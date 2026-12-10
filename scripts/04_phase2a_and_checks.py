#!/usr/bin/env python3
"""
Phase 2A + Sanity Checks:
  1. GENCODE vM25 (+/- 10 kb) neighborhood check around Trpc2 & Npy TSS
  2. Remote file sizes for GSE239969 pre-merged LiMCA 3D contact maps
  3. Clean cell-type re-annotation & formal P4-7 -> P14 -> P28 rewiring stats (73.5k 10x cells)
"""

import gzip
import os
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

ROOT = Path.home() / "olfaction_reanalysis"
DATA_DIR = ROOT / "data" / "geo_GSE240128"
OUT_DIR = ROOT / "results" / "phase2a_scrna"
OUT_DIR.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(ROOT / "tmp")


def check_neighborhood():
    coords_path = ROOT / "results" / "phase2b_metatac" / "gencode_vM25_target_coords.csv"
    gtf_path = DATA_DIR / "gencode.vM25.basic.annotation.gtf.gz"
    coords = pd.read_csv(coords_path)
    targets = coords[coords["gene"].isin(["Trpc2", "Npy", "Npy1r", "Plcb2", "Insr", "Cnr1"])]
    print("=== 1. TARGET GENE COORDINATES (mm10 / GENCODE vM25) ===")
    print(targets.to_string(index=False))

    name_re = re.compile(r'gene_name "([^"]+)"')
    type_re = re.compile(r'gene_type "([^"]+)"')
    print("\n=== 2. NEIGHBORING GENES WITHIN +/- 10 KB OF Trpc2 & Npy TSS ===")
    for _, t in targets[targets["gene"].isin(["Trpc2", "Npy"])].iterrows():
        gene_name = t["gene"]
        chrom = t["chrom"]
        tss = int(t["tss"])
        hits = []
        with gzip.open(gtf_path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                p = line.split("\t")
                if p[2] == "gene" and p[0] == chrom:
                    s, e = int(p[3]), int(p[4])
                    if e >= tss - 10000 and s <= tss + 10000:
                        gn = name_re.search(p[8]).group(1)
                        gt = type_re.search(p[8]).group(1)
                        hits.append(f"{gn} ({gt}, {s}-{e}, {p[6]})")
        print(f"{gene_name} ({chrom}:{tss}): " + "; ".join(hits))


def check_limca_sizes():
    print("\n=== 3. GSE239969 PRE-MERGED LiMCA 3D CONTACT FILE SIZES ===")
    files = [
        "GSE239969_progenitor-1.allValidPairs.txt.gz",
        "GSE239969_progenitor-2.allValidPairs.txt.gz",
        "GSE239969_iOSN.allValidPairs.txt.gz",
        "GSE239969_mOSN.allValidPairs.txt.gz",
    ]
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239969/suppl/"
    for f in files:
        try:
            req = urllib.request.Request(base + f, method="HEAD")
            with urllib.request.urlopen(req, timeout=15) as resp:
                size_mb = int(resp.headers.get("Content-Length", 0)) / (1024 * 1024)
                print(f"  {f:<48} {size_mb:8.1f} MB")
        except Exception as exc:
            print(f"  {f:<48} ERROR: {exc}")


def run_phase2a_rna():
    print("\n=== 4. RUNNING PHASE 2A CLEAN 10x ANNOTATION & REWIRING STATS ===")
    adata = sc.read_h5ad(ROOT / "data" / "processed" / "MOE_10x_phase1_qc.h5ad")
    print(f"Loaded 10x AnnData: {adata.n_obs} cells x {adata.n_vars} genes")

    full_markers = {
        "HBC": ["Krt5", "Krt14", "Trp63"],
        "GBC": ["Ascl1", "Kit", "Top2a"],
        "INP": ["Neurog1", "Neurod1"],
        "iOSN": ["Gap43", "Gng8", "Stmn2"],
        "mOSN": ["Omp", "Gnal", "Cnga2"],
        "SUS": ["Cyp2g1", "Cyp1a2", "Sox2"],
        "MV_Brush": ["Trpm5", "Pou2f3", "Avil"],
        "MV_Ionocyte": ["Foxi1", "Cftr", "Ascl3"],
        "Bowmans": ["Sox9", "Bpifb9b", "Muc5b"],
        "OEC": ["Plp1", "Fabp7", "S100b"],
        "VSMC_Pericyte": ["Acta2", "Rgs5", "Myh11", "Tagln", "Pdgfrb"],
        "Fibroblast": ["Col1a1", "Col1a2", "Dcn", "Lum"],
        "Endothelial": ["Pecam1", "Cdh5", "Flt1"],
        "Macrophage": ["C1qa", "C1qb", "Adgre1"],
        "Immune": ["Ptprc", "Cd79a", "Cd3d"],
        "RBC": ["Hba-a1", "Hbb-bs", "Alas2"],
    }

    score_dict = {}
    for cell_type, genes in full_markers.items():
        present = [g for g in genes if g in adata.var_names]
        if not present:
            continue
        X_m = adata[:, present].X
        X_m = X_m.toarray() if hasattr(X_m, "toarray") else np.asarray(X_m)
        score_dict[cell_type] = pd.Series(X_m.mean(axis=1), index=adata.obs_names)

    m_df = pd.DataFrame(score_dict)
    m_df["leiden"] = adata.obs["leiden"].astype(str).values
    cl_means = m_df.groupby("leiden").mean()
    cl_z = (cl_means - cl_means.mean()) / (cl_means.std() + 1e-6)

    cl_map = {}
    for cl in cl_z.index:
        top_ct = cl_z.loc[cl].idxmax()
        if cl_means.loc[cl, "RBC"] > 1.5 and top_ct != "RBC":
            cl_map[cl] = "Ambient_RBC_mix"
        else:
            cl_map[cl] = top_ct

    adata.obs["cell_type_clean"] = adata.obs["leiden"].astype(str).map(cl_map)
    adata.obs["cluster_clean"] = (
        adata.obs["cell_type_clean"].astype(str) + "_c" + adata.obs["leiden"].astype(str)
    )

    ct_counts = pd.crosstab(adata.obs["cell_type_clean"], adata.obs["age"])
    ct_counts["Total"] = ct_counts.sum(axis=1)
    ct_counts = ct_counts.sort_values("Total", ascending=False)
    ct_counts.to_csv(OUT_DIR / "clean_celltype_counts_by_age.csv")
    print("\n--- CLEAN CELL-TYPE COUNTS BY AGE ---")
    print(ct_counts.to_string())

    out_h5ad = ROOT / "data" / "processed" / "MOE_10x_phase2_annotated.h5ad"
    adata.write_h5ad(out_h5ad, compression="gzip")
    print(f"\nSaved cleanly annotated AnnData to: {out_h5ad}")

    test_pairs = [
        ("OEC", "Npy"),
        ("VSMC_Pericyte", "Npy1r"),
        ("Fibroblast", "Npy1r"),
        ("Fibroblast", "Lepr"),
        ("MV_Brush", "Plcb2"),
        ("MV_Ionocyte", "Gnaq"),
        ("MV_Ionocyte", "Insr"),
        ("INP", "Insr"),
        ("iOSN", "Insr"),
        ("mOSN", "Insr"),
        ("SUS", "Insr"),
        ("mOSN", "Npy1r"),
        ("mOSN", "Npy"),
    ]

    ages_order = ["P4-7", "P14", "P28"]
    results = []
    for ct, gene in test_pairs:
        if gene not in adata.var_names:
            continue
        sub = adata[adata.obs["cell_type_clean"] == ct, gene]
        if sub.n_obs < 30:
            continue
        vals = sub.X.toarray().ravel() if hasattr(sub.X, "toarray") else np.asarray(sub.X).ravel()
        ages = sub.obs["age"].astype(str).values

        pct_by_age, mean_by_age, n_by_age = {}, {}, {}
        groups_vals, contingency = [], []
        for age in ages_order:
            v = vals[ages == age]
            n_by_age[age] = len(v)
            n_pos = int((v > 0).sum())
            pct_by_age[age] = round(100.0 * n_pos / len(v), 2) if len(v) else np.nan
            mean_by_age[age] = round(float(v.mean()), 4) if len(v) else np.nan
            if len(v) > 0:
                groups_vals.append(v)
                contingency.append([n_pos, len(v) - n_pos])

        kw_p = stats.kruskal(*groups_vals)[1] if len(groups_vals) >= 2 else np.nan
        cont_arr = np.array(contingency)
        if cont_arr.shape[0] >= 2 and cont_arr[:, 0].sum() > 0 and cont_arr[:, 1].sum() > 0:
            chi2_p = stats.chi2_contingency(cont_arr)[1]
        else:
            chi2_p = np.nan

        results.append({
            "cell_type": ct,
            "gene": gene,
            "n_P4_7": n_by_age["P4-7"],
            "n_P14": n_by_age["P14"],
            "n_P28": n_by_age["P28"],
            "pct_P4_7": pct_by_age["P4-7"],
            "pct_P14": pct_by_age["P14"],
            "pct_P28": pct_by_age["P28"],
            "mean_P4_7": mean_by_age["P4-7"],
            "mean_P14": mean_by_age["P14"],
            "mean_P28": mean_by_age["P28"],
            "chi2_p": chi2_p,
            "kruskal_p": kw_p,
        })

    res_df = pd.DataFrame(results)
    valid_p = res_df["chi2_p"].fillna(1.0).values
    order = np.argsort(valid_p)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(valid_p) + 1)
    res_df["chi2_fdr"] = np.minimum(1.0, valid_p * len(valid_p) / ranks)

    res_df.to_csv(OUT_DIR / "postnatal_rewiring_stats.csv", index=False)
    print("\n--- POSTNATAL REWIRING STATISTICAL TESTS (P4-7 -> P14 -> P28) ---")
    cols = ["cell_type", "gene", "n_P4_7", "n_P14", "n_P28", "pct_P4_7", "pct_P14", "pct_P28", "chi2_fdr"]
    print(res_df[cols].to_string(index=False))


if __name__ == "__main__":
    check_neighborhood()
    check_limca_sizes()
    run_phase2a_rna()