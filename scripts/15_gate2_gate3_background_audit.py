#!/usr/bin/env python3
"""
v2.0.2 Gate 3 control suite:
  1. Reclassify rho & opn1lw1 in GSE103692 to local_tissue (Dang et al. 2018
     dissected larval heads containing the olfactory pits).
  2. Mouse GSE239969 (n=140 mOSNs): 2x2 Fisher overlap of Npy1r, Plcb2, Npy,
     and Trpc2 against Acta2/Myh11/Pecam1/Hbb-bs, plus genes-detected-per-cell
     comparison (Mann-Whitney U) between Npy1r+ and Npy1r- mOSNs.
  3. Zebrafish GSE103692 (n=47 OMP+ OSNs): 2x2 Fisher overlap of npy1r against
     acta2, col1a1a, krt4, and rho, plus genes-detected-per-cell comparison.
  4. Recompile Supplementary_Data_Tables.xlsx and bump .zenodo.json & CITATION.cff to 2.0.2.
"""

import gzip
import importlib.util
import json
import py_compile
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path.home() / "olfaction_reanalysis"
REPO = Path.home() / "Downloads" / "olfaction_npy_insr_repo"
OUT_P3_WORK = ROOT / "results" / "phase3_validation"
OUT_P3_REPO = REPO / "results" / "phase3_validation"


def wilson(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return round(100.0 * max(0.0, c - h), 2), round(100.0 * min(1.0, c + h), 2)


def save_both(df: pd.DataFrame, fname: str):
    df.to_csv(OUT_P3_WORK / fname, index=False)
    df.to_csv(OUT_P3_REPO / fname, index=False)


# 1. Zebrafish GSE103692: reclassify rho/opn1lw1 + run overlap & depth test
def run_zebrafish_audit():
    sc_path = ROOT / "data" / "external_validation" / "zebrafish_gse103692" / "GSE103692_sc_counts.txt.gz"
    with gzip.open(sc_path, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    n = df.shape[1]
    idx_lower = {str(g).lower(): g for g in df.index}

    panel = [
        ("positive_control", "ompb", "canonical ciliated OSN marker"),
        ("target", "npy1r", "primary target receptor"),
        ("target", "npy8ar", "zebrafish Y1-family paralog"),
        ("target", "npy", "neuropeptide Y ligand"),
        ("target", "npy2r", "Y2-family paralog"),
        ("target", "insra", "insulin receptor paralog a"),
        ("target", "insrb", "insulin receptor paralog b"),
        ("distant_tissue", "ins", "pancreatic beta-cell hormone"),
        ("distant_tissue", "gcga", "pancreatic alpha-cell hormone"),
        ("distant_tissue", "hbaa1", "erythroid alpha-globin"),
        ("distant_tissue", "myod1", "skeletal muscle myogenic TF"),
        ("distant_tissue", "fabp10a", "hepatocyte fatty-acid binding protein"),
        ("local_tissue", "rho", "retinal rod opsin; co-dissected larval head tissue (Dang 2018 Methods)"),
        ("local_tissue", "opn1lw1", "retinal cone opsin; co-dissected larval head tissue (Dang 2018 Methods)"),
        ("local_tissue", "krt4", "surface/olfactory epithelial keratin"),
        ("local_tissue", "acta2", "vascular smooth muscle actin in head/lamina propria"),
        ("local_tissue", "col1a1a", "stromal fibroblast collagen in head/lamina propria"),
    ]
    rows = []
    for cls, g, reason in panel:
        if g.lower() not in idx_lower:
            continue
        rg = idx_lower[g.lower()]
        v = df.loc[rg].astype(float)
        k0, k5, k10 = int((v > 0).sum()), int((v >= 5).sum()), int((v >= 10).sum())
        lo, hi = wilson(k0, n)
        rows.append({
            "control_class": cls, "class_reason": reason, "gene": rg, "n_cells": n,
            "n_gt0": k0, "pct_gt0": round(100.0 * k0 / n, 2), "wilson_95_lo": lo, "wilson_95_hi": hi,
            "n_ge5": k5, "pct_ge5": round(100.0 * k5 / n, 2),
            "n_ge10": k10, "pct_ge10": round(100.0 * k10 / n, 2),
            "max_count": round(float(v.max()), 2),
        })
    out = pd.DataFrame(rows)
    save_both(out, "zebrafish_gse103692_background_controls.csv")
    dist = out[out["control_class"] == "distant_tissue"]
    print(f"=== 1. ZEBRAFISH GSE103692 (n={n}) ===")
    print(f"distant_tissue (5 genes) pct_gt0 range: {dist['pct_gt0'].min():.2f}% to {dist['pct_gt0'].max():.2f}% "
          f"(pooled {int(dist['n_gt0'].sum())}/{int(dist['n_cells'].sum())})")

    # Overlap test for npy1r against local_tissue markers
    npy1r_pos = df.loc[idx_lower["npy1r"]].astype(float) > 0
    n_genes_per_cell = (df.astype(float) > 0).sum(axis=0)
    u_stat, u_p = mannwhitneyu(n_genes_per_cell[npy1r_pos], n_genes_per_cell[~npy1r_pos], alternative="two-sided")
    print(f"n_genes detected per cell: npy1r+ median={n_genes_per_cell[npy1r_pos].median():.1f} "
          f"(n={int(npy1r_pos.sum())}) vs npy1r- median={n_genes_per_cell[~npy1r_pos].median():.1f} "
          f"(n={int((~npy1r_pos).sum())}), Mann-Whitney p={u_p:.5f}")

    ov_rows = []
    for mk in ["acta2", "col1a1a", "krt4", "rho"]:
        mk_pos = df.loc[idx_lower[mk]].astype(float) > 0
        a = int((npy1r_pos & mk_pos).sum())
        b = int((npy1r_pos & ~mk_pos).sum())
        c = int((~npy1r_pos & mk_pos).sum())
        d = int((~npy1r_pos & ~mk_pos).sum())
        or_val, p_val = fisher_exact([[a, b], [c, d]])
        ov_rows.append({
            "target": "npy1r", "marker": mk,
            "target_pos_marker_pos": a, "target_pos_marker_neg": b,
            "target_neg_marker_pos": c, "target_neg_marker_neg": d,
            "pct_marker_in_target_pos": round(100.0 * a / (a + b), 2),
            "pct_marker_in_target_neg": round(100.0 * c / (c + d), 2),
            "odds_ratio": round(float(or_val), 3) if np.isfinite(or_val) else np.inf,
            "fisher_p": round(float(p_val), 5),
        })
    ov_df = pd.DataFrame(ov_rows)
    save_both(ov_df, "zebrafish_gse103692_npy1r_local_overlap.csv")
    print(ov_df.to_string(index=False))


# 2. Mouse GSE239969: overlap controls for Plcb2, Npy, Trpc2 + n_genes per cell
def run_mouse_overlap_controls():
    spec = importlib.util.spec_from_file_location("p02", ROOT / "scripts" / "02_phase1_gene_audit.py")
    p02 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p02)

    fpkm_path = sorted((ROOT / "data" / "geo_GSE240128").glob("*fpkm*"))[0]
    df = pd.read_csv(fpkm_path, sep="\t", index_col=0)
    if "Omp" in df.index or "Gnal" in df.index:
        df = df.T

    ad = sc.AnnData(np.log1p(df.values.astype(np.float32)))
    ad.obs_names = df.index.astype(str)
    ad.var_names = df.columns.astype(str)
    score_cols = []
    for lin, gs in p02.LINEAGE_MARKERS.items():
        present = [g for g in gs if g in ad.var_names]
        if present:
            sc.tl.score_genes(ad, present, score_name=f"score_{lin}")
            score_cols.append(f"score_{lin}")
    ad.obs["rough_lineage"] = ad.obs[score_cols].idxmax(axis=1).str.replace("score_", "", regex=False)
    sub = df.loc[(ad.obs["rough_lineage"] == "mOSN").values]
    assert len(sub) == 140

    # Genes detected per cell (depth/quality check)
    n_genes = (sub.astype(float) > 0).sum(axis=1)
    print("\n=== 2. MOUSE GSE239969 (n=140 mOSNs) OVERLAP CONTROLS & DEPTH ===")
    depth_rows = []
    for tg in ["Npy1r", "Plcb2", "Npy", "Trpc2", "Acta2"]:
        pos = sub[tg].astype(float) > 0
        u_stat, u_p = mannwhitneyu(n_genes[pos], n_genes[~pos], alternative="two-sided")
        depth_rows.append({
            "gene": tg, "n_pos": int(pos.sum()), "n_neg": int((~pos).sum()),
            "median_genes_pos": round(float(n_genes[pos].median()), 1),
            "median_genes_neg": round(float(n_genes[~pos].median()), 1),
            "mean_genes_pos": round(float(n_genes[pos].mean()), 1),
            "mean_genes_neg": round(float(n_genes[~pos].mean()), 1),
            "mannwhitney_p": round(float(u_p), 5),
        })
    depth_df = pd.DataFrame(depth_rows)
    save_both(depth_df, "mouse_gse239969_depth_by_gene.csv")
    print("Genes detected per cell (pos vs neg):")
    print(depth_df.to_string(index=False))

    # 2x2 overlap of Npy1r, Plcb2, Npy, Trpc2 against Acta2 (and Myh11, Pecam1, Hbb-bs)
    ctrl_rows = []
    for tg in ["Npy1r", "Plcb2", "Npy", "Trpc2"]:
        tg_pos = sub[tg].astype(float) > 0
        for mk in ["Acta2", "Myh11", "Pecam1", "Hbb-bs"]:
            mk_pos = sub[mk].astype(float) > 0
            a = int((tg_pos & mk_pos).sum())
            b = int((tg_pos & ~mk_pos).sum())
            c = int((~tg_pos & mk_pos).sum())
            d = int((~tg_pos & ~mk_pos).sum())
            or_val, p_val = fisher_exact([[a, b], [c, d]])
            ctrl_rows.append({
                "target": tg, "marker": mk,
                "target_pos_marker_pos": a, "target_pos_marker_neg": b,
                "target_neg_marker_pos": c, "target_neg_marker_neg": d,
                "pct_marker_in_target_pos": round(100.0 * a / (a + b), 2),
                "pct_marker_in_target_neg": round(100.0 * c / (c + d), 2),
                "odds_ratio": round(float(or_val), 3) if np.isfinite(or_val) else np.inf,
                "fisher_p": round(float(p_val), 5),
            })
    ctrl_df = pd.DataFrame(ctrl_rows)
    save_both(ctrl_df, "mouse_gse239969_sparse_gene_overlap_controls.csv")
    print("\nSparse-gene overlap with Acta2:")
    print(ctrl_df[ctrl_df["marker"] == "Acta2"].to_string(index=False))


# 3. Recompile workbook & set version 2.0.2 in .zenodo.json and CITATION.cff
def recompile_and_bump():
    shutil.copy2(__file__, REPO / "scripts" / "15_gate2_gate3_background_audit.py")
    for pyf in sorted((REPO / "scripts").glob("*.py")):
        py_compile.compile(str(pyf), doraise=True)

    res_dir = REPO / "results"
    csvs = sorted(res_dir.rglob("*.csv"))
    out_xlsx = res_dir / "Supplementary_Data_Tables.xlsx"
    index_rows, dfs, used = [], [], set()
    for p in csvs:
        rel = str(p.relative_to(res_dir))
        name = p.stem[:31]
        while name in used:
            name = name[:29] + "_2"
        used.add(name)
        df = pd.read_csv(p)
        index_rows.append({"Sheet_Name": name, "Source_CSV": rel, "Rows": len(df), "Columns": len(df.columns)})
        dfs.append((name, df))
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        pd.DataFrame(index_rows).to_excel(writer, sheet_name="00_Table_Index", index=False)
        for name, df in dfs:
            df.to_excel(writer, sheet_name=name, index=False)
    print(f"\nRecompiled {len(csvs)} CSVs into {out_xlsx}")

    # Set version 2.0.2 in .zenodo.json and CITATION.cff
    z = REPO / ".zenodo.json"
    zd = json.loads(z.read_text())
    zd["version"] = "v2.0.2"
    z.write_text(json.dumps(zd, indent=2) + "\n")

    c = REPO / "CITATION.cff"
    ct = c.read_text()
    for old in ['version: 2.0.0', 'version: "2.0.0"', 'version: 2.0.1', 'version: "2.0.1"']:
        ct = ct.replace(old, 'version: "2.0.2"')
    c.write_text(ct)
    print("Set version to 2.0.2 in .zenodo.json and CITATION.cff.")


if __name__ == "__main__":
    run_zebrafish_audit()
    run_mouse_overlap_controls()
    recompile_and_bump()
    print("\nALL v2.0.2 CONTROLS COMPLETE.")