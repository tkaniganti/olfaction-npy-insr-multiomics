#!/usr/bin/env python3
"""
Phase 3C: Adult Zebrafish Olfactory Epithelium scRNA-seq Audit
Dataset: Chen et al. (2025), Water Biology and Security (NCBI GEO: GSE283486)
Downloads GSE283486_RAW.tar (49.5 MB), loads CTR and CAS 10x matrices, and audits
npy, teleost Y-receptor paralogs, trpc2a/b, plcb1-4, plcxd1, gnaq, and insra/b.
"""

import os
import re
import shutil
import subprocess
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path.home() / "olfaction_reanalysis"
ZF_DIR = ROOT / "data" / "external_validation" / "zebrafish_chen2025"
OUT_DIR = ROOT / "results" / "phase3_validation"
TMP_DIR = ROOT / "tmp"
for d in (ZF_DIR, OUT_DIR, TMP_DIR):
    d.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(TMP_DIR)

TAR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283486/suppl/GSE283486_RAW.tar"
TAR_PATH = ZF_DIR / "GSE283486_RAW.tar"
UNPACK_DIR = ZF_DIR / "unpacked"

# Chen et al. (2025) canonical zebrafish (GRCz11) markers + niche markers
ZF_MARKERS = {
    "Ciliated_OSN": ["ompa", "ompb", "cnga2b", "gnal", "adcy3b"],
    "Microvillous_OSN": ["trpc2b", "trpc2a", "v2rl1", "cgna", "s100z", "gnao1b"],
    "Crypt_OSN": ["ora4", "s100b", "pvalb7"],
    "Immature_OSN": ["gap43", "stmn1b", "neurod4", "gng8"],
    "GBC": ["sox2", "ascl1b", "pcna", "neurod1"],
    "HBC": ["tp63", "krt5", "six1b"],
    "Sustentacular": ["epas1a", "epas1b", "cyp1c1", "krt8", "sult1st6"],
    "Vascular_Stromal": ["acta2", "tagln", "rgs5a", "kdrl", "flt4", "col1a1a", "pdgfrb"],
    "Immune": ["il7r", "il2rb", "cd74b", "il1fma", "mpeg1.1", "ptprc", "marco"],
}

TARGET_PREFIXES = ("npy", "trpc2", "plcb", "plcxd", "gnaq", "gnao", "insr", "lepr", "cnr1")


def download_and_unpack():
    if not TAR_PATH.exists() or TAR_PATH.stat().st_size < 10_000_000:
        print(f"Downloading {TAR_URL} ...")
        subprocess.run(
            ["curl", "-L", "-C", "-", "--retry", "5", "-o", str(TAR_PATH), TAR_URL],
            check=True,
        )
    else:
        print(f"Already present: {TAR_PATH.name} ({TAR_PATH.stat().st_size / 1e6:.1f} MB)")

    UNPACK_DIR.mkdir(exist_ok=True)
    if not any(UNPACK_DIR.iterdir()):
        print("Unpacking GSE283486_RAW.tar ...")
        with tarfile.open(TAR_PATH, "r:*") as tf:
            tf.extractall(UNPACK_DIR)
        # Unpack any nested .tar.gz archives inside
        for nested in list(UNPACK_DIR.rglob("*.tar.gz")) + list(UNPACK_DIR.rglob("*.tgz")):
            sub = nested.parent / nested.name.replace(".tar.gz", "").replace(".tgz", "")
            sub.mkdir(exist_ok=True)
            with tarfile.open(nested, "r:*") as tf:
                tf.extractall(sub)

    all_files = sorted([p for p in UNPACK_DIR.rglob("*") if p.is_file()])
    print(f"Unpacked {len(all_files)} file(s):")
    for p in all_files:
        print(f"  {p.relative_to(UNPACK_DIR)} ({p.stat().st_size / 1e6:.2f} MB)")
    return all_files


def load_samples(all_files):
    adatas = []

    # Case 1: .h5 files
    h5_files = [p for p in all_files if p.suffix == ".h5"]
    if h5_files:
        for f in h5_files:
            print(f"  Loading 10x HDF5: {f.name}")
            ad = sc.read_10x_h5(f)
            ad.var_names_make_unique()
            ad.obs["sample"] = f.stem
            adatas.append(ad)
        return adatas

    # Case 2: 10x MTX files (either standard folder or GSM-prefixed triplets)
    mtx_files = [p for p in all_files if p.name.endswith(("matrix.mtx.gz", "matrix.mtx"))]
    if mtx_files:
        for mtx in mtx_files:
            # Strip trailing matrix.mtx(.gz) to find prefix
            prefix = re.sub(r"[_.-]?matrix\.mtx(\.gz)?$", "", mtx.name)
            parent = mtx.parent
            if prefix == "":
                # Standard Cell Ranger directory
                sample_name = parent.name
                print(f"  Loading 10x MTX dir: {sample_name}")
                ad = sc.read_10x_mtx(parent, var_names="gene_symbols", make_unique=True)
                ad.obs["sample"] = sample_name
                adatas.append(ad)
            else:
                # GSM-prefixed triplet in flat folder -> symlink into temp 10x dir
                sample_name = prefix
                print(f"  Loading prefixed 10x triplet: {sample_name}")
                sym_dir = TMP_DIR / f"chen2025_{sample_name}"
                if sym_dir.exists():
                    shutil.rmtree(sym_dir)
                sym_dir.mkdir(parents=True)

                bc = next((p for p in parent.iterdir() if p.name.startswith(prefix) and "barcode" in p.name.lower()), None)
                ft = next((p for p in parent.iterdir() if p.name.startswith(prefix) and ("feature" in p.name.lower() or "gene" in p.name.lower())), None)
                if bc is None or ft is None:
                    raise FileNotFoundError(f"Could not find companion barcodes/features for {mtx.name}")

                mtx_dst = "matrix.mtx.gz" if mtx.name.endswith(".gz") else "matrix.mtx"
                bc_dst = "barcodes.tsv.gz" if bc.name.endswith(".gz") else "barcodes.tsv"
                ft_base = "features.tsv" if "feature" in ft.name.lower() else "genes.tsv"
                ft_dst = ft_base + (".gz" if ft.name.endswith(".gz") else "")

                os.symlink(mtx.resolve(), sym_dir / mtx_dst)
                os.symlink(bc.resolve(), sym_dir / bc_dst)
                os.symlink(ft.resolve(), sym_dir / ft_dst)

                ad = sc.read_mtx(mtx).T
                ad.X = ad.X.tocsr()
                bc_df = pd.read_csv(bc, sep="\t", header=None)
                ft_df = pd.read_csv(ft, sep="\t", header=None)
                sym_col = 1 if (ft_df.shape[1] >= 2 and str(ft_df.iloc[0, 1]) != "Gene Expression") else 0
                ad.obs_names = bc_df[0].astype(str).values
                ad.var_names = ft_df[sym_col].astype(str).values
                ad.var_names_make_unique()
                ad.obs["sample"] = sample_name
                adatas.append(ad)
        return adatas



def main():
    all_files = download_and_unpack()
    adatas = load_samples(all_files)

    adata = adatas[0] if len(adatas) == 1 else sc.concat(adatas, label="sample_idx", index_unique="-")
    print(f"\nCombined raw adult zebrafish OE matrix: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    print("Sample counts:", adata.obs["sample"].value_counts().to_dict())

    # Label CTR vs CAS based on sample name (fallback: keep sample name)
    def map_cond(s: str) -> str:
        sl = s.lower()
        if "ctr" in sl or "ctrl" in sl or "control" in sl:
            return "CTR"
        if "cas" in sl or "alarm" in sl:
            return "CAS"
        return s

    adata.obs["condition"] = adata.obs["sample"].astype(str).map(map_cond)

    # Chen et al. (2025) QC: 250 <= n_genes <= 2500, mito <= 15%
    adata.var["mt"] = adata.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    adata = adata[
        (adata.obs["n_genes_by_counts"] >= 250)
        & (adata.obs["n_genes_by_counts"] <= 2500)
        & (adata.obs["pct_counts_mt"] <= 15.0)
    ].copy()
    print(f"Post-QC adult zebrafish OE cells: {adata.n_obs:,} (Chen et al. reported 10,587)")
    print("Post-QC by condition:", adata.obs["condition"].value_counts().to_dict())

    # Discover target paralogs (case-insensitive)
    target_genes = sorted([g for g in adata.var_names if g.lower().startswith(TARGET_PREFIXES)])
    print(f"\nDetected target genes ({len(target_genes)}): {target_genes}")

    # 1. Global raw UMI detection check (before log normalization)
    X_raw = adata[:, target_genes].X
    X_raw = X_raw.toarray() if hasattr(X_raw, "toarray") else np.asarray(X_raw)
    print("\n=== 1. GLOBAL 10x DETECTION ACROSS ALL POST-QC ADULT ZF OE CELLS ===")
    rows = []
    for idx, g in enumerate(target_genes):
        v = X_raw[:, idx]
        pos = v[v > 0]
        if len(pos) > 0 or g.lower().startswith(("npy", "trpc2", "plcb", "insr")):
            rows.append({
                "gene": g,
                "n_pos_cells": int(len(pos)),
                "pct_all_cells": round(100.0 * len(pos) / adata.n_obs, 2),
                "max_umi": int(pos.max()) if len(pos) else 0,
                "mean_umi_in_pos": round(float(pos.mean()), 2) if len(pos) else 0.0,
            })
    glob_df = pd.DataFrame(rows).sort_values("n_pos_cells", ascending=False)
    print(glob_df.to_string(index=False))

    # Normalize log1p(CP10K)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Lineage assignment via Z-scored marker panel
    lower_map = {g.lower(): g for g in adata.var_names}
    score_dict = {}
    for lin, markers in ZF_MARKERS.items():
        present = [lower_map[m.lower()] for m in markers if m.lower() in lower_map]
        if not present:
            continue
        Xm = adata[:, present].X
        Xm = Xm.toarray() if hasattr(Xm, "toarray") else np.asarray(Xm)
        score_dict[lin] = pd.Series(Xm.mean(axis=1), index=adata.obs_names)
    sc_df = pd.DataFrame(score_dict)
    sc_z = (sc_df - sc_df.mean()) / (sc_df.std() + 1e-6)
    adata.obs["zf_lineage"] = sc_z.idxmax(axis=1).values

    X_t = adata[:, target_genes].X
    X_t = X_t.toarray() if hasattr(X_t, "toarray") else np.asarray(X_t)
    t_df = pd.DataFrame(X_t, columns=target_genes, index=adata.obs_names)
    t_df["zf_lineage"] = adata.obs["zf_lineage"].values
    t_df["condition"] = adata.obs["condition"].values

    key_cols = [
        g for g in [
            "npy", "npy1r", "npy2r", "npy2rl", "npy4r", "npy7r", "npy8ar", "npy8br",
            "trpc2b", "trpc2a", "plcb1", "plcb2", "plcb3", "plcb4", "plcxd1",
            "gnaq", "gnao1b", "insra", "insrb", "lepr", "cnr1"
        ] if g in t_df.columns
    ]

    # Save full combined table
    pct_all = t_df.groupby("zf_lineage")[target_genes].apply(lambda x: (x > 0).mean() * 100.0).round(1)
    pct_all.insert(0, "n_cells", t_df.groupby("zf_lineage").size())
    pct_all = pct_all.sort_values("n_cells", ascending=False)
    pct_all.to_csv(OUT_DIR / "zebrafish_chen2025_all_pct_expressing.csv")

    print("\n=== 2. ADULT ZEBRAFISH OE (ALL CELLS, CTR+CAS): % EXPRESSING BY LINEAGE ===")
    print(pct_all[["n_cells"] + key_cols].to_string())

    # Also print unstimulated CTR alone if present
    if "CTR" in t_df["condition"].values:
        ctr_df = t_df[t_df["condition"] == "CTR"]
        pct_ctr = ctr_df.groupby("zf_lineage")[target_genes].apply(lambda x: (x > 0).mean() * 100.0).round(1)
        pct_ctr.insert(0, "n_cells", ctr_df.groupby("zf_lineage").size())
        pct_ctr = pct_ctr.sort_values("n_cells", ascending=False)
        pct_ctr.to_csv(OUT_DIR / "zebrafish_chen2025_CTR_pct_expressing.csv")
        print("\n=== 3. ADULT ZEBRAFISH OE (UNSTIMULATED CTR ONLY): % EXPRESSING BY LINEAGE ===")
        print(pct_ctr[["n_cells"] + key_cols].to_string())

    # Direct comparison inside trpc2b+ microvillous vs ompb+ ciliated OSNs
    print("\n=== 4. DIRECT COMPARISON: trpc2b+ vs ompb+ ADULT ZEBRAFISH OSNs ===")
    chen_marker_rows = []
    for subset_label, mask in [
        ("ALL (CTR+CAS)", np.ones(adata.n_obs, dtype=bool)),
        ("CTR ONLY", (adata.obs["condition"] == "CTR").values),
    ]:
        if not mask.any():
            continue
        print(f"\n--- {subset_label} ---")
        for marker in ["trpc2b", "ompb"]:
            if marker not in lower_map:
                continue
            g_real = lower_map[marker]
            v = adata[:, g_real].X
            v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
            sub = t_df.loc[mask & (v > 0), key_cols]
            print(f"Inside {g_real}+ cells (n = {len(sub):,}):")
            for g in key_cols:
                k = int((sub[g] > 0).sum())
                pct = 100.0 * (sub[g] > 0).mean()
                mean_v = float(sub[g].mean())
                chen_marker_rows.append({
                    "condition_subset": subset_label,
                    "marker_subset": f"{g_real}+",
                    "n_cells": int(len(sub)),
                    "gene": g,
                    "n_expressing": k,
                    "pct_expressing": round(pct, 2),
                    "mean_log1p": round(mean_v, 4),
                })
                if pct >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb", "insr")):
                    print(f"  {g:<10}: {pct:5.2f}%  (mean log1p = {mean_v:.4f})")
    pd.DataFrame(chen_marker_rows).to_csv(
        OUT_DIR / "zebrafish_chen2025_marker_positive_osns.csv", index=False
    )
    glob_rows = []
    for g in key_cols:
        k = int((t_df[g] > 0).sum())
        glob_rows.append({
            "gene": g,
            "total_cells": int(len(t_df)),
            "n_expressing": k,
            "pct_expressing": round(100.0 * k / len(t_df), 4),
        })
    pd.DataFrame(glob_rows).to_csv(
        OUT_DIR / "zebrafish_chen2025_global_detection.csv", index=False
    )

    print("\nPhase 3C Chen et al. (2025) audit complete. Saved in:", OUT_DIR)


if __name__ == "__main__":
    main()