#!/usr/bin/env python3
"""
Phase 3C: Adult Zebrafish Olfactory Epithelium scRNA-seq Audit
Dataset: Takaoka et al. (2025), Genes to Cells (RIKEN CBS DOI: 10.60178/cbs.20241218-001)
Tests npy, teleost Y-receptor paralogs, trpc2a/b, plcb2, gnaq, and insra/b
across ciliated (ompb+) vs. microvillous (trpc2b+) OSNs and non-neuronal cells.
"""

import os
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path.home() / "olfaction_reanalysis"
ZF_DIR = ROOT / "data" / "external_validation" / "zebrafish_takaoka2025"
OUT_DIR = ROOT / "results" / "phase3_validation"
OUT_DIR.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(ROOT / "tmp")

# Zebrafish (GRCz11) lineage markers
ZF_MARKERS = {
    "mOSN_ciliated": ["ompb", "gnal", "cnga2a", "cnga2b", "adcy3b"],
    "mOSN_microvillous": ["trpc2b", "trpc2a", "s100z", "gnao1a", "gnao1b", "plcb2"],
    "OSN_crypt_kappe": ["ora4", "s100a10b", "tubb5"],
    "iOSN_progenitor": ["gap43", "neurod1", "neurog1", "ascl1a", "ascl1b", "pcna"],
    "Supporting_SUS": ["sox2", "epcam", "cyp2k19", "krt4", "cldn15la"],
    "Ionocyte": ["foxi3a", "foxi3b", "trpv6", "ceacam1"],
    "Vascular_Stromal": ["acta2", "tagln", "rgs5a", "col1a1a", "col1a2", "pdgfrb"],
    "Glia_OEC_like": ["plp1a", "plp1b", "s100b", "fabp7a", "fabp7b", "sox10"],
    "Immune": ["ptprc", "mpeg1.1", "mpx", "cd74a"],
}

TARGET_PREFIXES = ("npy", "trpc2", "plcb", "gnaq", "insr", "lepr", "cnr1")


def load_zebrafish_h5(zf_dir: Path):
    h5_files = sorted(zf_dir.rglob("*.h5"))
    if not h5_files:
        raise FileNotFoundError(
            f"No .h5 files found under {zf_dir}.\n"
            "Download the Cell Ranger HDF5 matrix from https://neurodata.riken.jp/id/20241218-001/ "
            "and place (and unzip, if zipped) into that folder."
        )
    print(f"Found {len(h5_files)} HDF5 file(s):")
    adatas = []
    for f in h5_files:
        print(f"  Loading {f.name} ...")
        ad = sc.read_10x_h5(f)
        ad.var_names_make_unique()
        ad.obs["sample"] = f.stem
        adatas.append(ad)
    if len(adatas) == 1:
        return adatas[0]
    return sc.concat(adatas, label="sample_id", index_unique="-")


def main():
    adata = load_zebrafish_h5(ZF_DIR)
    print(f"Raw zebrafish matrix: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    # Standard QC + log1p(CP10K)
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_cells(adata, min_counts=500)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    print(f"Post-QC zebrafish cells: {adata.n_obs:,}")

    # Case-insensitive gene lookup
    lower_map = {g.lower(): g for g in adata.var_names}

    # Discover all NPY, Y-receptor, TRPC2, PLCB, GNAQ, INSR paralogs present
    target_genes = sorted([
        g for g in adata.var_names
        if g.lower().startswith(TARGET_PREFIXES)
    ])
    print(f"\nDetected target paralogs ({len(target_genes)}): {target_genes}")

    # Assign lineages via Z-scored marker panel
    score_dict = {}
    for lin, markers in ZF_MARKERS.items():
        present = [lower_map[m.lower()] for m in markers if m.lower() in lower_map]
        if not present:
            continue
        X_m = adata[:, present].X
        X_m = X_m.toarray() if hasattr(X_m, "toarray") else np.asarray(X_m)
        score_dict[lin] = pd.Series(X_m.mean(axis=1), index=adata.obs_names)

    sc_df = pd.DataFrame(score_dict)
    sc_z = (sc_df - sc_df.mean()) / (sc_df.std() + 1e-6)
    adata.obs["zf_lineage"] = sc_z.idxmax(axis=1).values

    # Extract target gene expression
    X_t = adata[:, target_genes].X
    X_t = X_t.toarray() if hasattr(X_t, "toarray") else np.asarray(X_t)
    t_df = pd.DataFrame(X_t, columns=target_genes, index=adata.obs_names)
    t_df["zf_lineage"] = adata.obs["zf_lineage"].values

    pct_tab = t_df.groupby("zf_lineage")[target_genes].apply(lambda x: (x > 0).mean() * 100.0).round(1)
    pct_tab.insert(0, "n_cells", t_df.groupby("zf_lineage").size())
    pct_tab = pct_tab.sort_values("n_cells", ascending=False)
    pct_tab.to_csv(OUT_DIR / "zebrafish_takaoka2025_pct_expressing.csv")

    print("\n=== 1. ZEBRAFISH OE (TAKAOKA ET AL. 2025): % CELLS EXPRESSING BY LINEAGE ===")
    print(pct_tab.to_string())

    # Direct check inside trpc2b+ microvillous OSNs vs ompb+ ciliated OSNs
    print("\n=== 2. DIRECT COMPARISON: trpc2b+ vs ompb+ OSNs ===")
    for marker in ["trpc2b", "ompb"]:
        if marker not in lower_map:
            continue
        g_real = lower_map[marker]
        v = adata[:, g_real].X
        v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
        sub = t_df.loc[v > 0, target_genes]
        print(f"\nInside {g_real}+ cells (n = {len(sub):,}):")
        pcts = ((sub > 0).mean() * 100.0).round(2)
        for g, p in pcts.items():
            if p >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb2", "insr")):
                print(f"  {g:<14}: {p:5.2f}%  (mean log1p = {sub[g].mean():.4f})")

    print("\nPhase 3C zebrafish audit complete. Saved to:", OUT_DIR / "zebrafish_takaoka2025_pct_expressing.csv")


if __name__ == "__main__":
    main()