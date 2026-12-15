#!/usr/bin/env python3
"""
Phase 3A: External Validation
  1. GSE151346 (Brann et al. 2020) - Independent Adult Mouse Whole Olfactory Mucosa (WOM)
  2. GSE190330 (Katreddi et al. 2022) - Mouse Vomeronasal Organ (VNO, Trpc2+ VSNs)
"""

import gzip
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio
from scipy import sparse

ROOT = Path.home() / "olfaction_reanalysis"
VAL_DIR = ROOT / "data" / "external_validation"
OUT_DIR = ROOT / "results" / "phase3_validation"
for d in (VAL_DIR, OUT_DIR):
    d.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(ROOT / "tmp")

TARGET_GENES = ["Npy", "Npy1r", "Npy2r", "Npy5r", "Trpc2", "Xndc1", "Plcb2", "Gnaq", "Insr", "Lepr", "Cnr1"]

DOWNLOADS = [
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151346/suppl/GSE151346_MOE_all_counts.csv.gz",
     VAL_DIR / "GSE151346_MOE_all_counts.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151346/suppl/GSE151346_MOE_metadata.tsv.gz",
     VAL_DIR / "GSE151346_MOE_metadata.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190330/suppl/GSE190330_barcodes.tsv.gz",
     VAL_DIR / "GSE190330_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190330/suppl/GSE190330_features.tsv.gz",
     VAL_DIR / "GSE190330_features.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190330/suppl/GSE190330_matrix.mtx.gz",
     VAL_DIR / "GSE190330_matrix.mtx.gz"),
]


def start_caffeinate():
    caf = shutil.which("caffeinate")
    return subprocess.Popen([caf, "-i", "-w", str(os.getpid())]) if caf else None


def download_all():
    print("=== DOWNLOADING EXTERNAL VALIDATION MATRICES (~245 MB TOTAL) ===")
    for url, dest in DOWNLOADS:
        if dest.exists() and dest.stat().st_size > 10_000:
            print(f"  Already present: {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
            continue
        print(f"  Downloading {dest.name} ...")
        subprocess.run(
            ["curl", "-L", "-C", "-", "--retry", "5", "--retry-delay", "3", "-o", str(dest), url],
            check=True,
        )


def validate_gse151346():
    print("\n=== 1. VALIDATION: GSE151346 (ADULT MOUSE WHOLE OLFACTORY MUCOSA) ===")
    meta = pd.read_csv(VAL_DIR / "GSE151346_MOE_metadata.tsv.gz", sep="\t", index_col=0)
    print(f"  Metadata shape: {meta.shape}; columns: {list(meta.columns)}")

    # Pick the author cell-type annotation column automatically
    ct_col = None
    for cand in ["leiden_name", "celltype", "cell_type", "CellType", "cluster_name"]:
        for c in meta.columns:
            if cand.lower() in c.lower():
                ct_col = c
                break
        if ct_col:
            break
    if ct_col is None:
        ct_col = meta.columns[0]
    print(f"  Using metadata cell-type column: '{ct_col}'")

    # Stream genes x cells CSV to extract only target genes + total counts per cell
    counts_path = VAL_DIR / "GSE151346_MOE_all_counts.csv.gz"
    target_set = set(TARGET_GENES) | {"Omp", "Plp1", "Acta2", "Rgs5", "Trpm5", "Foxi1"}
    found_rows = {}
    with gzip.open(counts_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split(",")
        cell_names = [h.strip('"') for h in header[1:]]
        totals = np.zeros(len(cell_names), dtype=np.float64)
        for line in fh:
            idx = line.find(",")
            if idx == -1:
                continue
            gene = line[:idx].strip('"')
            if gene in target_set:
                vals = np.fromstring(line[idx + 1:], sep=",", dtype=np.float32)
                found_rows[gene] = vals
                totals += vals
            else:
                vals = np.fromstring(line[idx + 1:], sep=",", dtype=np.float32)
                totals += vals

    print(f"  Parsed {len(cell_names):,} cells; found target genes: {sorted(found_rows.keys())}")
    expr_df = pd.DataFrame(found_rows, index=cell_names)
    # Normalize to log1p(CP10K)
    scale = np.where(totals > 0, 1e4 / totals, 0.0)
    expr_df = np.log1p(expr_df.mul(scale, axis=0))

    common = expr_df.index.intersection(meta.index)
    expr_df = expr_df.loc[common].copy()
    expr_df["cell_type"] = meta.loc[common, ct_col].astype(str).values

    genes_show = [g for g in TARGET_GENES if g in expr_df.columns]
    pct_tab = expr_df.groupby("cell_type")[genes_show].apply(lambda x: (x > 0).mean() * 100.0).round(1)
    pct_tab.insert(0, "n_cells", expr_df.groupby("cell_type").size())
    pct_tab = pct_tab.sort_values("n_cells", ascending=False)
    pct_tab.to_csv(OUT_DIR / "GSE151346_adult_WOM_pct_expressing.csv")

    print("\n--- GSE151346 Adult WOM: % Cells Expressing by Author Cell Type ---")
    print(pct_tab.to_string())


def validate_gse190330():
    print("\n=== 2. VALIDATION: GSE190330 (MOUSE VNO scRNA-seq, Trpc2+ VSNs) ===")
    barcodes = pd.read_csv(VAL_DIR / "GSE190330_barcodes.tsv.gz", sep="\t", header=None)[0].values
    feats = pd.read_csv(VAL_DIR / "GSE190330_features.tsv.gz", sep="\t", header=None)
    gene_names = feats[1].astype(str).values if feats.shape[1] >= 2 else feats[0].astype(str).values

    mat = sio.mmread(VAL_DIR / "GSE190330_matrix.mtx.gz").tocsr()
    # Standard 10x MTX is genes x cells -> transpose to cells x genes
    if mat.shape[0] == len(gene_names) and mat.shape[1] == len(barcodes):
        mat = mat.T.tocsr()
    print(f"  Loaded VNO matrix: {mat.shape[0]:,} cells x {mat.shape[1]:,} genes")

    # Basic QC: >= 500 UMIs and >= 200 genes
    cell_umis = np.asarray(mat.sum(axis=1)).ravel()
    cell_ngenes = np.diff(mat.indptr)
    keep = (cell_umis >= 500) & (cell_ngenes >= 200)
    mat = mat[keep]
    cell_umis = cell_umis[keep]
    print(f"  Post-QC VNO cells: {mat.shape[0]:,}")

    # Normalize to log1p(CP10K)
    inv_u = 1e4 / np.maximum(cell_umis, 1.0)
    mat_norm = sparse.diags(inv_u) @ mat
    mat_norm.data = np.log1p(mat_norm.data)

    # Map gene names to column indices (keep first occurrence if duplicated)
    g2i = {}
    for idx, g in enumerate(gene_names):
        if g not in g2i:
            g2i[g] = idx

    vno_markers = {
        "mVSN_apical": ["Omp", "Trpc2", "Gnai2", "Nrp2"],
        "mVSN_basal": ["Omp", "Trpc2", "Gnao1", "Robo2"],
        "iVSN": ["Gap43", "Gng8", "Stmn2"],
        "Progenitor_INP_GBC": ["Neurog1", "Neurod1", "Ascl1"],
        "HBC": ["Krt5", "Krt14"],
        "SUS": ["Cyp2g1", "Sox2", "Epcam"],
        "OEC": ["Plp1", "Fabp7", "S100b"],
        "VSMC_Pericyte": ["Acta2", "Rgs5", "Tagln", "Myh11"],
        "Fibroblast": ["Col1a1", "Col1a2", "Dcn"],
        "Endothelial": ["Pecam1", "Cdh5"],
        "Immune": ["Ptprc", "C1qa"],
    }

    def get_col(g):
        if g not in g2i:
            return None
        return np.asarray(mat_norm[:, g2i[g]].todense()).ravel()

    # Score each cell by Z-scored marker mean
    score_dict = {}
    for ct, gs in vno_markers.items():
        cols = [get_col(g) for g in gs if g in g2i]
        if cols:
            score_dict[ct] = np.mean(cols, axis=0)
    sc_df = pd.DataFrame(score_dict)
    sc_z = (sc_df - sc_df.mean()) / (sc_df.std() + 1e-6)
    cell_types = sc_z.idxmax(axis=1).values

    t_dict = {}
    for g in TARGET_GENES:
        c = get_col(g)
        if c is not None:
            t_dict[g] = c
    t_df = pd.DataFrame(t_dict)
    t_df["cell_type"] = cell_types

    genes_show = [g for g in TARGET_GENES if g in t_df.columns]
    pct_tab = t_df.groupby("cell_type")[genes_show].apply(lambda x: (x > 0).mean() * 100.0).round(1)
    pct_tab.insert(0, "n_cells", t_df.groupby("cell_type").size())
    pct_tab = pct_tab.sort_values("n_cells", ascending=False)
    pct_tab.to_csv(OUT_DIR / "GSE190330_VNO_pct_expressing.csv")

    print("\n--- GSE190330 Mouse VNO: % Cells Expressing by Lineage ---")
    print(pct_tab.to_string())

    if "Trpc2" in t_df.columns:
        trpc2_pos = t_df[t_df["Trpc2"] > 0]
        print(f"\n--- Direct Check inside Trpc2+ VNO Cells (n = {len(trpc2_pos):,}) ---")
        for g in ["Npy", "Npy1r", "Npy2r", "Npy5r", "Plcb2", "Gnaq", "Insr"]:
            if g in trpc2_pos.columns:
                pct = 100.0 * (trpc2_pos[g] > 0).mean()
                print(f"  {g:<8}: {pct:5.2f}% expressing (mean log1p = {trpc2_pos[g].mean():.4f})")


def main():
    caf = start_caffeinate()
    try:
        download_all()
        validate_gse151346()
        validate_gse190330()
        print("\nPhase 3A external validation complete. Results saved in:", OUT_DIR)
    finally:
        if caf is not None and caf.poll() is None:
            caf.terminate()


if __name__ == "__main__":
    main()