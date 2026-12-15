#!/usr/bin/env python3
"""
Phase 3C: Streaming Zebrafish Olfactory Epithelium Audit (Daniocell / Sur et al. 2023, GSE223922)
Extracts olfactory clusters and teleost NPY, Y-receptor, TRPC2, PLCB, GNAQ, and INSR paralogs
from the 2.68 GB MatrixMarket file using a fast gzcat | awk stream (<500 MB RAM).
"""

import gzip
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path.home() / "olfaction_reanalysis"
ZF_DIR = ROOT / "data" / "external_validation" / "zebrafish_daniocell"
OUT_DIR = ROOT / "results" / "phase3_validation"
TMP_DIR = ROOT / "tmp"
for d in (OUT_DIR, TMP_DIR):
    d.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(TMP_DIR)

MTX_PATH = ZF_DIR / "GSE223922_Sur2023_counts.mtx.gz"
CELLS_PATH = ZF_DIR / "GSE223922_Sur2023_counts_cols_cells.txt.gz"
GENES_PATH = ZF_DIR / "GSE223922_Sur2023_counts_rows_genes.txt.gz"
META_PATH = ZF_DIR / "GSE223922_Sur2023_metadata.tsv.gz"

TARGET_PREFIXES = ("npy", "trpc2", "plcb", "gnaq", "insr", "lepr", "cnr1")
MARKER_GENES = {
    "ompa", "ompb", "gnal", "cnga2a", "cnga2b", "s100z", "gnao1a", "gnao1b",
    "gap43", "neurod1", "neurog1", "sox2", "foxi3a", "foxi3b",
    "acta2", "rgs5a", "plp1a", "plp1b", "fabp7a", "fabp7b", "s100b",
}


def start_caffeinate():
    caf = shutil.which("caffeinate")
    return subprocess.Popen([caf, "-i", "-w", str(os.getpid())]) if caf else None


def main():
    caf = start_caffeinate()
    try:
        # 1. Load gene list and cell list (1-indexed for MatrixMarket)
        with gzip.open(GENES_PATH, "rt") as fh:
            genes = [line.strip() for line in fh if line.strip()]
        with gzip.open(CELLS_PATH, "rt") as fh:
            cells = [line.strip() for line in fh if line.strip()]
        print(f"Loaded {len(genes):,} genes and {len(cells):,} cells.")

        # Identify target gene row indices (1-based)
        row_to_gene = {}
        for idx, g in enumerate(genes, start=1):
            gl = g.lower()
            if gl.startswith(TARGET_PREFIXES) or gl in MARKER_GENES:
                row_to_gene[idx] = g
        target_genes = sorted(row_to_gene.values())
        print(f"Matched {len(target_genes)} target/marker genes:")
        print(" ", [g for g in target_genes if g.lower().startswith(TARGET_PREFIXES)])

        # 2. Load metadata and identify olfactory / taste clusters
        meta = pd.read_csv(META_PATH, sep="\t", low_memory=False)
        print(f"Metadata shape: {meta.shape}; columns: {list(meta.columns)}")

        # Search all object/string columns for olfactory / taste / OSN terms
        str_cols = [c for c in meta.columns if meta[c].dtype == object and c != "cell"]
        olf_mask = pd.Series(False, index=meta.index)
        for c in str_cols:
            olf_mask |= meta[c].astype(str).str.contains(
                r"olfac|tast|osn|nose|odor", case=False, na=False, regex=True
            )
        olf_meta = meta[olf_mask].copy()
        print(f"\nFound {len(olf_meta):,} olfactory/taste cells across metadata.")

        # Pick best cluster label column
        clust_col = "clust" if "clust" in olf_meta.columns else str_cols[0]
        tissue_col = "tissue" if "tissue" in olf_meta.columns else clust_col
        print("\n=== 1. DANIOCELL OLFACTORY/TASTE CLUSTERS ===")
        print(olf_meta.groupby([tissue_col, clust_col]).size().sort_values(ascending=False).head(30).to_string())

        # Map olfactory cells to 1-based MTX column indices
        cell_to_col = {c: idx for idx, c in enumerate(cells, start=1)}
        olf_meta["col_idx"] = olf_meta["cell"].map(cell_to_col)
        olf_meta = olf_meta.dropna(subset=["col_idx"]).copy()
        olf_meta["col_idx"] = olf_meta["col_idx"].astype(np.int64)
        col_to_pos = {int(c): i for i, c in enumerate(olf_meta["col_idx"].values)}
        row_to_pos = {r: i for i, r in enumerate(sorted(row_to_gene.keys()))}
        gene_order = [row_to_gene[r] for r in sorted(row_to_gene.keys())]

        # 3. Write temporary filter files for fast gzcat | awk streaming
        rows_tmp = TMP_DIR / "daniocell_target_rows.txt"
        cols_tmp = TMP_DIR / "daniocell_target_cols.txt"
        rows_tmp.write_text("\n".join(str(r) for r in sorted(row_to_gene.keys())) + "\n")
        cols_tmp.write_text("\n".join(str(c) for c in olf_meta["col_idx"].values) + "\n")

        print(
            f"\nStreaming {MTX_PATH.name} via gzcat | awk "
            f"({len(row_to_gene)} genes x {len(olf_meta):,} cells; typically 45–90 sec)..."
        )
        gzcat = shutil.which("gzcat") or shutil.which("zcat")
        awk_prog = (
            'BEGIN { '
            f'while ((getline r < "{rows_tmp}") > 0) R[r]=1; '
            f'while ((getline c < "{cols_tmp}") > 0) C[c]=1; '
            '} '
            'NR > 2 && ($1 in R) && ($2 in C) { print $1, $2, $3 }'
        )
        p1 = subprocess.Popen([gzcat, str(MTX_PATH)], stdout=subprocess.PIPE)
        p2 = subprocess.Popen(
            ["awk", awk_prog],
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            text=True,
            bufsize=1024 * 1024,
        )
        p1.stdout.close()

        mat = np.zeros((len(olf_meta), len(gene_order)), dtype=np.float32)
        n_hits = 0
        for line in p2.stdout:
            r_s, c_s, v_s = line.split()
            mat[col_to_pos[int(c_s)], row_to_pos[int(r_s)]] = float(v_s)
            n_hits += 1
        p2.stdout.close()
        p2.wait()
        p1.wait()
        print(f"Extracted {n_hits:,} non-zero entries.")

        # 4. Normalize to log1p(CP10K) using author nUMI
        numi = pd.to_numeric(olf_meta["nUMI"], errors="coerce").fillna(1000.0).values.astype(np.float32)
        scale = 1e4 / np.maximum(numi, 1.0)
        mat_norm = np.log1p(mat * scale[:, None])

        df = pd.DataFrame(mat_norm, columns=gene_order, index=olf_meta["cell"].values)
        df["clust"] = olf_meta[clust_col].astype(str).values
        df["stage"] = olf_meta["stage.group"].astype(str).values if "stage.group" in olf_meta.columns else "All"

        # Columns to display in summary tables
        show_genes = [g for g in gene_order if g.lower().startswith(TARGET_PREFIXES)]

        # Filter to clusters with >= 30 cells
        cl_counts = df["clust"].value_counts()
        keep_cl = cl_counts[cl_counts >= 30].index
        sub_df = df[df["clust"].isin(keep_cl)]

        pct_tab = sub_df.groupby("clust")[show_genes].apply(lambda x: (x > 0).mean() * 100.0).round(1)
        pct_tab.insert(0, "n_cells", sub_df.groupby("clust").size())
        # Add ompb and trpc2b percentages for instant OSN subtype identification
        for m in ["ompb", "trpc2b", "trpc2a"]:
            if m in sub_df.columns and m not in show_genes:
                pct_tab.insert(1, m, (sub_df.groupby("clust")[m].apply(lambda x: (x > 0).mean() * 100.0)).round(1))
        pct_tab = pct_tab.sort_values("n_cells", ascending=False)
        pct_tab.to_csv(OUT_DIR / "zebrafish_daniocell_oe_pct_expressing.csv")

        # Print compact view of key columns
        key_cols = ["n_cells"] + [
            g for g in [
                "ompb", "trpc2b", "trpc2a", "npy", "npy1r", "npy2r", "npy4r",
                "npy7r", "npy8ar", "npy8br", "plcb2", "gnaq", "insra", "insrb", "lepr", "cnr1"
            ] if g in pct_tab.columns
        ]
        print("\n=== 2. DANIOCELL OLFACTORY/TASTE CLUSTERS: % CELLS EXPRESSING ===")
        print(pct_tab[key_cols].to_string())

        # Direct comparison inside trpc2b+ microvillous OSNs vs ompb+ ciliated OSNs
        print("\n=== 3. DIRECT COMPARISON: trpc2b+ vs ompb+ LARVAL ZEBRAFISH OSNs ===")
        marker_rows = []
        for marker in ["trpc2b", "ompb"]:
            if marker not in df.columns:
                continue
            sub = df[df[marker] > 0]
            print(f"\nInside {marker}+ cells (n = {len(sub):,}):")
            for g in show_genes:
                k = int((sub[g] > 0).sum())
                pct = 100.0 * (sub[g] > 0).mean()
                mean_v = float(sub[g].mean())
                marker_rows.append({
                    "marker_subset": f"{marker}+",
                    "n_cells": int(len(sub)),
                    "gene": g,
                    "n_expressing": k,
                    "pct_expressing": round(pct, 2),
                    "mean_log1p": round(mean_v, 4),
                })
                if pct >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb2", "insr")):
                    print(f"  {g:<14}: {pct:5.2f}%  (mean log1p = {mean_v:.4f})")
        pd.DataFrame(marker_rows).to_csv(
            OUT_DIR / "zebrafish_daniocell_marker_positive_osns.csv", index=False
        )

        print("\nPhase 3C Daniocell audit complete. Saved to:", OUT_DIR / "zebrafish_daniocell_oe_pct_expressing.csv")
    finally:
        if caf is not None and caf.poll() is None:
            caf.terminate()


if __name__ == "__main__":
    main()