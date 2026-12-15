#!/usr/bin/env python3
"""
Global Positive-Control Check for npy & Y-receptor paralogs across ALL 489,686 cells
in Daniocell (GSE223922) to test for Drop-seq technical dropout vs. tissue specificity.
"""

import gzip
import shutil
import subprocess
from pathlib import Path
import pandas as pd

ROOT = Path.home() / "olfaction_reanalysis"
ZF_DIR = ROOT / "data" / "external_validation" / "zebrafish_daniocell"
TMP_DIR = ROOT / "tmp"

MTX_PATH = ZF_DIR / "GSE223922_Sur2023_counts.mtx.gz"
CELLS_PATH = ZF_DIR / "GSE223922_Sur2023_counts_cols_cells.txt.gz"
GENES_PATH = ZF_DIR / "GSE223922_Sur2023_counts_rows_genes.txt.gz"
META_PATH = ZF_DIR / "GSE223922_Sur2023_metadata.tsv.gz"

CHECK_GENES = {"npy", "npy1r", "npy2r", "npy2rl", "npy4r", "npy7r", "npy8ar", "npy8br", "trpc2b", "ompb"}

with gzip.open(GENES_PATH, "rt") as fh:
    genes = [line.strip() for line in fh if line.strip()]
with gzip.open(CELLS_PATH, "rt") as fh:
    cells = [line.strip() for line in fh if line.strip()]

row_to_gene = {i: g for i, g in enumerate(genes, start=1) if g.lower() in CHECK_GENES}
print("Checking global detection across all 489,686 cells for:", sorted(row_to_gene.values()))

rows_tmp = TMP_DIR / "daniocell_global_npy_rows.txt"
rows_tmp.write_text("\n".join(str(r) for r in row_to_gene) + "\n")

gzcat = shutil.which("gzcat") or shutil.which("zcat")
awk_prog = (
    f'BEGIN {{ while ((getline r < "{rows_tmp}") > 0) R[r]=1; }} '
    'NR > 2 && ($1 in R) { print $1, $2, $3 }'
)
p1 = subprocess.Popen([gzcat, str(MTX_PATH)], stdout=subprocess.PIPE)
p2 = subprocess.Popen(["awk", awk_prog], stdin=p1.stdout, stdout=subprocess.PIPE, text=True, bufsize=1024*1024)
p1.stdout.close()

hits = []
for line in p2.stdout:
    r_s, c_s, v_s = line.split()
    hits.append((row_to_gene[int(r_s)], int(c_s) - 1, int(v_s)))
p2.stdout.close()
p2.wait()
p1.wait()

hit_df = pd.DataFrame(hits, columns=["gene", "cell_idx", "umi"])
hit_df["cell"] = [cells[i] for i in hit_df["cell_idx"]]

print("\n=== 1. GLOBAL DETECTION ACROSS ALL 489,686 DANIOCELL CELLS ===")
glob = hit_df.groupby("gene").agg(
    n_pos_cells=("cell", "nunique"),
    max_umi=("umi", "max"),
    mean_umi_in_pos=("umi", "mean"),
)
glob["total_cells"] = len(cells)
glob["pct_of_489k"] = (100.0 * glob["n_pos_cells"] / len(cells)).round(4)
glob_sorted = glob.sort_values("n_pos_cells", ascending=False)
out_glob = Path.home() / "olfaction_reanalysis" / "results" / "phase3_validation" / "zebrafish_daniocell_global_detection.csv"
out_glob.parent.mkdir(parents=True, exist_ok=True)
glob_sorted.to_csv(out_glob)
print(glob_sorted.to_string())
print(f"Saved global table to: {out_glob}")

# Merge with metadata to see top tissues/clusters for npy1r, npy8ar, npy8br, npy
meta = pd.read_csv(META_PATH, sep="\t", usecols=["cell", "tissue", "clust", "stage.group"], low_memory=False)
m_df = hit_df.merge(meta, on="cell", how="left")

for g in ["npy", "npy1r", "npy8ar", "npy8br", "npy2r"]:
    sub = m_df[m_df["gene"] == g]
    print(f"\n=== TOP TISSUES FOR {g} (total positive cells = {len(sub):,}) ===")
    if len(sub) == 0:
        print("  (0 cells detected globally)")
        continue
    print(sub.groupby(["tissue", "clust"]).size().sort_values(ascending=False).head(8).to_string())