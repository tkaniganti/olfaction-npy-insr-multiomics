#!/usr/bin/env python3
"""
Align mouse_gse239969_smartseq2_background_controls.csv to the exact mOSN
lineage assignment used in 02_phase1_gene_audit.py (n = 140, Npy1r = 5/140),
then recompile Supplementary_Data_Tables.xlsx and sync the repo.
"""

import importlib.util
import inspect
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path.home() / "olfaction_reanalysis"
REPO = Path.home() / "Downloads" / "olfaction_npy_insr_repo"
OUT_P3 = ROOT / "results" / "phase3_validation"
GEO_DIR = ROOT / "data" / "geo_GSE240128"


def wilson(k: int, n: int, z: float = 1.959963984540054):
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return round(100.0 * max(0.0, c - h), 2), round(100.0 * min(1.0, c + h), 2)


# Load 02_phase1_gene_audit.py as a module to reuse its exact LINEAGE_MARKERS
spec = importlib.util.spec_from_file_location("p02", ROOT / "scripts" / "02_phase1_gene_audit.py")
p02 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p02)

fpkm_path = sorted(GEO_DIR.glob("*fpkm*"))[0]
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
n = len(sub)
k_npy1r = int((sub["Npy1r"].astype(float) > 0).sum())
print(f"Aligned mOSN count: n = {n}, Npy1r > 0: {k_npy1r}/{n} ({100*k_npy1r/n:.2f}%)")

if n != 140 or k_npy1r != 5:
    print("\n--- Mismatch vs phase1_limca_lineage_summary (expected 140, 5). Printing audit_limca() ---")
    print(inspect.getsource(p02.audit_limca))
    sys.exit(1)

panel = [
    ("positive_control", "Omp"),
    ("positive_control", "Gnal"),
    ("target", "Npy1r"),
    ("target", "Npy"),
    ("target", "Plcb2"),
    ("target", "Insr"),
    ("target", "Trpc2"),
    ("negative_control", "Npy5r"),
    ("negative_control", "Hcrtr1"),
    ("negative_control", "Cckbr"),
    ("negative_control", "Ins1"),
    ("negative_control", "Ins2"),
    ("negative_control", "Alb"),
    ("negative_control", "Hbb-bs"),
    ("negative_control", "Myod1"),
    ("negative_control", "Myh11"),
    ("negative_control", "Acta2"),
    ("negative_control", "Cd19"),
    ("negative_control", "Cd3e"),
    ("negative_control", "Pecam1"),
    ("negative_control", "Sftpc"),
    ("negative_control", "Afp"),
]
rows = []
for role, g in panel:
    if g not in sub.columns:
        continue
    v = sub[g].astype(float)
    k0 = int((v > 0).sum())
    k1 = int((v >= 1.0).sum())
    k5 = int((v >= 5.0).sum())
    lo, hi = wilson(k0, n)
    rows.append({
        "role": role,
        "gene": g,
        "n_cells": n,
        "n_gt0": k0,
        "pct_gt0": round(100.0 * k0 / n, 2),
        "wilson_95_lo": lo,
        "wilson_95_hi": hi,
        "n_ge1_fpkm": k1,
        "pct_ge1_fpkm": round(100.0 * k1 / n, 2),
        "n_ge5_fpkm": k5,
        "pct_ge5_fpkm": round(100.0 * k5 / n, 2),
        "max_fpkm": round(float(v.max()), 2),
    })
out = pd.DataFrame(rows)
out.to_csv(OUT_P3 / "mouse_gse239969_smartseq2_background_controls.csv", index=False)
print(out.to_string(index=False))

for script in [
    REPO / "scripts" / "11_compile_supplementary_excel.py",
    Path.home() / "Downloads" / "sync_v2_repo.py",
]:
    subprocess.run([sys.executable, str(script)], check=True)
print("\nALIGNED AND RECOMPILED.")