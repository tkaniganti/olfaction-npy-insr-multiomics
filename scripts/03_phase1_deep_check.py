#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path.home() / "olfaction_reanalysis"
OUT_DIR = ROOT / "results" / "phase1_audit"
adata = sc.read_h5ad(ROOT / "data" / "processed" / "MOE_10x_phase1_qc.h5ad")

target_clusters = [
    "OEC_c23", "OEC_c19", "Bowmans_c9",
    "mOSN_c29", "mOSN_c10", "MV_Brush_c27", "MV_Ionocyte_c28",
]

# 1. True cell-type marker profile
check_markers = [
    "Omp", "Gnal", "Cnga2", "Gap43", "Neurog1", "Ascl1", "Krt5", "Cyp2g1",
    "Plp1", "S100b", "Fabp7", "Col1a1", "Col1a2", "Dcn", "C1qa", "Ptprc",
    "Hba-a1", "Trpm5", "Pou2f3", "Foxi1", "Sox9", "Npy", "Npy1r", "Plcb2", "Gnaq",
]
present = [m for m in check_markers if m in adata.var_names]
sub = adata[adata.obs["cluster_label"].isin(target_clusters), present]
X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
df_m = pd.DataFrame(X, columns=present)
df_m["cluster"] = sub.obs["cluster_label"].astype(str).values
print("=== 1. TRUE MARKER PROFILE OF KEY CLUSTERS (mean log1p expr) ===")
print(df_m.groupby("cluster").mean().round(2).T.to_string())

# 2. Within-cluster age dynamics
print("\n=== 2. WITHIN-CLUSTER AGE DYNAMICS (Npy, Npy1r, Plcb2, Gnaq) ===")
genes_age = [g for g in ["Npy", "Npy1r", "Plcb2", "Gnaq"] if g in adata.var_names]
sub2 = adata[adata.obs["cluster_label"].isin(target_clusters), genes_age]
X2 = sub2.X.toarray() if hasattr(sub2.X, "toarray") else np.asarray(sub2.X)
df_a = pd.DataFrame(X2, columns=genes_age)
df_a["cluster"] = sub2.obs["cluster_label"].astype(str).values
df_a["age"] = sub2.obs["age"].astype(str).values

rows = []
for (cl, age), grp in df_a.groupby(["cluster", "age"]):
    row = {"cluster": cl, "age": age, "n_cells": len(grp)}
    for g in genes_age:
        row[f"{g}_pct"] = round(100.0 * (grp[g] > 0).mean(), 1)
    rows.append(row)
print(pd.DataFrame(rows).to_string(index=False))

# 3. Top hits across the other 3 gene modules
print("\n=== 3. TOP HITS: METABOLIC GPCRs, PLC ISOFORMS & ERK/IEG (10x) ===")
s10x = pd.read_csv(OUT_DIR / "phase1_10x_cluster_summary.csv")
for mod in ["Metabolic_GPCRs", "PLC_TRP_cascade", "Activity_ERK"]:
    print(f"\n--- Top 8 in {mod} ---")
    top = s10x[s10x["module"] == mod].sort_values("pct_expressing", ascending=False).head(8)
    print(top[["gene", "group", "n_cells", "pct_expressing", "mean_expr"]].to_string(index=False))

# 4. TRPC family check
print("\n=== 4. TRPC GENES IN 10x ===")
print([g for g in adata.var_names if "trpc" in g.lower()])