#!/usr/bin/env python3
"""
Fix Smart-seq2 FPKM background control audit (n = 140 mOSNs), update Figure 2
Daniocell labels to 10x, recompile Supplementary_Data_Tables.xlsx, and sync repo.
"""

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


def run_fpkm_background_audit():
    fpkm_files = sorted(GEO_DIR.glob("*fpkm*")) + sorted(GEO_DIR.glob("*FPKM*"))
    if not fpkm_files:
        avail = [p.name for p in sorted(GEO_DIR.glob("*239969*"))]
        raise FileNotFoundError(f"No FPKM file found in {GEO_DIR}. Available GSE239969 files: {avail}")
    fpkm_path = fpkm_files[0]
    print("Using exact FPKM file:", fpkm_path.name)

    df = pd.read_csv(fpkm_path, sep="\t", index_col=0)
    if "Omp" in df.index or "Gnal" in df.index:
        df = df.T

    ad = sc.AnnData(np.log1p(df.values.astype(np.float32)))
    ad.obs_names = df.index.astype(str)
    ad.var_names = df.columns.astype(str)

    markers = {
        "HBC": ["Krt5", "Krt14", "Trp63"],
        "GBC": ["Ascl1", "Kit", "Mki67"],
        "INP": ["Neurog1", "Neurod1", "Cxcr4"],
        "iOSN": ["Gap43", "Gng8", "Stmn2"],
        "mOSN": ["Omp", "Gnal", "Cnga2", "Adcy3"],
        "SUS": ["Cyp2g1", "Sox2", "Epcam", "Krt8"],
        "MV_Brush": ["Trpm5", "Plcb2", "Pou2f3"],
        "MV_Ionocyte": ["Foxi1", "Cftr", "Ascl3"],
        "OEC": ["Plp1", "S100b", "Fabp7", "Mpz"],
        "Bowmans": ["Sox9", "Bpifb9b", "Gp2"],
    }
    score_cols = []
    for lin, gs in markers.items():
        present = [g for g in gs if g in ad.var_names]
        sc.tl.score_genes(ad, present, score_name=f"score_{lin}")
        score_cols.append(f"score_{lin}")

    ad.obs["rough_lineage"] = ad.obs[score_cols].idxmax(axis=1).str.replace("score_", "", regex=False)
    sub = df.loc[(ad.obs["rough_lineage"] == "mOSN").values]
    n = len(sub)
    print(f"mOSN cells (FPKM): {n}")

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


def patch_fig2_labels():
    p14 = ROOT / "scripts" / "14_generate_v2_figures.py"
    txt = p14.read_text()
    txt = txt.replace("Zebrafish larval ompb+ OSN (Drop-seq)", "Zebrafish larval ompb+ OSN (10x)")
    txt = txt.replace("Daniocell Drop-seq", "Daniocell 10x")
    p14.write_text(txt)
    print("\nPatched 14_generate_v2_figures.py for Daniocell 10x.")


def main():
    run_fpkm_background_audit()
    patch_fig2_labels()
    for script in [
        ROOT / "scripts" / "14_generate_v2_figures.py",
        REPO / "scripts" / "11_compile_supplementary_excel.py",
        Path.home() / "Downloads" / "sync_v2_repo.py",
    ]:
        print(f"\n=== Running {script.name} ===")
        subprocess.run([sys.executable, str(script)], check=True)
    print("\nALL DONE.")


if __name__ == "__main__":
    main()