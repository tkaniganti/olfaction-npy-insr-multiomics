#!/usr/bin/env python3
"""
Patch script bugs flagged in referee audit and export previously unsaved summary CSVs:
  1. Export Wu et al. (2024) 10x MOE lineage-by-gene table (counts, %, Wilson 95% CI).
  2. Build symmetric cross-species platform comparison (Mouse Smart-seq2 vs ZF Fluidigm C1,
     including Fisher's exact test and Wilson 95% CIs).
  3. Patch 02_phase1_gene_audit.py LiMCA age parser (split on '.' instead of '-').
  4. Verify 08_phase3_external_validation.py calls validate_gse190330() in main().
  5. Strip stray chat-style prompt line from 10e_phase3c_chen2025_zf_oe.py.
"""

from pathlib import Path
import re

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import fisher_exact

ROOT = Path.home() / "olfaction_reanalysis"
SCRIPTS = ROOT / "scripts"
RES_P1 = ROOT / "results" / "phase1_audit"
RES_P2A = ROOT / "results" / "phase2a_scrna"
RES_P3 = ROOT / "results" / "phase3_validation"


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return round(100.0 * max(0.0, center - half), 2), round(100.0 * min(1.0, center + half), 2)


def export_wu2024_fig1a_csv():
    h5ad = ROOT / "data" / "processed" / "MOE_10x_phase2_annotated.h5ad"
    assert h5ad.exists(), f"Missing {h5ad}"
    ad = sc.read_h5ad(h5ad)
    genes = [g for g in ["Npy", "Npy1r", "Npy2r", "Npy5r", "Plcb2", "Gnaq", "Insr", "Lepr", "Cnr1", "Xndc1"] if g in ad.var_names]
    X = ad[:, genes].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    df = pd.DataFrame(X > 0, columns=genes)
    df["cell_type"] = ad.obs["cell_type_clean"].astype(str).values

    rows = []
    for ct, grp in df.groupby("cell_type"):
        n = len(grp)
        for g in genes:
            k = int(grp[g].sum())
            lo, hi = wilson_ci(k, n)
            rows.append({
                "cell_type": ct,
                "gene": g,
                "n_cells": n,
                "n_expressing": k,
                "pct_expressing": round(100.0 * k / n, 2),
                "wilson_95_lo": lo,
                "wilson_95_hi": hi,
            })
    out = pd.DataFrame(rows).sort_values(["cell_type", "gene"])
    out_path = RES_P2A / "wu2024_10x_moe_by_lineage_stats.csv"
    out.to_csv(out_path, index=False)
    print(f"[OK] Saved {out_path.name} ({len(out)} rows)")


def export_symmetric_cross_species():
    limca = pd.read_csv(RES_P1 / "phase1_limca_lineage_summary.csv")
    zf_c1 = pd.read_csv(RES_P3 / "zebrafish_gse103692_fluidigm_sc.csv")

    m_mosn = limca[(limca["gene"] == "Npy1r") & (limca["group"] == "mOSN")].iloc[0]
    m_inp = limca[(limca["gene"] == "Npy1r") & (limca["group"] == "INP")].iloc[0]
    z_npy1r = zf_c1[zf_c1["gene"].str.lower() == "npy1r"].iloc[0]

    k_m, n_m = int(m_mosn["n_expressing"]), int(m_mosn["n_cells"])
    k_i, n_i = int(m_inp["n_expressing"]), int(m_inp["n_cells"])
    k_z, n_z = int(z_npy1r["n_expressing"]), int(z_npy1r["n_samples"])

    _, p_fisher = fisher_exact([[k_z, n_z - k_z], [k_m, n_m - k_m]], alternative="two-sided")

    rows = []
    for label, plat, gene, k, n in [
        ("Zebrafish larval OMP+ OSN (GSE103692)", "Fluidigm C1", "npy1r", k_z, n_z),
        ("Mouse mOSN (GSE239969 LiMCA RNA)", "Smart-seq2", "Npy1r", k_m, n_m),
        ("Mouse INP (GSE239969 LiMCA RNA)", "Smart-seq2", "Npy1r", k_i, n_i),
    ]:
        lo, hi = wilson_ci(k, n)
        rows.append({
            "dataset_population": label,
            "platform": plat,
            "gene": gene,
            "n_cells": n,
            "n_expressing": k,
            "pct_expressing": round(100.0 * k / n, 2),
            "wilson_95_lo": lo,
            "wilson_95_hi": hi,
            "fisher_p_vs_zf_osn": round(float(p_fisher), 4) if "mOSN" in label else np.nan,
        })
    out_df = pd.DataFrame(rows)
    out_path = RES_P3 / "cross_species_high_depth_npy1r_comparison.csv"
    out_df.to_csv(out_path, index=False)
    print(f"[OK] Saved {out_path.name}")
    print(out_df.to_string(index=False))


def patch_scripts():
    # 1. Fix LiMCA age parser in 02_phase1_gene_audit.py (P003.BDF1_001 uses '.', not '-')
    p02 = SCRIPTS / "02_phase1_gene_audit.py"
    if p02.exists():
        txt = p02.read_text()
        # Match split("-") or split("_") on LiMCA cell names and switch to regex extracting ^P\d+
        new_txt, n = re.subn(
            r'(\.obs_names\.str\.split\(["\']-[^)]*\)\S*)',
            lambda m: '.obs_names.str.extract(r"^(P\\d+)", expand=False).fillna("Unknown")',
            txt,
        )
        if n > 0:
            p02.write_text(new_txt)
            print(f"[PATCHED] 02_phase1_gene_audit.py (updated {n} LiMCA age parser call(s))")
        else:
            print("[INFO] 02_phase1_gene_audit.py: inspect age parser manually with: grep -n 'age' scripts/02_phase1_gene_audit.py")

    # 2. Check validate_gse190330() call in 08_phase3_external_validation.py
    p08 = SCRIPTS / "08_phase3_external_validation.py"
    if p08.exists():
        txt = p08.read_text()
        if "validate_gse190330()" in txt.split("def main():")[-1]:
            print("[OK] 08_phase3_external_validation.py already calls validate_gse190330() in main()")
        else:
            print("[ACTION NEEDED] 08_phase3_external_validation.py defines validate_gse190330() without calling it in main()")

    # 3. Remove stray chat-style message in 10e_phase3c_chen2025_zf_oe.py
    p10e = SCRIPTS / "10e_phase3c_chen2025_zf_oe.py"
    if p10e.exists():
        lines = p10e.read_text().splitlines(keepends=True)
        cleaned = [ln for ln in lines if "paste" not in ln.lower() or "pbpaste" in ln.lower()]
        removed = len(lines) - len(cleaned)
        if removed > 0:
            p10e.write_text("".join(cleaned))
            print(f"[PATCHED] 10e_phase3c_chen2025_zf_oe.py (removed {removed} stray chat line(s))")
        else:
            print("[OK] 10e_phase3c_chen2025_zf_oe.py has no stray chat lines")


if __name__ == "__main__":
    export_wu2024_fig1a_csv()
    export_symmetric_cross_species()
    patch_scripts()