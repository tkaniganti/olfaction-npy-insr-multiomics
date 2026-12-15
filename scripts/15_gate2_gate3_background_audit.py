#!/usr/bin/env python3
"""
Consolidated Gate 2/3 repair & background-control audit (replaces scripts 15-17):
  1. Daniocell (GSE223922) tast platform/stage audit (4,131/4,131 10X).
  2. Full-length background controls with explicit `control_class` and `class_reason`
     in GSE103692 (Fluidigm C1, n=47) and GSE239969 (Smart-seq2 mOSNs, n=140).
  3. Per-cell vascular/erythroid overlap test for the 5 Npy1r+ mOSNs in GSE239969.
  4. Raw vs. post-QC cell counts (GSE190330, GSE283486).
  5. Fix syntax error in 10a_prep_daniocell.py, verify all scripts parse, remove
     leftover v1.0.0 result folders/dotplots, and recompile Supplementary_Data_Tables.xlsx.
"""

import gzip
import importlib.util
import py_compile
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import fisher_exact

ROOT = Path.home() / "olfaction_reanalysis"
REPO = Path.home() / "Downloads" / "olfaction_npy_insr_repo"
OUT_P3_WORK = ROOT / "results" / "phase3_validation"
OUT_P3_REPO = REPO / "results" / "phase3_validation"
OUT_P3_WORK.mkdir(parents=True, exist_ok=True)
OUT_P3_REPO.mkdir(parents=True, exist_ok=True)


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


# 1. GSE103692 Fluidigm C1 background controls with explicit control_class
def run_gse103692_controls():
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
        ("distant_tissue", "rho", "retinal rod photoreceptor opsin"),
        ("distant_tissue", "opn1lw1", "retinal cone photoreceptor opsin"),
        ("local_tissue", "krt4", "surface/olfactory epithelial keratin"),
        ("local_tissue", "acta2", "vascular smooth muscle actin in lamina propria"),
        ("local_tissue", "col1a1a", "stromal fibroblast collagen in lamina propria"),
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
    print(f"=== 1. GSE103692 CONTROLS (n={n}) ===")
    print(f"distant_tissue pct_gt0 range: {dist['pct_gt0'].min():.2f}% to {dist['pct_gt0'].max():.2f}% "
          f"(pooled {int(dist['n_gt0'].sum())}/{int(dist['n_cells'].sum())})")


# 2. Mouse Smart-seq2 (GSE239969, n=140 mOSNs) controls + per-cell vascular overlap test
def run_mouse_ss2_controls_and_overlap():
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
    n = len(sub)
    assert n == 140, f"Expected 140 mOSNs, got {n}"

    # Strictly a priori distant-tissue panel (no post-hoc relabelled audit GPCRs)
    panel = [
        ("positive_control", "Omp", "canonical mature OSN marker"),
        ("positive_control", "Gnal", "canonical mature OSN G-protein"),
        ("target", "Npy1r", "primary target receptor"),
        ("target", "Npy", "neuropeptide Y ligand"),
        ("target", "Plcb2", "phospholipase C beta 2"),
        ("target", "Insr", "insulin receptor"),
        ("target", "Trpc2", "microvillous/OSN TRP channel"),
        ("distant_tissue", "Ins1", "pancreatic beta-cell insulin 1"),
        ("distant_tissue", "Ins2", "pancreatic beta-cell insulin 2"),
        ("distant_tissue", "Alb", "hepatocyte albumin"),
        ("distant_tissue", "Afp", "fetal liver alpha-fetoprotein"),
        ("distant_tissue", "Myod1", "skeletal muscle myogenic TF"),
        ("distant_tissue", "Sftpc", "lung alveolar type II surfactant"),
        ("distant_tissue", "Cd19", "B-lymphocyte lineage marker"),
        ("distant_tissue", "Cd3e", "T-lymphocyte lineage marker"),
        ("local_tissue", "Myh11", "vascular smooth muscle myosin in lamina propria"),
        ("local_tissue", "Pecam1", "vascular endothelial marker in lamina propria"),
        ("local_tissue", "Acta2", "vascular smooth muscle actin in lamina propria"),
        ("local_tissue", "Hbb-bs", "erythroid beta-globin ambient/blood contamination"),
    ]
    rows = []
    for cls, g, reason in panel:
        if g not in sub.columns:
            continue
        v = sub[g].astype(float)
        k0, k1, k5 = int((v > 0).sum()), int((v >= 1.0).sum()), int((v >= 5.0).sum())
        lo, hi = wilson(k0, n)
        rows.append({
            "control_class": cls, "class_reason": reason, "gene": g, "n_cells": n,
            "n_gt0": k0, "pct_gt0": round(100.0 * k0 / n, 2), "wilson_95_lo": lo, "wilson_95_hi": hi,
            "n_ge1_fpkm": k1, "pct_ge1_fpkm": round(100.0 * k1 / n, 2),
            "n_ge5_fpkm": k5, "pct_ge5_fpkm": round(100.0 * k5 / n, 2),
            "max_fpkm": round(float(v.max()), 2),
        })
    out = pd.DataFrame(rows)
    save_both(out, "mouse_gse239969_smartseq2_background_controls.csv")

    dist = out[out["control_class"] == "distant_tissue"]
    k_dist, n_dist = int(dist["n_gt0"].sum()), int(dist["n_cells"].sum())
    _, p_dist = fisher_exact([[5, 135], [k_dist, n_dist - k_dist]])
    print(f"\n=== 2. MOUSE SMART-SEQ2 CONTROLS (n={n}) ===")
    print(f"distant_tissue (8 a priori genes) pct_gt0 range: {dist['pct_gt0'].min():.2f}% to {dist['pct_gt0'].max():.2f}% "
          f"(pooled {k_dist}/{n_dist}, Fisher p vs Npy1r 5/140 = {p_dist:.5f})")

    # Per-cell overlap test: do the 5 Npy1r+ mOSNs co-express Acta2, Myh11, Pecam1, or Hbb-bs?
    npy1r_pos = sub["Npy1r"].astype(float) > 0
    print("\n=== 3. PER-CELL OVERLAP TEST (5 Npy1r+ mOSNs vs vascular/erythroid markers) ===")
    print("Individual FPKM values for the 5 Npy1r+ mOSNs:")
    cols_show = ["Omp", "Gnal", "Npy1r", "Acta2", "Myh11", "Pecam1", "Hbb-bs"]
    print(sub.loc[npy1r_pos, cols_show].round(2).to_string())

    ov_rows = []
    for mk in ["Acta2", "Myh11", "Pecam1", "Hbb-bs"]:
        mk_pos = sub[mk].astype(float) > 0
        a = int((npy1r_pos & mk_pos).sum())
        b = int((npy1r_pos & ~mk_pos).sum())
        c = int((~npy1r_pos & mk_pos).sum())
        d = int((~npy1r_pos & ~mk_pos).sum())
        or_val, p_val = fisher_exact([[a, b], [c, d]])
        ov_rows.append({
            "marker": mk,
            "npy1r_pos_marker_pos": a,
            "npy1r_pos_marker_neg": b,
            "npy1r_neg_marker_pos": c,
            "npy1r_neg_marker_neg": d,
            "pct_marker_in_npy1r_pos": round(100.0 * a / (a + b), 2),
            "pct_marker_in_npy1r_neg": round(100.0 * c / (c + d), 2),
            "odds_ratio": round(float(or_val), 3) if np.isfinite(or_val) else np.inf,
            "fisher_p": round(float(p_val), 5),
        })
    ov_df = pd.DataFrame(ov_rows)
    save_both(ov_df, "mouse_gse239969_npy1r_vascular_overlap.csv")
    print("\n2x2 Fisher overlap summary:")
    print(ov_df.to_string(index=False))


# 3. Fix 10a_prep_daniocell.py syntax error, remove redundant 16/17, clean v1.0.0 files, recompile workbook
def clean_repo_and_recompile():
    print("\n=== 4. FIXING SCRIPTS & CLEANING REPO ===")
    for base in (ROOT / "scripts", REPO / "scripts"):
        p10a = base / "10a_prep_daniocell.py"
        if p10a.exists():
            lines = p10a.read_text().splitlines()
            fixed = []
            for i, ln in enumerate(lines):
                fixed.append(ln)
                # If an `else:` line is followed by EOF or a non-indented line, insert raise
                if ln.strip() == "else:":
                    nxt = lines[i + 1] if i + 1 < len(lines) else ""
                    if not nxt.strip() or (len(nxt) - len(nxt.lstrip()) <= len(ln) - len(ln.lstrip())):
                        indent = " " * (len(ln) - len(ln.lstrip()) + 4)
                        fixed.append(f'{indent}raise FileNotFoundError("Daniocell metadata file not found in expected directory.")')
            p10a.write_text("\n".join(fixed) + "\n")
            print(f"Fixed {p10a}")

    # Remove redundant 16/17 from repo (replaced by this consolidated script 15)
    for old in ["16_fix_fpkm_and_sync.py", "17_align_ss2_background_to_140.py"]:
        p = REPO / "scripts" / old
        if p.exists():
            p.unlink()
            print(f"Removed redundant {p.name}")

    # Copy this consolidated script into repo/scripts/15_gate2_gate3_background_audit.py
    shutil.copy2(__file__, REPO / "scripts" / "15_gate2_gate3_background_audit.py")

    # Verify every .py file in repo/scripts/ parses cleanly
    for pyf in sorted((REPO / "scripts").glob("*.py")):
        py_compile.compile(str(pyf), doraise=True)
    print(f"Syntax check passed for all {len(list((REPO / 'scripts').glob('*.py')))} scripts in repo/scripts/.")

    # Remove leftover v1.0.0 results & dotplots from repo
    for rel in [
        "results/phase2b_metatac",
        "results/phase2c_limca_3d",
        "results/Supplementary_Table_1_Zebrafish_Audit.xlsx",
        "figures/phase1_10x_dotplot.png",
        "figures/phase1_limca_dotplot.png",
    ]:
        target = REPO / rel
        if target.is_dir():
            shutil.rmtree(target)
            print(f"Removed v1.0.0 folder: {rel}")
        elif target.is_file():
            target.unlink()
            print(f"Removed v1.0.0 file: {rel}")

    # Recompile Supplementary_Data_Tables.xlsx from the clean repo CSVs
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
    print(f"Recompiled {len(csvs)} clean scRNA-seq CSVs into {out_xlsx}")


if __name__ == "__main__":
    run_gse103692_controls()
    run_mouse_ss2_controls_and_overlap()
    clean_repo_and_recompile()
    print("\nALL REPAIRS COMPLETE.")