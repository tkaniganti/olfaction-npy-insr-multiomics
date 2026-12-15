#!/usr/bin/env python3
"""
Gate 2 & Gate 3 repair audit:
  1. Check exact 'method' and 'stage.group' breakdown of Daniocell (GSE223922)
     olfactory/taste cells (n = 4,131) and ompb+/trpc2b+ subsets.
  2. Audit negative-control (non-OSN) background genes & ERCC spike-ins in
     GSE103692 (Fluidigm C1) and GSE239969 (Smart-seq2 mOSNs) at >0 and higher
     thresholds, and save summary CSVs for the workbook.
  3. Save raw vs. post-QC cell counts (GSE190330: 24,084 -> 23,891;
     GSE283486: 13,970 -> 10,592) so Gate 1 has zero untraceable literals.
  4. Strip stray chat line from 10a_prep_daniocell.py and fix CITATION.cff.
"""

import gzip
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path.home() / "olfaction_reanalysis"
REPO = Path.home() / "Downloads" / "olfaction_npy_insr_repo"
OUT_P3 = ROOT / "results" / "phase3_validation"
OUT_P3.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / d
    return round(100.0 * max(0.0, c - h), 2), round(100.0 * min(1.0, c + h), 2)


# 1. Daniocell metadata method & stage audit
def audit_daniocell_platform():
    meta_path = ROOT / "data" / "external_validation" / "zebrafish_daniocell" / "GSE223922_Sur2023_metadata.tsv.gz"
    meta = pd.read_csv(meta_path, sep="\t", usecols=["cell", "method", "stage.group", "stage.integer", "tissue", "clust"], low_memory=False)
    tast = meta[meta["tissue"] == "tast"].copy()

    print("=== 1. DANIOCELL PLATFORM AUDIT (GSE223922) ===")
    print("\nWhole atlas (489,686 cells) by method:")
    print(meta["method"].value_counts(dropna=False).to_string())

    print(f"\nOlfactory/taste subset (tissue=='tast', n={len(tast):,}) by method:")
    m_counts = tast["method"].value_counts(dropna=False)
    print(m_counts.to_string())

    print("\nOlfactory/taste subset by method x stage.group:")
    ct = pd.crosstab(tast["stage.group"], tast["method"], margins=True)
    print(ct.to_string())

    out_df = (
        tast.groupby(["method", "stage.group"], dropna=False)
        .size()
        .reset_index(name="n_cells")
        .sort_values(["method", "stage.group"])
    )
    out_df.to_csv(OUT_P3 / "zebrafish_daniocell_tast_method_stage.csv", index=False)
    print("Saved: zebrafish_daniocell_tast_method_stage.csv")


# 2. Full-length background control audit (GSE103692 Fluidigm C1 + ERCC)
def audit_gse103692_background():
    sc_path = ROOT / "data" / "external_validation" / "zebrafish_gse103692" / "GSE103692_sc_counts.txt.gz"
    with gzip.open(sc_path, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    n = df.shape[1]

    # Check for ERCC spike-in rows
    ercc = [g for g in df.index.astype(str) if g.upper().startswith("ERCC")]
    print(f"\n=== 2. GSE103692 (FLUIDIGM C1, n={n}) ERCC & BACKGROUND CONTROL AUDIT ===")
    print(f"ERCC rows found in count matrix: {len(ercc)}")
    if ercc:
        sub_e = df.loc[ercc]
        print(f"  ERCC nonzero cells median={int((sub_e > 0).sum(axis=1).median())}, max_count={float(sub_e.values.max()):.1f}")

    # Matched non-OSN negative-control panel (pancreatic, hepatic, erythroid, muscle, retinal, epithelial)
    # + positive/target references
    panel = [
        ("positive_control", "ompb"),
        ("target", "npy1r"),
        ("target", "npy8ar"),
        ("target", "npy"),
        ("target", "npy2r"),
        ("target", "insra"),
        ("target", "insrb"),
        ("negative_control", "ins"),
        ("negative_control", "gcga"),
        ("negative_control", "hbaa1"),
        ("negative_control", "hbba1"),
        ("negative_control", "myod1"),
        ("negative_control", "fabp10a"),
        ("negative_control", "rho"),
        ("negative_control", "opn1lw1"),
        ("negative_control", "krt4"),
        ("negative_control", "acta2"),
        ("negative_control", "col1a1a"),
        ("negative_control", "npy5r"),
    ]
    idx_lower = {str(g).lower(): g for g in df.index}
    rows = []
    for role, g in panel:
        if g.lower() not in idx_lower:
            continue
        real_g = idx_lower[g.lower()]
        vals = df.loc[real_g].astype(float)
        k0 = int((vals > 0).sum())
        k5 = int((vals >= 5).sum())
        k10 = int((vals >= 10).sum())
        lo, hi = wilson_ci(k0, n)
        rows.append({
            "role": role,
            "gene": real_g,
            "n_cells": n,
            "n_gt0": k0,
            "pct_gt0": round(100.0 * k0 / n, 2),
            "wilson_95_lo": lo,
            "wilson_95_hi": hi,
            "n_ge5": k5,
            "pct_ge5": round(100.0 * k5 / n, 2),
            "n_ge10": k10,
            "pct_ge10": round(100.0 * k10 / n, 2),
            "max_count": round(float(vals.max()), 2),
        })
    res = pd.DataFrame(rows)
    res.to_csv(OUT_P3 / "zebrafish_gse103692_background_controls.csv", index=False)
    print(res.to_string(index=False))


# 3. Mouse Smart-seq2 (GSE239969 LiMCA RNA) background control audit in mOSNs (n=140)
def audit_limca_ss2_background():
    print("\n=== 3. MOUSE SMART-SEQ2 (GSE239969 LiMCA RNA) BACKGROUND CONTROL AUDIT ===")
    # Locate the GSE239969 FPKM file used in 02_phase1_gene_audit.py
    geo_dir = ROOT / "data" / "geo_GSE240128"
    cand = sorted(geo_dir.glob("*GSE239969*")) + sorted(geo_dir.glob("*LiMCA*")) + sorted(geo_dir.glob("*FPKM*"))
    fpkm_files = [p for p in cand if p.is_file() and any(s in p.name.lower() for s in ("fpkm", "rna", "expr", "tsv", "txt", "csv"))]
    if not fpkm_files:
        print("  Could not auto-locate GSE239969 FPKM file in", geo_dir)
        return
    fpkm_path = fpkm_files[0]
    print(f"  Loading: {fpkm_path.name}")
    sep = "\t" if any(s in fpkm_path.name.lower() for s in (".tsv", ".txt")) else ","
    df = pd.read_csv(fpkm_path, sep=sep, index_col=0)
    # Orient as cells x genes
    if "Omp" in df.index or "Gnal" in df.index:
        df = df.T
    print(f"  Matrix shape: {df.shape[0]} cells x {df.shape[1]} genes")

    # Identify mOSN cells identically to 02_phase1_gene_audit.py (log1p FPKM + marker score)
    # Use the exact same marker scoring as 02_phase1_gene_audit.py
    import scanpy as sc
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
        if present:
            sc.tl.score_genes(ad, present, score_name=f"score_{lin}")
            score_cols.append(f"score_{lin}")
    ad.obs["rough_lineage"] = ad.obs[score_cols].idxmax(axis=1).str.replace("score_", "", regex=False)
    mosn_mask = (ad.obs["rough_lineage"] == "mOSN").values
    sub_fpkm = df.loc[mosn_mask]
    n = len(sub_fpkm)
    print(f"  mOSN cells identified: {n}")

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
        if g not in sub_fpkm.columns:
            continue
        vals = sub_fpkm[g].astype(float)
        k0 = int((vals > 0).sum())
        k1 = int((vals >= 1.0).sum())
        k5 = int((vals >= 5.0).sum())
        lo, hi = wilson_ci(k0, n)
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
            "max_fpkm": round(float(vals.max()), 2),
        })
    res = pd.DataFrame(rows)
    res.to_csv(OUT_P3 / "mouse_gse239969_smartseq2_background_controls.csv", index=False)
    print(res.to_string(index=False))


# 4. Save raw vs. post-QC cell counts directly from raw files so Gate 1 traces 24,084 and 13,970
def save_qc_counts():
    vno_bc = pd.read_csv(ROOT / "data" / "external_validation" / "GSE190330_barcodes.tsv.gz", sep="\t", header=None)
    vno_post = pd.read_csv(OUT_P3 / "GSE190330_VNO_pct_expressing.csv")["n_cells"].sum()

    chen_dir = ROOT / "data" / "external_validation" / "zebrafish_chen2025"
    chen_bcs = list(chen_dir.rglob("*barcodes.tsv.gz"))
    chen_raw = sum(len(pd.read_csv(p, sep="\t", header=None)) for p in chen_bcs)
    chen_post = int(pd.read_csv(OUT_P3 / "zebrafish_chen2025_global_detection.csv").iloc[0]["total_cells"])

    qc_df = pd.DataFrame([
        {"accession": "GSE190330", "dataset": "Katreddi et al. 2022 Mouse VNO", "raw_cells": int(len(vno_bc)), "post_qc_cells": int(vno_post)},
        {"accession": "GSE283486", "dataset": "Chen et al. 2025 Adult ZF OE", "raw_cells": int(chen_raw), "post_qc_cells": int(chen_post)},
    ])
    qc_df.to_csv(OUT_P3 / "dataset_qc_cell_counts.csv", index=False)
    print("\n=== 4. SAVED RAW VS POST-QC CELL COUNTS ===")
    print(qc_df.to_string(index=False))


# 5. Clean 10a_prep_daniocell.py and CITATION.cff
def clean_repo_strays():
    for base in (ROOT / "scripts", REPO / "scripts"):
        p10a = base / "10a_prep_daniocell.py"
        if p10a.exists():
            lines = p10a.read_text().splitlines(keepends=True)
            cleaned = [ln for ln in lines if "let me know its exact path" not in ln.lower()]
            if len(cleaned) != len(lines):
                p10a.write_text("".join(cleaned))
                print(f"[PATCHED] Removed stray chat line from {p10a}")

    cff = REPO / "CITATION.cff"
    if cff.exists():
        txt = cff.read_text()
        txt = txt.replace("2026-12-10", "2026-12-15")
        # Remove METATAC / 3D genome keywords if present
        out_lines = [
            ln for ln in txt.splitlines()
            if not any(k in ln.lower() for k in ("metatac", "3d genome", "limca", "chromatin"))
        ]
        cff.write_text("\n".join(out_lines) + "\n")
        print(f"[PATCHED] Updated date and keywords in {cff}")


if __name__ == "__main__":
    audit_daniocell_platform()
    audit_gse103692_background()
    audit_limca_ss2_background()
    save_qc_counts()
    clean_repo_strays()
    print("\nALL AUDIT CHECKS COMPLETE.")