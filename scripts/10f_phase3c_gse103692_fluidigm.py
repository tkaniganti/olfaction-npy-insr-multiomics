#!/usr/bin/env python3
"""
Phase 3C: Reproducible audit of GSE103692 (Dang et al., 2018, PLoS Genetics)
Larval zebrafish OMP+ OSNs profiled on Fluidigm C1 (47 single cells + 3 bulk).
Saves machine-readable CSV tables with Wilson 95% confidence intervals.
"""

import gzip
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path.home() / "olfaction_reanalysis"
DATA_DIR = ROOT / "data" / "external_validation" / "zebrafish_gse103692"
OUT_DIR = ROOT / "results" / "phase3_validation"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE103nnn/GSE103692/suppl/"
FILES = [
    ("GSE103692_sc_counts.txt.gz", "zebrafish_gse103692_fluidigm_sc.csv"),
    ("GSE103692_bulk_counts.txt.gz", "zebrafish_gse103692_fluidigm_bulk.csv"),
]
TARGET_PREFIXES = ("npy", "trpc2", "plcb", "gnaq", "insr", "lepr", "cnr1", "ompb")


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return round(100.0 * max(0.0, center - half), 2), round(100.0 * min(1.0, center + half), 2)


def download_if_needed(fname: str) -> Path:
    dest = DATA_DIR / fname
    if not dest.exists() or dest.stat().st_size < 1_000:
        print(f"Downloading {fname} ...")
        urllib.request.urlretrieve(BASE_URL + fname, dest)
    return dest


def audit_matrix(path: Path, out_csv: Path):
    with gzip.open(path, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    n_samples = df.shape[1]
    hits = [g for g in df.index.astype(str) if g.lower().startswith(TARGET_PREFIXES)]
    rows = []
    for g in sorted(hits):
        vals = df.loc[g].astype(float)
        pos = vals > 0
        k = int(pos.sum())
        pct = round(100.0 * k / n_samples, 2)
        lo, hi = wilson_ci(k, n_samples)
        rows.append({
            "gene": g,
            "n_samples": n_samples,
            "n_expressing": k,
            "pct_expressing": pct,
            "wilson_95_lo": lo,
            "wilson_95_hi": hi,
            "max_count": round(float(vals.max()), 2),
            "mean_in_pos": round(float(vals[pos].mean()), 2) if k > 0 else 0.0,
        })
    out_df = pd.DataFrame(rows).sort_values(["n_expressing", "gene"], ascending=[False, True])
    out_df.to_csv(out_csv, index=False)
    print(f"\n=== {path.name} ({df.shape[0]} genes x {n_samples} samples) -> {out_csv.name} ===")
    print(out_df.to_string(index=False))


def main():
    for fname, out_name in FILES:
        p = download_if_needed(fname)
        audit_matrix(p, OUT_DIR / out_name)


if __name__ == "__main__":
    main()