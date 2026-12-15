#!/usr/bin/env python3
"""
Phase 3C Prep: Locate GSE223922_Sur2023_counts.mtx.gz, download small companion
genes/barcodes/metadata files from NCBI GEO, and inspect their layout.
"""

import gzip
import re
import shutil
import subprocess
import urllib.request
from pathlib import Path

ROOT = Path.home() / "olfaction_reanalysis"
ZF_DIR = ROOT / "data" / "external_validation" / "zebrafish_daniocell"
ZF_DIR.mkdir(parents=True, exist_ok=True)

MTX_NAME = "GSE223922_Sur2023_counts.mtx.gz"
BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223922/suppl/"

# 1. Locate the downloaded .mtx.gz file
candidates = [
    ZF_DIR / MTX_NAME,
    Path.home() / "Downloads" / MTX_NAME,
    ROOT / "data" / "geo_GSE240128" / MTX_NAME,
    ROOT / "data" / "external_validation" / MTX_NAME,
]
mtx_path = next((p for p in candidates if p.exists()), None)
if mtx_path is None:
    print(f"Could not find {MTX_NAME} in standard folders. Searching ~/Downloads and ~/olfaction_reanalysis...")
    for base in (Path.home() / "Downloads", ROOT):
        hits = list(base.rglob(MTX_NAME))
        if hits:
            mtx_path = hits[0]
            break

if mtx_path is not None:
    dest = ZF_DIR / MTX_NAME
    if mtx_path.resolve() != dest.resolve():
        print(f"Moving {mtx_path} -> {dest}")
        shutil.move(str(mtx_path), str(dest))
    mtx_path = dest
    print(f"Confirmed local MTX: {mtx_path} ({mtx_path.stat().st_size / 1e9:.2f} GB)")
else:
    raise FileNotFoundError("Daniocell metadata file not found in expected directory.")

# 2. List & download small companion files from GSE223922/suppl/
print(f"\n=== CHECKING COMPANION FILES IN {BASE_URL} ===")
html = urllib.request.urlopen(BASE_URL, timeout=20).read().decode("utf-8", errors="ignore")
files = sorted(set(re.findall(r'href="(GSE223922[^"]+)"', html)))
for f in files:
    req = urllib.request.Request(BASE_URL + f, method="HEAD")
    with urllib.request.urlopen(req, timeout=15) as resp:
        mb = int(resp.headers.get("Content-Length", 0)) / (1024 * 1024)
    print(f"  {f:<55} {mb:8.1f} MB")
    # Download every companion file smaller than 500 MB (skip counts.mtx.gz)
    if f != MTX_NAME and mb < 500:
        out_f = ZF_DIR / f
        if not out_f.exists() or out_f.stat().st_size < 1000:
            print(f"    -> Downloading {f} ...")
            subprocess.run(
                ["curl", "-L", "-C", "-", "--retry", "5", "-o", str(out_f), BASE_URL + f],
                check=True,
            )

# 3. Inspect headers of all files in ZF_DIR
print("\n=== INSPECTING HEADERS ===")
for p in sorted(ZF_DIR.iterdir()):
    print(f"\n--- {p.name} ({p.stat().st_size / 1e6:.2f} MB) ---")
    try:
        opener = gzip.open if p.suffix == ".gz" else open
        with opener(p, "rt", errors="ignore") as fh:
            for _ in range(5):
                line = fh.readline()
                if not line:
                    break
                print("  " + line.rstrip("\n")[:140])
    except Exception as exc:
        print(f"  (Could not preview as text: {exc})")
