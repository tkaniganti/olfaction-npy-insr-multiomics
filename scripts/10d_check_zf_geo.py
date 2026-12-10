#!/usr/bin/env python3
"""List supplementary files & sizes on NCBI GEO FTP for GSE283486 (Chen 2025) & GSE291626 (Barnes 2026)."""
import re
import urllib.request

ACCESSIONS = [
    ("GSE283486 (Chen et al. 2025 - Adult ZF OE)", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283486/suppl/"),
    ("GSE291626 (Barnes et al. 2026 - Larval OMP:RFP OSNs)", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291626/suppl/"),
]

for label, url in ACCESSIONS:
    print(f"\n=== {label} ===")
    try:
        html = urllib.request.urlopen(url, timeout=15).read().decode("utf-8", errors="ignore")
        files = sorted(set(re.findall(r'href="(GSE[^"]+|GSM[^"]+)"', html)))
        if not files:
            print("  No GSE/GSM supplementary files listed at series level.")
            continue
        for f in files:
            req = urllib.request.Request(url + f, method="HEAD")
            with urllib.request.urlopen(req, timeout=15) as resp:
                mb = int(resp.headers.get("Content-Length", 0)) / (1024 * 1024)
                print(f"  {f:<65} {mb:8.1f} MB")
    except Exception as exc:
        print(f"  ERROR: {exc}")