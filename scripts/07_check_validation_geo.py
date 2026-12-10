#!/usr/bin/env python3
"""List supplementary files & sizes on NCBI GEO FTP for Phase 3 external validation candidates."""
import re
import urllib.request

ACCESSIONS = [
    ("GSE192746", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE192nnn/GSE192746/suppl/"),
    ("GSE190330", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190330/suppl/"),
    ("GSE151346", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151346/suppl/"),
]

for acc, url in ACCESSIONS:
    print(f"\n=== {acc} ({url}) ===")
    try:
        html = urllib.request.urlopen(url, timeout=15).read().decode("utf-8", errors="ignore")
        files = sorted(set(re.findall(r'href="(GSE[^"]+)"', html)))
        if not files:
            print("  No GSE* supplementary files listed (may be per-GSM).")
            continue
        for f in files:
            req = urllib.request.Request(url + f, method="HEAD")
            with urllib.request.urlopen(req, timeout=15) as resp:
                mb = int(resp.headers.get("Content-Length", 0)) / (1024 * 1024)
                print(f"  {f:<65} {mb:8.1f} MB")
    except Exception as exc:
        print(f"  ERROR: {exc}")