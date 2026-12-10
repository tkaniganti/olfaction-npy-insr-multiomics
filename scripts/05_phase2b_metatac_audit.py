#!/usr/bin/env python3
"""
Phase 2B: Streaming METATAC Chromatin Accessibility Audit (GSE239876)
Tests promoter (TSS +/- 2 kb) and cis-regulatory (+/- 50 kb) accessibility for:
  - Npy, Npy1r, Npy2r, Npy5r
  - Trpc2, Trpm5, Plcb1-4, Gnaq, Gnal
  - Insr, Lepr, Cnr1
  - Controls: Omp, Lhx2, Ebf1
Uses exact GENCODE vM25 (mm10) coordinates matching Wu et al. (2024).
"""

import gzip
import os
import re
import shutil
import subprocess
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path.home() / "olfaction_reanalysis"
DATA_DIR = ROOT / "data" / "geo_GSE240128"
OUT_DIR = ROOT / "results" / "phase2b_metatac"
OUT_DIR.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(ROOT / "tmp")

GTF_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/"
    "gencode.vM25.basic.annotation.gtf.gz"
)
GTF_PATH = DATA_DIR / "gencode.vM25.basic.annotation.gtf.gz"
PEAKS_PATH = DATA_DIR / "GSE239876_MOE_METATAC_peaks.bed.gz"
CELLS_PATH = DATA_DIR / "GSE239876_MOE_METATAC_peakMatrix_Cells.csv.gz"
MATRIX_PATH = DATA_DIR / "GSE239876_MOE_METATAC_peakMatrix.csv.gz"

LINEAGE_MARKERS = {
    "HBC": ["Krt5", "Krt14", "Trp63"],
    "GBC": ["Ascl1", "Kit", "Top2a"],
    "INP": ["Neurog1", "Neurod1"],
    "iOSN": ["Gap43", "Gng8", "Stmn2"],
    "mOSN": ["Omp", "Gnal", "Cnga2"],
    "SUS": ["Cyp2g1", "Cyp1a2"],
    "MV_Brush": ["Trpm5", "Pou2f3", "Avil"],
    "MV_Ionocyte": ["Foxi1", "Cftr", "Ascl3"],
    "Bowmans": ["Sox9", "Bpifb9b"],
    "OEC": ["Plp1", "Fabp7", "S100b"],
    "VSMC_Pericyte": ["Acta2", "Rgs5", "Myh11", "Tagln", "Pdgfrb"],
    "Fibroblast": ["Col1a1", "Col1a2", "Dcn"],
    "Endothelial": ["Pecam1", "Cdh5", "Flt1"],
    "Immune": ["Ptprc", "C1qa", "Cd79a"],
}

TARGET_GENES = [
    "Npy", "Npy1r", "Npy2r", "Npy5r",
    "Trpc2", "Trpm5", "Plcb1", "Plcb2", "Plcb3", "Plcb4", "Gnaq", "Gnal",
    "Insr", "Lepr", "Cnr1",
    "Omp", "Lhx2", "Ebf1",
]


def start_caffeinate():
    caf = shutil.which("caffeinate")
    if caf:
        return subprocess.Popen([caf, "-i", "-w", str(os.getpid())])
    return None


def parse_gencode_genes(gtf_path: Path, wanted_genes: set) -> pd.DataFrame:
    if not gtf_path.exists():
        print(f"Downloading GENCODE vM25 annotation (~18 MB) to {gtf_path.name}...")
        urllib.request.urlretrieve(GTF_URL, gtf_path)

    rows = []
    name_re = re.compile(r'gene_name "([^"]+)"')
    with gzip.open(gtf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            m = name_re.search(parts[8])
            if not m:
                continue
            gname = m.group(1)
            if gname not in wanted_genes:
                continue
            start, end = int(parts[3]), int(parts[4])
            strand = parts[6]
            tss = start if strand == "+" else end
            rows.append({
                "gene": gname,
                "chrom": parts[0],
                "start": start,
                "end": end,
                "strand": strand,
                "tss": tss,
            })
    df = pd.DataFrame(rows).drop_duplicates(subset=["gene"])
    missing = sorted(wanted_genes - set(df["gene"]))
    print(f"Parsed {len(df)}/{len(wanted_genes)} GENCODE vM25 genes. Missing: {missing}")
    return df


def main():
    caf = start_caffeinate()
    try:
        all_marker_genes = {g for gs in LINEAGE_MARKERS.values() for g in gs}
        wanted = all_marker_genes | set(TARGET_GENES)
        genes_df = parse_gencode_genes(GTF_PATH, wanted)
        genes_df.to_csv(OUT_DIR / "gencode_vM25_target_coords.csv", index=False)

        # Load peaks (1-indexed) and cells
        peaks = pd.read_csv(
            PEAKS_PATH, sep="\t", header=None, names=["chrom", "start", "end", "name"]
        )
        peaks["peak_id"] = np.arange(1, len(peaks) + 1, dtype=np.int32)
        cells = pd.read_csv(CELLS_PATH)
        cells["age"] = cells["cellName"].str.extract(r"-(P\d+)-")[0].fillna("Unknown")
        max_cell_id = int(cells["id"].max())
        print(f"Loaded {len(peaks):,} peaks and {len(cells):,} METATAC cells.")
        print("METATAC cell counts by age:", cells["age"].value_counts().to_dict())

        # Map peaks to Promoter (TSS +/- 2 kb) and Locus (gene body +/- 50 kb)
        prom_map = {}   # gene -> list of peak_ids
        locus_map = {}  # target gene -> list of peak_ids
        selected_peaks = set()

        peaks_by_chr = {c: sub for c, sub in peaks.groupby("chrom")}
        for _, row in genes_df.iterrows():
            chrom = row["chrom"]
            if chrom not in peaks_by_chr:
                continue
            pchr = peaks_by_chr[chrom]
            # Promoter: overlap with [tss - 2000, tss + 2000]
            m_prom = (pchr["end"] >= row["tss"] - 2000) & (pchr["start"] <= row["tss"] + 2000)
            pids_prom = pchr.loc[m_prom, "peak_id"].tolist()
            if pids_prom:
                prom_map[row["gene"]] = pids_prom
                selected_peaks.update(pids_prom)
            # Locus (+/- 50 kb) for target genes
            if row["gene"] in TARGET_GENES:
                m_loc = (pchr["end"] >= row["start"] - 50000) & (pchr["start"] <= row["end"] + 50000)
                pids_loc = pchr.loc[m_loc, "peak_id"].tolist()
                if pids_loc:
                    locus_map[row["gene"]] = pids_loc
                    selected_peaks.update(pids_loc)

        print(f"Selected {len(selected_peaks):,} peaks across {len(prom_map)} promoters and {len(locus_map)} target loci.")

        # Stream the 583 MB sparse triplet CSV in chunks
        print("Streaming GSE239876_MOE_METATAC_peakMatrix.csv.gz (typically 30–60 sec)...")
        total_counts = np.zeros(max_cell_id + 1, dtype=np.int64)
        kept_chunks = []
        n_rows = 0
        for chunk in pd.read_csv(
            MATRIX_PATH,
            chunksize=5_000_000,
            dtype={"peak": np.int32, "cell": np.int32, "count": np.int32},
        ):
            n_rows += len(chunk)
            np.add.at(total_counts, chunk["cell"].values, chunk["count"].values)
            sub = chunk[chunk["peak"].isin(selected_peaks)]
            if not sub.empty:
                kept_chunks.append(sub)
        print(f"Streamed {n_rows:,} non-zero entries.")

        kept = pd.concat(kept_chunks, ignore_index=True)
        # Build compact sparse matrix (cells x selected_peaks)
        sel_sorted = sorted(selected_peaks)
        pid_to_col = {pid: idx for idx, pid in enumerate(sel_sorted)}
        col_idx = kept["peak"].map(pid_to_col).values
        row_idx = kept["cell"].values - 1  # 0-based cell index matching cells["id"] - 1
        mat = sparse.csr_matrix(
            (kept["count"].values.astype(np.float32), (row_idx, col_idx)),
            shape=(max_cell_id, len(sel_sorted)),
        )

        # Normalize to log1p(CPM) using each cell's genome-wide peak counts
        cell_totals = total_counts[1:].astype(np.float32)
        inv_totals = np.where(cell_totals > 0, 1e6 / cell_totals, 0.0)
        mat_cpm = sparse.diags(inv_totals) @ mat

        def score_gene_window(gene_map):
            out = {}
            for g, pids in gene_map.items():
                cols = [pid_to_col[p] for p in pids]
                vals = np.asarray(mat_cpm[:, cols].sum(axis=1)).ravel()
                out[g] = np.log1p(vals)
            return pd.DataFrame(out, index=cells["cellName"].values)

        prom_df = score_gene_window(prom_map)
        locus_df = score_gene_window(locus_map)

        # Rough lineage assignment via Z-scored marker promoter accessibility
        lin_scores = {}
        for lin, markers in LINEAGE_MARKERS.items():
            present = [m for m in markers if m in prom_df.columns]
            if present:
                lin_scores[lin] = prom_df[present].mean(axis=1)
        lin_df = pd.DataFrame(lin_scores)
        lin_z = (lin_df - lin_df.mean()) / (lin_df.std() + 1e-6)
        cells["rough_lineage"] = lin_z.idxmax(axis=1).values

        print("\n=== 1. METATAC ROUGH LINEAGE COUNTS BY AGE ===")
        ct_tab = pd.crosstab(cells["rough_lineage"], cells["age"])
        ct_tab["Total"] = ct_tab.sum(axis=1)
        print(ct_tab.sort_values("Total", ascending=False).to_string())
        ct_tab.to_csv(OUT_DIR / "metatac_lineage_counts_by_age.csv")

        # Summarize Promoter and Locus (+/- 50 kb) accessibility across key lineages
        key_lineages = [
            "HBC", "GBC", "INP", "iOSN", "mOSN", "SUS",
            "MV_Brush", "MV_Ionocyte", "OEC", "VSMC_Pericyte", "Fibroblast",
        ]
        summary_genes = [g for g in ["Npy", "Npy1r", "Trpc2", "Insr", "Plcb2", "Gnaq", "Lepr", "Cnr1", "Lhx2", "Omp"] if g in locus_df.columns]

        def summarize_by_group(val_df, group_series, label):
            df_tmp = val_df[summary_genes].copy()
            df_tmp["group"] = group_series.values
            pct_open = df_tmp.groupby("group").apply(lambda x: (x[summary_genes] > 0).mean() * 100.0).round(1)
            mean_acc = df_tmp.groupby("group")[summary_genes].mean().round(2)
            pct_open.to_csv(OUT_DIR / f"metatac_{label}_pct_open.csv")
            mean_acc.to_csv(OUT_DIR / f"metatac_{label}_mean_logcpm.csv")
            return pct_open, mean_acc

        pct_prom, _ = summarize_by_group(
            prom_df[[g for g in summary_genes if g in prom_df.columns]],
            cells["rough_lineage"],
            "promoter_by_lineage",
        )
        pct_loc, mean_loc = summarize_by_group(locus_df, cells["rough_lineage"], "locus50kb_by_lineage")

        print("\n=== 2. PROMOTER (TSS +/- 2 kb) % CELLS ACCESSIBLE BY LINEAGE ===")
        print(pct_prom.reindex([l for l in key_lineages if l in pct_prom.index]).to_string())

        print("\n=== 3. CIS-REGULATORY LOCUS (+/- 50 kb) MEAN log1p(CPM) BY LINEAGE ===")
        print(mean_loc.reindex([l for l in key_lineages if l in mean_loc.index]).to_string())

        # Postnatal age check inside OEC, VSMC_Pericyte, INP, iOSN, mOSN
        print("\n=== 4. METATAC AGE DYNAMICS (LOCUS +/- 50 kb mean log1p CPM) ===")
        age_rows = []
        for lin, g in [("OEC", "Npy"), ("VSMC_Pericyte", "Npy1r"), ("INP", "Trpc2"), ("iOSN", "Trpc2"), ("mOSN", "Trpc2"), ("INP", "Insr"), ("iOSN", "Insr"), ("mOSN", "Insr")]:
            if g not in locus_df.columns:
                continue
            row = {"lineage": lin, "gene": g}
            for age in ["P3", "P7", "P14", "P28"]:
                mask = (cells["rough_lineage"] == lin) & (cells["age"] == age)
                vals = locus_df.loc[mask.values, g].values
                row[f"{age}_n"] = len(vals)
                row[f"{age}_mean"] = round(float(vals.mean()), 2) if len(vals) else np.nan
            age_rows.append(row)
        age_df = pd.DataFrame(age_rows)
        age_df.to_csv(OUT_DIR / "metatac_age_dynamics.csv", index=False)
        print(age_df.to_string(index=False))

        print("\nPhase 2B METATAC audit complete. Results saved in:", OUT_DIR)
    finally:
        if caf is not None and caf.poll() is None:
            caf.terminate()


if __name__ == "__main__":
    main()