#!/usr/bin/env python3
"""
Phase 2C:
  1. Xndc1 expression check in 10x scRNA-seq (resolves Trpc2/Xndc1 locus overlap)
  2. Stage-resolved LiMCA 3D chromatin architecture (Progenitor-1 -> Progenitor-2 -> iOSN -> mOSN)
     using pre-merged 4DN .pairs files from GSE239969.
"""

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

ROOT = Path.home() / "olfaction_reanalysis"
DATA_DIR = ROOT / "data" / "geo_GSE240128"
OUT_DIR = ROOT / "results" / "phase2c_limca_3d"
OUT_DIR.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(ROOT / "tmp")

STAGES = [
    ("Progenitor-1", DATA_DIR / "GSE239969_progenitor-1.allValidPairs.txt.gz"),
    ("Progenitor-2", DATA_DIR / "GSE239969_progenitor-2.allValidPairs.txt.gz"),
    ("iOSN", DATA_DIR / "GSE239969_iOSN.allValidPairs.txt.gz"),
    ("mOSN", DATA_DIR / "GSE239969_mOSN.allValidPairs.txt.gz"),
]

TARGET_GENES = ["Npy", "Npy1r", "Trpc2", "Plcb2", "Insr", "Cnr1", "Lhx2", "Omp"]
VP_HALF = 10_000        # Viewpoint: TSS +/- 10 kb
V4C_HALF = 500_000      # Virtual 4C window: +/- 500 kb
BIN_SIZE = 25_000       # 25 kb bins
N_BINS = (2 * V4C_HALF) // BIN_SIZE


def start_caffeinate():
    caf = shutil.which("caffeinate")
    if caf:
        return subprocess.Popen([caf, "-i", "-w", str(os.getpid())])
    return None


def check_xndc1_10x():
    print("=== 1. Xndc1 EXPRESSION ACROSS CLEAN 10x MOE CELL TYPES ===")
    ad = sc.read_h5ad(ROOT / "data" / "processed" / "MOE_10x_phase2_annotated.h5ad")
    if "Xndc1" not in ad.var_names:
        print("Xndc1 not found in 10x AnnData.")
        return
    vals = ad[:, "Xndc1"].X
    vals = vals.toarray().ravel() if hasattr(vals, "toarray") else np.asarray(vals).ravel()
    df = pd.DataFrame({
        "cell_type": ad.obs["cell_type_clean"].astype(str).values,
        "expr": vals,
    })
    summary = df.groupby("cell_type").agg(
        n_cells=("expr", "size"),
        n_pos=("expr", lambda x: int((x > 0).sum())),
        pct_expressing=("expr", lambda x: round(100.0 * (x > 0).mean(), 2)),
        mean_log1p=("expr", lambda x: round(float(x.mean()), 4)),
    ).sort_values("pct_expressing", ascending=False)
    summary.to_csv(OUT_DIR / "xndc1_10x_by_celltype.csv")
    print(summary.to_string())


def process_pairs_file(stage_name: str, path: Path, targets_by_chr: dict, target_genes: list):
    """Streams a gzipped 4DN .pairs file via gzcat for fast low-RAM parsing."""
    if not path.exists():
        print(f"  Missing {path}, skipping {stage_name}.")
        return None, None

    print(f"\nStreaming {stage_name}: {path.name} ...")
    # Default 4DN pairs v1.0 columns: readID(0) chr1(1) pos1(2) chr2(3) pos2(4) ...
    c1_idx, p1_idx, c2_idx, p2_idx = 1, 2, 3, 4

    total_valid = 0
    total_cis = 0
    total_trans = 0

    # Per-gene counters
    stats_counts = {
        g: {"cis_short_lt20k": 0, "cis_ep_20k_250k": 0, "cis_long_250k_1m": 0, "cis_gt1m": 0, "trans": 0}
        for g in target_genes
    }
    v4c_bins = {g: np.zeros(N_BINS, dtype=np.int64) for g in target_genes}

    target_chrs = set(targets_by_chr.keys())
    gzcat = shutil.which("gzcat") or shutil.which("zcat")
    proc = subprocess.Popen([gzcat, str(path)], stdout=subprocess.PIPE, text=True, bufsize=1024 * 1024)

    try:
        for line in proc.stdout:
            if not line or line[0] == "#":
                if line.startswith("#columns:"):
                    cols = line.strip().split()[1:]
                    if "chr1" in cols and "pos1" in cols and "chr2" in cols and "pos2" in cols:
                        c1_idx = cols.index("chr1")
                        p1_idx = cols.index("pos1")
                        c2_idx = cols.index("chr2")
                        p2_idx = cols.index("pos2")
                continue

            parts = line.split("\t")
            if len(parts) <= max(c1_idx, p1_idx, c2_idx, p2_idx):
                continue

            total_valid += 1
            c1 = parts[c1_idx]
            c2 = parts[c2_idx]
            is_cis = (c1 == c2)
            if is_cis:
                total_cis += 1
            else:
                total_trans += 1

            # Fast skip if neither chromosome holds a target gene
            if c1 not in target_chrs and c2 not in target_chrs:
                continue

            p1 = int(parts[p1_idx])
            p2 = int(parts[p2_idx])

            # Check anchor 1 against targets on c1
            if c1 in targets_by_chr:
                for g, tss in targets_by_chr[c1]:
                    if abs(p1 - tss) <= VP_HALF:
                        if is_cis:
                            dist = abs(p2 - tss)
                            if dist < 20_000:
                                stats_counts[g]["cis_short_lt20k"] += 1
                            elif dist <= 250_000:
                                stats_counts[g]["cis_ep_20k_250k"] += 1
                            elif dist <= 1_000_000:
                                stats_counts[g]["cis_long_250k_1m"] += 1
                            else:
                                stats_counts[g]["cis_gt1m"] += 1
                            rel = p2 - (tss - V4C_HALF)
                            if 0 <= rel < 2 * V4C_HALF:
                                v4c_bins[g][rel // BIN_SIZE] += 1
                        else:
                            stats_counts[g]["trans"] += 1

            # Check anchor 2 against targets on c2 (avoid double-counting self-viewpoint cis pairs)
            if c2 in targets_by_chr:
                for g, tss in targets_by_chr[c2]:
                    if abs(p2 - tss) <= VP_HALF:
                        if is_cis:
                            if abs(p1 - tss) <= VP_HALF:
                                continue
                            dist = abs(p1 - tss)
                            if dist < 20_000:
                                stats_counts[g]["cis_short_lt20k"] += 1
                            elif dist <= 250_000:
                                stats_counts[g]["cis_ep_20k_250k"] += 1
                            elif dist <= 1_000_000:
                                stats_counts[g]["cis_long_250k_1m"] += 1
                            else:
                                stats_counts[g]["cis_gt1m"] += 1
                            rel = p1 - (tss - V4C_HALF)
                            if 0 <= rel < 2 * V4C_HALF:
                                v4c_bins[g][rel // BIN_SIZE] += 1
                        else:
                            stats_counts[g]["trans"] += 1
    finally:
        proc.stdout.close()
        proc.wait()

    print(
        f"  {stage_name}: {total_valid:,} valid pairs "
        f"(cis={100.0 * total_cis / max(total_valid, 1):.1f}%, "
        f"trans={100.0 * total_trans / max(total_valid, 1):.1f}%)"
    )

    scale = 1e7 / max(total_valid, 1)  # Contacts per 10 million valid pairs (CP10M)
    rows = []
    for g in target_genes:
        sc_g = stats_counts[g]
        tot_g = sum(sc_g.values())
        rows.append({
            "stage": stage_name,
            "gene": g,
            "total_valid_pairs": total_valid,
            "locus_total_contacts": tot_g,
            "ep_20k_250k_raw": sc_g["cis_ep_20k_250k"],
            "ep_20k_250k_CP10M": round(sc_g["cis_ep_20k_250k"] * scale, 2),
            "long_250k_1m_CP10M": round(sc_g["cis_long_250k_1m"] * scale, 2),
            "gt1m_cis_CP10M": round(sc_g["cis_gt1m"] * scale, 2),
            "trans_CP10M": round(sc_g["trans"] * scale, 2),
            "pct_trans_at_locus": round(100.0 * sc_g["trans"] / max(tot_g, 1), 1),
            "genome_pct_trans": round(100.0 * total_trans / max(total_valid, 1), 1),
        })

    v4c_norm = {g: v4c_bins[g] * scale for g in target_genes}
    return rows, v4c_norm


def plot_virtual4c(v4c_by_stage: dict, target_genes: list, out_path: Path):
    bin_centers_kb = (np.arange(N_BINS) * BIN_SIZE - V4C_HALF + BIN_SIZE / 2) / 1000.0
    fig, axes = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    axes = axes.ravel()
    colors = {
        "Progenitor-1": "#7f7f7f",
        "Progenitor-2": "#1f77b4",
        "iOSN": "#ff7f0e",
        "mOSN": "#d62728",
    }

    for ax, g in zip(axes, target_genes):
        for stage_name, _ in STAGES:
            if stage_name not in v4c_by_stage:
                continue
            y = v4c_by_stage[stage_name][g].copy()
            # Mask immediate viewpoint center bin so off-diagonal enhancer loops are visible
            center_mask = np.abs(bin_centers_kb) < 25.0
            y[center_mask] = np.nan
            ax.plot(bin_centers_kb, y, label=stage_name, color=colors[stage_name], lw=1.6)
        ax.axvline(0, color="black", ls="--", lw=0.8, alpha=0.6)
        ax.set_title(g, fontsize=11, fontweight="bold")
        ax.set_ylabel("Contacts / 10M pairs")
        ax.grid(alpha=0.25)

    for ax in axes[4:]:
        ax.set_xlabel("Distance from TSS (kb)")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Stage-Resolved Virtual 4C Profiles (LiMCA 3D Contacts, 25-kb bins)", fontsize=13)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"\nSaved Virtual 4C figure to: {out_path}")


def main():
    caf = start_caffeinate()
    try:
        check_xndc1_10x()

        coords = pd.read_csv(ROOT / "results" / "phase2b_metatac" / "gencode_vM25_target_coords.csv")
        coords = coords[coords["gene"].isin(TARGET_GENES)].copy()
        targets_by_chr = {}
        for _, r in coords.iterrows():
            targets_by_chr.setdefault(r["chrom"], []).append((r["gene"], int(r["tss"])))

        all_rows = []
        v4c_by_stage = {}
        for stage_name, path in STAGES:
            rows, v4c_norm = process_pairs_file(stage_name, path, targets_by_chr, TARGET_GENES)
            if rows is not None:
                all_rows.extend(rows)
                v4c_by_stage[stage_name] = v4c_norm

        res_df = pd.DataFrame(all_rows)
        res_df.to_csv(OUT_DIR / "limca_3d_locus_summary.csv", index=False)

        # Save Virtual 4C binned matrix
        bin_centers_kb = (np.arange(N_BINS) * BIN_SIZE - V4C_HALF + BIN_SIZE / 2) / 1000.0
        v4c_rows = []
        for stage_name, d in v4c_by_stage.items():
            for g, arr in d.items():
                for kb, val in zip(bin_centers_kb, arr):
                    v4c_rows.append({"stage": stage_name, "gene": g, "dist_kb": kb, "CP10M": round(float(val), 3)})
        pd.DataFrame(v4c_rows).to_csv(OUT_DIR / "limca_virtual4c_25kb.csv", index=False)

        print("\n=== 2. ENHANCER-PROMOTER RANGE CIS CONTACTS (20-250 kb, CP10M) ===")
        piv_ep = res_df.pivot(index="gene", columns="stage", values="ep_20k_250k_CP10M")
        piv_ep = piv_ep[[s for s, _ in STAGES if s in piv_ep.columns]]
        print(piv_ep.reindex(TARGET_GENES).to_string())

        print("\n=== 3. LONG-RANGE CIS CONTACTS (250 kb-1 Mb, CP10M) ===")
        piv_lr = res_df.pivot(index="gene", columns="stage", values="long_250k_1m_CP10M")
        piv_lr = piv_lr[[s for s, _ in STAGES if s in piv_lr.columns]]
        print(piv_lr.reindex(TARGET_GENES).to_string())

        print("\n=== 4. TRANS-CONTACT FRACTION AT LOCUS (% trans; compare to genome-wide baseline) ===")
        piv_tr = res_df.pivot(index="gene", columns="stage", values="pct_trans_at_locus")
        piv_tr = piv_tr[[s for s, _ in STAGES if s in piv_tr.columns]]
        print(piv_tr.reindex(TARGET_GENES).to_string())

        plot_virtual4c(v4c_by_stage, TARGET_GENES, OUT_DIR / "phase2c_virtual4c_profiles.png")
        print("\nPhase 2C complete. Results saved in:", OUT_DIR)
    finally:
        if caf is not None and caf.poll() is None:
            caf.terminate()


if __name__ == "__main__":
    main()