#!/usr/bin/env python3
"""
Phase 3B: Generate 4 Publication-Grade Main Figures (300 DPI PDF + PNG)
from saved Phase 2A/2B/2C and Phase 3A external validation outputs.
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.spines.top"] = False
mpl.rcParams["axes.spines.right"] = False

ROOT = Path.home() / "olfaction_reanalysis"
FIG_DIR = ROOT / "results" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(ROOT / "tmp")


def save_fig(fig, name: str):
    for ext in ("pdf", "png"):
        out = FIG_DIR / f"{name}.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {name}.pdf / .png")


def make_fig1():
    print("[1/4] Building Figure 1: Cross-Atlas Evolutionary Partitioning...")
    genes = ["Npy", "Npy1r", "Plcb2", "Gnaq", "Insr", "Xndc1"]

    # Panel A: Wu et al. MOE (73,577 cells)
    ad = sc.read_h5ad(ROOT / "data" / "processed" / "MOE_10x_phase2_annotated.h5ad")
    present = [g for g in genes if g in ad.var_names]
    X = ad[:, present].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    df_wu = pd.DataFrame(X > 0, columns=present)
    df_wu["ct"] = ad.obs["cell_type_clean"].astype(str).values
    wu_order = ["OEC", "VSMC_Pericyte", "Fibroblast", "MV_Brush", "MV_Ionocyte", "SUS", "INP", "iOSN", "mOSN"]
    wu_pct = (df_wu.groupby("ct")[present].mean() * 100.0).reindex(wu_order)

    # Panel B: Brann et al. Adult WOM (GSE151346)
    wom = pd.read_csv(ROOT / "results" / "phase3_validation" / "GSE151346_adult_WOM_pct_expressing.csv", index_col=0)
    wom_order = [c for c in ["Smooth muscle", "MV Brush-like", "MV Ionocyte-like", "SUS Ventral", "INP", "iOSN", "mOSN", "Atypical OSN"] if c in wom.index]
    wom_pct = wom.loc[wom_order, [g for g in genes if g in wom.columns]]

    # Panel C: Katreddi et al. Mouse VNO (GSE190330)
    vno = pd.read_csv(ROOT / "results" / "phase3_validation" / "GSE190330_VNO_pct_expressing.csv", index_col=0)
    vno_order = [c for c in ["OEC", "VSMC_Pericyte", "Fibroblast", "SUS", "Progenitor_INP_GBC", "iVSN", "mVSN_apical", "mVSN_basal"] if c in vno.index]
    vno_pct = vno.loc[vno_order, [g for g in genes if g in vno.columns]].rename(index={"Progenitor_INP_GBC": "GBC/INP"})

    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), gridspec_kw={"wspace": 0.58})
    panels = [
        (axes[0], wu_pct, "A. Mouse MOE (Wu et al., n=73,577)"),
        (axes[1], wom_pct, "B. Adult WOM (Brann et al., n=29,585)"),
        (axes[2], vno_pct, "C. Mouse VNO (Katreddi et al., n=23,891)"),
    ]
    for ax, df, title in panels:
        im = ax.imshow(df.values, cmap="YlOrRd", vmin=0, vmax=55, aspect="auto")
        ax.set_xticks(range(len(df.columns)))
        ax.set_xticklabels(df.columns, rotation=45, ha="right", fontsize=9)
        ax.set_yticks(range(len(df.index)))
        ax.set_yticklabels(df.index, fontsize=9)
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)
        for i in range(df.shape[0]):
            for j in range(df.shape[1]):
                val = df.values[i, j]
                color = "white" if val > 32 else "black"
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=7.5, color=color)

    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.75, pad=0.02)
    cbar.set_label("% Cells Expressing", fontsize=9.5)
    fig.suptitle("Evolutionary Partitioning of NPY–PLC–Metabolic Signaling Across Mouse Olfactory Organs", fontsize=12.5, fontweight="bold", y=1.02)
    save_fig(fig, "Fig1_evolutionary_partitioning")


def make_fig2():
    print("[2/4] Building Figure 2: Postnatal Rewiring Across Weaning...")
    df = pd.read_csv(ROOT / "results" / "phase2a_scrna" / "postnatal_rewiring_stats.csv")
    ages = ["P4–7", "P14", "P28"]
    x = np.arange(3)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), gridspec_kw={"wspace": 0.28})

    # Panel A: Reciprocal NPY-NPY1R niche rewiring
    ax = axes[0]
    niche_pairs = [
        ("OEC", "Npy", "OEC: Npy (Sender)", "#d62728", "o"),
        ("VSMC_Pericyte", "Npy1r", "VSMC/Pericyte: Npy1r (Receiver)", "#1f77b4", "s"),
        ("Fibroblast", "Npy1r", "Fibroblast: Npy1r", "#9467bd", "^"),
        ("mOSN", "Npy1r", "mOSN: Npy1r (Control)", "#7f7f7f", "x"),
    ]
    for ct, g, label, col, mk in niche_pairs:
        row = df[(df["cell_type"] == ct) & (df["gene"] == g)]
        if row.empty:
            continue
        r = row.iloc[0]
        y = [r["pct_P4_7"], r["pct_P14"], r["pct_P28"]]
        fdr = r["chi2_fdr"]
        fdr_str = f"FDR={fdr:.1e}" if fdr < 0.01 else f"FDR={fdr:.2f}"
        ax.plot(x, y, marker=mk, color=col, lw=2.2, ms=7, label=f"{label} ({fdr_str})")
    ax.set_xticks(x)
    ax.set_xticklabels(ages, fontsize=10)
    ax.set_ylabel("% Cells Expressing", fontsize=10)
    ax.set_title("A. Reciprocal Neurovascular NPY–NPY1R Rewiring", fontsize=10.5, fontweight="bold")
    ax.set_ylim(-2, 78)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8.2, loc="upper left")

    # Panel B: OSN-lineage Insr upregulation
    ax = axes[1]
    osn_pairs = [
        ("INP", "Insr", "INP: Insr", "#ff7f0e", "o"),
        ("iOSN", "Insr", "iOSN: Insr", "#2ca02c", "s"),
        ("mOSN", "Insr", "mOSN: Insr", "#1f77b4", "D"),
        ("MV_Brush", "Plcb2", "MV_Brush: Plcb2", "#8c564b", "^"),
    ]
    for ct, g, label, col, mk in osn_pairs:
        row = df[(df["cell_type"] == ct) & (df["gene"] == g)]
        if row.empty:
            continue
        r = row.iloc[0]
        y = [r["pct_P4_7"], r["pct_P14"], r["pct_P28"]]
        fdr = r["chi2_fdr"]
        fdr_str = f"FDR={fdr:.1e}" if fdr < 0.01 else f"FDR={fdr:.2f}"
        ax.plot(x, y, marker=mk, color=col, lw=2.2, ms=7, label=f"{label} ({fdr_str})")
    ax.set_xticks(x)
    ax.set_xticklabels(ages, fontsize=10)
    ax.set_ylabel("% Cells Expressing", fontsize=10)
    ax.set_title("B. OSN-Lineage Insr Upregulation Across Weaning", fontsize=10.5, fontweight="bold")
    ax.set_ylim(0, 72)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8.2, loc="upper left")

    fig.suptitle("Postnatal Developmental Rewiring of Metabolic Signaling in Mouse MOE (Wu et al. 10x)", fontsize=12, fontweight="bold", y=1.02)
    save_fig(fig, "Fig2_postnatal_rewiring")


def make_fig3():
    print("[3/4] Building Figure 3: METATAC Epigenetic Landscape...")
    prom = pd.read_csv(ROOT / "results" / "phase2b_metatac" / "metatac_promoter_by_lineage_pct_open.csv", index_col=0)
    loc = pd.read_csv(ROOT / "results" / "phase2b_metatac" / "metatac_locus50kb_by_lineage_mean_logcpm.csv", index_col=0)

    osn_stages = ["HBC", "GBC", "INP", "iOSN", "mOSN"]
    niche_order = ["OEC", "VSMC_Pericyte", "Fibroblast", "MV_Brush", "MV_Ionocyte", "HBC", "INP", "iOSN", "mOSN"]
    genes_hm = [g for g in ["Npy", "Npy1r", "Plcb2", "Insr", "Cnr1", "Trpc2", "Omp"] if g in prom.columns]

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), gridspec_kw={"wspace": 0.32})

    # Panel A: Promoter % accessible along OSN differentiation
    ax = axes[0]
    x = np.arange(len(osn_stages))
    styles = [
        ("Insr", "#2ca02c", "o", "-"),
        ("Trpc2", "#9467bd", "s", "--"),
        ("Cnr1", "#ff7f0e", "^", "-"),
        ("Npy", "#d62728", "D", "-"),
        ("Plcb2", "#8c564b", "v", "-"),
        ("Npy1r", "#1f77b4", "P", "-"),
    ]
    for g, col, mk, ls in styles:
        if g not in prom.columns:
            continue
        lbl = f"{g} (Xndc1/Xntrpc overlap)" if g == "Trpc2" else g
        ax.plot(x, prom.loc[osn_stages, g].values, marker=mk, color=col, ls=ls, lw=2.2, ms=6.5, label=lbl)
    ax.set_xticks(x)
    ax.set_xticklabels(osn_stages, fontsize=10)
    ax.set_ylabel("% Cells with Open Promoter (TSS ± 2 kb)", fontsize=9.5)
    ax.set_title("A. Promoter Accessibility Across OSN Differentiation", fontsize=10.5, fontweight="bold")
    ax.set_ylim(0, 70)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8, loc="upper left")

    # Panel B: Cis-regulatory locus (+/- 50 kb) heatmap across lineages
    ax = axes[1]
    sub_loc = loc.reindex(niche_order)[genes_hm]
    im = ax.imshow(sub_loc.values, cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(genes_hm)))
    ax.set_xticklabels(genes_hm, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(niche_order)))
    ax.set_yticklabels(niche_order, fontsize=9)
    ax.set_title("B. Cis-Regulatory Locus (±50 kb, mean log1p CPM)", fontsize=10.5, fontweight="bold")
    for i in range(sub_loc.shape[0]):
        for j in range(sub_loc.shape[1]):
            val = sub_loc.values[i, j]
            col_txt = "white" if val < 3.2 else "black"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.5, color=col_txt)
    cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.03)
    cbar.set_label("Mean log1p(CPM)", fontsize=9)

    fig.suptitle("METATAC Chromatin Accessibility Reveals Npy Poising and Npy1r/Plcb2 Closure in OSNs (n=11,880 cells)", fontsize=11.8, fontweight="bold", y=1.02)
    save_fig(fig, "Fig3_metatac_epigenetics")


def make_fig4():
    print("[4/4] Building Figure 4: Stage-Resolved LiMCA 3D Genome Architecture...")
    summ = pd.read_csv(ROOT / "results" / "phase2c_limca_3d" / "limca_3d_locus_summary.csv")
    v4c = pd.read_csv(ROOT / "results" / "phase2c_limca_3d" / "limca_virtual4c_25kb.csv")

    stages = ["Progenitor-1", "Progenitor-2", "iOSN", "mOSN"]
    x = np.arange(len(stages))
    genes_plot = ["Npy", "Npy1r", "Plcb2", "Insr", "Omp"]
    colors_g = {"Npy": "#d62728", "Npy1r": "#1f77b4", "Plcb2": "#8c564b", "Insr": "#2ca02c", "Omp": "#7f7f7f"}

    fig = plt.figure(figsize=(14, 7.8))
    gs = fig.add_gridspec(2, 5, height_ratios=[1.1, 1.0], hspace=0.42, wspace=0.32)

    # Top-left: Enhancer-promoter cis contacts (20-250 kb)
    ax_ep = fig.add_subplot(gs[0, :2])
    piv_ep = summ.pivot(index="gene", columns="stage", values="ep_20k_250k_CP10M")[stages]
    for g in genes_plot:
        ax_ep.plot(x, piv_ep.loc[g].values, marker="o", lw=2.2, ms=6.5, color=colors_g[g], label=g)
    ax_ep.set_xticks(x)
    ax_ep.set_xticklabels(stages, fontsize=9)
    ax_ep.set_ylabel("EP Cis Contacts (20–250 kb, CP10M)", fontsize=9.5)
    ax_ep.set_title("A. Enhancer–Promoter Cis Contacts", fontsize=10.5, fontweight="bold")
    ax_ep.grid(alpha=0.25)
    ax_ep.legend(frameon=False, fontsize=8.5, ncol=2)

    # Top-right: Trans-contact enrichment above genome-wide baseline
    ax_tr = fig.add_subplot(gs[0, 2:])
    piv_tr = summ.pivot(index="gene", columns="stage", values="pct_trans_at_locus")[stages]
    base_tr = summ.drop_duplicates("stage").set_index("stage")["genome_pct_trans"][stages]
    delta_tr = piv_tr.sub(base_tr, axis=1)
    for g in genes_plot:
        ax_tr.plot(x, delta_tr.loc[g].values, marker="s", lw=2.2, ms=6.5, color=colors_g[g], label=g)
    ax_tr.axhline(0, color="black", ls="--", lw=1.0, alpha=0.6, label="Genome-wide baseline")
    ax_tr.set_xticks(x)
    ax_tr.set_xticklabels(stages, fontsize=9)
    ax_tr.set_ylabel("Δ Trans-Contact % (Locus − Genome)", fontsize=9.5)
    ax_tr.set_title("B. Inter-Chromosomal (Trans) Enrichment Above Baseline", fontsize=10.5, fontweight="bold")
    ax_tr.grid(alpha=0.25)
    ax_tr.legend(frameon=False, fontsize=8.5, ncol=3)

    # Bottom row: Virtual 4C profiles for the 5 key loci
    stage_colors = {"Progenitor-1": "#bdbdbd", "Progenitor-2": "#6baed6", "iOSN": "#fd8d3c", "mOSN": "#d62728"}
    for idx, g in enumerate(genes_plot):
        ax = fig.add_subplot(gs[1, idx])
        sub = v4c[v4c["gene"] == g]
        for st in stages:
            st_sub = sub[sub["stage"] == st].sort_values("dist_kb")
            y = st_sub["CP10M"].values.copy()
            y[np.abs(st_sub["dist_kb"].values) < 25.0] = np.nan
            ax.plot(st_sub["dist_kb"].values, y, color=stage_colors[st], lw=1.4, label=st)
        ax.axvline(0, color="black", ls="--", lw=0.8, alpha=0.5)
        ax.set_title(f"C{idx+1}. {g} Virtual 4C", fontsize=9.5, fontweight="bold")
        ax.set_xlabel("Dist. from TSS (kb)", fontsize=8.5)
        if idx == 0:
            ax.set_ylabel("CP10M (25-kb bins)", fontsize=8.5)
            ax.legend(frameon=False, fontsize=7)
        ax.grid(alpha=0.2)

    fig.suptitle("Stage-Resolved LiMCA 3D Genome Architecture Across Mouse OSN Maturation (244.6M Valid Pairs)", fontsize=12, fontweight="bold", y=0.98)
    save_fig(fig, "Fig4_limca_3d_genome")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("\nAll 4 publication figures saved to:", FIG_DIR)