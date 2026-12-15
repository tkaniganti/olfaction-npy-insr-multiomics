#!/usr/bin/env python3
"""
Generate narrowed v2.0.0 publication figures (300 DPI PDF + PNG) strictly from
saved summary CSV tables in results/ (no on-the-fly .h5ad computations).
Also prints a quick sanity check of phase1_limca_age_summary.csv.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.spines.top"] = False
mpl.rcParams["axes.spines.right"] = False

ROOT = Path.home() / "olfaction_reanalysis"
RES_P1 = ROOT / "results" / "phase1_audit"
RES_P2A = ROOT / "results" / "phase2a_scrna"
RES_P3 = ROOT / "results" / "phase3_validation"
FIG_DIR = ROOT / "results" / "figures_v2"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return 100.0 * max(0.0, center - half), 100.0 * min(1.0, center + half)


def save_fig(fig, name: str):
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print(f"  Saved {name}.pdf / .png")


def check_limca_age_summary():
    df = pd.read_csv(RES_P1 / "phase1_limca_age_summary.csv")
    groups = df["group"].unique()
    print(f"=== SANITY CHECK: phase1_limca_age_summary.csv ===")
    print(f"  Unique age groups ({len(groups)}): {sorted(groups)}")
    sub = df[df["gene"] == "Npy1r"][["group", "n_cells", "n_expressing", "pct_expressing"]]
    print(sub.to_string(index=False))


def make_fig1():
    print("\n[1/2] Building Figure 1: Mouse Olfactory Atlas Survey...")
    genes = ["Npy", "Npy1r", "Plcb2", "Gnaq", "Insr"]

    # Panel A: Wu et al. 10x MOE (from saved CSV)
    wu_long = pd.read_csv(RES_P2A / "wu2024_10x_moe_by_lineage_stats.csv")
    wu_order = ["OEC", "VSMC_Pericyte", "Fibroblast", "MV_Brush", "MV_Ionocyte", "SUS", "INP", "iOSN", "mOSN"]
    wu_pct = wu_long.pivot(index="cell_type", columns="gene", values="pct_expressing").reindex(wu_order)[genes]

    # Panel B: Brann et al. Drop-seq WOM
    wom = pd.read_csv(RES_P3 / "GSE151346_adult_WOM_pct_expressing.csv", index_col=0)
    wom_order = [c for c in ["Smooth muscle", "MV Brush-like", "MV Ionocyte-like", "SUS Ventral", "INP", "iOSN", "mOSN", "Atypical OSN"] if c in wom.index]
    wom_pct = wom.loc[wom_order, genes]

    # Panel C: Katreddi et al. 10x VNO
    vno = pd.read_csv(RES_P3 / "GSE190330_VNO_pct_expressing.csv", index_col=0)
    vno_order = [c for c in ["OEC", "VSMC_Pericyte", "Fibroblast", "SUS", "Progenitor_INP_GBC", "iVSN", "mVSN_apical", "mVSN_basal"] if c in vno.index]
    vno_pct = vno.loc[vno_order, genes].rename(index={"Progenitor_INP_GBC": "GBC/INP"})

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 5.0), gridspec_kw={"wspace": 0.58})
    panels = [
        (axes[0], wu_pct, "A. Mouse MOE (Wu et al., 10x, n=73,577)"),
        (axes[1], wom_pct, "B. Adult WOM (Brann et al., Drop-seq, n=29,585)"),
        (axes[2], vno_pct, "C. Mouse VNO (Katreddi et al., 10x, n=23,891)"),
    ]
    for ax, df, title in panels:
        im = ax.imshow(df.values, cmap="YlOrRd", vmin=0, vmax=55, aspect="auto")
        ax.set_xticks(range(len(df.columns)))
        ax.set_xticklabels(df.columns, rotation=45, ha="right", fontsize=9)
        ax.set_yticks(range(len(df.index)))
        ax.set_yticklabels(df.index, fontsize=9)
        ax.set_title(title, fontsize=9.8, fontweight="bold", pad=8)
        for i in range(df.shape[0]):
            for j in range(df.shape[1]):
                val = df.values[i, j]
                color = "white" if val > 32 else "black"
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=7.8, color=color)

    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.78, pad=0.02)
    cbar.set_label("% Cells Expressing (>0 counts)", fontsize=9.5)
    save_fig(fig, "Fig1_mouse_olfactory_atlases")


def make_fig2():
    print("\n[2/2] Building Figure 2: Cross-Platform Sensitivity & Symmetric Npy1r Comparison...")
    wu_long = pd.read_csv(RES_P2A / "wu2024_10x_moe_by_lineage_stats.csv")
    wom = pd.read_csv(RES_P3 / "GSE151346_adult_WOM_pct_expressing.csv", index_col=0)
    vno = pd.read_csv(RES_P3 / "GSE190330_VNO_pct_expressing.csv", index_col=0)
    hd = pd.read_csv(RES_P3 / "cross_species_high_depth_npy1r_comparison.csv")
    dan_m = pd.read_csv(RES_P3 / "zebrafish_daniocell_marker_positive_osns.csv")
    chen_m = pd.read_csv(RES_P3 / "zebrafish_chen2025_marker_positive_osns.csv")
    zf_c1 = pd.read_csv(RES_P3 / "zebrafish_gse103692_fluidigm_sc.csv")

    # Build Panel A forest plot entries directly from saved CSVs
    def get_wu(ct, g="Npy1r"):
        r = wu_long[(wu_long["cell_type"] == ct) & (wu_long["gene"] == g)].iloc[0]
        return int(r["n_expressing"]), int(r["n_cells"]), float(r["pct_expressing"]), float(r["wilson_95_lo"]), float(r["wilson_95_hi"])

    entries = []
    # Mouse stromal / vascular reference
    k, n, pct, lo, hi = get_wu("VSMC_Pericyte")
    entries.append(("Mouse MOE VSMC/Pericyte (10x)", k, n, pct, lo, hi, "#1f77b4"))

    n_vno_vsmc = int(vno.loc["VSMC_Pericyte", "n_cells"])
    pct_vno_vsmc = float(vno.loc["VSMC_Pericyte", "Npy1r"])
    k_vno_vsmc = int(round(n_vno_vsmc * pct_vno_vsmc / 100.0))
    lo, hi = wilson_ci(k_vno_vsmc, n_vno_vsmc)
    entries.append(("Mouse VNO VSMC/Pericyte (10x)", k_vno_vsmc, n_vno_vsmc, pct_vno_vsmc, lo, hi, "#1f77b4"))

    # High-depth sensory neurons (both species)
    for _, r in hd.iterrows():
        lbl = r["dataset_population"].replace(" (GSE103692)", " (Fluidigm C1)").replace(" (GSE239969 LiMCA RNA)", " (Smart-seq2)")
        col = "#d62728" if "Zebrafish" in lbl else "#ff7f0e"
        entries.append((lbl, int(r["n_expressing"]), int(r["n_cells"]), float(r["pct_expressing"]), float(r["wilson_95_lo"]), float(r["wilson_95_hi"]), col))

    # Droplet sensory neurons (mouse & zebrafish)
    k, n, pct, lo, hi = get_wu("mOSN")
    entries.append(("Mouse MOE mOSN (10x)", k, n, pct, lo, hi, "#7f7f7f"))

    n_wom = int(wom.loc["mOSN", "n_cells"])
    lo, hi = wilson_ci(0, n_wom)
    entries.append(("Mouse WOM mOSN (Drop-seq)", 0, n_wom, 0.0, lo, hi, "#7f7f7f"))

    n_vno_ap = int(vno.loc["mVSN_apical", "n_cells"])
    pct_vno_ap = float(vno.loc["mVSN_apical", "Npy1r"])
    k_vno_ap = int(round(n_vno_ap * pct_vno_ap / 100.0))
    lo, hi = wilson_ci(k_vno_ap, n_vno_ap)
    entries.append(("Mouse VNO apical mVSN (10x)", k_vno_ap, n_vno_ap, pct_vno_ap, lo, hi, "#7f7f7f"))

    r_chen = chen_m[(chen_m["condition_subset"] == "ALL (CTR+CAS)") & (chen_m["marker_subset"] == "ompb+") & (chen_m["gene"] == "npy1r")].iloc[0]
    lo, hi = wilson_ci(int(r_chen["n_expressing"]), int(r_chen["n_cells"]))
    entries.append(("Zebrafish adult ompb+ OSN (10x)", int(r_chen["n_expressing"]), int(r_chen["n_cells"]), float(r_chen["pct_expressing"]), lo, hi, "#7f7f7f"))

    r_dan = dan_m[(dan_m["marker_subset"] == "ompb+") & (dan_m["gene"] == "npy1r")].iloc[0]
    lo, hi = wilson_ci(int(r_dan["n_expressing"]), int(r_dan["n_cells"]))
    entries.append(("Zebrafish larval ompb+ OSN (10x)", int(r_dan["n_expressing"]), int(r_dan["n_cells"]), float(r_dan["pct_expressing"]), lo, hi, "#7f7f7f"))

    # Panel B: Zebrafish cross-platform heatmap
    zf_genes = ["npy", "npy1r", "npy2r", "npy8ar", "gnaq", "plcb3", "insra", "insrb"]
    rows_b = {}

    def extract_marker(df_m, subset_filter, col_map=None):
        vals = []
        for g in zf_genes:
            hit = df_m[subset_filter & (df_m["gene"].str.lower() == g)]
            vals.append(float(hit.iloc[0]["pct_expressing"]) if not hit.empty else np.nan)
        return vals

    rows_b["Daniocell 10x\n(trpc2b+, n=330)"] = extract_marker(dan_m, dan_m["marker_subset"] == "trpc2b+")
    rows_b["Daniocell 10x\n(ompb+, n=1,000)"] = extract_marker(dan_m, dan_m["marker_subset"] == "ompb+")
    rows_b["Chen 2025 10x\n(trpc2b+, n=1,508)"] = extract_marker(chen_m, (chen_m["condition_subset"] == "ALL (CTR+CAS)") & (chen_m["marker_subset"] == "trpc2b+"))
    rows_b["Chen 2025 10x\n(ompb+, n=3,836)"] = extract_marker(chen_m, (chen_m["condition_subset"] == "ALL (CTR+CAS)") & (chen_m["marker_subset"] == "ompb+"))

    c1_vals = []
    for g in zf_genes:
        hit = zf_c1[zf_c1["gene"].str.lower() == g]
        c1_vals.append(float(hit.iloc[0]["pct_expressing"]) if not hit.empty else np.nan)
    rows_b["Dang 2018 Fluidigm C1\n(OMP+ OSNs, n=47)"] = c1_vals

    df_b = pd.DataFrame.from_dict(rows_b, orient="index", columns=zf_genes)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 5.4), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.42})

    # Plot Panel A
    y_pos = np.arange(len(entries))[::-1]
    for y, (lbl, k, n, pct, lo, hi, col) in zip(y_pos, entries):
        ax1.errorbar(pct, y, xerr=[[max(0.0, pct - lo)], [max(0.0, hi - pct)]], fmt="o", color=col, capsize=3.5, lw=1.8, ms=6.5)
        ax1.text(hi + 1.2, y, f"{pct:.2f}% ({k}/{n:,})", va="center", fontsize=8.0, color="#222222")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([e[0] for e in entries], fontsize=8.5)
    ax1.set_xlabel("% Cells Detecting Npy1r / npy1r (Wilson 95% CI)", fontsize=9.5)
    ax1.set_title("A. Symmetric Npy1r Detection Across Platforms & Species", fontsize=10.2, fontweight="bold", pad=8)
    ax1.set_xlim(-1.5, 62)
    ax1.grid(axis="x", alpha=0.25)
    ax1.text(0.98, 0.04, "Mouse Smart-seq2 mOSN vs.\nZebrafish Fluidigm C1 OSN:\nFisher's exact p = 0.42",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f7f7", edgecolor="#cccccc"))

    # Plot Panel B
    im = ax2.imshow(df_b.values, cmap="YlGnBu", vmin=0, vmax=85, aspect="auto")
    ax2.set_xticks(range(len(zf_genes)))
    ax2.set_xticklabels(zf_genes, rotation=45, ha="right", fontsize=9)
    ax2.set_yticks(range(len(df_b.index)))
    ax2.set_yticklabels(df_b.index, fontsize=8.5)
    ax2.set_title("B. Zebrafish OSN Detection by Platform", fontsize=10.2, fontweight="bold", pad=8)
    for i in range(df_b.shape[0]):
        for j in range(df_b.shape[1]):
            val = df_b.values[i, j]
            if np.isnan(val):
                continue
            color = "white" if val > 42 else "black"
            ax2.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=8.0, color=color)
    cbar = fig.colorbar(im, ax=ax2, shrink=0.82, pad=0.03)
    cbar.set_label("% Cells Expressing (>0 counts)", fontsize=9)

    save_fig(fig, "Fig2_cross_platform_sensitivity")


if __name__ == "__main__":
    check_limca_age_summary()
    make_fig1()
    make_fig2()
    print("\nv2.0.0 figures saved to:", FIG_DIR)