#!/usr/bin/env python3
"""
Phase 1 Go/No-Go Feasibility Audit for Wu et al. (2024) Mouse MOE RNA Datasets:
  - GSE239969: LiMCA full-length Smart-seq2 (411 cells)
  - GSE239876: 10x scRNA-seq across P4-7, P14, P28 (~73,577 cells)

Includes built-in macOS caffeinate (-i -w <pid>) and automatic log teeing.
"""

import os
import sys
import shutil
import subprocess
from pathlib import Path

ROOT = Path.home() / "olfaction_reanalysis"
TMP_DIR = ROOT / "tmp"
LOG_DIR = ROOT / "logs"
DATA_DIR = ROOT / "data" / "geo_GSE240128"
OUT_DIR = ROOT / "results" / "phase1_audit"

for d in (TMP_DIR, LOG_DIR, OUT_DIR):
    d.mkdir(parents=True, exist_ok=True)

os.environ["TMPDIR"] = str(TMP_DIR)

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

sc.settings.verbosity = 2

GENE_PANELS = {
    "NPY_axis": ["Npy", "Npy1r", "Npy2r", "Npy4r", "Npy5r", "Dpp4"],
    "PLC_TRP_cascade": [
        "Gnaq", "Gna11", "Gnai1", "Gnai2", "Gnai3", "Gnao1", "Gnal",
        "Plcb1", "Plcb2", "Plcb3", "Plcb4", "Trpc2", "Trpm5", "Itpr3",
        "Mapk1", "Mapk3",
    ],
    "Metabolic_GPCRs": [
        "Insr", "Lepr", "Ghsr", "Hcrtr1", "Hcrtr2", "Cnr1", "Cckar", "Cckbr", "Gnrhr",
    ],
    "Activity_ERK": ["Fos", "Egr1", "Nr4a1", "Arc", "Dusp1", "Dusp4", "Dusp6", "S100a5"],
}

LINEAGE_MARKERS = {
    "HBC": ["Krt5", "Krt14"],
    "GBC": ["Ascl1", "Kit"],
    "INP": ["Neurog1", "Neurod1"],
    "iOSN": ["Gap43", "Gng8", "Stmn2"],
    "mOSN": ["Omp", "Gnal", "Cnga2"],
    "SUS": ["Cyp2g1", "Sox2"],
    "MV_Brush": ["Trpm5", "Pou2f3", "Avil"],
    "MV_Ionocyte": ["Foxi1", "Cftr", "Ascl3"],
    "OEC": ["Plp1", "S100b"],
    "Bowmans": ["Sox9", "Bpifb9b"],
}


class TeeStream:
    def __init__(self, stream, log_file):
        self.stream = stream
        self.log_file = log_file

    def write(self, data):
        self.stream.write(data)
        self.log_file.write(data)
        self.flush()

    def flush(self):
        self.stream.flush()
        self.log_file.flush()


def start_caffeinate():
    caf = shutil.which("caffeinate")
    if caf:
        print("macOS caffeinate active (-i): preventing idle sleep until audit finishes.")
        return subprocess.Popen([caf, "-i", "-w", str(os.getpid())])
    return None


def summarize_panel(adata: sc.AnnData, group_col: str, panel_dict: dict) -> pd.DataFrame:
    all_genes = [g for genes in panel_dict.values() for g in genes]
    present = [g for g in all_genes if g in adata.var_names]
    missing = [g for g in all_genes if g not in adata.var_names]
    print(f"  Found {len(present)}/{len(all_genes)} panel genes. Missing: {missing}")

    sub = adata[:, present]
    X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    expr_df = pd.DataFrame(X, index=sub.obs_names, columns=present)
    expr_df[group_col] = adata.obs[group_col].astype(str).values

    rows = []
    for module, genes in panel_dict.items():
        for g in genes:
            if g not in present:
                continue
            for grp, grp_df in expr_df.groupby(group_col):
                vals = grp_df[g].values
                n_cells = len(vals)
                n_pos = int((vals > 0).sum())
                rows.append({
                    "module": module,
                    "gene": g,
                    "group": grp,
                    "n_cells": n_cells,
                    "n_expressing": n_pos,
                    "pct_expressing": round(100.0 * n_pos / n_cells, 2) if n_cells else 0.0,
                    "mean_expr": round(float(vals.mean()), 4) if n_cells else 0.0,
                    "mean_expr_pos": round(float(vals[vals > 0].mean()), 4) if n_pos else 0.0,
                })
    return pd.DataFrame(rows)


def save_dotplot(adata: sc.AnnData, groupby: str, out_path: Path, title: str):
    valid_panels = {
        k: [g for g in v if g in adata.var_names]
        for k, v in GENE_PANELS.items()
    }
    valid_panels = {k: v for k, v in valid_panels.items() if v}
    sc.pl.dotplot(
        adata,
        var_names=valid_panels,
        groupby=groupby,
        standard_scale="var",
        title=title,
        show=False,
    )
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()


def print_diagnostic(df: pd.DataFrame, label: str):
    print(f"\n================ GO / NO-GO DIAGNOSTIC: {label} ================")
    for target in ["Npy", "Npy1r", "Npy2r", "Npy5r", "Trpc2", "Plcb2", "Gnaq"]:
        sub = df[df["gene"] == target].sort_values("pct_expressing", ascending=False)
        if not sub.empty:
            top3 = sub.head(3)[["group", "n_cells", "n_expressing", "pct_expressing", "mean_expr"]]
            print(f"\n--- {target} ---")
            print(top3.to_string(index=False))


def audit_limca():
    fpkm_path = DATA_DIR / "GSE239969_LiMCA_olfactory_rna_gene_fpkm.tsv.gz"
    if not fpkm_path.exists():
        print(f"Skipping LiMCA: {fpkm_path} not found.")
        return

    print("\n[1/2] Auditing LiMCA full-length Smart-seq2 RNA (FPKM)...")
    df = pd.read_csv(fpkm_path, sep="\t", index_col=0)
    if any(g in df.index for g in ["Omp", "Npy", "Gnal", "Lhx2"]):
        df = df.T
    adata = sc.AnnData(df.astype(np.float32))
    adata.var_names_make_unique()
    print(f"  Loaded LiMCA: {adata.n_obs} cells x {adata.n_vars} genes")

    adata.obs["age"] = [str(c).split(".")[0].split("-")[0].upper() for c in adata.obs_names]
    sc.pp.log1p(adata)

    score_cols = []
    for lineage, markers in LINEAGE_MARKERS.items():
        present = [m for m in markers if m in adata.var_names]
        if present:
            col = f"score_{lineage}"
            sc.tl.score_genes(adata, gene_list=present, score_name=col)
            score_cols.append(col)
    scores = adata.obs[score_cols]
    adata.obs["rough_lineage"] = scores.idxmax(axis=1).str.replace("score_", "", regex=False)

    summary_lin = summarize_panel(adata, "rough_lineage", GENE_PANELS)
    summary_lin.to_csv(OUT_DIR / "phase1_limca_lineage_summary.csv", index=False)

    summary_age = summarize_panel(adata, "age", GENE_PANELS)
    summary_age.to_csv(OUT_DIR / "phase1_limca_age_summary.csv", index=False)

    save_dotplot(
        adata,
        groupby="rough_lineage",
        out_path=OUT_DIR / "phase1_limca_dotplot.png",
        title="LiMCA Smart-seq2 (log1p FPKM) - Phase 1 Audit",
    )
    print_diagnostic(summary_lin, "LiMCA Smart-seq2 (by rough lineage)")


def audit_10x():
    files = {
        "P4-7": DATA_DIR / "GSE239876_MOE_10X_P4-7_count.h5",
        "P14": DATA_DIR / "GSE239876_MOE_10X_P14_count.h5",
        "P28": DATA_DIR / "GSE239876_MOE_10X_P28_count.h5",
    }
    adatas = []
    for age, path in files.items():
        if not path.exists():
            print(f"  Missing {path}, skipping.")
            continue
        print(f"\n[2/2] Loading 10x {age}: {path.name}")
        ad = sc.read_10x_h5(path)
        ad.var_names_make_unique()
        ad.obs["age"] = age
        adatas.append(ad)

    if not adatas:
        print("No 10x .h5 files found.")
        return

    adata = sc.concat(adatas, label="batch", keys=[a.obs["age"].iloc[0] for a in adatas], index_unique="-")
    print(f"  Merged 10x raw: {adata.n_obs} cells x {adata.n_vars} genes")

    adata.var["mt"] = adata.var_names.str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    adata = adata[
        (adata.obs["total_counts"] > 1000)
        & (adata.obs["total_counts"] < 25000)
        & (adata.obs["n_genes_by_counts"] > 200)
        & (adata.obs["pct_counts_mt"] < 10.0),
        :,
    ].copy()
    print(f"  Post-QC 10x: {adata.n_obs} cells x {adata.n_vars} genes")

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(adata, n_top_genes=2500, batch_key="age")
    ad_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(ad_hvg, max_value=10)
    sc.tl.pca(ad_hvg, n_comps=30, svd_solver="arpack")
    from sklearn.neighbors import kneighbors_graph
    print("  Building kNN graph via scikit-learn (73.5k cells x 30 PCs)...")
    adj = kneighbors_graph(ad_hvg.obsm["X_pca"], n_neighbors=15, mode="connectivity", include_self=False, n_jobs=-1)
    adj = adj.maximum(adj.T).tocsr()
    sc.tl.leiden(ad_hvg, resolution=0.6, key_added="leiden", adjacency=adj)
    adata.obs["leiden"] = ad_hvg.obs["leiden"]

    marker_means = {}
    for lineage, markers in LINEAGE_MARKERS.items():
        present = [m for m in markers if m in adata.var_names]
        if not present:
            continue
        X_m = adata[:, present].X
        X_m = X_m.toarray() if hasattr(X_m, "toarray") else np.asarray(X_m)
        marker_means[lineage] = pd.Series(X_m.mean(axis=1), index=adata.obs_names)
    m_df = pd.DataFrame(marker_means)
    m_df["leiden"] = adata.obs["leiden"].values
    cluster_means = m_df.groupby("leiden").mean()
    cluster_z = (cluster_means - cluster_means.mean()) / (cluster_means.std() + 1e-6)
    cluster_map = {cl: f"{cluster_z.loc[cl].idxmax()}_c{cl}" for cl in cluster_z.index}
    adata.obs["cluster_label"] = adata.obs["leiden"].map(cluster_map)

    out_h5ad = ROOT / "data" / "processed" / "MOE_10x_phase1_qc.h5ad"
    out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out_h5ad, compression="gzip")
    print(f"  Saved post-QC 10x AnnData to: {out_h5ad}")

    summary_cl = summarize_panel(adata, "cluster_label", GENE_PANELS)
    summary_cl.to_csv(OUT_DIR / "phase1_10x_cluster_summary.csv", index=False)

    summary_age = summarize_panel(adata, "age", GENE_PANELS)
    summary_age.to_csv(OUT_DIR / "phase1_10x_age_summary.csv", index=False)

    save_dotplot(
        adata,
        groupby="cluster_label",
        out_path=OUT_DIR / "phase1_10x_dotplot.png",
        title="10x MOE scRNA-seq (Post-QC) - Phase 1 Audit",
    )
    print_diagnostic(summary_cl, "10x scRNA-seq (by marker-tagged cluster)")
    print_diagnostic(summary_age, "10x scRNA-seq (by postnatal age)")


def main():
    log_path = LOG_DIR / "phase1_audit.log"
    orig_stdout, orig_stderr = sys.stdout, sys.stderr
    with open(log_path, "w") as log_file:
        sys.stdout = TeeStream(orig_stdout, log_file)
        sys.stderr = TeeStream(orig_stderr, log_file)
        caf_proc = start_caffeinate()
        try:
            audit_limca()
            audit_10x()
            print("\nPhase 1 audit complete. Results saved in:", OUT_DIR)
            print("Full log saved to:", log_path)
        finally:
            if caf_proc is not None and caf_proc.poll() is None:
                caf_proc.terminate()
            sys.stdout, sys.stderr = orig_stdout, orig_stderr


if __name__ == "__main__":
    main()