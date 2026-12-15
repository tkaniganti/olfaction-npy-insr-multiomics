#!/usr/bin/env python3
"""
Apply deterministic patches to scripts 02, 08, 10b, 10c, and 10e so every
statistic reported in the manuscript is persisted to CSV in results/.
"""

from pathlib import Path

SCRIPTS = Path.home() / "olfaction_reanalysis" / "scripts"


def patch_file(fname: str, old: str, new: str):
    p = SCRIPTS / fname
    txt = p.read_text()
    if new in txt:
        print(f"[SKIP] {fname} already patched.")
        return
    assert old in txt, f"Expected block not found in {fname}!"
    p.write_text(txt.replace(old, new, 1))
    print(f"[PATCHED] {fname}")


# 1. 02_phase1_gene_audit.py: split LiMCA age on '.' before '-' (P003.BDF1_001 -> P003)
patch_file(
    "02_phase1_gene_audit.py",
    '    adata.obs["age"] = [str(c).split("-")[0].upper() for c in adata.obs_names]',
    '    adata.obs["age"] = [str(c).split(".")[0].split("-")[0].upper() for c in adata.obs_names]',
)

# 2. 08_phase3_external_validation.py: call validate_gse190330() inside main()
patch_file(
    "08_phase3_external_validation.py",
    '        download_all()\n'
    '        validate_gse151346()\n'
    '        print("\\nPhase 3A external validation complete. Results saved in:", OUT_DIR)',
    '        download_all()\n'
    '        validate_gse151346()\n'
    '        validate_gse190330()\n'
    '        print("\\nPhase 3A external validation complete. Results saved in:", OUT_DIR)',
)

# 3. 10b_phase3c_daniocell_oe.py: save marker-positive trpc2b+/ompb+ table to CSV
patch_file(
    "10b_phase3c_daniocell_oe.py",
    '        # Direct comparison inside trpc2b+ microvillous OSNs vs ompb+ ciliated OSNs\n'
    '        print("\\n=== 3. DIRECT COMPARISON: trpc2b+ vs ompb+ LARVAL ZEBRAFISH OSNs ===")\n'
    '        for marker in ["trpc2b", "ompb"]:\n'
    '            if marker not in df.columns:\n'
    '                continue\n'
    '            sub = df[df[marker] > 0]\n'
    '            print(f"\\nInside {marker}+ cells (n = {len(sub):,}):")\n'
    '            for g in show_genes:\n'
    '                pct = 100.0 * (sub[g] > 0).mean()\n'
    '                if pct >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb2", "insr")):\n'
    '                    print(f"  {g:<14}: {pct:5.2f}%  (mean log1p = {sub[g].mean():.4f})")',
    '        # Direct comparison inside trpc2b+ microvillous OSNs vs ompb+ ciliated OSNs\n'
    '        print("\\n=== 3. DIRECT COMPARISON: trpc2b+ vs ompb+ LARVAL ZEBRAFISH OSNs ===")\n'
    '        marker_rows = []\n'
    '        for marker in ["trpc2b", "ompb"]:\n'
    '            if marker not in df.columns:\n'
    '                continue\n'
    '            sub = df[df[marker] > 0]\n'
    '            print(f"\\nInside {marker}+ cells (n = {len(sub):,}):")\n'
    '            for g in show_genes:\n'
    '                k = int((sub[g] > 0).sum())\n'
    '                pct = 100.0 * (sub[g] > 0).mean()\n'
    '                mean_v = float(sub[g].mean())\n'
    '                marker_rows.append({\n'
    '                    "marker_subset": f"{marker}+",\n'
    '                    "n_cells": int(len(sub)),\n'
    '                    "gene": g,\n'
    '                    "n_expressing": k,\n'
    '                    "pct_expressing": round(pct, 2),\n'
    '                    "mean_log1p": round(mean_v, 4),\n'
    '                })\n'
    '                if pct >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb2", "insr")):\n'
    '                    print(f"  {g:<14}: {pct:5.2f}%  (mean log1p = {mean_v:.4f})")\n'
    '        pd.DataFrame(marker_rows).to_csv(\n'
    '            OUT_DIR / "zebrafish_daniocell_marker_positive_osns.csv", index=False\n'
    '        )',
)

# 4. 10c_daniocell_global_npy_check.py: save global 489,686-cell detection table to CSV
patch_file(
    "10c_daniocell_global_npy_check.py",
    'glob["pct_of_489k"] = (100.0 * glob["n_pos_cells"] / len(cells)).round(4)\n'
    'print(glob.sort_values("n_pos_cells", ascending=False).to_string())',
    'glob["total_cells"] = len(cells)\n'
    'glob["pct_of_489k"] = (100.0 * glob["n_pos_cells"] / len(cells)).round(4)\n'
    'glob_sorted = glob.sort_values("n_pos_cells", ascending=False)\n'
    'out_glob = Path.home() / "olfaction_reanalysis" / "results" / "phase3_validation" / "zebrafish_daniocell_global_detection.csv"\n'
    'out_glob.parent.mkdir(parents=True, exist_ok=True)\n'
    'glob_sorted.to_csv(out_glob)\n'
    'print(glob_sorted.to_string())\n'
    'print(f"Saved global table to: {out_glob}")',
)

# 5. 10e_phase3c_chen2025_zf_oe.py: save marker-positive trpc2b+/ompb+ & global stats to CSV
patch_file(
    "10e_phase3c_chen2025_zf_oe.py",
    '    # Direct comparison inside trpc2b+ microvillous vs ompb+ ciliated OSNs\n'
    '    print("\\n=== 4. DIRECT COMPARISON: trpc2b+ vs ompb+ ADULT ZEBRAFISH OSNs ===")\n'
    '    for subset_label, mask in [\n'
    '        ("ALL (CTR+CAS)", np.ones(adata.n_obs, dtype=bool)),\n'
    '        ("CTR ONLY", (adata.obs["condition"] == "CTR").values),\n'
    '    ]:\n'
    '        if not mask.any():\n'
    '            continue\n'
    '        print(f"\\n--- {subset_label} ---")\n'
    '        for marker in ["trpc2b", "ompb"]:\n'
    '            if marker not in lower_map:\n'
    '                continue\n'
    '            g_real = lower_map[marker]\n'
    '            v = adata[:, g_real].X\n'
    '            v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()\n'
    '            sub = t_df.loc[mask & (v > 0), key_cols]\n'
    '            print(f"Inside {g_real}+ cells (n = {len(sub):,}):")\n'
    '            for g in key_cols:\n'
    '                pct = 100.0 * (sub[g] > 0).mean()\n'
    '                if pct >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb", "insr")):\n'
    '                    print(f"  {g:<10}: {pct:5.2f}%  (mean log1p = {sub[g].mean():.4f})")',
    '    # Direct comparison inside trpc2b+ microvillous vs ompb+ ciliated OSNs\n'
    '    print("\\n=== 4. DIRECT COMPARISON: trpc2b+ vs ompb+ ADULT ZEBRAFISH OSNs ===")\n'
    '    chen_marker_rows = []\n'
    '    for subset_label, mask in [\n'
    '        ("ALL (CTR+CAS)", np.ones(adata.n_obs, dtype=bool)),\n'
    '        ("CTR ONLY", (adata.obs["condition"] == "CTR").values),\n'
    '    ]:\n'
    '        if not mask.any():\n'
    '            continue\n'
    '        print(f"\\n--- {subset_label} ---")\n'
    '        for marker in ["trpc2b", "ompb"]:\n'
    '            if marker not in lower_map:\n'
    '                continue\n'
    '            g_real = lower_map[marker]\n'
    '            v = adata[:, g_real].X\n'
    '            v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()\n'
    '            sub = t_df.loc[mask & (v > 0), key_cols]\n'
    '            print(f"Inside {g_real}+ cells (n = {len(sub):,}):")\n'
    '            for g in key_cols:\n'
    '                k = int((sub[g] > 0).sum())\n'
    '                pct = 100.0 * (sub[g] > 0).mean()\n'
    '                mean_v = float(sub[g].mean())\n'
    '                chen_marker_rows.append({\n'
    '                    "condition_subset": subset_label,\n'
    '                    "marker_subset": f"{g_real}+",\n'
    '                    "n_cells": int(len(sub)),\n'
    '                    "gene": g,\n'
    '                    "n_expressing": k,\n'
    '                    "pct_expressing": round(pct, 2),\n'
    '                    "mean_log1p": round(mean_v, 4),\n'
    '                })\n'
    '                if pct >= 0.5 or g.lower().startswith(("npy", "trpc2", "plcb", "insr")):\n'
    '                    print(f"  {g:<10}: {pct:5.2f}%  (mean log1p = {mean_v:.4f})")\n'
    '    pd.DataFrame(chen_marker_rows).to_csv(\n'
    '        OUT_DIR / "zebrafish_chen2025_marker_positive_osns.csv", index=False\n'
    '    )\n'
    '    glob_rows = []\n'
    '    for g in key_cols:\n'
    '        k = int((t_df[g] > 0).sum())\n'
    '        glob_rows.append({\n'
    '            "gene": g,\n'
    '            "total_cells": int(len(t_df)),\n'
    '            "n_expressing": k,\n'
    '            "pct_expressing": round(100.0 * k / len(t_df), 4),\n'
    '        })\n'
    '    pd.DataFrame(glob_rows).to_csv(\n'
    '        OUT_DIR / "zebrafish_chen2025_global_detection.csv", index=False\n'
    '    )',
)

print("\nAll 5 script patches completed.")