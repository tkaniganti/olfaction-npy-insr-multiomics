# Cross-Platform Single-Cell Survey of Npy, Npy1r, and Insr Detection Across Mouse and Zebrafish Olfactory Atlases

Reproducible analysis code, compiled source data, and automated verification gates accompanying the manuscript:

**Cross-Platform Single-Cell Survey of *Npy*, *Npy1r*, and *Insr* Detection Across Mouse and Zebrafish Olfactory Atlases**  
Tarun Kaniganti (2026) - Columbia University Irving Medical Center (ORCID: 0009-0008-7617-1662)

## Overview

This repository contains the Python analysis pipeline, figure-generation scripts, compiled summary source data (`results/Supplementary_Data_Tables.xlsx`, 33 CSV tables), and Gate 1/Gate 2 verification harnesses (`gates/`) for a cross-platform single-cell RNA-seq survey of *Npy*, *Npy1r*, *Plcb2*/*plcb3*, *Gnaq*/*gnaq*, and *Insr*/*insra*/*insrb* across **142,234** olfactory cells from seven public mouse and zebrafish datasets profiled by Drop-seq, 10x Chromium, Smart-seq2, and Fluidigm C1.

## Public Datasets Analyzed

All raw and processed input datasets are publicly available from NCBI GEO (no raw data files are redistributed in this repository):

| Accession | Reference | Species & Tissue | Platform | Cells |
| :--- | :--- | :--- | :--- | :--- |
| `GSE239876` | Wu et al., 2024 (*Nat. Methods*) | Mouse postnatal MOE (P4-7, P14, P28) | 10x Chromium | 73,577 post-QC cells |
| `GSE239969` | Wu et al., 2024 (*Nat. Methods*) | Mouse MOE (P3-P119, LiMCA RNA) | Smart-seq2 | 411 cells |
| `GSE151346` | Brann et al., 2020 (*Sci. Adv.*) | Adult mouse whole olfactory mucosa (WOM) | Drop-seq (8 runs) | 29,585 cells |
| `GSE190330` | Katreddi et al., 2022 (*Development*) | Mouse vomeronasal organ (VNO, P60) | 10x Chromium | 23,891 post-QC (24,084 raw) |
| `GSE283486` | Chen et al., 2025 (*Water Biol. Secur.*) | Adult zebrafish OE (CTR + CAS) | 10x Chromium | 10,592 post-QC (13,970 raw) |
| `GSE223922` | Sur et al., 2023 (*Dev. Cell*, Daniocell) | Larval zebrafish (14-120 hpf `tast` subset) | 10x Chromium 3' v3.1 (4,131/4,131 `tast` cells) | 489,686 total (4,131 olfactory/taste) |
| `GSE103692` | Dang et al., 2018 (*PLoS Genet.*) | Larval zebrafish OMP+ OSNs | Fluidigm C1 | 47 single cells + 3 bulk |

## Environment Setup

```bash
conda env create -f environment.yml
conda activate olfaction_npy_insr
```

Or install via pip:

```bash
pip install -r requirements.txt
```

## Pipeline Structure

1. **Mouse MOE 10x & Smart-seq2 (`GSE239876`, `GSE239969`):**
   - `scripts/02_phase1_gene_audit.py`: QC, normalization, and Smart-seq2/10x lineage and age summaries.
   - `scripts/04_phase2a_and_checks.py` and `scripts/12_patch_and_export_missing_csvs.py`: Clean lineage counts by age, lineage-level detection with Wilson 95% CIs, and symmetric cross-species comparison.
2. **Independent Mouse Replication (`GSE151346`, `GSE190330`):**
   - `scripts/08_phase3_external_validation.py`: Adult mouse WOM (Drop-seq, author annotations) and P60 mouse VNO (10x, >=500 UMIs and >=200 genes).
3. **Cross-Platform Zebrafish Audit (`GSE223922`, `GSE283486`, `GSE103692`):**
   - `scripts/10a_prep_daniocell.py`, `scripts/10b_phase3c_daniocell_oe.py`, `scripts/10c_daniocell_global_npy_check.py`: Daniocell global UMI audit and olfactory/taste cluster + marker-positive tables.
   - `scripts/10e_phase3c_chen2025_zf_oe.py`: Adult zebrafish OE 10x lineage, global, and marker-positive tables.
   - `scripts/10f_phase3c_gse103692_fluidigm.py`: Larval zebrafish OMP+ OSN Fluidigm C1 single-cell and bulk tables with Wilson 95% CIs.
4. **Full-Length Background Controls & QC Counts:**
   - `scripts/15_gate2_gate3_background_audit.py`, `scripts/16_fix_fpkm_and_sync.py`, `scripts/17_align_ss2_background_to_140.py`: Daniocell `tast` platform/stage audit, matched non-OSN negative-control panels in `GSE103692` (n = 47) and `GSE239969` mOSNs (n = 140), and raw vs. post-QC cell counts.
5. **Figures, Source Data & Verification Gates:**
   - `scripts/14_generate_v2_figures.py`: Generates 300 DPI publication PDFs/PNGs for Figures 1-2 from saved summary CSVs.
   - `scripts/11_compile_supplementary_excel.py`: Compiles all 33 summary CSVs into `results/Supplementary_Data_Tables.xlsx`.
   - `gates/`: Automated Gate 1 (number-to-workbook verification) and Gate 2 (DOI/GEO resolution) scripts, configuration files (`claims_v5.json`, `datasets_expected_v5.json`), and run reports (`gates/out/`).

*(Exploratory v1.0.0 scripts `05_phase2b_metatac_audit.py`, `06_phase2c_limca_3d.py`, and `09_generate_pub_figures.py` are retained in `scripts/` for version history and are not part of the v2.0.0 manuscript.)*

## License

Code is released under the MIT License (see `LICENSE`).

## Citation

If you use this code or derived summary tables, please cite this repository via `CITATION.cff` and the Zenodo Concept DOI (`10.5281/zenodo.25068726`).
