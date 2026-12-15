# Evolutionary Partitioning, Postnatal Rewiring, and 3D Epigenetic Silencing of Olfactory NPY-NPY1R Signaling Relative to Conserved Insulin-Receptor Sensing

Reproducible analysis code and summary source data accompanying the manuscript:

> **Evolutionary Partitioning, Postnatal Rewiring, and 3D Epigenetic Silencing of Olfactory NPY-NPY1R Signaling Relative to Conserved Insulin-Receptor Sensing**  
> *Tarun Kaniganti* (2026) - Columbia University Irving Medical Center (ORCID: 0009-0008-7617-1662)

## Overview

This repository contains the complete Python analysis pipeline used to integrate **141,823 vertebrate olfactory single-cell transcriptomes** (mouse MOE, adult mouse WOM, mouse VNO, and zebrafish OE across Drop-seq, 10x Genomics, and Fluidigm C1), **11,880 METATAC single-cell chromatin accessibility profiles**, and **244.6 million LiMCA single-cell 3D genome contact pairs**.

## Public Datasets Analyzed

All raw and processed input datasets are publicly available from NCBI GEO (no raw data files are redistributed in this repository):

| Accession | Reference | Species & Tissue | Modality | Cells / Pairs |
| :--- | :--- | :--- | :--- | :--- |
| `GSE239876` | Wu et al., 2024 (*Nat. Methods*) | Mouse postnatal MOE (P4-7, P14, P28) | 10x scRNA-seq + METATAC | 73,577 scRNA + 11,880 METATAC |
| `GSE239969` | Wu et al., 2024 (*Nat. Methods*) | Mouse OSN lineage (Progenitor-1 to mOSN) | LiMCA single-cell 3D genome | 244.6M valid pairs |
| `GSE151346` | Brann et al., 2020 (*Sci. Adv.*) | Adult mouse whole olfactory mucosa (WOM) | 10x scRNA-seq | 29,585 cells |
| `GSE190330` | Katreddi et al., 2022 (*eLife*) | Mouse vomeronasal organ (VNO) | 10x scRNA-seq | 23,891 post-QC cells |
| `GSE283486` | Chen et al., 2025 (*Water Biol. Secur.*) | Adult zebrafish OE (CTR + CAS) | 10x scRNA-seq | 10,592 post-QC cells |
| `GSE223922` | Sur et al., 2023 (*Dev. Cell*, Daniocell) | Larval zebrafish (14-120 hpf `tast` subset) | 10x Chromium 3' v3.1 (4,131/4,131 `tast` cells) | 489,686 total (4,131 olfactory/taste) |
| `GSE103692` | Dang et al., 2018 (*PLoS Genet.*) | Larval zebrafish OMP+ OSNs | Fluidigm C1 scRNA-seq | 47 single cells + 3 bulk |

## Environment Setup

```bash
conda env create -f environment.yml
conda activate olfaction_npy_insr
```

Or install via `pip`:

```bash
pip install -r requirements.txt
```

## Pipeline Structure

Run scripts sequentially after downloading the GEO accessions listed above into `data/`:

1. **Phase 1 & 2A (Mouse MOE scRNA-seq & Postnatal Rewiring):** Lineages, expression percentages, and P4-7 vs. P14 vs. P28 chi-square/FDR trajectories (`GSE239876`).
2. **Phase 2B (METATAC Chromatin Accessibility):** Promoter (TSS +/- 2 kb) and cis-regulatory locus (+/- 50 kb) accessibility across mouse MOE lineages, including disambiguation of *Trpc2* vs. *Xndc1*.
3. **Phase 2C (LiMCA 3D Genome Architecture):** Stage-resolved enhancer-promoter cis contacts (20-250 kb, CP10M), inter-chromosomal trans-contact enrichment, and Virtual 4C tracks (`GSE239969`).
4. **Phase 3A-B (Independent Mouse Replication):** Adult mouse WOM (`GSE151346`) and mouse VNO (`GSE190330`).
5. **Phase 3C (Cross-Platform Zebrafish Audit):** Streaming Drop-seq audit (`GSE223922`), adult 10x OE audit (`GSE283486`), and Fluidigm C1 deep OSN check (`GSE103692`).
6. **Figure & Source Data Generation:**
   - `scripts/09_generate_pub_figures.py`: Generates 300 DPI publication PDFs/PNGs for Figures 1-4.
   - `scripts/11_compile_supplementary_excel.py`: Compiles all summary CSV tables into a single multi-sheet Excel Source Data workbook (`results/Supplementary_Data_Tables.xlsx`).

## License

Code is released under the MIT License (see `LICENSE`).

## Citation

If you use this code or derived summary tables, please cite this repository via `CITATION.cff` and the associated manuscript/Zenodo DOI.
