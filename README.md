# SHXXT-compound-prediction

Analysis code for the manuscript

> **Evaluating Compound-Based Transcriptomic Predictions of Herbal Formulas Against Random Compound Sets: A Case Study of San-Huang-Xie-Xin-Tang** (submitted).

The study tests whether transcriptional responses of MDA-MB-231 cells to San-Huang-Xie-Xin-Tang (SHXXT) and its three single herbs (rhubarb, Coptis, Scutellaria) can be predicted from compound perturbation profiles in the ITCM database (MCF-7 cells), and compares each prediction with random combinations of the same number of compounds.

This repository contains code only. No data are redistributed (see **Data**). The scripts are provided as they were run for the study; absolute paths on the authors' computers were replaced with the relative paths listed below, and comments not needed to understand the code were removed. The code itself was not changed. Remaining code comments are partly in Chinese.

## Requirements

- R 4.5.3 (main analyses) and R 4.6.1 (reproduction analyses, LINCS, external data, figures).
- Main packages: DESeq2, fgsea, msigdbr (26.1.1), org.Hs.eg.db, AnnotationDbi, data.table, readxl, cmapR, ggplot2, pheatmap, cowplot, limma. Exact versions are given in the Software section of the manuscript.
- Python 3 with pandas and numpy (two helper scripts).

## Data

Place the input data under the repository root as follows (none of these files are included here):

| Folder | Content | Source |
|---|---|---|
| `SHXXT_231_quant/` | DRAGEN `*.quant.genes.sf` files of the 15 MDA-MB-231 samples | Gene Expression Omnibus (accession will be provided upon publication) |
| `data/DRAGEN_output/` | per-sample DRAGEN metrics (mapping, coverage) used for quality control | available from the authors on request |
| `data/ITCM/` | ITCM log2FC (`ITCM_log2.txt`) and FDR (`ITCM_fdr.txt`) matrices and compound metadata (`metadata.xlsx`) | derived from the ITCM database (Tian et al., Brief Bioinform 2023) as processed in Zuo et al., Pharmaceuticals 2026, 19, 936 |
| `data/ITCM_reanalysis/` | QC table, v4 log2FC and v5 robust z matrices used in the sensitivity analyses (Supplementary Text S2) | reanalysis of the ITCM matrix (not yet published; code and intermediate files available from the authors on request) |
| `ccTCM/` | ccTCM v1 compound-content and ingredient–target files | ccTCM database |
| `data/BATMAN-TCM/` | BATMAN-TCM 2.0 known and predicted targets | BATMAN-TCM 2.0 |
| `data/LINCS/`, `ref/lincs/` | LINCS L1000 Level 5 data and annotation files | GEO GSE70138 (gene list from GSE92742) |
| `external/` and KORE-Map count tables | KORE-Map 1.1 | GEO GSE248976, GSE250627, GSE252820, GSE254458; figshare doi:10.6084/m9.figshare.30215833.v4 |
| `data/TCGA/` | TCGA expression data | GDC Data Portal and UCSC Xena |
| `data/kraken2/` | Kraken2 reports of unmapped read pairs (mycoplasma screening) | available from the authors on request |

`sample_sheet.csv` lists the 15 samples of this study and is read by `00_config.R`.

## Scripts and run order

Run from the repository root (`scripts/analysis/00_config.R` is sourced by the R scripts). Results are written to `results/<script name>/`.

| Script(s) | Purpose | Manuscript |
|---|---|---|
| `00_config.R`, `01_import_QC.R`, `01b`, `01c`, `01g` | import, sample QC, exclusion candidates, sequencing units | Methods 2.4–2.5, Table S3 |
| `18_kraken2_231_check.R`, `18b_tableS4c.R` | mycoplasma screening from Kraken2 reports | Table S3B |
| `02_DE.R`, `02b_DE_diagnostics.R` | DESeq2 differential expression and diagnostics | Table S4 |
| `03_signatures.R`, `21_multiscale_go_kegg.R` | Hallmark GSEA; GO/KEGG scales | Figure 2A, Tables S5, S7 |
| `12_herb_formula_extended.R`, `23_shxxt_vs_rhubarb.R` | herbs to formula; direct SHXXT vs rhubarb | Figure 2B–C, Table 2, Tables S6, S8 |
| `06`, `08`, `10_cctcm_itcm_mapping.R` | ITCM and ccTCM preparation, compound mapping, coverage | Methods 2.8 |
| `11`, `14_permutation_excl_residual.R`, `14b`–`14f`, `16` | compounds to herbs: random-compound nulls, batch stratification, ITCM versions, robustness statistics, single compounds | Figures 3–5, Table 3, Tables S1, S2, S9, S10, S15 |
| `13_compound_to_formula.R` | compounds to formula | Table S12 |
| `26_inflam_sensitivity.R` | exclusion of inflammation-related genes | Table S11 |
| `27_itcm_qc_sensitivity.R`, `27a_itcm_qc_diagnostics.py` | ITCM technical-effect sensitivity analyses | Table S22, Supplementary Text S2 |
| `15_lincs.R` | MCF-7 vs MDA-MB-231 similarity in LINCS L1000 | Figures S1–S2, Tables S13–S14 |
| `19a`–`19d` | KORE-Map external data | Figure 6, Tables S16–S18 |
| `20_np_cctcm.R` | network pharmacology | Figure 7, Table S19 |
| `24_cancer_signatures.R`, `25_cancer_sig_treatment_baseline.R` | tumor signatures | Supplementary Text S1, Figure S3, Tables S20–S21 |
| `scripts/figures_tables/` | figures and supplementary tables | all figures and tables |

Notes:

- The pipeline was first written for a larger project that also contained 786-O samples, which are not part of this study and are not deposited. `00_config.R` expects the corresponding folders; to run with the MDA-MB-231 data only, the 786-O strata must be removed from the configuration.
- Several scripts compare against an earlier independent Python implementation of the permutation analyses (folder `14_claudeai_原始交付`, not included); these comparisons were used only to verify reproducibility.
- Some figure/table sections produce outputs that are not part of the final manuscript.
- Random seeds are set in the scripts (main seed 20261020; 10,000 draws).
- Generative AI (Claude, Anthropic) was used to write and execute these scripts; see the manuscript for details.

## License

MIT License (see `LICENSE`).
