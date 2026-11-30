#   xlsx 由 Excel 開啟不會有編碼問題（CSV 為 UTF-8 無 BOM，Excel 直接開中文會亂碼，數值本身無誤）。
suppressPackageStartupMessages({ library(readr); library(dplyr); library(writexl) })
TAB <- "output/tables"
OUT <- "output/tables_submission"
dir.create(OUT, showWarnings = FALSE)
rd <- function(f) read_csv(file.path(TAB, f), show_col_types = FALSE)
herb <- function(x) recode(x, skullcap = "Scutellaria", .default = x)
ver3 <- function(x) recode(x, Raw = "Raw", raw = "Raw", `Common-axis removed` = "Common-response-subtracted",
                           residual = "Common-response-subtracted", `Plate-centred` = "Batch-centered", platecenter = "Batch-centered")
chk_map <- function(old, new) { stopifnot(!anyNA(new), length(old) == length(new)) ; new }

# 寫一個補充表：sheets 為 list(名稱 = data.frame)；cols 為 list(名稱 = c(欄名 = 說明))
write_supp <- function(id, title, desc, sheets, cols) {
  leg <- data.frame(Item = c(paste0("Table ", sub("[AB]$", "", id)), "Description"), Text = c(title, desc))
  for (s in names(sheets)) {
    d <- cols[[s]]; stopifnot(identical(names(d), names(sheets[[s]])))
    leg <- rbind(leg, data.frame(Item = "", Text = ""),
                 data.frame(Item = paste0("Columns (sheet ", s, ")"), Text = ""),
                 data.frame(Item = names(d), Text = unname(d)))
  }
  write_xlsx(c(list(Legend = leg), sheets), file.path(OUT, paste0("Table", sub("[AB]$", "", id), ".xlsx")))
}
SAMPLE_NOTE <- " Sample IDs are those used by the sequencing provider; \"skullcap\" in a sample ID denotes Scutellaria."

# ---------------- S1
x <- rd("TableS1_viability_MTT_AnnexinV_231.csv")
s1 <- transmute(x, `Cell line` = cell_line, Treatment = drug, `Concentration (µg/mL)` = conc_ug_mL,
  `MTT viability, mean (%)` = MTT_viability_mean_pct, `MTT viability, SD (%)` = MTT_SD,
  `Live, mean (%)` = AnnexinV_live_mean_pct, `Live, SD (%)` = AnnexinV_live_SD,
  `Total death, mean (%)` = AnnexinV_total_death_mean_pct,
  `Annexin V+/PI−, mean (%)` = AnnexinV_pos_PI_neg_mean_pct, `Annexin V+/PI+, mean (%)` = AnnexinV_pos_PI_pos_mean_pct,
  `Concentration used for RNA-seq` = ifelse(RNAseq_dose, "Yes", "No"))
write_supp("S1", "Viability of MDA-MB-231 cells after 24 h of treatment, measured by MTT assay and Annexin V/PI flow cytometry.",
  "Concentrations are total powder weight per volume of medium. MTT: three wells per concentration in a single experiment; viability is the absorbance of each well relative to the mean of the three control wells on the same plate. Flow cytometry: two samples per condition in a single experiment; adherent cells only; percentages of gated events. Live, Annexin V−/PI−; total death, Annexin V+/PI− plus Annexin V+/PI+.",
  list(S1 = s1), list(S1 = c(`Cell line` = "Cell line", Treatment = "Preparation",
    `Concentration (µg/mL)` = "Concentration (total powder weight per volume of medium)",
    `MTT viability, mean (%)` = "MTT viability relative to control wells, mean of three wells", `MTT viability, SD (%)` = "Standard deviation of the three wells",
    `Live, mean (%)` = "Annexin V−/PI− fraction, mean of two samples", `Live, SD (%)` = "Standard deviation of the two samples",
    `Total death, mean (%)` = "Annexin V+/PI− plus Annexin V+/PI+ fraction, mean of two samples",
    `Annexin V+/PI−, mean (%)` = "Annexin V+/PI− fraction, mean of two samples", `Annexin V+/PI+, mean (%)` = "Annexin V+/PI+ fraction, mean of two samples",
    `Concentration used for RNA-seq` = "Yes if this concentration was used for RNA sequencing")))

# ---------------- S2
x <- rd("TableS2_compound_set_permutation_all_versions_excl.csv")
s2 <- transmute(x, `ITCM version` = ver3(version),
  Prediction = chk_map(analysis, recode(analysis, L1_mode5_ccTCM_equal = "Equal-weight mean of the herb's compounds",
                                        L3_equal = "Equal-weight mean of the 23 compounds")),
  `Target treatment` = herb(target), `Random sampling` = ifelse(stratified_by_plate, "Stratified by ITCM batch", "Unstratified"),
  `No. of compounds (k)` = k, `No. of target DEGs used` = n_sigDE_used, `Direction concordance` = concordance,
  `Haldane OR` = round(haldane_OR, 3), `Fisher exact test p` = signif(fisher_p, 3), `Random median OR` = round(null_median, 3),
  `Random 95th percentile OR` = round(null_p95, 3), `Empirical p` = signif(empirical_p, 3))
write_supp("S2", "Prediction of the DEG directions of each herb and of SHXXT from ITCM compounds, compared with random compound combinations, for the three ITCM versions and two sampling schemes (QC-passed set).",
  "For each target, the DEG directions were predicted from the equal-weight mean of the ITCM log2FC values of its compounds (herbs: 3 Coptis, 10 Scutellaria, and 10 rhubarb compounds; SHXXT: the 23 compounds). Null distributions: 10,000 random combinations of the same number of compounds, excluding the target's own compounds, sampled either within the same ITCM batch (stratified; primary analysis) or from all compounds (unstratified). Empirical p = (r + 1)/(N + 1), upper tail.",
  list(S2 = s2), list(S2 = c(`ITCM version` = "Raw; common-response-subtracted (mean log2FC of each gene across all 496 compounds subtracted); batch-centered (mean log2FC of each gene within the same ITCM batch subtracted)",
    Prediction = "Compound combination used for prediction", `Target treatment` = "Treatment whose DEG directions were predicted",
    `Random sampling` = "Sampling scheme of the random-compound null distribution", `No. of compounds (k)` = "Number of compounds averaged",
    `No. of target DEGs used` = "DEGs of the target treatment that were also present in ITCM", `Direction concordance` = "Proportion of DEGs whose observed direction matched the predicted direction",
    `Haldane OR` = "Odds ratio of the 2 × 2 table of observed by predicted direction, with 0.5 added to each cell", `Fisher exact test p` = "Fisher exact test p value for the same 2 × 2 table (not used for inference)",
    `Random median OR` = "Median Haldane OR of the 10,000 random combinations", `Random 95th percentile OR` = "95th percentile of the random Haldane ORs",
    `Empirical p` = "Proportion of random ORs greater than or equal to the observed OR, (r + 1)/(N + 1)")))

# ---------------- S3
x <- rd("TableS3_primary_tests_holm_allsample.csv")
s3 <- transmute(x, `Primary test` = gsub("->", "→", test), `Haldane OR` = OR, `Random median OR` = null_median, `Empirical p` = p, `Holm-corrected p` = p_holm)
write_supp("S3", "The eight primary tests in the all-sample set (n = 15; raw ITCM) with Holm correction.",
  "Sensitivity analysis corresponding to Table 3 (QC-passed set). For multi-compound means, the random median is that of 10,000 random combinations stratified by ITCM batch; for single compounds, it is the median OR of all other single ITCM compounds, excluding the herb's own compounds.",
  list(S3 = s3), list(S3 = c(`Primary test` = "Test", `Haldane OR` = "Observed Haldane odds ratio", `Random median OR` = "Median OR of the random-compound null distribution",
    `Empirical p` = "Empirical p value (upper tail)", `Holm-corrected p` = "Empirical p adjusted by the Holm method across the eight primary tests")))

# ---------------- S4 (A: sequencing QC; B: mycoplasma)
x <- rd("TableS4A_sequencing_QC_15samples.csv")
s4a <- transmute(x, Sample = sample, Group = herb(group), Replicate = rep,
  `Total reads before downsampling (M)` = raw_reads_M, `Reads after downsampling (M)` = used_reads_M,
  `Mean input read length (bp)` = avg_input_read_len, `Mean insert length (bp)` = insert_mean_bp,
  `Duplicate-marked reads (%)` = dup_pct, `Filtered rRNA reads (%)` = rRNA_pct, `Mapped reads (%)` = mapped_pct,
  `Mapped reads including filtered reads (%)` = mapped_incl_rRNA_pct, `Unique mapped reads, excluding duplicates (%)` = unique_mapped_pct,
  `Unique mapped reads, excluding duplicates (M)` = unique_mapped_M, `Q30 bases (%)` = q30_pct, `Mismatched bases, read 1 (%)` = mismatch_R1_pct,
  `Reads with splice junction (%)` = splice_pct, `Intron fragments (%)` = intron_pct, `Library orientation` = orientation,
  `Genes with coverage > 10×` = genes_gt10x, `Median transcript CV coverage` = cv_cov,
  `Median 5′ coverage bias` = bias5, `Median 3′ coverage bias` = bias3)
x <- rd("TableS4B_mycoplasma_kraken2_15samples.csv")
s4b <- transmute(x, Sample = sample, Group = herb(group), Replicate = rep, `Total read pairs` = total_read_pairs,
  `Unaligned read pairs classified` = unaligned_pairs_classified, `Mycoplasmatota read pairs` = mycoplasmatota_pairs,
  `M. hyorhinis read pairs` = M_hyorhinis_pairs, `Mycoplasmatota, % of total read pairs` = signif(mycoplasmatota_pct_of_total_pairs, 3),
  `M. hyorhinis, % of total read pairs` = signif(M_hyorhinis_pct_of_total_pairs, 3))
stopifnot(identical(s4a$Sample, s4b$Sample))
write_supp("S4A", "Sequencing quality (A) and mycoplasma screening (B) of the 15 RNA-seq samples (MDA-MB-231 cells).",
  paste0("(A) Metrics from the DRAGEN mapping, trimmer, and RNA quantification reports; metric names follow DRAGEN. Mapped reads (%) is the mapping rate used for the QC criterion. control-3 and Coptis-3 met both exclusion criteria and were excluded from the QC-passed set. (B) Read pairs in which neither mate aligned to the human genome were classified with Kraken2 (version 2.17.2; RefSeq PlusPF database, 26 June 2026; paired mode, confidence 0.1). Total read pairs are the read pairs analyzed by DRAGEN after downsampling.", SAMPLE_NOTE),
  list(S4A = s4a, S4B = s4b),
  list(S4A = c(Sample = "Sample ID", Group = "Treatment group", Replicate = "Replicate well",
    `Total reads before downsampling (M)` = "Total input reads plus reads removed by downsampling (millions of reads)", `Reads after downsampling (M)` = "Total input reads after downsampling to 105 million read pairs (millions of reads)",
    `Mean input read length (bp)` = "DRAGEN trimmer: average input read length", `Mean insert length (bp)` = "DRAGEN: insert length, mean",
    `Duplicate-marked reads (%)` = "DRAGEN: number of duplicate marked reads", `Filtered rRNA reads (%)` = "DRAGEN: filtered rRNA reads", `Mapped reads (%)` = "DRAGEN: mapped reads",
    `Mapped reads including filtered reads (%)` = "DRAGEN: mapped reads with filtered mapping (non-reference decoys + rRNA filter)",
    `Unique mapped reads, excluding duplicates (%)` = "DRAGEN: number of unique & mapped reads (excluding duplicate marked reads)",
    `Unique mapped reads, excluding duplicates (M)` = "Same, in millions of reads", `Q30 bases (%)` = "DRAGEN: Q30 bases", `Mismatched bases, read 1 (%)` = "DRAGEN: mismatched bases R1",
    `Reads with splice junction (%)` = "DRAGEN: reads with splice junction", `Intron fragments (%)` = "DRAGEN RNA quantification: intron fragments",
    `Library orientation` = "DRAGEN RNA quantification: library orientation", `Genes with coverage > 10×` = "DRAGEN RNA quantification: number of genes with coverage > 10x",
    `Median transcript CV coverage` = "DRAGEN RNA quantification: median transcript CV coverage", `Median 5′ coverage bias` = "DRAGEN RNA quantification: median 5' coverage bias",
    `Median 3′ coverage bias` = "DRAGEN RNA quantification: median 3' coverage bias"),
  S4B = c(Sample = "Sample ID", Group = "Treatment group", Replicate = "Replicate well", `Total read pairs` = "Read pairs analyzed by DRAGEN after downsampling",
    `Unaligned read pairs classified` = "Read pairs in which neither mate aligned to the human genome, classified by Kraken2",
    `Mycoplasmatota read pairs` = "Read pairs assigned to the phylum Mycoplasmatota (clade count)", `M. hyorhinis read pairs` = "Read pairs assigned to Mesomycoplasma hyorhinis (clade count)",
    `Mycoplasmatota, % of total read pairs` = "Mycoplasmatota read pairs / total read pairs × 100", `M. hyorhinis, % of total read pairs` = "M. hyorhinis read pairs / total read pairs × 100")))

# ---------------- S5
x <- rd("TableS5_DEG_counts_231.csv")
s5 <- transmute(x, `Sample set` = chk_map(set, recode(set, all = "All-sample set (n = 15)", excl = "QC-passed set (n = 13)")),
  `Treatment (vs. control)` = herb(treatment), `Genes tested` = n_tested, `Upregulated DEGs` = n_up, `Downregulated DEGs` = n_down, `Total DEGs` = n_sig)
write_supp("S5", "Numbers of DEGs for each treatment compared with control (MDA-MB-231 cells).",
  "DEGs were defined as padj < 0.05 and |log2FC| > log2(1.5) (DESeq2 Wald test, Benjamini–Hochberg adjustment, unshrunken log2FC).",
  list(S5 = s5), list(S5 = c(`Sample set` = "Sample set", `Treatment (vs. control)` = "Treatment compared with control", `Genes tested` = "Genes tested by DESeq2",
    `Upregulated DEGs` = "DEGs with log2FC > 0", `Downregulated DEGs` = "DEGs with log2FC < 0", `Total DEGs` = "All DEGs")))

# ---------------- S6 (A: NES; B: concordance)
x <- rd("TableS6A_hallmark_NES_padj_excl.csv")
s6a <- transmute(x, `Gene set` = pathway, Treatment = herb(treatment), NES = round(NES, 3), padj = signif(padj, 3), `Gene set size` = size)
x <- rd("TableS6B_hallmark_concordance_vs_SHXXT.csv")
s6b <- transmute(x, Comparison = comparison, `Gene sets with padj < 0.05 in both` = n_sig_both, `Same NES sign` = n_same_direction,
  `Median |NES difference|` = median_abs_NES_diff, `Maximum |NES difference|` = max_abs_NES_diff,
  `Gene sets with opposite NES sign` = ifelse(is.na(opposite_gene_sets), "None", opposite_gene_sets))
write_supp("S6A", "Hallmark gene set enrichment for each treatment (A) and pathway-level concordance of each herb with SHXXT (B) (MDA-MB-231 cells, QC-passed set).",
  "(A) Preranked GSEA (fgseaMultilevel; 50 MSigDB Hallmark gene sets; genes ranked by the DESeq2 Wald statistic). (B) Among gene sets with padj < 0.05 in both treatments, the number with the same NES sign in the herb and in SHXXT.",
  list(S6A = s6a, S6B = s6b),
  list(S6A = c(`Gene set` = "MSigDB Hallmark gene set", Treatment = "Treatment compared with control", NES = "Normalized enrichment score", padj = "Adjusted p value (fgsea)", `Gene set size` = "Number of genes in the gene set after matching"),
       S6B = c(Comparison = "Herb compared with SHXXT", `Gene sets with padj < 0.05 in both` = "Number of Hallmark gene sets with padj < 0.05 in both treatments",
         `Same NES sign` = "Number of those gene sets with the same NES sign", `Median |NES difference|` = "Median absolute NES difference between the two treatments across those gene sets",
         `Maximum |NES difference|` = "Maximum absolute NES difference", `Gene sets with opposite NES sign` = "Gene sets with padj < 0.05 in both treatments but opposite NES signs")))

# ---------------- S7
x <- rd("TableS7_pairwise_concordance_OR_excl.csv")
s7 <- transmute(x, `DEG source (A)` = a, `Compared treatment (B)` = b, `A up, B up` = uu, `A up, B down` = ud, `A down, B up` = du, `A down, B down` = dd,
  `DEGs of A` = n_DEG_a, `Same direction` = n_same, `Opposite direction` = n_opposite, `Direction concordance (%)` = concordance_pct,
  OR = OR, `95% CI, lower` = OR_lo, `95% CI, upper` = OR_hi)
write_supp("S7", "Direction concordance for the 12 directed pairs of the four treatments (MDA-MB-231 cells, QC-passed set).",
  "For each pair, the DEGs of treatment A were classified by their direction in A and by the sign of log2FC in treatment B. ORs and 95% confidence intervals are conditional maximum-likelihood estimates, obtained by solving the conditional likelihood on the log scale; in the main text, ORs above 1,000 are shown as > 1,000.",
  list(S7 = s7), list(S7 = c(`DEG source (A)` = "Treatment providing the DEGs", `Compared treatment (B)` = "Treatment whose direction is compared",
    `A up, B up` = "DEGs upregulated in A with log2FC > 0 in B", `A up, B down` = "DEGs upregulated in A with log2FC < 0 in B",
    `A down, B up` = "DEGs downregulated in A with log2FC > 0 in B", `A down, B down` = "DEGs downregulated in A with log2FC < 0 in B",
    `DEGs of A` = "DEGs of A tested in both comparisons", `Same direction` = "DEGs changing in the same direction in A and B", `Opposite direction` = "DEGs changing in opposite directions",
    `Direction concordance (%)` = "Same direction / DEGs of A × 100", OR = "Odds ratio (conditional maximum-likelihood estimate)",
    `95% CI, lower` = "Lower limit of the 95% confidence interval", `95% CI, upper` = "Upper limit of the 95% confidence interval")))

# ---------------- S8
x <- rd("TableS8_random_k_curve.csv")
s8 <- x %>% mutate(target = herb(target)) %>% rename(`Target treatment` = target, `OR of the mean of all 496 compounds` = OR_496_average,
  `Median OR at k = 10, common-response-subtracted` = median_k10_residual)
for (k in c(1, 3, 10, 23, 100)) s8 <- s8 %>% rename(!!paste0("Median OR, k = ", k) := !!paste0("median_k", k),
  !!paste0("5th percentile, k = ", k) := !!paste0("p05_k", k), !!paste0("95th percentile, k = ", k) := !!paste0("p95_k", k))
s8 <- s8 %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
c8 <- c(`Target treatment` = "Treatment whose DEG directions were predicted", `OR of the mean of all 496 compounds` = "Haldane OR when the mean of all 496 ITCM compounds was used as the prediction (raw ITCM)")
for (k in c(1, 3, 10, 23, 100)) c8 <- c(c8, setNames(c(paste0("Median Haldane OR of averages of ", k, " random compounds"), "5th percentile of the same", "95th percentile of the same"),
  paste0(c("Median OR, k = ", "5th percentile, k = ", "95th percentile, k = "), k)))
c8 <- c(c8, `Median OR at k = 10, common-response-subtracted` = "Median Haldane OR of averages of 10 random compounds with common-response-subtracted ITCM")
s8 <- s8[, names(c8)]
write_supp("S8", "Odds ratios of averages of k randomly drawn ITCM compounds (values for Figure 3; QC-passed set, raw ITCM unless stated).",
  "k compounds were drawn at random from all 496 ITCM compounds (unstratified, 400 draws per k), averaged, and used to predict the DEG directions of each treatment.",
  list(S8 = s8), list(S8 = c8))

# ---------------- S9 (A: per compound; B: selected single compounds)
x <- rd("TableS9A_per_compound_OR_raw_platecenter_excl.csv")
s9a <- transmute(x, `ITCM version` = ver3(data), Herb = herb(herb), Compound = compound, `ITCM column ID` = itcm_col,
  `Haldane OR` = round(haldane_OR_excl, 3), `Empirical p` = signif(single_compound_empirical_p, 3), `ITCM genes with FDR < 0.05` = itcm_n_sig_fdr05)
x <- rd("TableS9B_selected_single_compounds_3versions_excl.csv")
s9b <- transmute(x, `ITCM version` = ver3(version), Herb = herb(herb), Compound = compound, `Fisher OR` = fisher_OR, `Empirical p` = single_compound_empirical_p)
write_supp("S9A", "Prediction of herb DEG directions by single ITCM compounds (QC-passed set): each of the 23 compounds (A) and the single compounds selected by the two predefined rules in the three ITCM versions (B).",
  "Each single compound was compared with all other single ITCM compounds, excluding the herb's own compounds, to obtain an empirical p value. (B) Selection rules: the compound with the highest content in the herb and the compound with the strongest mean |log2FC| in MCF-7 cells. The Fisher OR is the conditional maximum-likelihood estimate; for berberine with raw ITCM, the Haldane OR (A) is 2.74 and the Fisher OR (B) is 2.75.",
  list(S9A = s9a, S9B = s9b),
  list(S9A = c(`ITCM version` = "Raw or batch-centered ITCM", Herb = "Herb whose DEGs were predicted", Compound = "Compound", `ITCM column ID` = "Column identifier of the compound in the ITCM data files",
               `Haldane OR` = "Haldane odds ratio for the herb's DEG directions", `Empirical p` = "Empirical p value against all other single ITCM compounds (upper tail)",
               `ITCM genes with FDR < 0.05` = "Number of genes with FDR < 0.05 for the compound in ITCM (MCF-7 cells)"),
       S9B = c(`ITCM version` = "Raw, common-response-subtracted, or batch-centered ITCM", Herb = "Herb whose DEGs were predicted", Compound = "Compound name in ITCM",
               `Fisher OR` = "Fisher exact test odds ratio (conditional maximum-likelihood estimate)", `Empirical p` = "Empirical p value against all other single ITCM compounds (upper tail)")))

# ---------------- S10
x <- rd("TableS10_tier3_211_weights_excl.csv")
stopifnot(all(ver3(x$mode) == ver3(x$version)), all(x$ver == "excl"))
s10 <- transmute(x, `Weighting scheme` = chk_map(analysis, recode(analysis, L3_ratio211_herb = "Scheme A: herb ratio (2:1:1) only",
                                                                   L3_ratio211_x_content = "Scheme B: herb ratio (2:1:1) × compound content")),
  `ITCM version` = ver3(mode), `No. of compounds (k)` = k, `No. of SHXXT DEGs used` = n_sigDE_used, `Direction concordance` = concordance,
  `Fisher OR` = round(fisher_OR, 3), `Fisher exact test p` = signif(fisher_p, 3), `Haldane OR` = round(haldane_OR, 3),
  `Random median OR` = round(null_median, 3), `Random 95th percentile OR` = round(null_p95, 3), `Empirical p` = signif(empirical_p, 3))
write_supp("S10", "Prediction of SHXXT DEG directions from the 23 compounds with weights based on the 2:1:1 herb ratio of the formula (QC-passed set).",
  "Scheme A: each herb's weight (rhubarb 0.5, Coptis 0.25, Scutellaria 0.25) divided equally among its compounds. Scheme B: herb weight multiplied by the ccTCM content of each compound. Null distributions: 23 random compounds, excluding these 23, with the weights randomly permuted, 10,000 times (unstratified). Empirical p = (r + 1)/(N + 1), upper tail.",
  list(S10 = s10), list(S10 = c(`Weighting scheme` = "Weighting scheme", `ITCM version` = "Raw, common-response-subtracted, or batch-centered ITCM",
    `No. of compounds (k)` = "Number of compounds", `No. of SHXXT DEGs used` = "SHXXT DEGs also present in ITCM", `Direction concordance` = "Proportion of DEGs whose observed direction matched the predicted direction",
    `Fisher OR` = "Fisher exact test odds ratio (conditional maximum-likelihood estimate)", `Fisher exact test p` = "Fisher exact test p value (not used for inference)",
    `Haldane OR` = "Haldane odds ratio", `Random median OR` = "Median Haldane OR of the random combinations", `Random 95th percentile OR` = "95th percentile of the random Haldane ORs",
    `Empirical p` = "Empirical p value against the random combinations")))

# ---------------- S11
x <- rd("TableS11_LINCS_analysisA_summary.csv")
s11 <- transmute(x, `Time point` = time,
  Subset = chk_map(subset, recode(subset, all_doses = "All doses", dose_10uM = "10 µM only", active_pairs_top25pct = "Strong signals in both cell lines (mean |z| in the top 25%)")),
  `Matched pairs` = n_matched_pairs, `Null pairs` = n_null_pairs, `Median ρ, matched pairs` = round(matched_median_rho, 3), `Median ρ, null pairs` = round(null_median_rho, 3),
  `95th percentile ρ, null pairs` = round(null_p95_pair, 3), `Fraction of matched pairs above null 95th percentile` = round(frac_matched_above_null_p95, 3),
  `Wilcoxon p (descriptive)` = signif(wilcox_p_descriptive, 3), `Mean ρ, matched pairs (permutation statistic)` = round(observed, 3),
  `Permutation null, mean` = round(null_mean, 3), `Permutation null, 95th percentile` = round(null_p95, 3), `Permutation p` = signif(p_perm, 3),
  `Upper reference, MCF-7: median ρ between adjacent doses` = round(upper_bound_MCF7_adjacent_dose_median, 3), `Upper reference, MCF-7: no. of dose pairs` = n_MCF7,
  `Upper reference, MDA-MB-231: median ρ between adjacent doses` = round(upper_bound_MDAMB231_adjacent_dose_median, 3), `Upper reference, MDA-MB-231: no. of dose pairs` = n_231)
write_supp("S11", "Similarity of responses to the same compounds in MCF-7 and MDA-MB-231 cells in LINCS L1000 (GSE70138; values for Figure S1).",
  "Spearman correlations (978 landmark genes, level 5 signatures) between MCF-7 and MDA-MB-231 signatures. Matched pairs: same compound at the same dose; null pairs: different compounds at the same dose. Permutation test: compound labels permuted 10,000 times. Upper reference: correlation between adjacent standard doses of the same compound within one cell line.",
  list(S11 = s11), list(S11 = setNames(c("Treatment duration", "Subset of signature pairs", "Number of matched pairs", "Number of null pairs",
    "Median Spearman ρ of matched pairs", "Median Spearman ρ of null pairs", "95th percentile of null-pair ρ", "Fraction of matched pairs with ρ above the null 95th percentile",
    "Wilcoxon rank-sum p, matched vs null pairs (descriptive only)", "Mean ρ of matched pairs (observed statistic of the permutation test)",
    "Mean of the statistic over 10,000 permutations", "95th percentile of the permuted statistic", "Permutation p value, (r + 1)/(N + 1)",
    "Median ρ between adjacent standard doses of the same compound in MCF-7", "Number of adjacent-dose pairs in MCF-7",
    "Median ρ between adjacent standard doses of the same compound in MDA-MB-231", "Number of adjacent-dose pairs in MDA-MB-231"), names(s11))))

# ---------------- S12
x <- rd("TableS12_LINCS_analysisB_per_cell.csv")
s12 <- transmute(x, Compound = recode(compound, cianidanol = "catechin (cianidanol)"), `Cell line` = cell, `Spearman ρ` = round(rho, 3),
  `Empirical p` = signif(p_emp, 3), `Percentile among other compounds` = round(pct, 3), `Other-compound signatures` = n_null)
write_supp("S12", "Reproduction of the MCF-7 signatures of the study compounds in other cell lines in LINCS L1000 (24 h, 10 µM; values for Figure S2).",
  "For each compound and cell line, the Spearman correlation between the MCF-7 signature and the signature of the same compound in that cell line was compared with its correlations with the signatures of other compounds in that cell line.",
  list(S12 = s12), list(S12 = c(Compound = "Compound (LINCS name in parentheses where different)", `Cell line` = "LINCS cell line",
    `Spearman ρ` = "Spearman correlation between the MCF-7 signature and the same compound in this cell line (mean if several signatures)",
    `Empirical p` = "(1 + number of other-compound correlations ≥ ρ)/(1 + number of other-compound signatures)",
    `Percentile among other compounds` = "Proportion of other-compound correlations below ρ", `Other-compound signatures` = "Number of other-compound signatures in this cell line")))

# ---------------- S13
x <- rd("TableS13_robustness_stratified_excl.csv")
s13 <- transmute(x, `ITCM version` = ver3(mode),
  Statistic = chk_map(metric, recode(metric, spearman = "Spearman correlation of effect sizes",
                                     zero1.5_FC = "Predictions < 1.5-fold set to zero (fold change only)",
                                     `zero1.5_FC+FDR` = "Predictions < 1.5-fold or FDR ≥ 0.05 set to zero (fold change plus FDR)")),
  `Target treatment` = herb(target),
  Prediction = chk_map(predictor, recode(predictor, `黃連3成分` = "Mean of the 3 Coptis compounds", `黃芩10成分` = "Mean of the 10 Scutellaria compounds",
                                         `大黃10成分` = "Mean of the 10 rhubarb compounds", `23成分等權重` = "Equal-weight mean of the 23 compounds")),
  `No. of compounds (k)` = k, `Observed value` = stat, `Stratified random median` = null_median, `Empirical p` = strat_empirical_p)
write_supp("S13", "Robustness of the multi-compound predictions to the choice of statistic (QC-passed set; random sampling stratified by ITCM batch).",
  "Observed value: Spearman correlation between the ranked predicted log2FC and the ranked observed log2FC over the target's DEGs (Spearman), or the Haldane OR after predicted values below 1.5-fold (and, for the FDR version, with ITCM FDR ≥ 0.05) were set to zero. Null distributions: 10,000 random combinations stratified by ITCM batch. Empirical p = (r + 1)/(N + 1), upper tail.",
  list(S13 = s13), list(S13 = c(`ITCM version` = "Raw, common-response-subtracted, or batch-centered ITCM", Statistic = "Statistic", `Target treatment` = "Treatment whose DEGs were predicted",
    Prediction = "Compound combination", `No. of compounds (k)` = "Number of compounds", `Observed value` = "Observed statistic",
    `Stratified random median` = "Median of the statistic over the stratified random combinations", `Empirical p` = "Empirical p value (upper tail)")))

# 檢查：輸出中不得有中文
for (f in list.files(OUT, pattern = "\\.xlsx$", full.names = TRUE)) {
  sh <- readxl::excel_sheets(f)
  for (s in sh) { d <- readxl::read_excel(f, sheet = s, col_types = "text"); txt <- c(names(d), unlist(d))
    if (any(grepl("[\u4e00-\u9fff]", txt))) stop("Chinese characters remain in ", basename(f), " / ", s) }
  cat(basename(f), ":", paste(sh, collapse = ", "), "\n")
}
