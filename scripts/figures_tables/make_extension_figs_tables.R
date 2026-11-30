#   Figure 6（KORE-Map）、Figure 7（網絡藥理學）、Figure S3（腫瘤特徵網路）；Table S14–S22（英文 xlsx，第一個工作表為 Legend）
#   所有數值直接讀 SHXXT_quant/results 的結果檔，不手抄；只改欄名、四捨五入與標籤。
#   執行：Rscript make_extension_figs_tables.R
suppressPackageStartupMessages({ library(readr); library(dplyr); library(tidyr); library(ggplot2); library(cowplot); library(writexl) })
Q   <- "results"
FIG <- "output/figures"
OUT <- "output/tables_submission"
rd  <- function(p) read_csv(file.path(Q, p), show_col_types = FALSE)
herb_col <- c(SHXXT = "#4D4D4D", Rhubarb = "#B2182B", Coptis = "#E6A817", Scutellaria = "#2166AC")
cells <- c("HepG2", "HT29", "A549", "SW1783")
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92")))
pfmt <- function(p) ifelse(p < 0.001, "p<0.001", sprintf("p=%.3f", p))
sig3 <- function(x) signif(x, 3)

write_supp <- function(id, title, desc, sheets, cols) {
  leg <- data.frame(Item = c(paste0("Table ", id), "Description"), Text = c(title, desc))
  for (s in names(sheets)) {
    d <- cols[[s]]; stopifnot(identical(names(d), names(sheets[[s]])))
    leg <- rbind(leg, data.frame(Item = "", Text = ""), data.frame(Item = paste0("Columns (sheet ", s, ")"), Text = ""),
                 data.frame(Item = names(d), Text = unname(d)))
  }
  write_xlsx(c(list(Legend = leg), sheets), file.path(OUT, paste0("Table", id, ".xlsx")))
  cat("Table", id, ":", paste(sapply(sheets, nrow), collapse = "/"), "rows\n")
}
KH <- function(x) recode(x, `Coptidis Rhizoma` = "Coptis (Coptidis Rhizoma)", `Scutellariae Radix` = "Scutellaria (Scutellariae Radix)",
                         `Banhasasim-tang` = "Ban-Xia-Xie-Xin-Tang (Banhasasim-tang)", `Yijung-tang` = "Li-Zhong-Tang (Yijung-tang)")
OH <- function(x) recode(x, skullcap = "Scutellaria")

# ======================================================================== Figure 6（KORE-Map）
a1 <- rd("19_kore_map/A1_our_vs_kore.csv") %>% mutate(our_herb = OH(our_herb), cell = factor(cell, rev(cells)),
       grp = ifelse(same_herb, "Same herb in KORE-Map", "Other KORE-Map treatments"))
f6a <- ggplot(a1, aes(fwd_conc, cell)) + geom_vline(xintercept = 0.5, linetype = 3) +
  geom_point(data = filter(a1, !same_herb), shape = 1, colour = "grey45", size = 1.8) +
  geom_point(data = filter(a1, same_herb), aes(colour = our_herb), size = 3) +
  facet_wrap(~ paste("DEGs of", our_herb, "(this study)")) +
  scale_colour_manual(values = herb_col, guide = "none") + scale_x_continuous(limits = c(0.4, 0.85)) +
  labs(x = "Direction concordance with each KORE-Map treatment", y = NULL,
       subtitle = "Filled: same herb in KORE-Map; open: the other six treatments")
a3 <- rd("19_kore_map/A3_itcm_prediction.csv") %>% mutate(herb = OH(herb))
tests <- a3 %>% filter(cell %in% cells, test %in% c("mean of 3 compounds (stratified)", "berberine", "mean of 10 compounds (stratified)", "baicalin")) %>%   # 本研究的值以 Table 3 為準，圖中只列 KORE-Map 四株
  mutate(panel = recode(test, `mean of 3 compounds (stratified)` = "Coptis: mean of 3 compounds", berberine = "Coptis: berberine",
                        `mean of 10 compounds (stratified)` = "Scutellaria: mean of 10 compounds", baicalin = "Scutellaria: baicalin"),
         panel = factor(panel, c("Coptis: mean of 3 compounds", "Coptis: berberine", "Scutellaria: mean of 10 compounds", "Scutellaria: baicalin")),
         cell = factor(cell, rev(cells)))
f6b <- ggplot(tests, aes(y = cell)) + geom_vline(xintercept = 1, linetype = 3) +
  geom_point(aes(x = null_median), shape = 124, size = 4, colour = "grey40") +
  geom_point(aes(x = haldane_OR, colour = herb, shape = empirical_p < 0.05), size = 2.6) +
  geom_text(aes(x = 30, label = pfmt(empirical_p)), hjust = 1, size = 2.4) +
  facet_wrap(~panel, nrow = 1) + scale_x_log10(limits = c(0.4, 30), breaks = c(0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = herb_col, guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "p < 0.05", `FALSE` = "p \u2265 0.05"), name = "Empirical p (B)") +
  labs(x = "Haldane OR (log scale); | = random median", y = NULL) + theme(legend.position = "right")
a2 <- rd("19_kore_map/A2_baseline_nonconstituent.csv") %>%
  mutate(group = recode(group, `constituent (batch A)` = "Constituent herb (different batch from formula)", `non-constituent herb (batch B)` = "Non-constituent herb (same batch as formula)",
                        `other formula (batch B)` = "Li-Zhong-Tang (same batch as formula)"),
         lab = factor(paste0(cell, "\n(", formula_DEG, " DEGs)"), levels = rev(paste0(cells, "\n(", formula_DEG[match(cells, cell)], " DEGs)"))))
f6c <- ggplot(a2, aes(conc, lab, colour = group, shape = group)) + geom_vline(xintercept = 0.5, linetype = 3) +
  geom_point(size = 2.4, alpha = 0.85, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  scale_colour_manual(values = c("Constituent herb (different batch from formula)" = "#E6A817", "Non-constituent herb (same batch as formula)" = "#7B3294",
                                 "Li-Zhong-Tang (same batch as formula)" = "#1B7837"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) + scale_x_continuous(limits = c(0.45, 1.0), breaks = seq(0.5, 1, 0.1)) +
  labs(x = "Direction concordance of Ban-Xia-Xie-Xin-Tang DEGs with each herb", y = NULL) +
  theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
f6 <- plot_grid(f6a, f6b, f6c, ncol = 1, labels = c("A", "B", "C"), rel_heights = c(1, 1.15, 1.15))
ggsave(file.path(FIG, "Figure6_kore_map.png"), f6, width = 8.5, height = 9.5, dpi = 300, bg = "white")

# ======================================================================== Figure 7（網絡藥理學）
src <- c(`20_np_cctcm` = "ccTCM", `20_np_batman_known` = "BATMAN-TCM 2.0, known", `20_np_batman_pred` = "BATMAN-TCM 2.0, predicted")
np1 <- bind_rows(lapply(names(src), function(d) rd(file.path(d, "NP1_NP3_target_DEG_enrichment.csv")) %>% mutate(source = src[[d]]))) %>%
  mutate(herb_targets = OH(herb_targets), DEG_of = OH(DEG_of), source = factor(source, src),
         row = factor(paste0(herb_targets, " targets \u2192 ", DEG_of, " DEGs"),
                      levels = rev(c(paste0(c("Rhubarb", "Coptis", "Scutellaria"), " targets \u2192 ", c("Rhubarb", "Coptis", "Scutellaria"), " DEGs"),
                                     paste0(c("Rhubarb", "Coptis", "Scutellaria"), " targets \u2192 SHXXT DEGs")))),
         lab = paste0("hyper ", pfmt(hypergeom_p), "\nrandom ", pfmt(empirical_p)))
f7a <- ggplot(np1, aes(y = row)) +
  geom_segment(aes(x = random_median, xend = random_p95, yend = row), colour = "grey60", linewidth = 2.2, alpha = 0.6) +
  geom_point(aes(x = random_median), shape = 124, size = 4, colour = "grey30") +
  geom_point(aes(x = frac_DEG_background), shape = 4, size = 2, colour = "black") +
  geom_point(aes(x = frac_DEG_in_targets, colour = herb_targets), size = 2.8) +
  geom_text(aes(x = 1.0, label = lab), hjust = 1, size = 2.2, lineheight = 0.85) +
  facet_wrap(~source, nrow = 1) + scale_x_continuous(limits = c(0, 1.0), breaks = c(0, 0.2, 0.4, 0.6)) +
  scale_colour_manual(values = herb_col, guide = "none") +
  labs(x = "Fraction of targets that are DEGs (dot); \u00d7 = all genes (hypergeometric background); gray bar = random compounds, median to 95th percentile", y = NULL)
np2 <- bind_rows(lapply(names(src), function(d) rd(file.path(d, "NP2_hallmark_overlap.csv")) %>% mutate(source = src[[d]]))) %>%
  mutate(herb = factor(OH(herb), rev(c("Rhubarb", "Coptis", "Scutellaria"))), source = factor(source, src))
f7b <- ggplot(np2, aes(y = herb)) +
  geom_point(aes(x = random_median_hit), shape = 124, size = 4, colour = "grey30") +
  geom_point(aes(x = n_predicted_and_measured, colour = herb), size = 2.8) +
  geom_text(aes(x = 60, label = paste0("random\n", pfmt(empirical_p_hit))), hjust = 1, size = 2.2, lineheight = 0.85) +
  facet_wrap(~source, nrow = 1) + scale_x_continuous(limits = c(0, 60), breaks = c(0, 10, 20, 30, 40)) +
  scale_colour_manual(values = herb_col, guide = "none") +
  labs(x = "Hallmark gene sets enriched in targets and significant in the herb's GSEA (dot); | = random median", y = NULL)
ggsave(file.path(FIG, "Figure7_network_pharmacology.png"), plot_grid(f7a, f7b, ncol = 1, labels = c("A", "B"), rel_heights = c(1.5, 1)),
       width = 10, height = 5.6, dpi = 300, bg = "white")

# ======================================================================== Figure S3（腫瘤特徵網路，原版、腫瘤特徵）
cs <- rd("24_cancer_signatures/cancer_signature_scores.csv") %>% filter(signature == "tumor") %>% mutate(treatment = OH(treatment))
tb <- rd("24_cancer_signatures/treatment_baseline_summary.csv") %>% filter(signature == "tumor") %>% distinct(cancer, KORE_frac_negative)
tr <- c("SHXXT", "Rhubarb", "Coptis", "Scutellaria"); ca <- c("BRCA", "KIRC", "LIHC", "COAD", "LUAD")
nodes <- bind_rows(tibble(name = tr, x = 0, y = rev(seq(1, 5, length.out = 4)), type = "treatment"),
                   tibble(name = ca, x = 1, y = rev(1:5), type = "cancer") %>% left_join(tb, by = c(name = "cancer")) %>%
                     mutate(label = sprintf("%s\n(KORE-Map negative: %.0f%%)", name, 100 * KORE_frac_negative)))
ed <- cs %>% filter(empirical_fdr < 0.05) %>% left_join(nodes %>% select(name, x0 = x, y0 = y), by = c(treatment = "name")) %>%
  left_join(nodes %>% select(name, x1 = x, y1 = y), by = c(cancer = "name")) %>%
  mutate(dir = ifelse(score < 0, "Opposite to tumor (score < 0)", "Same as tumor (score > 0)"))
fs3 <- ggplot() +
  geom_segment(data = ed, aes(x = x0 + 0.08, xend = x1 - 0.08, y = y0, yend = y1, colour = dir, linewidth = abs(score)), alpha = 0.8) +
  geom_label(data = filter(nodes, type == "treatment"), aes(x, y, label = name, fill = name), colour = "white", fontface = "bold", size = 3.2, linewidth = 0) +
  geom_label(data = filter(nodes, type == "cancer"), aes(x, y, label = label), size = 2.8, fill = "grey95") +
  scale_fill_manual(values = herb_col, guide = "none") +
  scale_colour_manual(values = c("Opposite to tumor (score < 0)" = "#2166AC", "Same as tumor (score > 0)" = "#B2182B"), name = NULL) +
  scale_linewidth(range = c(0.4, 2.6), name = "|Direction score|") +
  coord_cartesian(xlim = c(-0.25, 1.3), ylim = c(0.5, 5.5)) + theme_void(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(FIG, "FigureS3_tumor_signature_network.png"), fs3, width = 7, height = 5, dpi = 300, bg = "white")

# ======================================================================== Table S14
ms <- rd("21_multiscale/multiscale_cor_vs_SHXXT.csv")
s14a <- ms %>% transmute(`Sample set` = recode(ver, excl = "QC-passed set", all = "All-sample set"), Scale = recode(scale, GO_BP = "GO biological process", KEGG = "KEGG"),
  Herb = OH(herb), `Pearson r of NES with SHXXT` = round(pearson_r_all_NES, 3),
  `Gene sets significant in both` = n_sig_both, `Same direction` = n_same_sign)
s14b <- tibble(Item = c("Cell line", "Treatment duration", "Concentrations", "Preparation", "Sequencing and alignment"),
  `MCF-7 study (Li et al., 2024)` = c("MCF-7, serum-starved for 24 h before treatment", "12 h",
    "Formula 0.2, rhubarb 0.2, Scutellaria 0.1, Coptis 0.01 mg/mL (highest concentrations with viability > 80%)",
    "Laboratory decoction: rhubarb 50 g, Scutellaria 25 g, Coptis 17 g", "HiSeq 4000; STAR"),
  `This study` = c("MDA-MB-231, medium with serum", "24 h", "SHXXT, Coptis, and Scutellaria 1 mg/mL; rhubarb 0.5 mg/mL (total powder weight)",
    "Commercial concentrated preparations; crude-herb ratio 2:1:1; Scutellaria from a different manufacturer", "NovaSeq X Plus; DRAGEN"))
write_supp("S14", "Similarity of SHXXT and each herb at the GO biological process and KEGG pathway scales (A), and comparison of experimental conditions with the MCF-7 study (B).",
  "(A) Preranked GSEA (fgseaMultilevel; GO biological process and KEGG collections of MSigDB) for each treatment versus control in MDA-MB-231 cells; Pearson correlation of all NES values between SHXXT and each herb, and the number of gene sets with padj < 0.05 in both and changing in the same direction. (B) Experimental conditions of the MCF-7 study of the same formula (Li et al., 2024; reference 15 in the main text), as reported in that article, and of this study.",
  list(S14A = s14a, S14B = s14b),
  list(S14A = c(`Sample set` = "QC-passed set (n = 13) or all-sample set (n = 15)", Scale = "Gene set collection", Herb = "Single herb compared with SHXXT",
                `Pearson r of NES with SHXXT` = "Pearson correlation of NES values over all tested gene sets", `Gene sets significant in both` = "Gene sets with padj < 0.05 in both SHXXT and the herb",
                `Same direction` = "Of these, gene sets with NES of the same sign"),
       S14B = c(Item = "Design item", `MCF-7 study (Li et al., 2024)` = "Condition in the MCF-7 study", `This study` = "Condition in this study")))

# ======================================================================== Table S15（SHXXT vs 大黃）
sr <- read_csv(file.path(Q, "23_shxxt_vs_rhubarb/SHXXT_vs_Rhubarb_DE.csv.gz"), show_col_types = FALSE)
deg <- sr %>% filter(padj < 0.05, abs(log2FoldChange) > log2(1.5))
rh <- read_csv(file.path(Q, "02_DE/excl/231_new__Rhubarb.csv"), show_col_types = FALSE) %>%
  filter(!is.na(symbol), !is.na(padj)) %>% arrange(desc(abs(stat))) %>% distinct(symbol, .keep_all = TRUE)
s15a <- deg %>% left_join(rh %>% select(symbol, rl = log2FoldChange, rp = padj), by = "symbol") %>%
  transmute(Gene = symbol, `Ensembl ID` = gene_id, `log2FC, SHXXT vs rhubarb` = round(log2FoldChange, 3), `padj, SHXXT vs rhubarb` = signif(padj, 3),
            `log2FC, rhubarb vs control` = round(rl, 3), `padj, rhubarb vs control` = signif(rp, 3),
            `Rhubarb DEG vs control` = ifelse(!is.na(rp) & rp < 0.05 & abs(rl) > log2(1.5), "Yes", "No")) %>% arrange(`padj, SHXXT vs rhubarb`)
stopifnot(nrow(s15a) == 207, sum(s15a$`Rhubarb DEG vs control` == "Yes") == 172)
s15b <- rd("23_shxxt_vs_rhubarb/hallmark_SHXXT_vs_Rhubarb.csv") %>% transmute(`Gene set` = sub("HALLMARK_", "", pathway), NES = round(NES, 3), padj = signif(padj, 3), Size = size)
s15c <- rd("23_shxxt_vs_rhubarb/direction_vs_single_herbs.csv") %>% transmute(`Treatment vs control` = OH(treatment_vs_control), `Genes compared` = n,
  `Concordance, all 207 differences` = round(concordance_all, 3), `Of these, DEGs of the treatment` = n_also_DEG, `Concordance among these DEGs` = round(concordance_among_DEG, 3))
write_supp("S15", "Direct comparison of SHXXT with rhubarb in MDA-MB-231 cells (QC-passed set).",
  "DESeq2 comparison of SHXXT with rhubarb (three samples each). Genes were deduplicated by symbol (largest absolute Wald statistic). DEGs: padj < 0.05 and |fold change| > 1.5. (A) The 207 DEGs, with the corresponding rhubarb-versus-control values. (B) Hallmark preranked GSEA of SHXXT versus rhubarb; negative NES means lower in SHXXT than in rhubarb. (C) Direction concordance of the 207 SHXXT-versus-rhubarb differences with the changes induced by each treatment relative to control.",
  list(S15A = s15a, S15B = s15b, S15C = s15c),
  list(S15A = c(Gene = "Gene symbol", `Ensembl ID` = "GENCODE v44 gene ID", `log2FC, SHXXT vs rhubarb` = "DESeq2 log2 fold change, SHXXT relative to rhubarb",
                `padj, SHXXT vs rhubarb` = "BH-adjusted p", `log2FC, rhubarb vs control` = "log2 fold change, rhubarb relative to control",
                `padj, rhubarb vs control` = "BH-adjusted p", `Rhubarb DEG vs control` = "Yes if padj < 0.05 and |fold change| > 1.5 for rhubarb vs control"),
       S15B = c(`Gene set` = "Hallmark gene set", NES = "Normalized enrichment score (SHXXT relative to rhubarb)", padj = "BH-adjusted p", Size = "Genes in the set"),
       S15C = c(`Treatment vs control` = "Treatment compared with control", `Genes compared` = "Of the 207 genes, those with a nonzero log2FC for the treatment",
                `Concordance, all 207 differences` = "Fraction with the same sign as SHXXT minus rhubarb", `Of these, DEGs of the treatment` = "Genes that are also DEGs of the treatment",
                `Concordance among these DEGs` = "Fraction with the same sign among those DEGs")))

# ======================================================================== Table S16（KORE-Map A1）
s16a <- rd("19_kore_map/A1_our_vs_kore.csv") %>% transmute(`Our herb` = OH(our_herb), `Cell line` = cell, `KORE-Map treatment` = KH(kore_treatment),
  `Same herb` = ifelse(same_herb, "Yes", "No"), `Genes (our DEGs)` = fwd_n, `Concordance (our DEGs)` = round(fwd_conc, 3), `OR (our DEGs)` = sig3(fwd_OR),
  `Genes (KORE-Map DEGs)` = rev_n, `Concordance (KORE-Map DEGs)` = round(rev_conc, 3), `OR (KORE-Map DEGs)` = sig3(rev_OR))
s16b <- rd("19_kore_map/A1_bothsig.csv") %>% transmute(`Our herb` = OH(our_herb), `Cell line` = cell, `KORE-Map treatment` = KH(kore_treatment), `Same herb` = ifelse(same_herb, "Yes", "No"),
  `Our DEGs` = n_our_DEG, `KORE-Map DEGs` = n_kore_DEG, `DEGs in both` = n_both, `Concordance (DEGs in both)` = round(concordance, 3), `Haldane OR` = sig3(haldane_OR),
  `Rank (DEGs in both)` = rank_bothsig, `Rank (our DEGs)` = rank_orig) %>% arrange(`Our herb`, `Cell line`, `Rank (DEGs in both)`)
s16c <- rd("19_kore_map/A1_kore_cross_cell.csv") %>% transmute(`KORE-Map treatment` = KH(treatment), `DEGs from` = from, `Compared in` = to, Genes = n, Concordance = round(conc, 3), OR = sig3(OR))
write_supp("S16", "Direction concordance between the DEGs of this study and KORE-Map treatments in four cell lines.",
  "KORE-Map 1.1 hot-water extracts at the highest concentration, each compared with the vehicle control of the same batch using the DEG definition of this study (padj < 0.05 and |fold change| > 1.5). Genes were matched by symbol. (A) Concordance of our Coptis and Scutellaria DEGs with each KORE-Map treatment, and of the KORE-Map DEGs with our treatment. (B) Concordance using only genes that were DEGs in both datasets; the KORE-Map DEG numbers here are those cited in the main text. (C) Concordance of the same KORE-Map herb between cell lines.",
  list(S16A = s16a, S16B = s16b, S16C = s16c),
  list(S16A = c(`Our herb` = "Herb in this study", `Cell line` = "KORE-Map cell line", `KORE-Map treatment` = "KORE-Map treatment", `Same herb` = "Yes if the same herb as in this study",
                `Genes (our DEGs)` = "Our DEGs with a nonzero KORE-Map log2FC", `Concordance (our DEGs)` = "Fraction with the same direction", `OR (our DEGs)` = "Direction concordance odds ratio",
                `Genes (KORE-Map DEGs)` = "KORE-Map DEGs with a nonzero log2FC in this study", `Concordance (KORE-Map DEGs)` = "Fraction with the same direction", `OR (KORE-Map DEGs)` = "Direction concordance odds ratio"),
       S16B = c(`Our herb` = "Herb in this study", `Cell line` = "KORE-Map cell line", `KORE-Map treatment` = "KORE-Map treatment", `Same herb` = "Yes if the same herb",
                `Our DEGs` = "DEGs in this study", `KORE-Map DEGs` = "DEGs of the KORE-Map treatment", `DEGs in both` = "Genes that are DEGs in both",
                `Concordance (DEGs in both)` = "Fraction with the same direction", `Haldane OR` = "Haldane-corrected odds ratio",
                `Rank (DEGs in both)` = "Rank among the seven KORE-Map treatments by this concordance", `Rank (our DEGs)` = "Rank by the concordance in sheet S16A"),
       S16C = c(`KORE-Map treatment` = "KORE-Map herb", `DEGs from` = "Cell line providing the DEGs", `Compared in` = "Cell line whose direction is compared",
                Genes = "Genes compared", Concordance = "Fraction with the same direction", OR = "Direction concordance odds ratio")))

# ======================================================================== Table S17（KORE-Map A3）
s17 <- rd("19_kore_map/A3_itcm_prediction.csv") %>% transmute(Herb = OH(herb), `Cell line` = cell, Test = test, `Chemical form` = ifelse(is.na(form), "", form),
  `DEGs used` = n_DEG, `Haldane OR` = round(haldane_OR, 3), `Random median OR` = round(null_median, 3), `Empirical p` = signif(empirical_p, 3))
write_supp("S17", "Prediction of the DEG directions of KORE-Map Coptis and Scutellaria from ITCM compounds in four cell lines, with this study for comparison.",
  "Raw ITCM. Compound means were compared with 10,000 random combinations of the same number of compounds stratified by ITCM batch; single compounds were compared with all other single ITCM compounds (excluding the herb's own compounds). Empirical p values are upper-tailed and uncorrected. Rows for MDA-MB-231 were recomputed with the same code; values can differ from Table 3 in the last digit owing to Monte Carlo variation.",
  list(S17 = s17), list(S17 = c(Herb = "Herb", `Cell line` = "KORE-Map cell line or this study", Test = "Compound mean or single compound", `Chemical form` = "Free (aglycone) or conjugated, for Scutellaria compounds",
    `DEGs used` = "DEGs with ITCM data", `Haldane OR` = "Direction concordance odds ratio", `Random median OR` = "Median OR of the random reference", `Empirical p` = "Empirical p value against the random reference")))

# ======================================================================== Table S18（KORE-Map A2）
s18a <- rd("19_kore_map/A2_formula_vs_herbs.csv") %>% transmute(`Cell line` = cell, `Constituent herb` = KH(herb), `Formula DEGs` = formula_DEG, `Herb DEGs` = herb_DEG,
  `Concordance (formula DEGs)` = round(formula_to_herb_conc, 3), `OR (formula DEGs)` = sig3(formula_to_herb_OR),
  `Concordance (herb DEGs)` = round(herb_to_formula_conc, 3), `OR (herb DEGs)` = sig3(herb_to_formula_OR), `Spearman rho, all genes` = round(spearman_all, 3))
s18b <- rd("19_kore_map/A2_baseline_nonconstituent.csv") %>% transmute(`Cell line` = cell, Treatment = KH(treatment), Group = group, `Formula DEGs` = formula_DEG, `Concordance (formula DEGs)` = round(conc, 3))
write_supp("S18", "Correspondence between Ban-Xia-Xie-Xin-Tang and its constituent and non-constituent herbs in KORE-Map.",
  "Ban-Xia-Xie-Xin-Tang and the non-constituent herbs (Cimicifugae Rhizoma, Bupleuri Radix, Citri Unshius Pericarpium, and Aconiti Lateralis Radix Preparata) and Li-Zhong-Tang were processed in one batch with a shared vehicle control, whereas the constituent herbs were processed in another batch; this comparison is therefore confounded by batch and is descriptive only. DEG numbers are counted after matching genes by symbol. (A) Constituent herbs. (B) Concordance of the formula DEGs with all herbs by batch group.",
  list(S18A = s18a, S18B = s18b),
  list(S18A = c(`Cell line` = "KORE-Map cell line", `Constituent herb` = "Constituent herb of Ban-Xia-Xie-Xin-Tang", `Formula DEGs` = "DEGs of Ban-Xia-Xie-Xin-Tang", `Herb DEGs` = "DEGs of the herb",
                `Concordance (formula DEGs)` = "Fraction of formula DEGs changing in the same direction in the herb", `OR (formula DEGs)` = "Direction concordance odds ratio",
                `Concordance (herb DEGs)` = "Fraction of herb DEGs changing in the same direction in the formula", `OR (herb DEGs)` = "Direction concordance odds ratio",
                `Spearman rho, all genes` = "Spearman correlation of log2FC over all genes"),
       S18B = c(`Cell line` = "KORE-Map cell line", Treatment = "Herb or formula", Group = "Constituent herb (batch A), non-constituent herb (batch B), or other formula (batch B)",
                `Formula DEGs` = "DEGs of Ban-Xia-Xie-Xin-Tang", `Concordance (formula DEGs)` = "Fraction of formula DEGs changing in the same direction")))

# ======================================================================== Table S19（網絡藥理學）
s19a <- np1 %>% transmute(`Target source` = as.character(source), `Herb targets` = herb_targets, `DEGs of` = DEG_of, `Compounds with targets` = n_ingredients, `Targets in gene universe` = n_targets,
  `Targets that are DEGs` = n_target_DEG, `Fraction of targets that are DEGs` = round(frac_DEG_in_targets, 3), `Fraction of all genes that are DEGs` = round(frac_DEG_background, 3),
  `Hypergeometric p` = signif(hypergeom_p, 3), `Random median fraction` = round(random_median, 3), `Random 95th percentile` = round(random_p95, 3), `Empirical p vs random compounds` = signif(empirical_p, 3))
s19b <- np2 %>% transmute(`Target source` = as.character(source), Herb = as.character(herb), `Hallmark sets significant in herb GSEA` = n_measured_sig, `Hallmark sets enriched in targets` = n_predicted,
  `Overlap` = n_predicted_and_measured, Precision = round(precision, 3), `Random median overlap` = random_median_hit, `Empirical p vs random compounds` = signif(empirical_p_hit, 3))
write_supp("S19", "Network pharmacology: enrichment of herb targets among DEGs and Hallmark overlap, against the hypergeometric and random-compound references, for three target sources.",
  "Targets from ccTCM and from BATMAN-TCM 2.0 (known targets, and predicted targets with confidence score \u2265 0.8). Gene universe: genes with padj values in DESeq2 for the treatment concerned (QC-passed set). Random compounds: compounds of the same database not belonging to the three herbs, drawn in the same number and matched by decile of target number (10,000 draws for A; 2,000 for B). Extension analyses; no correction for multiple comparisons.",
  list(S19A = s19a, S19B = s19b),
  list(S19A = c(`Target source` = "Database and target type", `Herb targets` = "Herb whose compound targets were used", `DEGs of` = "Treatment whose DEGs were tested",
                `Compounds with targets` = "Compounds of the herb with targets in the gene universe", `Targets in gene universe` = "Union of targets in the gene universe",
                `Targets that are DEGs` = "Targets that are DEGs", `Fraction of targets that are DEGs` = "Observed fraction", `Fraction of all genes that are DEGs` = "Background fraction (hypergeometric expectation)",
                `Hypergeometric p` = "Upper-tail hypergeometric p", `Random median fraction` = "Median fraction for random compounds", `Random 95th percentile` = "95th percentile for random compounds",
                `Empirical p vs random compounds` = "Empirical p against random compounds"),
       S19B = c(`Target source` = "Database and target type", Herb = "Herb", `Hallmark sets significant in herb GSEA` = "Hallmark sets with padj < 0.05 in the measured GSEA",
                `Hallmark sets enriched in targets` = "Hallmark sets enriched in the target union (BH-adjusted p < 0.05)", Overlap = "Sets in both", Precision = "Overlap / sets enriched in targets",
                `Random median overlap` = "Median overlap for random compounds", `Empirical p vs random compounds` = "Empirical p against random compounds")))

# ======================================================================== Table S20（腫瘤特徵分數）
vers <- c(`24_cancer_signatures` = "Original", `24_cancer_signatures_excl_prolif_hypoxia` = "Excluding proliferation and hypoxia genes",
          `24_cancer_signatures_excl_inflam` = "Excluding inflammation-related genes", `24_cancer_signatures_prog_nominal01` = "Prognostic signature with unadjusted p < 0.01")
s20a <- bind_rows(lapply(names(vers), function(d) rd(file.path(d, "cancer_signature_scores.csv")) %>% mutate(Version = vers[[d]]))) %>% filter(!is.na(score)) %>%
  transmute(Version, Cancer = cancer, Signature = signature, Treatment = OH(treatment), `Genes up` = n_up, `Genes down` = n_down,
            `NES, tumor-up set` = round(NES_up, 3), `NES, tumor-down set` = round(NES_down, 3), `Direction score` = round(score, 3),
            `Random median` = round(random_median, 3), `Random 2.5th percentile` = round(random_p025, 3), `Random 97.5th percentile` = round(random_p975, 3),
            `Empirical p` = signif(empirical_p, 3), `Empirical FDR` = signif(empirical_fdr, 3))
s20b <- bind_rows(lapply(names(vers), function(d) rd(file.path(d, "treatment_baseline_summary.csv")) %>% mutate(Version = vers[[d]]))) %>% filter(!is.na(score)) %>%
  transmute(Version, Cancer = cancer, Signature = signature, Treatment = OH(treatment), `Direction score` = round(score, 3),
            `ITCM median` = round(ITCM_median, 3), `ITCM fraction negative` = round(ITCM_frac_negative, 3), `ITCM percentile` = round(ITCM_percentile, 3),
            `KORE-Map median` = round(KORE_median, 3), `KORE-Map fraction negative` = round(KORE_frac_negative, 3), `KORE-Map percentile` = round(KORE_percentile, 3))
s20c <- bind_rows(lapply(names(vers), function(d) rd(file.path(d, "signature_sizes.csv")) %>% mutate(Version = vers[[d]]))) %>%
  transmute(Version, Cancer = cancer, Signature = signature, Side = side, `Genes in TCGA signature` = n_TCGA, `In gene universe` = n_in_universe, `Used` = n_used)
write_supp("S20", "Tumor signature direction scores for each cancer type, signature, and treatment in four versions (Supplementary Text S1).",
  "Direction score = NES of the tumor-upregulated set minus NES of the tumor-downregulated set, with genes ranked by the DESeq2 Wald statistic of each treatment versus control (MDA-MB-231, QC-passed set); negative scores indicate changes opposite to the tumor signature. Empirical p: 1,000 random gene-set pairs matched by baseMean decile; FDR: BH within each version. (A) Scores. (B) Position relative to the 496 ITCM compounds and the 28 KORE-Map herbal treatments (percentile = fraction of reference scores \u2264 the score). (C) Signature sizes. Signatures with fewer than 15 genes on either side were not scored.",
  list(S20A = s20a, S20B = s20b, S20C = s20c),
  list(S20A = c(Version = "Signature version", Cancer = "TCGA cancer type", Signature = "Tumor or prognostic signature", Treatment = "Treatment", `Genes up` = "Genes in the tumor-upregulated set", `Genes down` = "Genes in the tumor-downregulated set",
                `NES, tumor-up set` = "NES of the tumor-upregulated set", `NES, tumor-down set` = "NES of the tumor-downregulated set", `Direction score` = "NES up minus NES down",
                `Random median` = "Median score of random gene sets", `Random 2.5th percentile` = "2.5th percentile of random scores", `Random 97.5th percentile` = "97.5th percentile of random scores",
                `Empirical p` = "Two-sided empirical p (r + 1)/(N + 1)", `Empirical FDR` = "BH-adjusted empirical p within the version"),
       S20B = c(Version = "Signature version", Cancer = "TCGA cancer type", Signature = "Tumor or prognostic signature", Treatment = "Treatment", `Direction score` = "Score of the treatment",
                `ITCM median` = "Median score of the 496 ITCM compounds", `ITCM fraction negative` = "Fraction of ITCM compounds with negative scores", `ITCM percentile` = "Fraction of ITCM scores \u2264 the treatment score",
                `KORE-Map median` = "Median score of 28 KORE-Map herbal treatments", `KORE-Map fraction negative` = "Fraction with negative scores", `KORE-Map percentile` = "Fraction of KORE-Map scores \u2264 the treatment score"),
       S20C = c(Version = "Signature version", Cancer = "TCGA cancer type", Signature = "Tumor or prognostic signature", Side = "Up or down in tumor",
                `Genes in TCGA signature` = "Genes meeting the criteria in TCGA", `In gene universe` = "Of these, genes in the gene universe of this study", Used = "Genes used (top 250 by |log2FC|)")))

# ======================================================================== Table S21（腫瘤特徵中的發炎基因）
s21 <- rd("24_cancer_signatures/inflam_genes_in_tumor_signatures.csv") %>% transmute(Cancer = cancer, `Tumor signature side` = side,
  Class = recode(class, IEG_stress = "Immediate-early or stress response", cytokine_chemokine = "Cytokine or chemokine", other = "Other"), Gene = symbol,
  `log2FC, SHXXT` = SHXXT, `log2FC, rhubarb` = Rhubarb, `log2FC, Coptis` = Coptis, `log2FC, Scutellaria` = skullcap,
  `SHXXT DEG` = ifelse(SHXXT_sig, "Yes", "No"), `Rhubarb DEG` = ifelse(Rhubarb_sig, "Yes", "No"))
write_supp("S21", "Inflammation-related genes in the tumor signatures, with log2FC values of the four treatments.",
  "Genes of the tumor signatures (original version) that belong to the seven Hallmark inflammation-related gene sets (TNFA_SIGNALING_VIA_NFKB, INFLAMMATORY_RESPONSE, IL6_JAK_STAT3_SIGNALING, INTERFERON_ALPHA_RESPONSE, INTERFERON_GAMMA_RESPONSE, ALLOGRAFT_REJECTION, and COMPLEMENT). log2FC: each treatment versus control in MDA-MB-231 cells (QC-passed set).",
  list(S21 = s21), list(S21 = c(Cancer = "TCGA cancer type", `Tumor signature side` = "Up or down in tumor", Class = "Gene class", Gene = "Gene symbol",
    `log2FC, SHXXT` = "log2 fold change vs control", `log2FC, rhubarb` = "log2 fold change vs control", `log2FC, Coptis` = "log2 fold change vs control", `log2FC, Scutellaria` = "log2 fold change vs control",
    `SHXXT DEG` = "Yes if padj < 0.05 and |fold change| > 1.5", `Rhubarb DEG` = "Yes if padj < 0.05 and |fold change| > 1.5")))

# ======================================================================== Table S22（發炎基因敏感度）
l1 <- rd("26_inflam_sensitivity/layer1_primary8_inflam.csv") %>% transmute(`Genes excluded` = recode(exclude, none = "None (re-run)", inflam = "Inflammation-related genes"),
  `Sample set` = recode(ver, excl = "QC-passed set", all = "All-sample set"), Test = test, `DEGs used` = n_DEG, Concordance = round(concordance, 3),
  `Haldane OR` = round(OR, 3), `Random median OR` = round(null_median, 3), `Empirical p` = signif(p, 3), `Holm-corrected p` = signif(p_holm, 3))
l2 <- rd("26_inflam_sensitivity/layer2_herb_SHXXT_inflam.csv") %>% transmute(`Genes excluded` = recode(exclude, none = "None", inflam = "Inflammation-related genes"),
  `Sample set` = recode(ver, excl = "QC-passed set", all = "All-sample set"), Herb = OH(herb), Direction = sub("herb", "Herb", direction),
  `DEGs` = n_DEG, `Opposite direction` = n_opposite, `Concordance (%)` = concordance_pct)
write_supp("S22", "Sensitivity of the eight primary tests and of herb\u2013SHXXT concordance to the exclusion of inflammation-related genes.",
  "The genes of seven Hallmark inflammation-related gene sets (834 genes) were removed from the DEGs of each treatment before the analyses were repeated. This analysis was added after the induction of inflammation-related genes by rhubarb and SHXXT was observed. (A) Primary tests. Rows with no exclusion are a re-run of the original permutation with a new random draw; their p values differ slightly from Table 3 and Table S3 owing to Monte Carlo variation (e.g., mean of 10 Scutellaria compounds, QC-passed set: p = 0.0105 here versus 0.0114 in Table 3), and Table 3 and Table S3 remain the reported primary results. (B) Direction concordance between each herb and SHXXT.",
  list(S22A = l1, S22B = l2),
  list(S22A = c(`Genes excluded` = "None (re-run) or inflammation-related genes", `Sample set` = "QC-passed set or all-sample set", Test = "Primary test", `DEGs used` = "DEGs with ITCM data",
                Concordance = "Direction concordance", `Haldane OR` = "Direction concordance odds ratio", `Random median OR` = "Median OR of the random reference",
                `Empirical p` = "Empirical p value", `Holm-corrected p` = "Holm correction over the eight primary tests"),
       S22B = c(`Genes excluded` = "None or inflammation-related genes", `Sample set` = "QC-passed set or all-sample set", Herb = "Single herb", Direction = "Herb\u2192SHXXT uses herb DEGs; SHXXT\u2192herb uses SHXXT DEGs",
                DEGs = "DEGs used", `Opposite direction` = "DEGs changing in the opposite direction", `Concordance (%)` = "Percentage changing in the same direction")))
writeLines(capture.output(sessionInfo()), "output/sessionInfo_extension_figs.txt")
cat("done\n")
