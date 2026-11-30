# 所有數字直接讀 SHXXT_quant/results 的 R 結果檔，不手抄。
# 執行：Rscript make_figures_tables.R（cwd 任意；路徑以 Q、OUT 指定）
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(pheatmap); library(cowplot)
})
Q   <- "."
OUT <- "output"
R14 <- file.path(Q, "results/14_permutation_excl_residual")
rd  <- function(p) read_csv(p, show_col_types = FALSE)
FIG <- file.path(OUT, "figures"); TAB <- file.path(OUT, "tables")
herb_lab <- c(SHXXT = "SHXXT", Rhubarb = "Rhubarb", Coptis = "Coptis", skullcap = "Scutellaria")
herb_col <- c(SHXXT = "#4D4D4D", Rhubarb = "#B2182B", Coptis = "#E6A817", skullcap = "#2166AC")
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank()))

# ---------------------------------------------------------------- Figure 1 研究設計
boxes <- tibble(
  x = c(1, 1, 1, 3.2, 3.2, 3.2, 5.4),
  y = c(3, 2, 1, 3, 2, 1, 2),
  lab = c("Coptis compounds\n(n = 3)", "Scutellaria compounds\n(n = 10)", "Rhubarb compounds\n(n = 10)",
          "Coptis\nRNA-seq", "Scutellaria\nRNA-seq", "Rhubarb\nRNA-seq", "SHXXT\nRNA-seq"),
  fill = c("cmp", "cmp", "cmp", "herb", "herb", "herb", "formula"))
arrows <- tibble(x = c(1.75, 1.75, 1.75, 3.95, 3.95, 3.95, 1.75),
                 xend = c(2.45, 2.45, 2.45, 4.65, 4.65, 4.65, 4.65),
                 y = c(3, 2, 1, 3, 2, 1, 0.45), yend = c(3, 2, 1, 2.2, 2, 1.8, 1.6))
f1 <- ggplot() +
  geom_tile(data = boxes, aes(x, y, fill = fill), width = 1.45, height = 0.7, colour = "grey30") +
  geom_text(data = boxes, aes(x, y, label = lab), size = 3) +
  geom_segment(data = arrows[1:6, ], aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(2, "mm")), colour = "grey20") +
  geom_curve(data = arrows[7, ], aes(x = 1, xend = 5.4, y = 0.62, yend = 1.62), curvature = 0.25,
             arrow = arrow(length = unit(2, "mm")), colour = "grey20", linetype = 2) +
  annotate("text", x = 2.1, y = 3.55, label = "Tier 1\ncompound -> herb", size = 3, fontface = "bold") +
  annotate("text", x = 4.3, y = 3.55, label = "Tier 2\nherb -> formula", size = 3, fontface = "bold") +
  annotate("text", x = 3.3, y = 0.2, label = "Tier 3: 23 compounds -> formula (bypassing herbs)", size = 3, fontface = "bold") +
  annotate("text", x = 1, y = 3.95, label = "ITCM (MCF-7, 12 h, \u2264 10 \u00b5M)\nmatched via ccTCM; equal-weight mean", size = 2.7, colour = "grey30") +
  annotate("text", x = 5.4, y = 2.6, label = "MDA-MB-231, 24 h", size = 2.7, colour = "grey30") +
  scale_fill_manual(values = c(cmp = "#F2F2F2", herb = "#DCE9F5", formula = "#F6D8D8"), guide = "none") +
  coord_cartesian(xlim = c(0.2, 6.2), ylim = c(0, 4.2)) + theme_void()
ggsave(file.path(FIG, "Figure1_study_design.png"), f1, width = 7, height = 4, dpi = 300, bg = "white")

# ---------------------------------------------------------------- Figure 2A Hallmark 熱圖（excl）
hm <- rd(file.path(Q, "results/03_signatures/excl/hallmark_GSEA_all.csv")) %>% filter(stratum == "231_new")
keep <- hm %>% group_by(pathway) %>% summarise(k = sum(padj < 0.05)) %>% filter(k >= 2) %>% pull(pathway)
m  <- hm %>% filter(pathway %in% keep) %>% select(pathway, treatment, NES) %>%
  pivot_wider(names_from = treatment, values_from = NES)
pm <- hm %>% filter(pathway %in% keep) %>% select(pathway, treatment, padj) %>%
  pivot_wider(names_from = treatment, values_from = padj)
ord <- c("SHXXT", "Rhubarb", "Coptis", "skullcap")
M  <- as.matrix(m[, ord]); rownames(M) <- sub("HALLMARK_", "", m$pathway); colnames(M) <- herb_lab[ord]
P  <- as.matrix(pm[match(m$pathway, pm$pathway), ord])
star <- ifelse(P < 0.001, "***", ifelse(P < 0.01, "**", ifelse(P < 0.05, "*", "")))
lim <- max(abs(M), na.rm = TRUE)
png(file.path(FIG, "Figure2A_hallmark_heatmap.png"), width = 5.2, height = 9, units = "in", res = 300)
pheatmap(M, color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
         breaks = seq(-lim, lim, length.out = 102), cluster_cols = FALSE, display_numbers = star,
         number_color = "black", fontsize_row = 7, fontsize_col = 9, border_color = NA,
         main = "Hallmark NES (MDA-MB-231, QC-passed set)")
dev.off()
write_csv(hm %>% select(treatment, pathway, NES, padj, size) %>% arrange(pathway, treatment),
          file.path(TAB, "TableS6A_hallmark_NES_padj_excl.csv"))

# ---------------------------------------------------------------- Figure 2B 交叉對照 OR、2C SHXXT vs 大黃散布圖
cm <- rd(file.path(Q, "results/12_herb_formula_extended/cross_matrix_231_excl.csv"))
# 2C 的基因範圍與 2.10 線性模型相同（12_herb_formula_extended.R 的 fit_combined_lm）：
# 四個比較的 padj 都不是 NA，依基因符號去重複（取 |stat| 最大者），共 18,018 個基因
de <- function(t) rd(file.path(Q, sprintf("results/02_DE/excl/231_new__%s.csv", t))) %>%
  filter(!is.na(padj), !is.na(symbol)) %>% group_by(symbol) %>%
  slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup() %>% select(symbol, log2FoldChange, padj)
lm_genes <- Reduce(intersect, lapply(c("SHXXT", "Rhubarb", "Coptis", "skullcap"), function(t) de(t)$symbol))
sc <- inner_join(de("SHXXT"), de("Rhubarb"), by = "symbol", suffix = c("_S", "_R")) %>%
  filter(symbol %in% lm_genes) %>%
  mutate(sig = ifelse(padj_R < 0.05 & abs(log2FoldChange_R) > log2(1.5), "Rhubarb DEG", "other"))
stopifnot(nrow(sc) == rd(file.path(Q, "results/12_herb_formula_extended/combined_lm_r2_excl.csv"))$n_genes[1])
rho <- cor(sc$log2FoldChange_S, sc$log2FoldChange_R, method = "spearman")

# R 的 fisher.test 以固定容許誤差求根，OR 上萬時估計偏低、CI 上限發散（大黃 vs SHXXT：8,957 vs 精確 15,006）；
# 這裡在對數尺度上以 uniroot（tol 1e-12）解同一個條件概似，估計量不變，只是算得更準。
# 2x2 表的建法同 12_herb_formula_extended.R 的 compare_pair；OR < 1,000 的配對必須與 fisher.test 一致（相對差 < 0.1%）。
cmle <- function(tab) {
  x <- tab[1, 1]; m <- sum(tab[, 1]); n <- sum(tab[, 2]); k <- sum(tab[1, ])
  s <- max(0, k - n):min(k, m); logdc <- dhyper(s, m, n, k, log = TRUE)
  dn <- function(l) { d <- logdc + l * s; d <- exp(d - max(d)); d / sum(d) }
  c(OR = exp(uniroot(function(l) sum(s * dn(l)) - x, c(-50, 50), tol = 1e-12)$root),
    lo = exp(uniroot(function(l) sum(dn(l)[s >= x]) - 0.025, c(-50, 50), tol = 1e-12)$root),
    hi = exp(uniroot(function(l) sum(dn(l)[s <= x]) - 0.025, c(-50, 80), tol = 1e-12)$root))
}
trt <- c("SHXXT", "Rhubarb", "Coptis", "skullcap")
pw <- bind_rows(lapply(trt, function(a) bind_rows(lapply(setdiff(trt, a), function(b) {
  m <- inner_join(de(a) %>% select(symbol, a_l = log2FoldChange, a_p = padj),
                  de(b) %>% select(symbol, b_l = log2FoldChange), by = "symbol")
  up <- m$a_p < 0.05 & m$a_l > log2(1.5); dn <- m$a_p < 0.05 & m$a_l < -log2(1.5)
  tab <- matrix(c(sum(up & m$b_l > 0), sum(up & m$b_l < 0), sum(dn & m$b_l > 0), sum(dn & m$b_l < 0)), 2, byrow = TRUE)
  e <- cmle(tab)
  tibble(a = a, b = b, uu = tab[1, 1], ud = tab[1, 2], du = tab[2, 1], dd = tab[2, 2],
         n_DEG_a = sum(tab), n_same = tab[1, 1] + tab[2, 2], n_opposite = tab[1, 2] + tab[2, 1],
         concordance_pct = round(100 * (tab[1, 1] + tab[2, 2]) / sum(tab), 1),
         OR = unname(e["OR"]), OR_lo = unname(e["lo"]), OR_hi = unname(e["hi"]), OR_fisher_test = unname(fisher.test(tab)$estimate))
}))))
chk <- pw %>% inner_join(cm %>% select(a, b, n_a_sig, fisher_OR), by = c("a", "b"))
stopifnot(nrow(chk) == 12, all(chk$n_DEG_a == chk$n_a_sig),
          all(abs(chk$OR_fisher_test / chk$fisher_OR - 1) < 1e-6),
          all(abs(chk$OR / chk$OR_fisher_test - 1)[chk$OR < 1000] < 1e-3))
pw_out <- pw %>% mutate(a = herb_lab[a], b = herb_lab[b], across(c(OR, OR_lo, OR_hi), ~ signif(.x, 4))) %>% select(-OR_fisher_test)
write_csv(pw_out, file.path(TAB, "TableS7_pairwise_concordance_OR_excl.csv"))
print(pw_out)
f2b <- ggplot(pw, aes(b, a, fill = log10(OR))) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(OR > 1000, "> 1,000", sprintf("%.1f", OR))), size = 3) +
  scale_fill_gradient(low = "#F7F7F7", high = "#B2182B", name = "log10 OR") +
  scale_x_discrete(labels = herb_lab) + scale_y_discrete(labels = herb_lab) +
  labs(x = "Compared treatment (direction tested)", y = "Treatment whose DEGs are used",
       title = "Direction concordance OR (QC-passed set)") + theme(panel.grid = element_blank())
f2c <- ggplot(sc %>% arrange(sig == "Rhubarb DEG"), aes(log2FoldChange_R, log2FoldChange_S, colour = sig)) +
  geom_point(size = 0.4, alpha = 0.5) + geom_abline(linetype = 2, colour = "grey40") +
  scale_colour_manual(values = c(other = "grey75", `Rhubarb DEG` = "#B2182B"), name = NULL) +
  labs(x = "Rhubarb log2FC", y = "SHXXT log2FC",
       title = sprintf("SHXXT vs Rhubarb log2FC (n = %s genes)", format(nrow(sc), big.mark = ","))) +
  coord_cartesian(xlim = c(-6, 6), ylim = c(-6, 6)) + theme(legend.position = c(0.2, 0.88))
ggsave(file.path(FIG, "Figure2BC_herb_to_formula.png"), plot_grid(f2b, f2c, labels = c("B", "C"), rel_widths = c(1, 1)),
       width = 11, height = 4.6, dpi = 300, bg = "white")

# ---------------------------------------------------------------- Table 2 藥材→複方
lmr <- rd(file.path(Q, "results/12_herb_formula_extended/combined_lm_r2_excl.csv"))
lmc <- rd(file.path(Q, "results/12_herb_formula_extended/combined_lm_coef_excl.csv"))
t2 <- cm %>% filter(b == "SHXXT") %>% transmute(herb = a, n_herb_DEG = n_a_sig, concordance_pct = round(100 * direction_concordance, 1),
                                                 fisher_OR = signif(fisher_OR, 4), spearman_rho = spearman_rho) %>%
  left_join(cm %>% filter(a == "SHXXT") %>% transmute(herb = b, reverse_OR = signif(fisher_OR, 4)), by = "herb") %>%
  left_join(lmr %>% filter(grepl("單獨", model)) %>% transmute(herb = sub("單獨_", "", model), adjR2_alone = round(adj_r2, 3)), by = "herb") %>%
  left_join(lmc %>% transmute(herb = term, coef_joint = round(estimate, 3)), by = "herb")
attr_joint <- round(lmr$adj_r2[grepl("合併", lmr$model)], 3)
t2$adjR2_joint <- attr_joint
t2 <- t2 %>% select(-fisher_OR, -reverse_OR) %>%
  left_join(pw %>% filter(b == "SHXXT") %>% transmute(herb = a, n_opposite, OR = signif(OR, 4), OR_lo = signif(OR_lo, 4), OR_hi = signif(OR_hi, 4)), by = "herb") %>%
  left_join(pw %>% filter(a == "SHXXT") %>% transmute(herb = b, reverse_n_opposite = n_opposite, reverse_OR = signif(OR, 4),
                                                      reverse_OR_lo = signif(OR_lo, 4), reverse_OR_hi = signif(OR_hi, 4)), by = "herb")
write_csv(t2, file.path(TAB, "Table2_herb_to_formula.csv"))
print(t2)

hw <- hm %>% select(treatment, pathway, NES, padj) %>% pivot_wider(names_from = treatment, values_from = c(NES, padj))
s3b <- bind_rows(lapply(c("Rhubarb", "Coptis", "skullcap"), function(h) {
  x <- hw[hw$padj_SHXXT < 0.05 & hw[[paste0("padj_", h)]] < 0.05, ]
  d <- abs(x$NES_SHXXT - x[[paste0("NES_", h)]])
  tibble(comparison = paste(herb_lab[h], "vs SHXXT"), n_sig_both = nrow(x),
         n_same_direction = sum(sign(x$NES_SHXXT) == sign(x[[paste0("NES_", h)]])),
         median_abs_NES_diff = round(median(d), 3), max_abs_NES_diff = round(max(d), 3),
         opposite_gene_sets = paste(sub("HALLMARK_", "", x$pathway[sign(x$NES_SHXXT) != sign(x[[paste0("NES_", h)]])]), collapse = "; "))
}))
write_csv(s3b, file.path(TAB, "TableS6B_hallmark_concordance_vs_SHXXT.csv"))
print(s3b)

# ---------------------------------------------------------------- 主要檢定與 Holm（Table 3）
pr  <- rd(file.path(R14, "permutation_results.csv"))
pco <- rd(file.path(R14, "per_compound_or.csv"))
g   <- function(d, an, tg) d %>% filter(analysis == an, target == tg, ver == "excl", stratified_by_plate)
pri <- bind_rows(
  g(pr, "L1_mode5_ccTCM_equal", "Coptis")   %>% transmute(test = "Coptis 3-compound mean (stratified)", OR = haldane_OR, null_median, p = empirical_p),
  g(pr, "L1_mode5_ccTCM_equal", "skullcap") %>% transmute(test = "Scutellaria 10-compound mean (stratified)", OR = haldane_OR, null_median, p = empirical_p),
  g(pr, "L1_mode5_ccTCM_equal", "Rhubarb")  %>% transmute(test = "Rhubarb 10-compound mean (stratified)", OR = haldane_OR, null_median, p = empirical_p),
  pco %>% filter(ver == "excl", compound == "berberine") %>% transmute(test = "Berberine (single compound)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  pco %>% filter(ver == "excl", compound == "baicalin")  %>% transmute(test = "Baicalin (single compound)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  pco %>% filter(ver == "excl", compound == "catechin")  %>% transmute(test = "Catechin (single compound, rhubarb)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  pco %>% filter(ver == "excl", compound == "emodin")    %>% transmute(test = "Emodin (single compound, rhubarb)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  g(pr, "L3_equal", "SHXXT") %>% transmute(test = "23 compounds -> SHXXT, equal weight (stratified)", OR = haldane_OR, null_median, p = empirical_p))
stopifnot(nrow(pri) == 8)
s16 <- rd(file.path(Q, "results/16_single_compound_null_median/single_compound_null_median.csv"))
sgl <- c("Berberine (single compound)" = "berberine", "Baicalin (single compound)" = "baicalin",
         "Catechin (single compound, rhubarb)" = "catechin", "Emodin (single compound, rhubarb)" = "emodin")
fill_null <- function(tab, v) {
  m <- s16 %>% filter(ver == v)
  i <- match(sgl[tab$test], m$compound)
  tab$null_median[!is.na(i)] <- m$null_median[i[!is.na(i)]]
  stopifnot(!anyNA(tab$null_median))
  tab
}
pri <- fill_null(pri, "excl")
pri$p_holm <- p.adjust(pri$p, method = "holm")
pri <- pri %>% mutate(across(c(OR, null_median), ~ round(.x, 2)), p = signif(p, 3), p_holm = signif(p_holm, 3))
write_csv(pri, file.path(TAB, "Table3_primary_tests_holm.csv"))
print(pri)

ga  <- function(d, an, tg) d %>% filter(analysis == an, target == tg, ver == "all", stratified_by_plate)
pra <- bind_rows(
  ga(pr, "L1_mode5_ccTCM_equal", "Coptis")   %>% transmute(test = "Coptis 3-compound mean (stratified)", OR = haldane_OR, null_median, p = empirical_p),
  ga(pr, "L1_mode5_ccTCM_equal", "skullcap") %>% transmute(test = "Scutellaria 10-compound mean (stratified)", OR = haldane_OR, null_median, p = empirical_p),
  ga(pr, "L1_mode5_ccTCM_equal", "Rhubarb")  %>% transmute(test = "Rhubarb 10-compound mean (stratified)", OR = haldane_OR, null_median, p = empirical_p),
  pco %>% filter(ver == "all", compound == "berberine") %>% transmute(test = "Berberine (single compound)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  pco %>% filter(ver == "all", compound == "baicalin")  %>% transmute(test = "Baicalin (single compound)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  pco %>% filter(ver == "all", compound == "catechin")  %>% transmute(test = "Catechin (single compound, rhubarb)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  pco %>% filter(ver == "all", compound == "emodin")    %>% transmute(test = "Emodin (single compound, rhubarb)", OR = haldane_OR, null_median = NA, p = single_compound_empirical_p),
  ga(pr, "L3_equal", "SHXXT") %>% transmute(test = "23 compounds -> SHXXT, equal weight (stratified)", OR = haldane_OR, null_median, p = empirical_p))
stopifnot(nrow(pra) == 8)
pra <- fill_null(pra, "all")
pra$p_holm <- p.adjust(pra$p, method = "holm")
pra <- pra %>% mutate(across(c(OR, null_median), ~ round(.x, 2)), p = signif(p, 3), p_holm = signif(p_holm, 3))
write_csv(pra, file.path(TAB, "TableS3_primary_tests_holm_allsample.csv"))
print(pra)

# ---------------------------------------------------------------- Figure 4 成分→藥材：實測 OR vs 隨機虛無（三版本）
ld <- function(f, v) rd(file.path(R14, f)) %>% mutate(version = v)
allv <- bind_rows(ld("permutation_results.csv", "Raw"), ld("permutation_results_residual.csv", "Common-axis removed"),
                  ld("permutation_results_platecenter.csv", "Plate-centred")) %>%
  filter(ver == "excl", analysis %in% c("L1_mode5_ccTCM_equal", "L3_equal"))
f3d <- allv %>% filter(stratified_by_plate) %>%
  mutate(target = factor(target, levels = c("Coptis", "skullcap", "Rhubarb", "SHXXT")),
         version = factor(version, levels = c("Raw", "Common-axis removed", "Plate-centred")),
         lab = ifelse(empirical_p < 0.001, "p<0.001", sprintf("p=%.3f", empirical_p)))
f3 <- ggplot(f3d, aes(y = target)) +
  geom_segment(aes(x = null_median, xend = null_p95, yend = target), colour = "grey60", linewidth = 2.2, alpha = 0.6) +
  geom_point(aes(x = null_median), shape = 124, size = 4, colour = "grey30") +
  geom_point(aes(x = haldane_OR, colour = target), size = 3) +
  geom_text(aes(x = pmax(haldane_OR, null_p95), label = lab), hjust = -0.25, size = 2.8) +
  geom_vline(xintercept = 1, linetype = 3) + facet_wrap(~version, nrow = 1) +
  geom_hline(yintercept = 1.5, colour = "grey40", linewidth = 0.4) +   # 分隔第一層（上三列）與第三層（最下列）
  scale_x_log10(expand = expansion(mult = c(0.05, 0.45))) +
  scale_y_discrete(limits = rev, labels = c(Coptis = "Tier 1: Coptis (3 cmpds)", skullcap = "Tier 1: Scutellaria (10)",
                                            Rhubarb = "Tier 1: Rhubarb (10)", SHXXT = "Tier 3: SHXXT (23)")) +
  scale_colour_manual(values = herb_col, guide = "none") +
  labs(x = "Haldane OR (log scale); grey bar = random-compound null median to 95th percentile", y = NULL,
       title = "Observed compound-set OR vs plate-stratified random-compound null (QC-passed set, 10,000 draws)")
ggsave(file.path(FIG, "Figure4_compound_to_herb_null.png"), f3, width = 10, height = 3.6, dpi = 300, bg = "white")
write_csv(allv %>% select(version, analysis, target, stratified_by_plate, k, n_sigDE_used, concordance, haldane_OR, fisher_p, null_median, null_p95, empirical_p),
          file.path(TAB, "TableS2_compound_set_permutation_all_versions_excl.csv"))

# ---------------------------------------------------------------- Figure 5 黃芩逐成分
pc <- rd(file.path(R14, "platecenter_per_compound_and_palmatine.csv")) %>%
  filter(!grepl("_", compound) | grepl("glucuronide|Epicatechin", compound)) %>% filter(!grepl("palmatine_", compound))
free <- c("luteolin", "wogonin", "chrysin", "baicalein", "apigenin")
sk <- pc %>% filter(herb == "skullcap") %>%
  mutate(type = ifelse(compound %in% free, "Free (aglycone)", "Conjugated (glucuronide)"),
         data = factor(ifelse(data == "raw", "Raw ITCM", "Plate-centred ITCM"), levels = c("Raw ITCM", "Plate-centred ITCM")),
         sig = single_compound_empirical_p < 0.05,
         compound = tools::toTitleCase(sub("apigenin-7-O-beta-D-glucuronide", "apigenin-7-glucuronide", compound)))
ordc <- sk %>% filter(data == "Raw ITCM") %>% arrange(type, haldane_OR_excl) %>% pull(compound)
f4 <- ggplot(sk, aes(haldane_OR_excl, factor(compound, levels = ordc), colour = type, shape = sig)) +
  geom_vline(xintercept = 1, linetype = 3) + geom_point(size = 3) +
  # p 值標籤固定放在每格右側一欄，避免壓到點與 OR = 1 虛線
  geom_text(aes(x = 12, label = sprintf("p = %.3f", single_compound_empirical_p)), hjust = 0, size = 2.6, colour = "grey20") +
  facet_wrap(~data) + scale_x_log10(breaks = c(0.5, 1, 2, 5, 10), limits = c(0.5, 30)) +
  scale_colour_manual(values = c("Free (aglycone)" = "#2166AC", "Conjugated (glucuronide)" = "#9E9E9E"), name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "beats random single compounds (p<0.05)", `FALSE` = "not"), name = NULL) +
  labs(x = "Haldane OR vs Scutellaria DEGs (QC-passed set, log scale)", y = NULL,
       title = "Scutellaria compounds: free vs conjugated (post hoc observation)") +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +   # 固定圖例順序，避免每次執行順序不同
  theme(legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(FIG, "Figure5_scutellaria_per_compound.png"), f4, width = 8.5, height = 4.6, dpi = 300, bg = "white")
nsig <- rd(file.path(R14, "itcm_compound_strength_all496.csv")) %>% select(itcm_col = compound, itcm_n_sig_fdr05 = n_sig_fdr05)
write_csv(pc %>% filter(!grepl("lower_tail|spearman", compound)) %>% left_join(nsig, by = "itcm_col"),
          file.path(TAB, "TableS9A_per_compound_OR_raw_platecenter_excl.csv"))

# 扣共通反應版的單一成分結果只在 mode_comparison 檔（依選法挑出的成分）；三版本都取自同一組檔，OR 為 Fisher OR
s5b_cmp <- c("Berberine hydrochloride", "Baicalin", "(+)-Catechin Hydrate", "Emodin")
s5b <- bind_rows(ld("mode_comparison_231only.csv", "Raw"), ld("mode_comparison_231only_residual.csv", "Common-axis removed"),
                 ld("mode_comparison_231only_platecenter.csv", "Plate-centred")) %>%
  filter(ver == "excl", k == 1, compounds %in% s5b_cmp) %>%
  distinct(version, herb, compound = compounds, fisher_OR, single_compound_empirical_p) %>%
  mutate(fisher_OR = round(fisher_OR, 3), single_compound_empirical_p = signif(single_compound_empirical_p, 3))
stopifnot(nrow(s5b) == 12)
write_csv(s5b, file.path(TAB, "TableS9B_selected_single_compounds_3versions_excl.csv"))

# ---------------------------------------------------------------- Figure 3 隨機 k 成分曲線
kc <- rd(file.path(R14, "common_axis_k_curve.csv"))
kl <- kc %>% select(target, matches("^(median|p05|p95)_k\\d+$")) %>%
  pivot_longer(-target, names_to = c("stat", "k"), names_pattern = "(median|p05|p95)_k(\\d+)") %>%
  pivot_wider(names_from = stat, values_from = value) %>% mutate(k = as.integer(k))
f5 <- ggplot(kl, aes(k, median, colour = target, fill = target)) +
  geom_ribbon(aes(ymin = p05, ymax = p95), alpha = 0.12, colour = NA) + geom_line() + geom_point() +
  geom_hline(data = kc, aes(yintercept = OR_496_average, colour = target), linetype = 2) +
  geom_hline(yintercept = 1, linetype = 3) +
  scale_x_log10(breaks = c(1, 3, 10, 23, 100)) + scale_y_log10() +
  scale_colour_manual(values = herb_col, labels = herb_lab, name = NULL) +
  scale_fill_manual(values = herb_col, labels = herb_lab, name = NULL) +
  labs(x = "Number of randomly drawn ITCM compounds averaged (k)", y = "Haldane OR (median, 5th-95th pct)",
       title = "Random compound averages: OR rises with k (dashed: average of all 496)")
ggsave(file.path(FIG, "Figure3_random_k_curve.png"), f5, width = 6.5, height = 4.3, dpi = 300, bg = "white")
write_csv(kc, file.path(TAB, "TableS8_random_k_curve.csv"))

# ---------------------------------------------------------------- 補充表：QC、LINCS、穩健性、tier3 權重
file.copy(file.path(Q, "14_claudeai_原始交付/results/231_seq_QC_15samples.csv"), file.path(TAB, "TableS4A_sequencing_QC_15samples.csv"), overwrite = TRUE)
write_csv(rd(file.path(Q, "results/01g_flowcell/flowcell_lane_by_sample.csv")), file.path(TAB, "notsubmitted_sequencing_units_by_sample.csv"))
write_csv(rd(file.path(Q, "results/02_DE/DE_summary.csv")) %>% filter(stratum == "231_new") %>% mutate(n_sig = n_up + n_down),
          file.path(TAB, "TableS5_DEG_counts_231.csv"))
write_csv(rd(file.path(Q, "results/15_lincs/A_summary.csv")), file.path(TAB, "TableS11_LINCS_analysisA_summary.csv"))
not_ours <- "epigallocatechin-gallate-(-)"
write_csv(rd(file.path(Q, "results/15_lincs/B_ours_MCF7_vs_other_cells.csv")) %>% filter(!is.na(rho), compound != not_ours),
          file.path(TAB, "TableS12_LINCS_analysisB_per_cell.csv"))
write_csv(rd(file.path(R14, "stratified_extras_excl.csv")), file.path(TAB, "TableS13_robustness_stratified_excl.csv"))
t3w <- bind_rows(ld("layer3_ratio211_raw.csv", "Raw"), ld("layer3_ratio211_residual.csv", "Common-axis removed"),
                 ld("layer3_ratio211_platecenter.csv", "Plate-centred")) %>% filter(ver == "excl")
write_csv(t3w, file.path(TAB, "TableS10_tier3_211_weights_excl.csv"))
# ---------------------------------------------------------------- Table S1 存活率（MTT／Annexin V），讀濕實驗整理表
vx <- readxl::read_excel(file.path(dirname(Q), "流式細胞儀_vs_MTT_交叉比對.xlsx"), sheet = "Comparison", skip = 3)
names(vx)[1:8] <- c("cell_line", "drug", "conc_ug_mL", "MTT_viability_mean_pct", "MTT_SD",
                    "AnnexinV_live_mean_pct", "AnnexinV_live_SD", "AnnexinV_total_death_mean_pct")
drug_en <- c(SHXXT = "SHXXT", "大黃" = "Rhubarb", "黃連" = "Coptis", "黃芩" = "Scutellaria")
rna_dose <- c(SHXXT = 1000, Rhubarb = 500, Coptis = 1000, Scutellaria = 1000)
s11 <- vx[, 1:8] %>% filter(cell_line == "MDA-MB-231", drug %in% names(drug_en)) %>%
  mutate(drug = unname(drug_en[drug]), conc_ug_mL = as.numeric(conc_ug_mL),
         RNAseq_dose = conc_ug_mL == rna_dose[drug])
stopifnot(nrow(s11) == 20, sum(s11$RNAseq_dose) == 4)
qx <- readxl::read_excel(file.path(dirname(Q), "Annexin_V_PI_數據整理_平均SD與趨勢圖.xlsx"), sheet = "Summary", skip = 1)
qx <- qx %>% transmute(cell_line = `Cell Line`, drug = unname(drug_en[Drug]), conc_ug_mL = as.numeric(`Concentration (µg/mL)`),
                       live_chk = `Live avg`, AnnexinV_pos_PI_neg_mean_pct = round(`Apoptotic avg`, 1),
                       AnnexinV_pos_PI_pos_mean_pct = round(`Dead avg`, 1)) %>%
  filter(cell_line == "MDA-MB-231", !is.na(drug))
s11 <- s11 %>% left_join(qx, by = c("cell_line", "drug", "conc_ug_mL"))
stopifnot(!anyNA(s11$live_chk), all(abs(s11$live_chk - s11$AnnexinV_live_mean_pct) <= 0.06))   # 兩份整理表的 Live 必須一致
s11 <- s11 %>% select(-live_chk) %>% relocate(RNAseq_dose, .after = last_col())
write_csv(s11, file.path(TAB, "TableS1_viability_MTT_AnnexinV_231.csv"))

# ---------------------------------------------------------------- Figure S1 LINCS 分析 A（由 15_lincs.R 輸出的逐筆數值重畫）
L15 <- file.path(Q, "results/15_lincs")
s1 <- bind_rows(lapply(c("24h", "3h"), function(tg) {
  ub <- rd(file.path(L15, sprintf("A_upper_bound_values_%s.csv", tg)))
  bind_rows(
    tibble(g = "Same compound,\nsame dose", rho = rd(file.path(L15, sprintf("A_matched_pairs_%s.csv", tg)))$rho),
    tibble(g = "Different compounds,\nsame dose", rho = rd(file.path(L15, sprintf("A_null_pairs_%s.csv", tg)))$rho),
    tibble(g = "Within MCF-7,\nadjacent doses", rho = ub$rho[ub$cell == "MCF7"]),
    tibble(g = "Within MDA-MB-231,\nadjacent doses", rho = ub$rho[ub$cell == "MDAMB231"])) %>%
    mutate(time = sub("h", " h", tg))
})) %>% mutate(g = factor(g, levels = unique(g)), time = factor(time, levels = c("24 h", "3 h")))
s1n <- s1 %>% group_by(time, g) %>% summarise(n = n(), med = median(rho), .groups = "drop")
fs1 <- ggplot(s1, aes(g, rho)) +
  geom_violin(fill = "grey85", scale = "width", colour = "grey40") +
  geom_boxplot(width = 0.14, outlier.shape = NA) +
  geom_text(data = s1n, aes(y = -0.62, label = sprintf("n = %s\nmedian %.3f", format(n, big.mark = ",", trim = TRUE), med)), size = 2.6, lineheight = 0.9) +
  geom_hline(yintercept = 0, linetype = 3) + facet_wrap(~time, nrow = 1) +
  coord_cartesian(ylim = c(-0.7, 1)) +
  labs(x = NULL, y = "Spearman rho (978 landmark genes)",
       title = "LINCS L1000 (GSE70138): MCF-7 vs MDA-MB-231 signatures of 110 shared compounds") +
  theme(axis.text.x = element_text(size = 7.5))
ggsave(file.path(FIG, "FigureS1_LINCS_crosscell_similarity.png"), fs1, width = 11, height = 4.8, dpi = 300, bg = "white")

# ---------------------------------------------------------------- Figure S2 LINCS 分析 B
cname <- c(berberine = "Berberine", luteolin = "Luteolin", baicalin = "Baicalin", chrysin = "Chrysin",
           cianidanol = "Catechin")
s2 <- rd(file.path(L15, "B_ours_MCF7_vs_other_cells.csv")) %>% filter(compound != not_ours) %>%
  mutate(compound = factor(cname[compound], levels = rev(cname)),
         lab = ifelse(is.na(rho), "", paste0(sprintf("%.2f", rho), ifelse(p_emp < 0.05, "*", ""))))
cell_ord <- s2 %>% group_by(cell) %>% summarise(k = sum(!is.na(rho))) %>% filter(k > 0) %>% arrange(desc(k), cell) %>% pull(cell)
s2 <- s2 %>% filter(cell %in% cell_ord)   # 移除 EGCG 後，只剩空白的細胞株欄位一併去掉
fs2 <- ggplot(s2, aes(factor(cell, levels = cell_ord), compound, fill = rho)) +
  geom_tile(colour = "white") + geom_text(aes(label = lab), size = 2.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey92",
                       name = "Spearman rho") +
  labs(x = "Comparison cell line", y = NULL,
       title = "MCF-7 signature vs the same compound in other cell lines (24 h, 10 \u00b5M)",
       subtitle = "* empirical p < 0.05 against other compounds in that cell line") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(FIG, "FigureS2_LINCS_compounds_other_cells.png"), fs2, width = 7, height = 3.8, dpi = 300, bg = "white")

# 正文需要的 Hallmark 數字
key <- c("APOPTOSIS", "P53_PATHWAY", "UNFOLDED_PROTEIN_RESPONSE", "E2F_TARGETS", "G2M_CHECKPOINT", "MTORC1_SIGNALING", "CHOLESTEROL_HOMEOSTASIS", "HYPOXIA")
print(hm %>% mutate(pathway = sub("HALLMARK_", "", pathway)) %>% filter(pathway %in% !!key) %>%
        transmute(treatment, pathway, NES = round(NES, 2), padj = signif(padj, 2)) %>% arrange(pathway, treatment), n = 40)
cat("rho SHXXT vs Rhubarb:", rho, " n =", nrow(sc), "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "scripts/sessionInfo_figures.txt"))
