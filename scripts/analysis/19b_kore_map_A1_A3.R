# ==============================================================================
#   A1 本研究黃連、黃芩 DEG（MDA-MB-231，QC 通過資料集）在 KORE-Map 同藥材的方向一致；基準＝KORE-Map 同細胞株其他處理。
#   A2 半夏瀉心湯 DEG 與各組成藥材 log2FC 的方向一致（跨批次，描述性）。
#   不 source 00_config.R；門檻與本研究相同。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
od <- "results/19_kore_map"; PADJ <- 0.05; LFC <- log2(1.5); N_PERM <- 10000; set.seed(20261103)
kr <- readRDS(file.path(od, "DE_results_water_high.rds"))
kr <- kr[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = .(cell, treatment, symbol)]   # 依基因符號去重複
de_all <- readRDS("results/rds/de_all.rds")
ours <- function(t) { d <- as.data.table(de_all[["excl"]][[paste0("231_new|", t)]])
  d <- d[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = symbol]; d }
isdeg <- function(d) d$padj < PADJ & abs(d$log2FoldChange) > LFC
conc <- function(src_sym, src_dir, tgt) {          # src 的 DEG 方向 vs tgt 的 log2FC 正負
  m <- match(src_sym, tgt$symbol); ok <- !is.na(m) & tgt$log2FoldChange[m] != 0
  s <- src_dir[ok]; t <- sign(tgt$log2FoldChange[m[ok]])
  tab <- matrix(c(sum(s > 0 & t > 0), sum(s > 0 & t < 0), sum(s < 0 & t > 0), sum(s < 0 & t < 0)), 2, byrow = TRUE)
  data.table(n = sum(tab), concordance = (tab[1, 1] + tab[2, 2]) / sum(tab),
             haldane_OR = ((tab[1, 1] + .5) * (tab[2, 2] + .5)) / ((tab[1, 2] + .5) * (tab[2, 1] + .5)))
}
cells <- c("HepG2", "HT29", "A549", "SW1783"); kt <- unique(kr$treatment)
herbs <- c(Coptis = "Coptidis Rhizoma", skullcap = "Scutellariae Radix")

# ---------------- A1
a1 <- list()
for (h in names(herbs)) { o <- ours(h); od_ <- o[isdeg(o)]
  for (cl in cells) for (t in kt) { k <- kr[cell == cl & treatment == t]
    f <- conc(od_$symbol, sign(od_$log2FoldChange), k)                    # 本研究 DEG → KORE-Map
    kd <- k[padj < PADJ & abs(log2FoldChange) > LFC]
    r <- conc(kd$symbol, sign(kd$log2FoldChange), o)                       # KORE-Map DEG → 本研究
    a1[[length(a1) + 1]] <- data.table(our_herb = h, cell = cl, kore_treatment = t, same_herb = t == herbs[[h]],
      fwd_n = f$n, fwd_conc = f$concordance, fwd_OR = f$haldane_OR, rev_n = r$n, rev_conc = r$concordance, rev_OR = r$haldane_OR) } }
a1 <- rbindlist(a1); fwrite(a1, file.path(od, "A1_our_vs_kore.csv"))
# KORE-Map 內部：同藥材跨細胞株（參考上限）
a1x <- list(); for (t in herbs) for (c1 in cells) for (c2 in setdiff(cells, c1)) {
  k1 <- kr[cell == c1 & treatment == t]; kd <- k1[padj < PADJ & abs(log2FoldChange) > LFC]
  f <- conc(kd$symbol, sign(kd$log2FoldChange), kr[cell == c2 & treatment == t])
  a1x[[length(a1x) + 1]] <- data.table(treatment = t, from = c1, to = c2, n = f$n, conc = f$concordance, OR = f$haldane_OR) }
a1x <- rbindlist(a1x); fwrite(a1x, file.path(od, "A1_kore_cross_cell.csv"))

# ---------------- A2
a2 <- list(); for (cl in cells) { f <- kr[cell == cl & treatment == "Banhasasim-tang"]; fd <- f[padj < PADJ & abs(log2FoldChange) > LFC]
  for (t in setdiff(kt, "Banhasasim-tang")) { k <- kr[cell == cl & treatment == t]; kd <- k[padj < PADJ & abs(log2FoldChange) > LFC]
    x <- conc(fd$symbol, sign(fd$log2FoldChange), k); y <- conc(kd$symbol, sign(kd$log2FoldChange), f)
    a2[[length(a2) + 1]] <- data.table(cell = cl, herb = t, formula_DEG = nrow(fd), herb_DEG = nrow(kd),
      formula_to_herb_conc = x$concordance, formula_to_herb_OR = x$haldane_OR, herb_to_formula_conc = y$concordance, herb_to_formula_OR = y$haldane_OR,
      spearman_all = suppressWarnings(cor(f$log2FoldChange[match(k$symbol, f$symbol)], k$log2FoldChange, method = "spearman", use = "complete.obs"))) } }
a2 <- rbindlist(a2); fwrite(a2, file.path(od, "A2_formula_vs_herbs.csv"))

# ---------------- A3（與 14_permutation_excl_residual.R 相同的 ITCM 讀取、成分、分層與單成分基準）
L_dt <- fread("data/ITCM/ITCM_log2.txt")
meta <- read_excel("data/ITCM/metadata.xlsx", sheet = "Sheet1")
L <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L) <- L_dt$gene_id; allc <- colnames(L)
plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`); byplate <- split(allc, plate[allc])
map10 <- fread("results/10_cctcm_coverage/三味藥成分_ccTCM對照ITCM.csv", encoding = "UTF-8")
orig <- list(Coptis = c("S17S8","S6S16","S3S27"), skullcap = c("S1","S2S16","S8S25","S5S10","S4S14"))
cmp <- c(palmatine = "S6S16", jatrorrhizine = "S9S16", berberine = "S17S8", wogonoside = "S2S16", wogonin = "S4S14", scutellarin = "S2S15",
         oroxyloside = "S5S2", luteolin = "S5S10", chrysin = "S14S13", baicalin = "S1", baicalein = "S8S25",
         `apigenin-7-O-glucuronide` = "S2S18", apigenin = "S2S17")
free <- c("wogonin", "luteolin", "chrysin", "baicalein", "apigenin")
hal <- function(obs, pred) { ok <- is.finite(pred) & pred != 0; o <- obs[ok]; p <- sign(pred[ok])
  ((sum(o > 0 & p > 0) + .5) * (sum(o < 0 & p < 0) + .5)) / ((sum(o > 0 & p < 0) + .5) * (sum(o < 0 & p > 0) + .5)) }
hal_cols <- function(obs, P) { U <- P > 0; D <- P < 0
  ((colSums(U[obs > 0, , drop = FALSE]) + .5) * (colSums(D[obs < 0, , drop = FALSE]) + .5)) /
  ((colSums(D[obs > 0, , drop = FALSE]) + .5) * (colSums(U[obs < 0, , drop = FALSE]) + .5)) }
strat_null <- function(obs, X, cols, pool) { k <- length(cols)
  # 與 14_permutation_excl_residual.R 完全相同：候選為同批次全部成分（不先排除本藥材成分），無則用 pool
  cand <- lapply(cols, function(c0) { v <- byplate[[plate[[c0]]]]; if (length(v)) v else pool })
  idx <- matrix(NA_character_, k, N_PERM)
  for (j in seq_len(N_PERM)) { used <- character(0)
    for (i in seq_len(k)) { cc <- setdiff(cand[[i]], used); if (!length(cc)) cc <- setdiff(pool, used)
      p <- if (length(cc) == 1) cc else sample(cc, 1); used <- c(used, p); idx[i, j] <- p } }
  W <- matrix(0, ncol(X), N_PERM); W[cbind(match(idx, colnames(X)), rep(seq_len(N_PERM), each = k))] <- 1 / k
  hal_cols(obs, X %*% W) }
a3 <- list()
for (h in names(herbs)) {
  cc <- intersect(unique(map10[herb == h & matched_by != "no_match"]$itcm_treat_col), allc)
  pool <- setdiff(allc, union(cc, orig[[h]]))
  for (cl in c(cells, "MDA-MB-231 (this study)")) {
    d <- if (cl == "MDA-MB-231 (this study)") ours(h) else kr[cell == cl & treatment == herbs[[h]]]
    g <- intersect(d$symbol, rownames(L)); d <- d[match(g, symbol)]; sig <- d$padj < PADJ & abs(d$log2FoldChange) > LFC
    obs <- sign(d$log2FoldChange[sig]); X <- L[g[sig], , drop = FALSE]
    hr <- hal(obs, rowMeans(X[, cc, drop = FALSE])); nl <- strat_null(obs, X, cc, pool)
    a3[[length(a3) + 1]] <- data.table(herb = h, cell = cl, test = paste0("mean of ", length(cc), " compounds (stratified)"),
      n_DEG = length(obs), haldane_OR = hr, null_median = median(nl), empirical_p = (sum(nl >= hr) + 1) / (N_PERM + 1))
    hs <- hal_cols(obs, X[, pool, drop = FALSE])
    for (nm in names(cmp)[cmp %in% cc]) { h1 <- hal(obs, X[, cmp[[nm]]])
      a3[[length(a3) + 1]] <- data.table(herb = h, cell = cl, test = nm, form = if (h == "skullcap") ifelse(nm %in% free, "free", "conjugated") else NA_character_,
        n_DEG = length(obs), haldane_OR = h1, null_median = median(hs), empirical_p = (sum(hs >= h1) + 1) / (length(pool) + 1)) } } }
a3 <- rbindlist(a3, fill = TRUE); fwrite(a3, file.path(od, "A3_itcm_prediction.csv"))

# ---------------- 摘要
options(width = 200)
cat("\n== A1 本研究 DEG → KORE-Map 同藥材 vs 其他處理（中位數）\n")
print(a1[, .(same_conc = round(fwd_conc[same_herb], 3), same_OR = round(fwd_OR[same_herb], 2),
             others_median_conc = round(median(fwd_conc[!same_herb & kore_treatment != "Banhasasim-tang"]), 3),
             rank_among_7 = frank(-fwd_conc)[same_herb]), by = .(our_herb, cell)])
cat("\n== A1 KORE-Map 內部同藥材跨細胞株一致率\n"); print(a1x[, .(min = round(min(conc), 3), median = round(median(conc), 3), max = round(max(conc), 3)), by = treatment])
cat("\n== A2 半夏瀉心湯 DEG → 各藥材\n"); print(dcast(a2, herb ~ cell, value.var = "formula_to_herb_conc", fun.aggregate = function(x) round(x, 3)))
print(unique(a2[, .(cell, formula_DEG)]))
cat("\n== A3\n"); print(a3[, .(herb, cell, test, n_DEG, OR = round(haldane_OR, 2), null = round(null_median, 2), p = signif(empirical_p, 2))])
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo_19b.txt"))
