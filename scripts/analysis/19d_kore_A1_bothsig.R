# ==============================================================================
#   原版 A1（19b）：本研究 DEG → KORE-Map 只讀方向（不要求 KORE-Map 顯著）。
#   本版：只取兩邊都是 DEG（padj < 0.05 且 |log2FC| > log2(1.5)）的共同基因，計算方向一致率。描述性。
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
od <- "results/19_kore_map"; PADJ <- 0.05; LFC <- log2(1.5)
kr <- readRDS(file.path(od, "DE_results_water_high.rds"))
kr <- kr[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = .(cell, treatment, symbol)]
de_all <- readRDS("results/rds/de_all.rds")
ours <- function(t) { d <- as.data.table(de_all[["excl"]][[paste0("231_new|", t)]]); d[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = symbol] }
cells <- c("HepG2", "HT29", "A549", "SW1783"); kt <- unique(kr$treatment); herbs <- c(Coptis = "Coptidis Rhizoma", skullcap = "Scutellariae Radix")
res <- list()
for (h in names(herbs)) { o <- ours(h)[padj < PADJ & abs(log2FoldChange) > LFC]
  for (cl in cells) for (t in kt) { k <- kr[cell == cl & treatment == t & padj < PADJ & abs(log2FoldChange) > LFC]
    m <- merge(o[, .(symbol, a = sign(log2FoldChange))], k[, .(symbol, b = sign(log2FoldChange))], by = "symbol")
    uu <- sum(m$a > 0 & m$b > 0); ud <- sum(m$a > 0 & m$b < 0); du <- sum(m$a < 0 & m$b > 0); dd <- sum(m$a < 0 & m$b < 0)
    res[[length(res) + 1]] <- data.table(our_herb = h, cell = cl, kore_treatment = t, same_herb = t == herbs[[h]], n_our_DEG = nrow(o), n_kore_DEG = nrow(k),
      n_both = nrow(m), concordance = if (nrow(m)) (uu + dd) / nrow(m) else NA_real_, haldane_OR = ((uu + .5) * (dd + .5)) / ((ud + .5) * (du + .5))) } }
res <- rbindlist(res)
orig <- fread(file.path(od, "A1_our_vs_kore.csv"))[, .(our_herb, cell, kore_treatment, orig_n = fwd_n, orig_conc = fwd_conc)]
res <- merge(res, orig, by = c("our_herb", "cell", "kore_treatment"))
res[, `:=`(rank_bothsig = frank(-concordance, ties.method = "min"), rank_orig = frank(-orig_conc, ties.method = "min")), by = .(our_herb, cell)]
fwrite(res, file.path(od, "A1_bothsig.csv"))
options(width = 200)
print(res[same_herb == TRUE, .(our_herb, cell, n_both, conc_both = round(concordance, 3), rank_both = rank_bothsig, orig_n, conc_orig = round(orig_conc, 3), rank_orig)])
print(res[, .(our_herb, cell, kore_treatment, n_both, conc = round(concordance, 3), rank_bothsig)][order(our_herb, cell, rank_bothsig)])
