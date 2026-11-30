# ==============================================================================
#   設計：231 新批，SHXXT（3）vs 大黃（3），兩組都沒有被排除的樣本；DESeq2（tximport 計數，與 02_DE 相同的過濾：≥10 counts 的樣本數 ≥ 3）。
#   注意：大黃單味藥 500 µg/mL ≈ SHXXT 內大黃量的 1.6 倍（Table 1），差異同時反映「其他兩味藥」與「大黃劑量」。
#   問題：(1) SHXXT vs 大黃 的 DEG 數；(2) 這些差異的方向是否與黃連、黃芩（各 vs 對照，QC 通過資料集）的變化一致；
#        (3) Hallmark 前排（fgsea，與正本 2.7 相同設定）。
# ==============================================================================
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(fgsea); library(msigdbr) })
od <- "results/23_shxxt_vs_rhubarb"; dir.create(od, showWarnings = FALSE, recursive = TRUE)
PADJ <- 0.05; LFC <- log2(1.5)
txi <- readRDS("results/rds/txi_all.rds"); gm <- readRDS("results/rds/gene_map.rds")
smp <- c(paste0("231_new_Rhubarb_", 1:3), paste0("231_new_SHXXT_", 1:3))
sub <- list(counts = txi$counts[, smp], abundance = txi$abundance[, smp], length = txi$length[, smp], countsFromAbundance = txi$countsFromAbundance)
sub$length[sub$length <= 0] <- NA; sub$length <- t(apply(sub$length, 1, function(v) { v[is.na(v)] <- mean(v, na.rm = TRUE); v }))
sub$length[is.na(sub$length)] <- 1
cd <- data.frame(trt = factor(rep(c("Rhubarb", "SHXXT"), each = 3), levels = c("Rhubarb", "SHXXT")), row.names = smp)
dds <- DESeqDataSetFromTximport(sub, cd, ~ trt); dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
r <- as.data.table(as.data.frame(results(DESeq(dds, quiet = TRUE), contrast = c("trt", "SHXXT", "Rhubarb"))), keep.rownames = "gene_id")
r[, symbol := gm$symbol[match(gene_id, gm$gene_id)]]
r <- r[!is.na(padj) & !is.na(symbol)][order(-abs(stat))][, .SD[1], by = symbol]
deg <- r[padj < PADJ & abs(log2FoldChange) > LFC]
cat("SHXXT vs Rhubarb: tested", nrow(r), "; DEG", nrow(deg), "(up", sum(deg$log2FoldChange > 0), ", down", sum(deg$log2FoldChange < 0), ")\n")
# (2) 與黃連、黃芩（vs 對照）方向的比較；基準為大黃（vs 對照）本身
de_all <- readRDS("results/rds/de_all.rds")
ours <- function(t) { d <- as.data.table(de_all[["excl"]][[paste0("231_new|", t)]]); d[!is.na(symbol)][order(-abs(stat))][, .SD[1], by = symbol] }
cmp <- rbindlist(lapply(c("Coptis", "skullcap", "Rhubarb", "SHXXT"), function(t) { o <- ours(t); m <- match(deg$symbol, o$symbol); ok <- !is.na(m) & o$log2FoldChange[m] != 0
  osig <- !is.na(o$padj[m]) & o$padj[m] < PADJ & abs(o$log2FoldChange[m]) > LFC
  data.table(treatment_vs_control = t, n = sum(ok), concordance_all = mean(sign(deg$log2FoldChange[ok]) == sign(o$log2FoldChange[m[ok]])),
             n_also_DEG = sum(ok & osig), concordance_among_DEG = mean(sign(deg$log2FoldChange[ok & osig]) == sign(o$log2FoldChange[m[ok & osig]]))) }))
fwrite(r, file.path(od, "SHXXT_vs_Rhubarb_DE.csv.gz")); fwrite(cmp, file.path(od, "direction_vs_single_herbs.csv"))
print(cmp)
# (3) Hallmark
hs <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H")); gs <- split(hs$gene_symbol, hs$gs_name)
set.seed(1); f <- as.data.table(fgseaMultilevel(gs, setNames(r$stat, r$symbol), minSize = 15, maxSize = 500))[order(padj)]
fwrite(f[, .(pathway, NES, padj, size)], file.path(od, "hallmark_SHXXT_vs_Rhubarb.csv"))
print(f[padj < 0.05, .(pathway = sub("HALLMARK_", "", pathway), NES = round(NES, 2), padj = signif(padj, 2))])
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
