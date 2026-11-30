# ==============================================================================
#   注意：組成藥材在 A 批、非組成藥材與複方同在 B 批；同批共享對照與批次效應，基準可能偏高（對「組成藥材較像」不利，屬保守）。
#   另列同批的理中湯（理中湯含乾薑、人參、白朮、甘草，與半夏瀉心湯有共同藥材）作參考。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(AnnotationDbi); library(org.Hs.eg.db) })
od <- "results/19_kore_map"; PADJ <- 0.05; LFC <- log2(1.5)
src <- readLines("19a_kore_map_DE.R"); eval(parse(text = src[grep("^read_rcm <- function", src):(grep("^treat_A <-", src) - 1)]))   # 沿用 19a 的讀檔函式
map <- fread("external/kore_map_sample_codes_HepG2_batchAB.csv")
files <- c(HepG2 = "GSE248970_RCM_digestion_HepG2.txt.gz", HT29 = "GSE250623_RCM_digestion_HT29.txt.gz",
           A549 = "GSE252815_RCM_digestion_A549.txt.gz", SW1783 = "GSE254452_RCM_digestion_SW1783_batchB.txt.gz")
nonc <- c("Cimicifugae Rhizoma", "Aconiti Lateralis Radix Preparata", "Bupleuri Radix", "Citri Unshius Pericarpium", "Yijung-tang")   # 補中益氣湯在 B 批只有 1 個重複，排除
res <- list()
for (cl in names(files)) { m <- read_rcm(files[[cl]]); veh <- map[batch == "B" & treatment == "Vehicle(DMSO)"]$code
  for (t in nonc) { tc <- map[batch == "B" & trimws(treatment) == t & extract == "water" & dose == "High"]$code; stopifnot(length(tc) == 3)
    mm <- m[, c(veh, tc)]; storage.mode(mm) <- "integer"; mm <- mm[rowSums(mm >= 10) >= 3, ]
    cd <- data.frame(cond = factor(rep(c("ctl", "trt"), each = 3), levels = c("ctl", "trt")), row.names = c(veh, tc))
    r <- as.data.table(as.data.frame(results(DESeq(DESeqDataSetFromMatrix(mm, cd, ~ cond), quiet = TRUE), contrast = c("cond", "trt", "ctl"))), keep.rownames = "ensembl")
    r[, `:=`(cell = cl, treatment = t)]; res[[paste(cl, t)]] <- r } }
res <- rbindlist(res); res[, symbol := mapIds(org.Hs.eg.db, ensembl, "SYMBOL", "ENSEMBL", multiVals = "first")]
res <- res[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = .(cell, treatment, symbol)]
kr <- readRDS(file.path(od, "DE_results_water_high.rds")); kr <- kr[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = .(cell, treatment, symbol)]
allk <- rbind(kr[, .(cell, treatment, symbol, log2FoldChange, padj)], res[, .(cell, treatment, symbol, log2FoldChange, padj)])
out <- list()
for (cl in names(files)) { f <- allk[cell == cl & treatment == "Banhasasim-tang"]; fd <- f[padj < PADJ & abs(log2FoldChange) > LFC]
  for (t in setdiff(unique(allk[cell == cl]$treatment), "Banhasasim-tang")) { k <- allk[cell == cl & treatment == t]
    mt <- match(fd$symbol, k$symbol); ok <- !is.na(mt) & k$log2FoldChange[mt] != 0
    out[[length(out) + 1]] <- data.table(cell = cl, treatment = t, formula_DEG = nrow(fd),
      group = fifelse(t %in% c("Coptidis Rhizoma", "Scutellariae Radix", "Pinelliae Tuber", "Zingiberis Rhizoma", "Zizyphi Fructus", "Zingiberis Rhizoma Recens"), "constituent (batch A)",
              fifelse(t %in% c("Bojungikgi-tang", "Yijung-tang"), "other formula (batch B)", "non-constituent herb (batch B)")),
      conc = mean(sign(fd$log2FoldChange[ok]) == sign(k$log2FoldChange[mt[ok]]))) } }
out <- rbindlist(out); fwrite(out, file.path(od, "A2_baseline_nonconstituent.csv")); fwrite(res, file.path(od, "DE_results_batchB_nonconstituent.csv.gz"))
options(width = 200); print(dcast(out, group + treatment ~ cell, value.var = "conc", fun.aggregate = function(x) round(x, 3)))
