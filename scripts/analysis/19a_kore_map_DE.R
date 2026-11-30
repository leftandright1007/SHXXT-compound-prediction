# ==============================================================================
#   主分析：水萃取、高濃度，各對同批 Vehicle(DMSO)，DESeq2，門檻同本研究（padj<0.05、|log2FC|>log2(1.5)）。
#   不 source 00_config.R。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(AnnotationDbi); library(org.Hs.eg.db) })
od <- "results/19_kore_map"; dir.create(od, showWarnings = FALSE, recursive = TRUE)
PADJ <- 0.05; LFC <- log2(1.5)
map <- fread("external/kore_map_sample_codes_HepG2_batchAB.csv")
files <- list(HepG2 = c(A = "GSE248969_RCM_digestion_HepG2.txt.gz", B = "GSE248970_RCM_digestion_HepG2.txt.gz"),
              HT29  = c(A = "GSE250621_RCM_digestion_HT29.txt.gz",  B = "GSE250623_RCM_digestion_HT29.txt.gz"),
              A549  = c(A = "GSE252814_RCM_digestion_A549.txt.gz",  B = "GSE252815_RCM_digestion_A549.txt.gz"),
              SW1783 = c(A = "GSE254450_RCM_digestion_SW1783_batchA.txt.gz", B = "GSE254452_RCM_digestion_SW1783_batchB.txt.gz"))
read_rcm <- function(f) {
  p <- file.path("external", f)
  bom <- readBin(gzfile(p, "rb"), "raw", 2)   # GSE254450 為 UTF-16LE（FF FE），其餘為 ASCII
  L <- if (identical(bom, as.raw(c(0xFF, 0xFE)))) readLines(gzfile(p, encoding = "UTF-16LE")) else readLines(gzfile(p))   # 不需 R.utils
  L <- sub("^﻿", "", L)
  h <- gsub('"', "", strsplit(trimws(L[1]), "[ \t]+")[[1]], useBytes = TRUE); h <- h[h != "" & h != "Gene"]
  x <- fread(text = L[-1], header = FALSE)
  stopifnot(ncol(x) == length(h) + 1)
  g <- gsub('"', "", x[[1]], useBytes = TRUE); m <- as.matrix(x[, -1, with = FALSE]); colnames(m) <- h; rownames(m) <- sub("\\..*$", "", g, useBytes = TRUE); m
}
treat_A <- c("Coptidis Rhizoma", "Scutellariae Radix", "Pinelliae Tuber", "Zingiberis Rhizoma", "Zingiberis Rhizoma Recens", "Zizyphi Fructus")
grp <- rbind(map[batch == "A" & treatment %in% treat_A & extract == "water" & dose == "High"],
             map[batch == "B" & treatment == "Banhasasim-tang" & extract == "water" & dose == "High"],
             map[treatment == "Vehicle(DMSO)"])
grp[, label := ifelse(treatment == "Vehicle(DMSO)", paste0("Vehicle_", batch), treatment)]

sym <- NULL; chk <- list(); summ <- list(); allres <- list()
for (cl in names(files)) {
  for (b in c("A", "B")) {
    m <- read_rcm(files[[cl]][b]); gb <- grp[batch == b]
    miss <- setdiff(gb$code, colnames(m)); if (length(miss)) stop(cl, " batch ", b, " missing codes: ", paste(miss, collapse = ","))
    m <- m[, gb$code]; storage.mode(m) <- "integer"
    lc <- log2(m[rowSums(m >= 10) >= 3, ] + 1); cc <- cor(lc, method = "spearman")
    for (L in unique(gb$label)) { i <- gb$label == L
      w <- cc[i, i][upper.tri(cc[i, i])]; o <- cc[i, !i]
      chk[[length(chk) + 1]] <- data.table(cell = cl, batch = b, label = L, within_min = min(w), between_max = max(o), ok = min(w) > max(o)) }
    for (L in setdiff(unique(gb$label), paste0("Vehicle_", b))) {
      s <- gb[label %in% c(L, paste0("Vehicle_", b))]
      cd <- data.frame(cond = factor(ifelse(s$label == L, "trt", "ctl"), levels = c("ctl", "trt")), row.names = s$code)
      mm <- m[, s$code]; mm <- mm[rowSums(mm >= 10) >= 3, ]
      dds <- DESeq(DESeqDataSetFromMatrix(mm, cd, ~ cond), quiet = TRUE)
      r <- as.data.frame(results(dds, contrast = c("cond", "trt", "ctl")))
      r$ensembl <- rownames(r); r$cell <- cl; r$treatment <- L
      allres[[paste(cl, L)]] <- r
      summ[[length(summ) + 1]] <- data.table(cell = cl, batch = b, treatment = L, n_tested = sum(!is.na(r$padj)),
        n_up = sum(r$padj < PADJ & r$log2FoldChange > LFC, na.rm = TRUE), n_down = sum(r$padj < PADJ & r$log2FoldChange < -LFC, na.rm = TRUE))
    }
  }
}
chk <- rbindlist(chk); summ <- rbindlist(summ); summ[, n_DEG := n_up + n_down]
res <- rbindlist(lapply(allres, as.data.table))
res[, symbol := mapIds(org.Hs.eg.db, ensembl, "SYMBOL", "ENSEMBL", multiVals = "first")]
fwrite(chk, file.path(od, "replicate_check.csv")); fwrite(summ, file.path(od, "DE_summary.csv"))
saveRDS(res, file.path(od, "DE_results_water_high.rds"))
print(chk[ok == FALSE]); cat("replicate check: ", sum(chk$ok), "/", nrow(chk), " groups OK\n")
print(dcast(summ, treatment ~ cell, value.var = "n_DEG"))
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
