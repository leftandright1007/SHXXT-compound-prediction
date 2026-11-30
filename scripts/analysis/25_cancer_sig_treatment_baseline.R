# ==============================================================================
#   問題：SHXXT 等處理「與腫瘤特徵相反／同向」是否為多數處理都會出現的普遍現象？
#   作法：用 24_cancer_signatures.R 存下的同一組癌症特徵（signatures.rds），對每個參考處理計算相同分數 NES(上) − NES(下)：
#     (1) ITCM 496 個成分（MCF-7、12 h；依 log2FC 排序；NES 只用排序，與 Wald stat 的尺度無關）；
#     (2) KORE-Map 各細胞株的藥材（水萃高濃度，依 Wald stat）。
#   報告本研究四個處理的分數在參考處理中的百分位，以及參考處理中「分數 < 0（與腫瘤相反）」的比例。
#   SIG_DIR 環境變數指定特徵來源（預設 results/24_cancer_signatures；排除版為 results/24_cancer_signatures_excl_prolif_hypoxia）。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
SIG_DIR <- Sys.getenv("SIG_DIR", "results/24_cancer_signatures"); od <- SIG_DIR
sig <- readRDS(file.path(SIG_DIR, "signatures.rds")); obs <- fread(file.path(SIG_DIR, "cancer_signature_scores.csv"))
keys <- unique(sub(" (up|down)$", "", names(sig))); keys <- keys[sapply(keys, function(k) length(sig[[paste(k, "up")]]) >= 15 && length(sig[[paste(k, "down")]]) >= 15)]
score_one <- function(r) { sets <- unlist(lapply(keys, function(k) setNames(list(sig[[paste(k, "up")]], sig[[paste(k, "down")]]), paste(k, c("up", "down")))), recursive = FALSE)
  set.seed(1); f <- suppressWarnings(as.data.table(fgseaMultilevel(sets, r, minSize = 10, maxSize = 1000))); n <- setNames(f$NES, f$pathway)
  sapply(keys, function(k) n[paste(k, "up")] - n[paste(k, "down")]) }
# (1) ITCM
L_dt <- fread("data/ITCM/ITCM_log2.txt")
L <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L) <- L_dt$gene_id
itcm <- t(sapply(colnames(L), function(c0) { v <- L[, c0]; v <- v[is.finite(v)]; v <- v + rnorm(length(v), 0, 1e-9); score_one(v) }))   # 微小抖動只為打破同分
colnames(itcm) <- keys
# (2) KORE-Map
kr <- readRDS("results/19_kore_map/DE_results_water_high.rds"); kr <- kr[!is.na(symbol) & !is.na(stat)][order(-abs(stat))][, .SD[1], by = .(cell, treatment, symbol)]
kk <- unique(kr[, .(cell, treatment)])
kore <- t(sapply(seq_len(nrow(kk)), function(i) { d <- kr[cell == kk$cell[i] & treatment == kk$treatment[i]]; score_one(setNames(d$stat, d$symbol)) }))
colnames(kore) <- keys; rownames(kore) <- paste(kk$cell, kk$treatment)
fwrite(data.table(ref = rownames(itcm), itcm), file.path(od, "ref_scores_ITCM.csv")); fwrite(data.table(ref = rownames(kore), kore), file.path(od, "ref_scores_KOREMap.csv"))
out <- rbindlist(lapply(keys, function(k) { cc <- strsplit(k, " ")[[1]]; o <- obs[cancer == cc[1] & signature == cc[2]]
  rbindlist(lapply(seq_len(nrow(o)), function(i) data.table(cancer = cc[1], signature = cc[2], treatment = o$treatment[i], score = o$score[i],
    ITCM_median = median(itcm[, k], na.rm = TRUE), ITCM_frac_negative = mean(itcm[, k] < 0, na.rm = TRUE), ITCM_percentile = mean(itcm[, k] <= o$score[i], na.rm = TRUE),
    KORE_median = median(kore[, k], na.rm = TRUE), KORE_frac_negative = mean(kore[, k] < 0, na.rm = TRUE), KORE_percentile = mean(kore[, k] <= o$score[i], na.rm = TRUE)))) }))
fwrite(out, file.path(od, "treatment_baseline_summary.csv"))
options(width = 220); print(out[, .(cancer, signature, treatment, score = round(score, 2), ITCM_med = round(ITCM_median, 2), ITCM_neg = round(ITCM_frac_negative, 2),
  ITCM_pct = round(ITCM_percentile, 3), KORE_med = round(KORE_median, 2), KORE_neg = round(KORE_frac_negative, 2), KORE_pct = round(KORE_percentile, 2))])
