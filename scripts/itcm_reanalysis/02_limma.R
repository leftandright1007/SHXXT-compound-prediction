# ITCM MCF7 差異表現分析：limma-trend（2026-11-24）
#
# 執行（在專案根目錄 data/ITCM_reanalysis）：
#   Rscript scripts/02_limma.R sum
#   Rscript scripts/02_limma.R mor
#   Rscript scripts/02_limma.R loess
#
# 參數（標準化方法）：
#   sum    每個樣本縮放成總和 1e6                         -> results/v2_limma_sum/
#   mor    先縮放成總和 1e6，再做 median-of-ratios 校正    -> results/v3_limma_mor/
#   loess  先縮放成總和 1e6，取 log 後做 cyclic loess      -> results/v4_limma_loess/（建議）
#   各方法原理見 the README of this repository 第 6 節
#
# 輸入：data/expression matrix.txt、data/test_control_id.txt
# 輸出（第一欄 gene_id，其後每欄一個處理組，順序同 test_control_id.txt）：
#   ITCM_log2FC_<tag>.txt   log2FC = mean(log2 處理組) - mean(log2 對照組)
#   ITCM_Pvalue_<tag>.txt   limma moderated t-test 雙尾 p 值
#   ITCM_FDR_<tag>.txt      每個比較分開的 BH FDR
#   ITCM_modT_<tag>.txt     moderated t（GSEA 排序值）
#   batch_summary_<tag>.txt 每批擬合資訊
#   size_factors_<tag>.txt  每個樣本的 median-of-ratios 係數（只有 mor 輸出）
#
# 流程：
#   1. 依欄名分組（去掉 _1/_2/_3）
#   2. 標準化（見上），取 log2(TPM + 1)
#   3. 依「對照組」分批：共用同一對照組的所有處理組 + 該對照組放進同一個模型
#      design = ~ 0 + group，contrast = 處理組 - 對照組
#   4. 每批只用「該批中至少一組平均 TPM >= 1」的基因擬合
#   5. eBayes(trend = TRUE, robust = TRUE)
#   6. 每個比較：只保留「處理組或對照組平均 TPM >= 1」的基因，在這些基因上做 BH；
#      其他基因的 p、FDR、moderated t 為 NaN（log2FC 全部基因都有值）

suppressPackageStartupMessages({
  library(limma)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
NORM <- if (length(args) >= 1) args[1] else "loess"
if (!NORM %in% c("sum", "mor", "loess")) stop("參數必須是 sum、mor 或 loess")
TAG     <- c(sum = "v2_limma_sum", mor = "v3_limma_mor", loess = "v4_limma_loess")[[NORM]]
OUT_DIR <- file.path("results", TAG)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

EXPR_FILE <- "data/expression matrix.txt"
PAIR_FILE <- "data/test_control_id.txt"
MIN_TPM   <- 1

expr_dt <- fread(EXPR_FILE, sep = "\t", header = TRUE, data.table = FALSE)
genes <- expr_dt[[1]]
expr <- as.matrix(expr_dt[, -1])
rownames(expr) <- genes
cat(sprintf("讀入 %d 基因 x %d 樣本，標準化方法：%s\n", nrow(expr), ncol(expr), NORM))

group_of <- sub("_[0-9]+$", "", colnames(expr))
pairs <- fread(PAIR_FILE, sep = "\t", header = FALSE, col.names = c("treat", "ctrl"),
               data.table = FALSE)
for (g in unique(c(pairs$treat, pairs$ctrl))) {
  if (sum(group_of == g) != 3) stop(sprintf("%s 找不到 3 個重複樣本", g))
}

# ---- 標準化 ----
# 第一步（兩種方法共用）：每個樣本縮放成總和 1e6
tpm <- sweep(expr, 2, colSums(expr), "/") * 1e6
size_factor <- setNames(rep(1, ncol(expr)), colnames(expr))

if (NORM == "mor") {
  # 第二步：median-of-ratios，每個對照組批次分開做
  #   (a) 參考樣本 = 批次內每個基因的幾何平均（只用批次內所有樣本都 > 0 的基因）
  #   (b) 每個樣本：比值 = 樣本 TPM / 參考值，size factor = 比值的中位數
  #   (c) 樣本 TPM 除以 size factor
  # 只納入參考值（幾何平均）>= MIN_TPM 的基因，避免低表現基因的比值雜訊過大
  for (ctrl in unique(pairs$ctrl)) {
    s <- group_of %in% c(ctrl, pairs$treat[pairs$ctrl == ctrl])
    m <- tpm[, s]
    ok <- rowSums(m > 0) == ncol(m)
    logref <- rowMeans(log(m[ok, ]))
    ok2 <- logref >= log(MIN_TPM)
    lr <- log(m[ok, ][ok2, ]) - logref[ok2]
    sf <- exp(apply(lr, 2, median))
    size_factor[colnames(m)] <- sf
  }
  tpm <- sweep(tpm, 2, size_factor, "/")
}
logm <- log2(tpm + 1)

if (NORM == "loess") {
  # cyclic loess（limma::normalizeCyclicLoess, method = "fast"），每個對照組批次分開做：
  #   對每個樣本，畫「樣本 log 值 − 批次平均 log 值」(M) 對「批次平均 log 值」(A) 的散佈圖，
  #   用 loess 擬合 M 隨 A 變化的曲線，再把曲線減掉。
  #   這會同時校正整體偏移與「隨表現量高低而變」的偏差。
  # 只對批次中至少一組平均 TPM >= 1 的基因做（低表現基因雜訊太大，維持總和標準化的值）。
  # 校正後 log 值再換回 TPM 尺度（2^x − 1），供表現量過濾使用。
  for (ctrl in unique(pairs$ctrl)) {
    grps <- c(ctrl, pairs$treat[pairs$ctrl == ctrl])
    s <- group_of %in% grps
    gm <- sapply(grps, function(g) rowMeans(tpm[, group_of == g, drop = FALSE]))
    keep <- apply(gm >= MIN_TPM, 1, any)
    logm[keep, s] <- normalizeCyclicLoess(logm[keep, s], method = "fast", iterations = 3)
  }
  tpm <- pmax(2^logm - 1, 0)
}

group_mean <- function(m, g) rowMeans(m[, group_of == g, drop = FALSE])

n_g <- nrow(expr); n_c <- nrow(pairs)
res_fc <- res_p <- res_q <- res_t <- matrix(NaN, n_g, n_c, dimnames = list(genes, pairs$treat))
batch_info <- list()

for (ctrl in unique(pairs$ctrl)) {
  treats <- pairs$treat[pairs$ctrl == ctrl]
  grps   <- c(ctrl, treats)
  keep_s <- group_of %in% grps
  y      <- logm[, keep_s]
  gfac   <- factor(group_of[keep_s], levels = grps)

  gm_tpm <- sapply(grps, function(g) group_mean(tpm, g))
  keep_g <- apply(gm_tpm >= MIN_TPM, 1, any)

  lv <- make.names(grps)
  levels(gfac) <- lv
  design <- model.matrix(~ 0 + gfac)
  colnames(design) <- lv
  contr <- makeContrasts(contrasts = paste0(make.names(treats), " - ", make.names(ctrl)),
                         levels = design)

  fit <- lmFit(y[keep_g, ], design)
  fit <- contrasts.fit(fit, contr)
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)

  batch_info[[ctrl]] <- data.frame(control = ctrl, n_treat = length(treats),
                                   n_genes_fit = sum(keep_g),
                                   resid_df = fit$df.residual[1],
                                   prior_df_median = median(fit$df.prior))

  for (k in seq_along(treats)) {
    tr <- treats[k]
    res_fc[, tr] <- group_mean(logm, tr) - group_mean(logm, ctrl)
    pair_expr <- (group_mean(tpm, tr) >= MIN_TPM) | (group_mean(tpm, ctrl) >= MIN_TPM)
    fit_genes <- rownames(fit)
    use <- fit_genes[pair_expr[fit_genes]]
    p <- fit$p.value[use, k]
    res_p[use, tr] <- p
    res_t[use, tr] <- fit$t[use, k]
    res_q[use, tr] <- p.adjust(p, method = "BH")
  }
  cat(sprintf("完成對照組 %-12s：%2d 個處理組，%d 基因擬合\n", ctrl, length(treats), sum(keep_g)))
}

write_mat <- function(m, name) {
  path <- file.path(OUT_DIR, sprintf("ITCM_%s_%s.txt", name, TAG))
  out <- data.frame(gene_id = rownames(m), signif(m, 6), check.names = FALSE)
  fwrite(out, path, sep = "\t", na = "nan", quote = FALSE)
  cat(sprintf("寫出 %s\n", path))
}
write_mat(res_fc, "log2FC")
write_mat(res_p,  "Pvalue")
write_mat(res_q,  "FDR")
write_mat(res_t,  "modT")

bi <- do.call(rbind, batch_info)
fwrite(bi, file.path(OUT_DIR, sprintf("batch_summary_%s.txt", TAG)), sep = "\t")
if (NORM == "mor") {
  fwrite(data.frame(sample = names(size_factor), group = group_of, size_factor = signif(size_factor, 6)),
         file.path(OUT_DIR, sprintf("size_factors_%s.txt", TAG)), sep = "\t")
}
print(bi, row.names = FALSE)
