# ITCM MCF7 v5：以同批次其他藥物為參考的穩健 z 分數（2026-11-25）
#
# 執行（在專案根目錄）：
#   Rscript scripts/08_v5_robust_z.R batch   -> results/v5_robust_z/        （建議）
#   Rscript scripts/08_v5_robust_z.R sub     -> results/v5b_robust_z_sub/   （子群參考，對照用）
# Windows：
#   Rscript scripts/08_v5_robust_z.R batch
#
# 為什麼要 v5（詳見 docs 第 12 節）
#   07_batch_structure.py 發現：組平均之間的變異約是重複雜訊的 4.6 倍（各批 2.7–11 倍），
#   批次內還有和編號連續有關的子群。limma（v2–v4）只用組內重複的變異當雜訊，
#   組層級的技術差異都會變成「顯著」；共用的 DMSO 組本身的偏差也會進入同批所有比較。
#   公開資料沒有培養盤、日期等批次資訊，無法放進模型，所以改用資料本身估計組層級雜訊。
#
# 方法
#   1. 前處理與 v4 完全相同：每樣本縮放成總和 1e6（FPKM 轉 TPM）、log2(TPM+1)、
#      每個對照組批次分開做 cyclic loess（只對批次中至少一組平均 TPM >= 1 的基因）。
#   2. 每批計算各組平均（3 重複）與合併組內變異 s2。
#   3. 對每個藥物 k（每個基因）：
#        參考值 ref = 參考組平均的中位數（參考組 = 同批次其他所有組，含 DMSO；不含 k 自己）
#        尺度 scale = max(1.4826 × MAD(參考組平均), sqrt(s2 / 3))
#                     MAD 反映「一般藥物之間」的組層級變異；下限是重複雜訊造成的組平均誤差
#        log2FC_v5 = 組平均_k − ref
#        z = log2FC_v5 / scale
#        p = 2 × P(T > |z|)，T ~ t 分佈，自由度 = 參考組數 − 1
#        FDR：每個藥物分開做 BH，只納入「藥物組平均或參考組平均中位數 TPM >= 1」的基因
#   4. sub 模式：參考組改成「同批次、同子群」的其他組。子群由樣本 PCA（PC1–PC2）的
#      k-means（k=2）決定，組依多數重複歸屬。若該子群（含 k）少於 MIN_SUB_GROUPS 組，
#      退回整批參考。輸出 reference_info 會記錄每個藥物實際用的參考。
#
# 假設與限制
#   - 假設同批次大多數藥物對大多數基因沒有效果（與 CMap/L1000 以整盤為參考的概念相同）。
#     如果同批多數藥物有相同的真實效應，這個效應會被當成參考而扣掉。
#   - DMSO 組只是參考組之一；v5 不再回答「和 DMSO 比較」，而是「和同批一般藥物比較」。
#   - p 值用 t 近似，MAD 在參考組約 23–34 組時估計穩定，但仍是近似；排序（z）比 p 值可靠。
#
# 輸出（第一欄 gene_id，之後 496 欄處理組代號，順序同 test_control_id.txt）
#   ITCM_log2FC_<tag>.txt  ITCM_z_<tag>.txt  ITCM_Pvalue_<tag>.txt  ITCM_FDR_<tag>.txt
#   reference_info_<tag>.txt  每個藥物的參考模式、參考組數、子群

suppressPackageStartupMessages({
  library(limma)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args) >= 1) args[1] else "batch"
if (!MODE %in% c("batch", "sub")) stop("參數必須是 batch 或 sub")
TAG     <- c(batch = "v5_robust_z", sub = "v5b_robust_z_sub")[[MODE]]
OUT_DIR <- file.path("results", TAG)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

EXPR_FILE <- "data/expression matrix.txt"
PAIR_FILE <- "data/test_control_id.txt"
MIN_TPM   <- 1
MIN_SUB_GROUPS <- 8      # sub 模式：子群至少要有幾組（含藥物本身）才用子群參考

expr_dt <- fread(EXPR_FILE, sep = "\t", header = TRUE, data.table = FALSE)
genes <- expr_dt[[1]]
expr <- as.matrix(expr_dt[, -1]); rownames(expr) <- genes
group_of <- sub("_[0-9]+$", "", colnames(expr))
pairs <- fread(PAIR_FILE, sep = "\t", header = FALSE, col.names = c("treat", "ctrl"),
               data.table = FALSE)
cat(sprintf("讀入 %d 基因 x %d 樣本，模式：%s\n", nrow(expr), ncol(expr), MODE))

# ---- 前處理（與 02_limma.R loess 相同）----
tpm  <- sweep(expr, 2, colSums(expr), "/") * 1e6
logm <- log2(tpm + 1)
for (ctrl in unique(pairs$ctrl)) {
  grps <- c(ctrl, pairs$treat[pairs$ctrl == ctrl])
  s <- group_of %in% grps
  gm <- sapply(grps, function(g) rowMeans(tpm[, group_of == g, drop = FALSE]))
  keep <- apply(gm >= MIN_TPM, 1, any)
  logm[keep, s] <- normalizeCyclicLoess(logm[keep, s], method = "fast", iterations = 3)
}
tpm <- pmax(2^logm - 1, 0)

# matrixStats 可大幅加速（install.packages("matrixStats")）；沒有安裝時改用 apply（約慢 10 倍）
if (requireNamespace("matrixStats", quietly = TRUE)) {
  rowMedians <- function(m) matrixStats::rowMedians(m)
  rowVar     <- function(m) matrixStats::rowVars(m)
} else {
  rowMedians <- function(m) apply(m, 1, median)
  rowVar     <- function(m) apply(m, 1, var)
}
n_g <- nrow(expr); n_c <- nrow(pairs)
res_fc <- res_z <- res_p <- res_q <- matrix(NaN, n_g, n_c, dimnames = list(genes, pairs$treat))
ref_info <- list()

for (ctrl in unique(pairs$ctrl)) {
  treats <- pairs$treat[pairs$ctrl == ctrl]
  grps   <- c(ctrl, treats)
  s      <- group_of %in% grps
  gm_tpm <- sapply(grps, function(g) rowMeans(tpm[, group_of == g, drop = FALSE]))
  keep   <- apply(gm_tpm >= MIN_TPM, 1, any)
  X      <- logm[keep, s, drop = FALSE]
  gX     <- group_of[s]
  M      <- sapply(grps, function(g) rowMeans(X[, gX == g, drop = FALSE]))
  S2     <- rowMeans(sapply(grps, function(g) rowVar(X[, gX == g, drop = FALSE])))
  Mtpm   <- gm_tpm[keep, , drop = FALSE]

  # 子群（sub 模式才用；batch 模式也記錄以便比較）
  Z <- X - rowMeans(X)
  sv <- svd(Z, nu = 0, nv = 2)
  pcs <- sweep(sv$v, 2, sv$d[1:2], "*")
  set.seed(1)
  km <- kmeans(pcs, centers = 2, nstart = 10)$cluster
  sub_of <- sapply(grps, function(g) if (mean(km[gX == g]) >= 1.5) 2L else 1L)  # 多數重複所屬的群

  for (k in treats) {
    others <- setdiff(grps, k)
    mode_used <- "batch"
    if (MODE == "sub") {
      same <- grps[sub_of == sub_of[k]]
      if (length(same) >= MIN_SUB_GROUPS) {
        others <- setdiff(same, k); mode_used <- "subcluster"
      }
    }
    R    <- M[, others, drop = FALSE]
    ref  <- rowMedians(R)
    mad  <- 1.4826 * rowMedians(abs(R - ref))
    scl  <- pmax(mad, sqrt(S2 / 3))
    lfc  <- M[, k] - ref
    z    <- lfc / scl
    p    <- 2 * pt(-abs(z), df = length(others) - 1)
    ref_tpm <- rowMedians(Mtpm[, others, drop = FALSE])
    use  <- (Mtpm[, k] >= MIN_TPM) | (ref_tpm >= MIN_TPM)
    gk   <- rownames(M)
    res_fc[gk, k] <- lfc
    res_z[gk[use], k] <- z[use]
    res_p[gk[use], k] <- p[use]
    res_q[gk[use], k] <- p.adjust(p[use], method = "BH")
    ref_info[[k]] <- data.frame(treat = k, control = ctrl, mode = mode_used,
                                n_ref_groups = length(others),
                                subcluster = sub_of[k],
                                subcluster_size = sum(sub_of == sub_of[k]),
                                control_in_ref = ctrl %in% others,
                                n_tested = sum(use))
  }
  cat(sprintf("完成 %-12s：%2d 個處理組，%d 基因\n", ctrl, length(treats), sum(keep)))
}

# 低表現基因（批次中沒有任何一組 >= 1 TPM）：log2FC 仍用全部組平均的 LOO 中位數計算，以便和 v4 一樣每格都有值
for (ctrl in unique(pairs$ctrl)) {
  treats <- pairs$treat[pairs$ctrl == ctrl]; grps <- c(ctrl, treats)
  miss <- rownames(res_fc)[is.nan(res_fc[, treats[1]])]
  if (length(miss) == 0) next
  Ml <- sapply(grps, function(g) rowMeans(logm[miss, group_of == g, drop = FALSE]))
  if (is.null(dim(Ml))) Ml <- matrix(Ml, nrow = 1, dimnames = list(miss, grps))
  for (k in treats) res_fc[miss, k] <- Ml[, k] - rowMedians(Ml[, setdiff(grps, k), drop = FALSE])
}

write_mat <- function(m, name) {
  path <- file.path(OUT_DIR, sprintf("ITCM_%s_%s.txt", name, TAG))
  fwrite(data.frame(gene_id = rownames(m), signif(m, 6), check.names = FALSE),
         path, sep = "\t", na = "nan", quote = FALSE)
  cat(sprintf("寫出 %s\n", path))
}
write_mat(res_fc, "log2FC"); write_mat(res_z, "z")
write_mat(res_p, "Pvalue");  write_mat(res_q, "FDR")
ri <- do.call(rbind, ref_info)
fwrite(ri, file.path(OUT_DIR, sprintf("reference_info_%s.txt", TAG)), sep = "\t")
cat(sprintf("參考模式：%s\n", paste(names(table(ri$mode)), table(ri$mode), collapse = "，")))
nsig <- colSums(res_q < 0.05, na.rm = TRUE)
ndeg <- colSums(res_q < 0.05 & abs(res_fc) > 1, na.rm = TRUE)
cat(sprintf("FDR<0.05 基因數：中位數 %.1f，0 個的藥物 %d；FDR<0.05 且 |log2FC|>1：中位數 %.1f\n",
            median(nsig), sum(nsig == 0), median(ndeg)))
