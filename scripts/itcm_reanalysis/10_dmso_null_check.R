# DMSO 對 DMSO 的陰性對照檢驗（2026-11-25）
#
# 執行（在專案根目錄）：
#   Rscript scripts/10_dmso_null_check.R
#
# 目的
#   資料中 S2 批有兩組 DMSO：S2SDMSO 與 S2Sp_3SDMSO（各 3 重複）。兩組都只加溶劑，
#   理論上不應該有差異基因。用和 v4 完全相同的流程（總和 1e6、log2(TPM+1)、cyclic loess、
#   limma-trend robust）比較這兩組 DMSO：
#     - 如果 limma 找到大量「顯著」基因，代表組層級的技術差異會被 v4 當成藥效
#     - 再和 v4 中一般藥物的顯著基因數比較，看 DMSO 對 DMSO 的「效果」有多大
#   另外用 v5 的做法（和同批其他組比較的穩健 z）計算每個 DMSO 組自己的 z，
#   看 DMSO 在 v5 中是否像一般「無效」組。
#
# 擬合範圍：兩個 DMSO 所屬的兩批全部組（S2SDMSO 批 24 組 + S2Sp_3SDMSO 批 35 組），
#   和 v4 一樣用整批估計變異數；cyclic loess 也對這 59 組一起做。
#
# 輸出：results/qc/dmso_null_check.txt

suppressPackageStartupMessages({ library(limma); library(data.table) })
MIN_TPM <- 1
D1 <- "S2SDMSO"; D2 <- "S2Sp_3SDMSO"

expr_dt <- fread("data/expression matrix.txt", sep = "\t", header = TRUE, data.table = FALSE)
expr <- as.matrix(expr_dt[, -1]); rownames(expr) <- expr_dt[[1]]
group_of <- sub("_[0-9]+$", "", colnames(expr))
pairs <- fread("data/test_control_id.txt", sep = "\t", header = FALSE,
               col.names = c("treat", "ctrl"), data.table = FALSE)

grps <- c(D1, D2, pairs$treat[pairs$ctrl %in% c(D1, D2)])
s <- group_of %in% grps
tpm <- sweep(expr, 2, colSums(expr), "/") * 1e6
gm <- sapply(grps, function(g) rowMeans(tpm[, group_of == g, drop = FALSE]))
keep <- apply(gm >= MIN_TPM, 1, any)
y <- log2(tpm[keep, s] + 1)
y <- normalizeCyclicLoess(y, method = "fast", iterations = 3)
gf <- factor(group_of[s], levels = grps); lv <- make.names(grps); levels(gf) <- lv
design <- model.matrix(~ 0 + gf); colnames(design) <- lv

fit <- lmFit(y, design)
fit2 <- eBayes(contrasts.fit(fit, makeContrasts(contrasts = paste(make.names(D1), "-", make.names(D2)),
                                                levels = design)), trend = TRUE, robust = TRUE)
tpm_n <- pmax(2^y - 1, 0)
gmean <- function(g) rowMeans(tpm_n[, group_of[s] == g, drop = FALSE])
use <- (gmean(D1) >= MIN_TPM) | (gmean(D2) >= MIN_TPM)
p <- fit2$p.value[use, 1]; q <- p.adjust(p, "BH"); lfc <- fit2$coefficients[use, 1]

n05 <- sum(q < 0.05); n01 <- sum(q < 0.01)
n_fc1 <- sum(q < 0.05 & abs(lfc) > 1); n_fc585 <- sum(q < 0.05 & abs(lfc) > 0.585)
cat(sprintf("DMSO vs DMSO（limma，v4 流程）：檢定 %d 基因；FDR<0.05：%d（%.1f%%）；FDR<0.01：%d；",
            sum(use), n05, 100 * n05 / sum(use), n01))
cat(sprintf("FDR<0.05 且 |log2FC|>0.585：%d；且 |log2FC|>1：%d；|modT| 中位數 %.2f\n",
            n_fc585, n_fc1, median(abs(fit2$t[use, 1]))))

# v4 一般藥物的顯著基因數，作為比較基準
q4 <- fread("results/v4_limma_loess/ITCM_FDR_v4_limma_loess.txt", data.table = FALSE)
fc4 <- fread("results/v4_limma_loess/ITCM_log2FC_v4_limma_loess.txt", data.table = FALSE)
n4 <- colSums(q4[, -1] < 0.05, na.rm = TRUE)
n4_585 <- colSums(q4[, -1] < 0.05 & abs(fc4[, -1]) > 0.585, na.rm = TRUE)
cat(sprintf("v4 藥物 FDR<0.05 基因數：中位數 %.0f；DMSO 對 DMSO 的 %d 個排在第 %.0f 百分位\n",
            median(n4), n05, 100 * mean(n4 < n05)))
cat(sprintf("v4 藥物 FDR<0.05 且 |log2FC|>0.585：中位數 %.0f；DMSO 對 DMSO 的 %d 個排在第 %.0f 百分位\n",
            median(n4_585), n_fc585, 100 * mean(n4_585 < n_fc585)))

# v5 方式：每個 DMSO 組和自己批次其他組比較（與 08 相同公式）
v5_rows <- list()
for (d in c(D1, D2)) {
  g2 <- c(d, pairs$treat[pairs$ctrl == d]); s2 <- group_of %in% g2
  gm2 <- sapply(g2, function(g) rowMeans(tpm[, group_of == g, drop = FALSE]))
  k2 <- apply(gm2 >= MIN_TPM, 1, any)
  X <- normalizeCyclicLoess(log2(tpm[k2, s2] + 1), method = "fast", iterations = 3)
  gX <- group_of[s2]
  M <- sapply(g2, function(g) rowMeans(X[, gX == g, drop = FALSE]))
  S2 <- rowMeans(sapply(g2, function(g) apply(X[, gX == g, drop = FALSE], 1, var)))
  Tn <- pmax(2^X - 1, 0); Mt <- sapply(g2, function(g) rowMeans(Tn[, gX == g, drop = FALSE]))
  oth <- setdiff(g2, d); R <- M[, oth]
  ref <- apply(R, 1, median); scl <- pmax(1.4826 * apply(abs(R - ref), 1, median), sqrt(S2 / 3))
  z <- (M[, d] - ref) / scl; pz <- 2 * pt(-abs(z), df = length(oth) - 1)
  u <- (Mt[, d] >= MIN_TPM) | (apply(Mt[, oth], 1, median) >= MIN_TPM)
  qz <- p.adjust(pz[u], "BH")
  v5_rows[[d]] <- data.frame(dmso = d, n_groups_batch = length(g2), n_tested = sum(u),
                             v5_nFDR05 = sum(qz < 0.05), v5_median_abs_z = round(median(abs(z[u])), 3))
  cat(sprintf("v5 方式：%s 和同批 %d 組比較，FDR<0.05：%d；|z| 中位數 %.2f\n",
              d, length(oth), sum(qz < 0.05), median(abs(z[u]))))
}

out <- data.frame(test = "S2SDMSO_vs_S2Sp_3SDMSO_limma_v4pipeline", n_tested = sum(use),
                  nFDR05 = n05, nFDR01 = n01, nFDR05_FC0.585 = n_fc585, nFDR05_FC1 = n_fc1,
                  median_abs_modT = round(median(abs(fit2$t[use, 1])), 3),
                  v4_drug_nFDR05_median = median(n4),
                  pct_rank_among_v4_drugs = round(100 * mean(n4 < n05), 1))
dir.create("results/qc", showWarnings = FALSE, recursive = TRUE)
fwrite(out, "results/qc/dmso_null_check.txt", sep = "\t")
fwrite(do.call(rbind, v5_rows), "results/qc/dmso_null_check.txt", sep = "\t", append = TRUE, col.names = TRUE)
cat("寫出 results/qc/dmso_null_check.txt\n")
