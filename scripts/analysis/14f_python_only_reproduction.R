# ==============================================================================
#   (1) common_axis_k_curve：隨機 k 個成分（k=1,3,10,23,100）平均的 OR 中位數，與 496 成分平均；
#       另算扣共通反應後 k=10。excl 版；每個 k 抽 400 次（與 python 相同）；另加 5/95 百分位供作圖。
#   (2) rhubarb_residual_lower_tail：大黃 10 成分平均在扣共通反應後 OR<1 是否顯著
#       （下尾 p＝隨機 OR ≤ 真實 OR 的比例）；all/excl × 分層/不分層，10,000 次。
#       另補原始與批次中心化兩版（python 只有 residual）。
#   (3) platecenter_per_compound_and_palmatine：原始與批次中心化下三味藥逐成分 Haldane OR（excl），
#       並補單一成分經驗 p（與 14b per_compound_or 同定義）；Palmatine 下尾 p 與同批相似度。
#   方法與14/14b一致（顯著門檻、dedup、Haldane OR、empirical p=(r+1)/(N+1)）。
#   最後與 python 版逐列比對，輸出 comparison_14f_*.csv。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(tidyr) })

od <- outdir("14_permutation_excl_residual")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"), show_col_types = FALSE)
py_dir <- "14_claudeai_原始交付/results"

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
meta_xlsx_path <- "data/ITCM/metadata.xlsx"
N_PERM <- 10000

L_dt <- fread(itcm_log2_path)
meta <- read_excel(meta_xlsx_path, sheet = "Sheet1")
L_mat <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_mat) <- L_dt$gene_id
allc <- colnames(L_mat)
plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
byplate_full <- split(allc, plate[allc])
L_res <- sweep(L_mat, 1, rowMeans(L_mat, na.rm = TRUE), "-")
L_pc <- L_mat
for (cs in byplate_full) L_pc[, cs] <- sweep(L_mat[, cs, drop = FALSE], 1, rowMeans(L_mat[, cs, drop = FALSE], na.rm = TRUE), "-")
versions <- list(raw = L_mat, residual = L_res, platecenter = L_pc)

orig <- list(
  Rhubarb  = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"),
  Coptis   = c("S17S8","S6S16","S3S27"),
  skullcap = c("S1","S2S16","S8S25","S5S10","S4S14")
)
m <- map10 %>% filter(!is.na(itcm_treat_col))
cc_herb <- function(h) unique(m$itcm_treat_col[m$herb == h])

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol), !is.na(stat)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}
prep <- function(ver, trt, L) {
  de <- de_all[[ver]][[paste0("231_new|", trt)]] %>% dedup_by_symbol()
  g <- intersect(de$symbol, rownames(L)); de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  list(obs = sign(de$log2FoldChange[sig]), X = L[g[sig], , drop = FALSE])
}
haldane_or <- function(obs, pred) {
  ok <- is.finite(pred) & pred != 0; o <- obs[ok]; p <- sign(pred[ok])
  ((sum(o > 0 & p > 0) + 0.5) * (sum(o < 0 & p < 0) + 0.5)) / ((sum(o > 0 & p < 0) + 0.5) * (sum(o < 0 & p > 0) + 0.5))
}
or_colwise <- function(obs, Pred_all) {
  Up <- Pred_all > 0; Dn <- Pred_all < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}
pred_all_from_idx <- function(X, idx_mat) {
  k <- nrow(idx_mat); n <- ncol(idx_mat)
  W <- matrix(0, nrow = ncol(X), ncol = n)
  W[cbind(match(as.vector(idx_mat), colnames(X)), rep(seq_len(n), each = k))] <- 1 / k
  X %*% W
}
strat_idx_mat <- function(cols, pool, byplate_pool, n_perm) {
  k <- length(cols); idx_mat <- matrix(NA_character_, nrow = k, ncol = n_perm)
  cand_list <- lapply(cols, function(c0) { cand <- byplate_pool[[ plate[[c0]] ]]; if (is.null(cand) || length(cand) == 0) pool else cand })
  for (j in seq_len(n_perm)) {
    used <- character(0)
    for (i in seq_len(k)) {
      cand <- setdiff(cand_list[[i]], used); if (length(cand) == 0) cand <- setdiff(pool, used)
      pick <- if (length(cand) == 1) cand else sample(cand, 1)
      used <- c(used, pick); idx_mat[i, j] <- pick
    }
  }
  idx_mat
}

# ==============================================================================
# (1) common_axis_k_curve
# ==============================================================================
message("==== (1) common_axis_k_curve ====")
set.seed(1)
KS <- c(1, 3, 10, 23, 100); NDRAW <- 400
rows1 <- list()
for (trt in c("Coptis", "skullcap", "Rhubarb", "SHXXT")) {
  pr <- prep("excl", trt, L_mat); obs <- pr$obs; X <- pr$X
  XR <- sweep(X, 1, rowMeans(X, na.rm = TRUE), "-")
  r <- tibble(target = trt, OR_496_average = round(haldane_or(obs, rowMeans(X, na.rm = TRUE)), 3))
  for (k in KS) {
    idx <- matrix(replicate(NDRAW, sample(allc, k)), nrow = k)
    v <- or_colwise(obs, pred_all_from_idx(X, idx))
    r[[paste0("median_k", k)]] <- round(median(v), 3)
    r[[paste0("p05_k", k)]] <- round(quantile(v, 0.05), 3); r[[paste0("p95_k", k)]] <- round(quantile(v, 0.95), 3)
  }
  idx <- matrix(replicate(NDRAW, sample(allc, 10)), nrow = 10)
  r[["median_k10_residual"]] <- round(median(or_colwise(obs, pred_all_from_idx(XR, idx))), 3)
  rows1[[length(rows1) + 1]] <- r
}
res1 <- bind_rows(rows1)
write_csv(res1, file.path(od, "common_axis_k_curve.csv"))

# ==============================================================================
# (2) rhubarb lower tail（residual 為 python 原版；另補 raw、platecenter）
# ==============================================================================
message("==== (2) rhubarb_lower_tail ====")
cc <- cc_herb("Rhubarb"); own <- union(cc, orig$Rhubarb); pool <- setdiff(allc, own)
byplate_pool <- split(pool, plate[pool])
set.seed(20261020); idx_plain <- matrix(replicate(N_PERM, sample(pool, length(cc))), nrow = length(cc))
set.seed(20261020); idx_strat <- strat_idx_mat(cc, pool, byplate_pool, N_PERM)
rows2 <- list()
for (MODE in names(versions)) for (ver in c("all", "excl")) {
  pr <- prep(ver, "Rhubarb", versions[[MODE]]); obs <- pr$obs; X <- pr$X
  h <- haldane_or(obs, rowMeans(X[, cc, drop = FALSE]))
  for (STRAT in c(FALSE, TRUE)) {
    nul <- or_colwise(obs, pred_all_from_idx(X, if (STRAT) idx_strat else idx_plain))
    rows2[[length(rows2) + 1]] <- tibble(mode = MODE, ver = ver, stratified_by_plate = STRAT, haldane_OR = round(h, 3),
      null_p5 = round(quantile(nul, 0.05), 3), null_median = round(median(nul), 3),
      lower_tail_p = (sum(nul <= h) + 1) / (N_PERM + 1))
  }
}
res2 <- bind_rows(rows2)
write_csv(res2, file.path(od, "rhubarb_lower_tail.csv"))

# ==============================================================================
# (3) 原始／批次中心化 逐成分 OR（excl）＋ Palmatine
# ==============================================================================
message("==== (3) platecenter per compound + palmatine ====")
batch_haldane_single <- function(obs, X, pool) {
  Xp <- X[, pool, drop = FALSE]; Up <- Xp > 0; Dn <- Xp < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}
rows3 <- list()
for (MODE in c("raw", "platecenter")) {
  D <- versions[[MODE]]
  for (herb in c("Coptis", "skullcap", "Rhubarb")) {
    pr <- prep("excl", herb, D); obs <- pr$obs; X <- pr$X
    hs <- batch_haldane_single(obs, X, allc)
    sub <- m %>% filter(herb == !!herb)
    pool_hs <- hs[setdiff(allc, union(unique(sub$itcm_treat_col), orig[[herb]]))]
    for (i in seq_len(nrow(sub))) {
      c1 <- sub$itcm_treat_col[i]
      rows3[[length(rows3) + 1]] <- tibble(data = MODE, herb = herb, compound = sub$compound[i], itcm_col = c1,
        haldane_OR_excl = round(unname(hs[c1]), 4),
        single_compound_empirical_p = round((sum(pool_hs >= hs[c1]) + 1) / (length(pool_hs) + 1), 4))
    }
  }
  pr <- prep("excl", "Coptis", D); obs <- pr$obs; X <- pr$X
  hs <- batch_haldane_single(obs, X, allc); pool <- hs[setdiff(allc, c("S17S8", "S6S16", "S3S27", "S9S16"))]
  rows3[[length(rows3) + 1]] <- tibble(data = MODE, herb = "Coptis", compound = "palmatine_lower_tail_p", itcm_col = "S6S16",
    haldane_OR_excl = round((sum(pool <= hs[["S6S16"]]) + 1) / (length(pool) + 1), 4), single_compound_empirical_p = NA_real_)
  same <- setdiff(allc[plate[allc] == plate[["S6S16"]]], "S6S16")
  rr <- vapply(same, function(c2) cor(D[, c2], D[, "S6S16"], method = "spearman", use = "complete.obs"), numeric(1))
  rows3[[length(rows3) + 1]] <- tibble(data = MODE, herb = "Coptis", compound = "palmatine_vs_S6_median_spearman", itcm_col = "S6S16",
    haldane_OR_excl = round(median(rr), 4), single_compound_empirical_p = NA_real_)
}
res3 <- bind_rows(rows3)
write_csv(res3, file.path(od, "platecenter_per_compound_and_palmatine.csv"))

# ==============================================================================
# 與 python 版比對
# ==============================================================================
message("==== 與 python 版比對 ====")
py1 <- read_csv(file.path(py_dir, "common_axis_k_curve.csv"), show_col_types = FALSE)
c1 <- res1 %>% select(names(py1)) %>% pivot_longer(-target, values_to = "R") %>%
  left_join(py1 %>% pivot_longer(-target, values_to = "Py"), by = c("target", "name")) %>% mutate(diff = R - Py)
write_csv(c1, file.path(od, "comparison_14f_k_curve.csv"))
cat("\n--- k 曲線（Monte Carlo，各 400 次）：最大|差| =", max(abs(c1$diff)), "；OR_496_average 最大|差| =",
    max(abs(c1$diff[c1$name == "OR_496_average"])), "\n"); print(as.data.frame(c1), digits = 3)

py2 <- read_csv(file.path(py_dir, "rhubarb_residual_lower_tail.csv"), show_col_types = FALSE)
c2 <- res2 %>% filter(mode == "residual") %>% select(-mode) %>%
  left_join(py2, by = c("ver", "stratified_by_plate"), suffix = c("_R", "_Py"))
write_csv(c2, file.path(od, "comparison_14f_rhubarb_lower_tail.csv"))
cat("\n--- 大黃下尾 p（residual）：\n"); print(as.data.frame(c2), digits = 4)

py3 <- read_csv(file.path(py_dir, "platecenter_per_compound_and_palmatine.csv"), show_col_types = FALSE)
c3 <- res3 %>% select(data, herb, compound, itcm_col, R = haldane_OR_excl) %>%
  full_join(py3 %>% rename(Py = haldane_OR_excl), by = c("data", "herb", "compound", "itcm_col")) %>% mutate(diff = R - Py)
write_csv(c3, file.path(od, "comparison_14f_per_compound_palmatine.csv"))
cat("\n--- 逐成分 OR／Palmatine（決定性）：列數", nrow(c3), "；僅R", sum(is.na(c3$Py)), "；僅Py", sum(is.na(c3$R)),
    "；最大|差| =", max(abs(c3$diff), na.rm = TRUE), "\n")
print(as.data.frame(c3 %>% filter(abs(diff) > 1e-3 | is.na(diff))))
message("\n==== 14f 全部完成 ====")
