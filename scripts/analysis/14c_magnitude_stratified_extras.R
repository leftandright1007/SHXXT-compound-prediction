# ==============================================================================
#   方法與14/14b一致（顯著門檻、dedup、empirical p=(r+1)/(N+1)、N=10000、seed=20261020）。
# ------------------------------------------------------------------------------
# (1) magnitude_spearman：強度版，預測值 vs 實測log2FC 的 rank-based 相關（Spearman），
#     raw/residual/platecenter 三版，非分層隨機對照。
# (2) threshold_zero_sum：成分 |log2FC| < log2(1.5) 設為0再加總（FC、FC+FDR兩種門檻），
#     sign(sum) 與 sign(mean) 等價（同一正常數縮放不影響符號），故沿用14號的
#     perm_null_vectorized／haldane_or 架構。
# (3) stratified_extras：把(1)的Spearman與(2)的FC/FC+FDR兩種門檻也補上「同批次分層」
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(tidyr) })

od <- outdir("14_permutation_excl_residual")  # 與14/14號共用輸出資料夾
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"),
                  show_col_types = FALSE)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_fdr_path  <- "data/ITCM/ITCM_fdr.txt"
meta_xlsx_path <- "data/ITCM/metadata.xlsx"

N_PERM <- 10000
set.seed(20261020)

# ---- 讀資料（與14/14號相同） ------------------------------------------------
L_dt <- fread(itcm_log2_path); F_dt <- fread(itcm_fdr_path)
meta <- read_excel(meta_xlsx_path, sheet = "Sheet1")
L_mat <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_mat) <- L_dt$gene_id
F_mat <- as.matrix(F_dt[, -1, with = FALSE]); rownames(F_mat) <- F_dt$gene_id
allc <- colnames(L_mat)
plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
byplate_full <- split(allc, plate[allc])
LFC <- log2(1.5)

orig <- list(
  Rhubarb  = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"),
  Coptis   = c("S17S8","S6S16","S3S27"),
  skullcap = c("S1","S2S16","S8S25","S5S10","S4S14")
)
# 對應 python common.py 的 mapping()：只要求 itcm_treat_col 非NA，不額外濾 matched_by
m <- map10 %>% filter(!is.na(itcm_treat_col))
cc_herb <- function(h) m %>% filter(herb == h) %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col)
own <- setNames(lapply(names(orig), function(h) union(cc_herb(h), orig[[h]])), names(orig))
allown <- Reduce(union, own)
all23 <- m %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col)

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

# ---- 三種ITCM版本 -----------------------------------------------------------
version_L <- function(mode) {
  if (mode == "raw") return(L_mat)
  if (mode == "residual") return(sweep(L_mat, 1, rowMeans(L_mat, na.rm = TRUE), "-"))
  if (mode == "platecenter") {
    Lp <- L_mat
    for (cs in byplate_full) Lp[, cs] <- sweep(L_mat[, cs, drop = FALSE], 1,
                                               rowMeans(L_mat[, cs, drop = FALSE], na.rm = TRUE), "-")
    return(Lp)
  }
  stop("未知mode")
}

# ---- 取sig基因、兩種obs版本（sign 與 標準化rank） ---------------------------
sig_prep <- function(trt, L) {
  de <- de_all[["excl"]][[paste0("231_new|", trt)]] %>% dedup_by_symbol()
  g <- intersect(de$symbol, rownames(L))
  de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  lfc <- de$log2FoldChange[sig]
  y <- rank(lfc); y <- (y - mean(y)) / sd(y)
  list(g = g[sig], obs_sign = sign(lfc), obs_rank = y, X = L[g[sig], , drop = FALSE])
}

# ---- 向量化：由指定的 k x n_perm 成分名稱矩陣算出全部n_perm個預測向量 ----------
pred_all_from_idx <- function(X, idx_mat, w = NULL) {
  k <- nrow(idx_mat); n_perm <- ncol(idx_mat)
  wk <- if (is.null(w)) rep(1, k) else w
  weight_mat <- if (is.null(w)) matrix(1, k, n_perm) else replicate(n_perm, sample(wk))
  row_pos <- match(idx_mat, colnames(X)); col_idx <- rep(seq_len(n_perm), each = k)
  W_all <- matrix(0, nrow = ncol(X), ncol = n_perm)
  W_all[cbind(as.vector(row_pos), col_idx)] <- as.vector(weight_mat) / sum(wk)
  X %*% W_all
}
pred_all_random <- function(X, pool, k, n_perm, w = NULL) {
  idx_mat <- matrix(replicate(n_perm, sample(pool, k)), nrow = k, ncol = n_perm)
  pred_all_from_idx(X, idx_mat, w = w)
}
strat_idx_mat <- function(cols, pool, byplate_pool, n_perm) {
  k <- length(cols)
  idx_mat <- matrix(NA_character_, nrow = k, ncol = n_perm)
  cand_list <- lapply(cols, function(c0) {
    cand <- byplate_pool[[ plate[[c0]] ]]
    if (is.null(cand) || length(cand) == 0) pool else cand
  })
  for (j in seq_len(n_perm)) {
    used <- character(0)
    for (i in seq_len(k)) {
      cand <- setdiff(cand_list[[i]], used)
      if (length(cand) == 0) cand <- setdiff(pool, used)
      pick <- if (length(cand) == 1) cand else sample(cand, 1)
      used <- c(used, pick); idx_mat[i, j] <- pick
    }
  }
  idx_mat
}
haldane_or <- function(obs, pred) {
  ok <- is.finite(pred) & pred != 0
  o <- obs[ok]; p <- sign(pred[ok])
  a <- sum(o > 0 & p > 0); b <- sum(o > 0 & p < 0); c_ <- sum(o < 0 & p > 0); d <- sum(o < 0 & p < 0)
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}
or_colwise <- function(obs, Pred_all) {
  Up <- Pred_all > 0; Dn <- Pred_all < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}
rho_colwise <- function(Pred_all, y) {
  apply(Pred_all, 2, function(col) {
    r <- rank(col); r <- (r - mean(r)) / sd(r); mean(r * y)
  })
}

tests7 <- list(
  list(herb = "Coptis",   name = "Berberine",       cols = c("S17S8"),           ex = own$Coptis),
  list(herb = "Coptis",   name = "黃連3成分平均",     cols = cc_herb("Coptis"),    ex = own$Coptis),
  list(herb = "skullcap", name = "Luteolin",         cols = c("S5S10"),           ex = own$skullcap),
  list(herb = "skullcap", name = "Baicalin",         cols = c("S1"),              ex = own$skullcap),
  list(herb = "skullcap", name = "黃芩10成分平均",     cols = cc_herb("skullcap"), ex = own$skullcap),
  list(herb = "Rhubarb",  name = "大黃10成分平均",     cols = cc_herb("Rhubarb"),  ex = own$Rhubarb),
  list(herb = "SHXXT",    name = "23成分等權重",       cols = all23,               ex = allown)
)
# 以便與python版csv直接合併比對（predictor欄位需逐字相符）
tests4 <- list(
  list(herb = "Coptis",   name = "黃連3成分",   cols = cc_herb("Coptis"),   ex = own$Coptis),
  list(herb = "skullcap", name = "黃芩10成分",  cols = cc_herb("skullcap"), ex = own$skullcap),
  list(herb = "Rhubarb",  name = "大黃10成分",  cols = cc_herb("Rhubarb"),  ex = own$Rhubarb),
  list(herb = "SHXXT",    name = "23成分等權重", cols = all23,              ex = allown)
)

# 2:1:1 配方比例權重（與14b的wA定義一致：ratio/同藥材成分數）
ratio211 <- c(Rhubarb = 0.5, Coptis = 0.25, skullcap = 0.25)
wA_list <- list()
for (h in names(ratio211)) {
  sub <- m %>% filter(herb == h) %>% distinct(itcm_treat_col)
  for (c1 in sub$itcm_treat_col) wA_list[[c1]] <- (if (is.null(wA_list[[c1]])) 0 else wA_list[[c1]]) +
    unname(ratio211[h]) / nrow(sub)
}
wA <- unlist(wA_list)

# ==============================================================================
# (1) magnitude_spearman
# ==============================================================================
message("==== (1) magnitude_spearman ====")
rows1 <- list()
for (MODE in c("raw", "residual", "platecenter")) {
  L <- version_L(MODE)
  for (t in tests7) {
    sp <- sig_prep(t$herb, L); y <- sp$obs_rank; X <- sp$X
    pred_real <- rowMeans(X[, t$cols, drop = FALSE])
    r_real <- rank(pred_real); r_real <- (r_real - mean(r_real)) / sd(r_real)
    obs_stat <- mean(r_real * y)
    pool <- setdiff(allc, t$ex)
    Pred_all <- pred_all_random(X, pool, length(t$cols), N_PERM)
    null <- rho_colwise(Pred_all, y)
    rows1[[length(rows1) + 1]] <- tibble(
      mode = MODE, target = t$herb, predictor = t$name, k = length(t$cols), n_sigDE = length(y),
      spearman = round(obs_stat, 3), null_median = round(median(null), 3),
      empirical_p = round((sum(null >= obs_stat) + 1) / (N_PERM + 1), 4),
      lower_p = round((sum(null <= obs_stat) + 1) / (N_PERM + 1), 4))
  }
  message("  mode=", MODE, " 完成")
}
write_csv(bind_rows(rows1), file.path(od, "magnitude_spearman_excl.csv"))

# ==============================================================================
# (2) threshold_zero_sum（只raw/residual，FC與FC+FDR兩種門檻）
# ==============================================================================
message("==== (2) threshold_zero_sum ====")
# threshold_zero_sum.py 的 tests 不含 Baicalin，且多成分名稱不帶「平均」二字
tests_thr <- list(
  list(herb = "Coptis",   name = "Berberine",    cols = c("S17S8"),          ex = own$Coptis,   w = NULL),
  list(herb = "Coptis",   name = "黃連3成分",     cols = cc_herb("Coptis"),   ex = own$Coptis,   w = NULL),
  list(herb = "skullcap", name = "Luteolin",      cols = c("S5S10"),          ex = own$skullcap, w = NULL),
  list(herb = "skullcap", name = "黃芩10成分",    cols = cc_herb("skullcap"), ex = own$skullcap, w = NULL),
  list(herb = "Rhubarb",  name = "大黃10成分",    cols = cc_herb("Rhubarb"),  ex = own$Rhubarb,  w = NULL),
  list(herb = "SHXXT",    name = "23成分等權重",  cols = all23,               ex = allown,       w = NULL),
  list(herb = "SHXXT",    name = "23成分 2:1:1",  cols = names(wA),           ex = allown,       w = unname(wA))
)
rows2 <- list()
for (MODE in c("raw", "residual")) {
  L0 <- if (MODE == "raw") L_mat else sweep(L_mat, 1, rowMeans(L_mat, na.rm = TRUE), "-")
  for (VAR in c("FC", "FC+FDR")) {
    Z <- L0
    mask <- abs(L0) < LFC
    if (VAR == "FC+FDR") mask <- mask | (F_mat[rownames(L0), colnames(L0)] >= 0.05)
    Z[mask] <- 0
    for (t in tests_thr) {
      w <- if (!is.null(t$w)) t$w else NULL
      sp <- sig_prep(t$herb, Z); obs <- sp$obs_sign; X <- sp$X
      pred_real <- if (is.null(w)) rowMeans(X[, t$cols, drop = FALSE]) else
        as.numeric(X[, t$cols, drop = FALSE] %*% w) / sum(w)
      ok <- pred_real != 0
      coverage <- mean(ok)
      concordance <- if (any(ok)) mean(obs[ok] == sign(pred_real[ok])) else NA_real_
      hreal <- haldane_or(obs, pred_real)
      pool <- setdiff(allc, t$ex)
      Pred_all <- pred_all_random(X, pool, length(t$cols), N_PERM, w = w)
      null <- or_colwise(obs, Pred_all)
      rows2[[length(rows2) + 1]] <- tibble(
        mode = MODE, threshold = VAR, target = t$herb, predictor = t$name, k = length(t$cols),
        n_sigDE = length(obs), coverage = round(coverage, 3), concordance = round(concordance, 3),
        OR = round(hreal, 3), null_median = round(median(null), 3),
        empirical_p = round((sum(null >= hreal) + 1) / (N_PERM + 1), 4))
    }
  }
  message("  mode=", MODE, " 完成")
}
write_csv(bind_rows(rows2), file.path(od, "threshold_zero_sum_excl.csv"))

# ==============================================================================
# (3) stratified_extras：Spearman + zero1.5(FC / FC+FDR) 的「同批次分層」虛無對照
#     （只對多成分組合的4個測試；單成分沒有分層意義）
# ==============================================================================
message("==== (3) stratified_extras ====")
rows3 <- list()
for (MODE in c("raw", "residual", "platecenter")) {
  L <- version_L(MODE)
  Z_fc  <- { Zx <- L; Zx[abs(L) < LFC] <- 0; Zx }
  Z_fcfdr <- { Zx <- Z_fc; Zx[F_mat[rownames(L), colnames(L)] >= 0.05] <- 0; Zx }
  variants <- list(spearman = L, zero1.5_FC = Z_fc, `zero1.5_FC+FDR` = Z_fcfdr)

  for (t in tests4) {
    sp_rank <- sig_prep(t$herb, L)   # 只用來取 g/sig 與 rank化的y（跨variant共用同一組基因）
    g <- sp_rank$g; y <- sp_rank$obs_rank; obs <- sp_rank$obs_sign
    pool <- setdiff(allc, t$ex)
    byplate_pool <- split(pool, plate[pool])

    for (vn in names(variants)) {
      M <- variants[[vn]]
      X <- M[g, , drop = FALSE]
      if (vn == "spearman") {
        pred_real <- rowMeans(X[, t$cols, drop = FALSE])
        r_real <- rank(pred_real); r_real <- (r_real - mean(r_real)) / sd(r_real)
        ob <- mean(r_real * y)
        idx_mat <- strat_idx_mat(t$cols, pool, byplate_pool, N_PERM)
        Pred_all <- pred_all_from_idx(X, idx_mat)
        null <- rho_colwise(Pred_all, y)
      } else {
        pred_real <- rowMeans(X[, t$cols, drop = FALSE])
        ob <- haldane_or(obs, pred_real)
        idx_mat <- strat_idx_mat(t$cols, pool, byplate_pool, N_PERM)
        Pred_all <- pred_all_from_idx(X, idx_mat)
        null <- or_colwise(obs, Pred_all)
      }
      rows3[[length(rows3) + 1]] <- tibble(
        mode = MODE, metric = vn, target = t$herb, predictor = t$name, k = length(t$cols),
        stat = round(ob, 3), null_median = round(median(null), 3),
        strat_empirical_p = round((sum(null >= ob) + 1) / (N_PERM + 1), 4))
    }
  }
  message("  mode=", MODE, " 完成")
}
write_csv(bind_rows(rows3), file.path(od, "stratified_extras_excl.csv"))

message("\n==== 14c 全部完成（magnitude_spearman / threshold_zero_sum / stratified_extras） ====")
