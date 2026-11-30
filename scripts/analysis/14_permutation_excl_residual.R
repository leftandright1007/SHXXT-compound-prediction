# ==============================================================================
#   (1) 原始ITCM資料、(2) residual版（每基因減去496成分平均，扣掉「共通反應」）
#   兩種版本，各算：成分->單味藥(L1，含批次分層permutation)、成分->複方(L3)、
#   模式比較(M1-M5含單一成分經驗p)、單味藥->複方(layer2 Haldane OR)。
#   範圍限231（786-O因Mycoplasma污染不納入，與11/13號一致）。
#   效能：permutation一律用「稀疏權重矩陣 + 一次矩陣乘法」同時算完全部10,000次，
#   不逐次迴圈重算pred（批次分層抽樣例外，因需要逐次排除重複，但抽完後仍一次性
#   向量化算OR，詳見perm_null_vectorized）。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(tidyr) })

od <- outdir("14_permutation_excl_residual")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"),
                  show_col_types = FALSE)
c0 <- read_csv(file.path(outdir("08_prediction_modes"), "compound_content_pct_ccTCM.csv"),
              show_col_types = FALSE)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_fdr_path  <- "data/ITCM/ITCM_fdr.txt"
meta_xlsx_path <- "data/ITCM/metadata.xlsx"

N_PERM <- 10000
set.seed(20261020)

# ---- 讀資料 ---------------------------------------------------------------
L_dt <- fread(itcm_log2_path); F_dt <- fread(itcm_fdr_path)
meta <- read_excel(meta_xlsx_path, sheet = "Sheet1")

L_mat <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_mat) <- L_dt$gene_id
F_mat <- as.matrix(F_dt[, -1, with = FALSE]); rownames(F_mat) <- F_dt$gene_id

allc <- colnames(L_mat)
plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
name_lookup <- setNames(meta$`Name(ENG)`, meta$`Treat  Sample`)
n2c <- setNames(meta$`Treat  Sample`, meta$`Name(ENG)`)

if (!(length(allc) == 496 && all(allc %in% names(plate)))) {
  message("警告：ITCM compound欄位數非496或與metadata不完全對應，實際數：", length(allc),
          "；與Python版(496)可能不一致，需人工核對。")
}

nsig <- colSums(F_mat[, allc] < 0.05, na.rm = TRUE)

orig <- list(
  Rhubarb  = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"),
  Coptis   = c("S17S8","S6S16","S3S27"),
  skullcap = c("S1","S2S16","S8S25","S5S10","S4S14")
)

cont <- map10 %>% filter(!is.na(itcm_treat_col)) %>%
  distinct(itcm_treat_col, .keep_all = TRUE) %>%
  { setNames(.$content_mid_pct, .$itcm_treat_col) }

cont_orig <- {
  v <- setNames(c0$content_mid_pct, n2c[c0$compound])
  v[!is.na(names(v)) & !is.na(v)]
}

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

prep <- function(ver, trt, L) {
  de <- de_all[[ver]][[paste0("231_new|", trt)]] %>% dedup_by_symbol()
  g <- intersect(de$symbol, rownames(L))
  de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  obs <- sign(de$log2FoldChange[sig])
  X <- L[g[sig], , drop = FALSE]
  list(obs = obs, X = X)
}

# ---- 基本統計函式（與common.py對應） ---------------------------------------
tab_counts <- function(obs, pred) {
  ok <- is.finite(pred) & pred != 0
  o <- obs[ok]; p <- sign(pred[ok])
  c(a = sum(o > 0 & p > 0), b = sum(o > 0 & p < 0), c_ = sum(o < 0 & p > 0), d = sum(o < 0 & p < 0))
}
haldane_or <- function(obs, pred) {
  t <- tab_counts(obs, pred)
  ((t["a"] + 0.5) * (t["d"] + 0.5)) / ((t["b"] + 0.5) * (t["c_"] + 0.5))
}
fisher_or_p <- function(obs, pred) {
  t <- tab_counts(obs, pred)
  ft <- fisher.test(matrix(c(t["a"], t["b"], t["c_"], t["d"]), 2, byrow = TRUE))
  list(OR = unname(ft$estimate), p = ft$p.value,
       conc = unname((t["a"] + t["d"]) / sum(t)), n = unname(sum(t)))
}
pred_of <- function(X, cols, w = NULL) {
  v <- X[, cols, drop = FALSE]
  if (is.null(w)) rowMeans(v, na.rm = TRUE) else as.numeric(v %*% w) / sum(w)
}
# 單一成分對一批compound(pool)的haldane OR，向量化（不逐個迴圈）
batch_haldane_single <- function(obs, X, pool) {
  Xp <- X[, pool, drop = FALSE]
  Up <- Xp > 0; Dn <- Xp < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}

#      再用一次矩陣乘法算出全部N_PERM個pred，最後用矩陣式一次性算出全部OR）--------
perm_null_vectorized <- function(obs, X, k, pool, w = NULL, strat_cols = NULL, byplate = NULL,
                                 n_perm = N_PERM) {
  if (is.null(strat_cols)) {
    idx_mat <- replicate(n_perm, sample(pool, k))                 # k x n_perm
  } else {
    idx_mat <- matrix(NA_character_, nrow = k, ncol = n_perm)
    cand_list <- lapply(strat_cols, function(c0) {
      cand <- byplate[[ plate[[c0]] ]]
      if (is.null(cand) || length(cand) == 0) pool else cand
    })
    for (j in seq_len(n_perm)) {
      used <- character(0)
      for (i in seq_len(k)) {
        cand <- setdiff(cand_list[[i]], used)
        if (length(cand) == 0) cand <- setdiff(pool, used)
        pick <- if (length(cand) == 1) cand else sample(cand, 1)
        used <- c(used, pick)
        idx_mat[i, j] <- pick
      }
    }
  }
  wk <- if (is.null(w)) rep(1, k) else w
  weight_mat <- if (is.null(w)) matrix(1, k, n_perm) else replicate(n_perm, sample(wk))
  row_pos <- match(idx_mat, colnames(X))                            # k*n_perm -> 1..496
  col_idx <- rep(seq_len(n_perm), each = k)
  W_all <- matrix(0, nrow = ncol(X), ncol = n_perm)
  W_all[cbind(as.vector(row_pos), col_idx)] <- as.vector(weight_mat) / sum(wk)
  Pred_all <- X %*% W_all                                           # n_sigDE x n_perm

  Up <- Pred_all > 0; Dn <- Pred_all < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}

summarize_row <- function(tag, target, ver, cols, obs, X, pool, byplate = NULL, w = NULL,
                          strat = FALSE, n_perm = N_PERM) {
  pred_real <- pred_of(X, cols, w)
  fe <- fisher_or_p(obs, pred_real)
  hreal <- haldane_or(obs, pred_real)
  null <- perm_null_vectorized(obs, X, length(cols), pool, w = w,
                               strat_cols = if (strat) cols else NULL, byplate = byplate,
                               n_perm = n_perm)
  r <- sum(null >= hreal)
  tibble(analysis = tag, target = target, ver = ver, k = length(cols), n_sigDE_used = fe$n,
        concordance = round(fe$conc, 3), fisher_OR = fe$OR, fisher_p = fe$p,
        haldane_OR = hreal, null_median = median(null), null_p95 = quantile(null, 0.95),
        perm_rank_pct = round(mean(null < hreal) * 100, 1),
        empirical_p = (r + 1) / (n_perm + 1), stratified_by_plate = strat)
}

byplate_full <- split(allc, plate[allc])

# ==============================================================================
# 主迴圈：raw、residual 兩種ITCM版本
# ==============================================================================
for (MODE in c("raw", "residual")) {
  message("\n==== MODE = ", MODE, " ====")
  SUF <- if (MODE == "raw") "" else "_residual"
  L <- if (MODE == "raw") L_mat else sweep(L_mat, 1, rowMeans(L_mat, na.rm = TRUE), "-")
  meanabs <- colMeans(abs(L[, allc]), na.rm = TRUE)

  perm_rows <- list(); mode_rows <- list()

  for (ver in c("all", "excl")) {
    for (herb in c("Coptis", "skullcap", "Rhubarb")) {
      pr <- prep(ver, herb, L); obs <- pr$obs; X <- pr$X
      cc <- map10 %>% filter(herb == !!herb, matched_by != "no_match") %>%
        distinct(itcm_treat_col) %>% pull(itcm_treat_col)
      cc <- intersect(cc, allc)
      own <- union(cc, orig[[herb]])
      pool_own <- setdiff(allc, own)

      key <- paste(MODE, ver, herb)
      perm_rows[[paste0(key, "_eq")]] <- summarize_row("L1_mode5_ccTCM_equal", herb, ver, cc, obs, X, pool_own)
      perm_rows[[paste0(key, "_eqS")]] <- summarize_row("L1_mode5_ccTCM_equal", herb, ver, cc, obs, X, pool_own,
                                                        byplate = byplate_full, strat = TRUE)
      wc <- cont[cc]
      perm_rows[[paste0(key, "_ctw")]] <- summarize_row("L1_ccTCM_content_weighted", herb, ver, cc, obs, X, pool_own, w = wc)
      wn <- cont[cc] * nsig[cc]
      perm_rows[[paste0(key, "_ctn")]] <- summarize_row("L1_ccTCM_content_x_nsig", herb, ver, cc, obs, X, pool_own, w = wn)

      # ---- 模式比較 M1-M5 ----
      o <- orig[[herb]]
      co <- intersect(o, names(cont_orig))
      defs <- list(
        M1_orig_equal    = list(cols = o,  w = NULL),
        M2_orig_content  = list(cols = co, w = cont_orig[co]),
        M3_top_content   = list(cols = co[which.max(cont_orig[co])], w = NULL),
        M4a_top_meanabs  = list(cols = o[which.max(meanabs[o])], w = NULL),
        M4b_top_nsig     = list(cols = cc[which.max(nsig[cc])], w = NULL),
        M5_ccTCM_equal   = list(cols = cc, w = NULL)
      )
      for (mn in names(defs)) {
        d <- defs[[mn]]
        pred <- pred_of(X, d$cols, d$w)
        fe <- fisher_or_p(obs, pred)
        single_p <- NA_real_
        if (length(d$cols) == 1) {
          h <- haldane_or(obs, X[, d$cols])
          hs <- batch_haldane_single(obs, X, pool_own)
          single_p <- (sum(hs >= h) + 1) / (length(pool_own) + 1)
        }
        mode_rows[[paste(MODE, ver, herb, mn)]] <- tibble(
          herb = herb, ver = ver, mode = mn,
          compounds = paste(name_lookup[d$cols], collapse = ";"),
          k = length(d$cols), fisher_OR = fe$OR, fisher_p = fe$p, concordance = round(fe$conc, 3),
          log_OR = log(fe$OR), single_compound_empirical_p = single_p)
      }
    }

    # ---- L3：成分 -> 複方 SHXXT ----
    pr <- prep(ver, "SHXXT", L); obs <- pr$obs; X <- pr$X
    cc_all <- map10 %>% filter(matched_by != "no_match") %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col)
    cc_all <- intersect(cc_all, allc)
    pool_l3 <- setdiff(allc, cc_all)

    key <- paste(MODE, ver, "SHXXT")
    perm_rows[[paste0(key, "_eq")]] <- summarize_row("L3_equal", "SHXXT", ver, cc_all, obs, X, pool_l3)
    perm_rows[[paste0(key, "_eqS")]] <- summarize_row("L3_equal", "SHXXT", ver, cc_all, obs, X, pool_l3,
                                                      byplate = byplate_full, strat = TRUE)
    wc <- cont[cc_all]
    perm_rows[[paste0(key, "_ctw")]] <- summarize_row("L3_content_weighted", "SHXXT", ver, cc_all, obs, X, pool_l3, w = wc)
    wn <- cont[cc_all] * nsig[cc_all]
    perm_rows[[paste0(key, "_ctn")]] <- summarize_row("L3_content_x_nsig", "SHXXT", ver, cc_all, obs, X, pool_l3, w = wn)

    # ---- common_axis_496_average（只在raw模式計算，與Python的 `if not RESID` 一致） ----
    if (MODE == "raw") {
      for (trt in c("Coptis", "skullcap", "Rhubarb", "SHXXT")) {
        pr2 <- prep(ver, trt, L); fe <- fisher_or_p(pr2$obs, rowMeans(pr2$X, na.rm = TRUE))
        perm_rows[[paste(MODE, ver, trt, "commonaxis")]] <- tibble(
          analysis = "common_axis_496_average", target = trt, ver = ver, k = 496,
          n_sigDE_used = fe$n, concordance = round(fe$conc, 3), fisher_OR = fe$OR, fisher_p = fe$p,
          haldane_OR = haldane_or(pr2$obs, rowMeans(pr2$X, na.rm = TRUE)),
          null_median = NA, null_p95 = NA, perm_rank_pct = NA, empirical_p = NA, stratified_by_plate = NA)
      }
    }
  }

  write_csv(bind_rows(perm_rows), file.path(od, paste0("permutation_results", SUF, ".csv")))
  write_csv(bind_rows(mode_rows), file.path(od, paste0("mode_comparison_231only", SUF, ".csv")))
  message("MODE=", MODE, " 完成，", length(perm_rows), " 筆permutation結果、", length(mode_rows), " 筆模式比較")
}

# ==============================================================================
# layer2：單味藥 -> 複方（與MODE無關，不經過ITCM）
# ==============================================================================
layer2_rows <- list()
for (ver in c("all", "excl")) {
  sh <- de_all[[ver]][["231_new|SHXXT"]] %>% dedup_by_symbol()
  for (h in c("Coptis", "Rhubarb", "skullcap")) {
    d <- de_all[[ver]][[paste0("231_new|", h)]] %>% dedup_by_symbol()
    g <- intersect(d$symbol, sh$symbol)
    d2 <- d[match(g, d$symbol), ]; sh2 <- sh[match(g, sh$symbol), ]
    sig <- !is.na(d2$padj) & d2$padj < padj_cut & abs(d2$log2FoldChange) > lfc_cut
    o <- sign(d2$log2FoldChange[sig]); pred_sh <- sh2$log2FoldChange[sig]
    ok <- is.finite(pred_sh) & pred_sh != 0
    o2 <- o[ok]; p2 <- sign(pred_sh[ok])
    a <- sum(o2 > 0 & p2 > 0); b <- sum(o2 > 0 & p2 < 0); c_ <- sum(o2 < 0 & p2 > 0); dd <- sum(o2 < 0 & p2 < 0)
    ft <- fisher.test(matrix(c(a, b, c_, dd), 2, byrow = TRUE))
    layer2_rows[[paste(ver, h)]] <- tibble(
      ver = ver, herb = h, n = a + b + c_ + dd, concordance = round((a + dd) / (a + b + c_ + dd), 4),
      a_up_up = a, b_up_down = b, c_down_up = c_, d_down_down = dd,
      fisher_OR = unname(ft$estimate), haldane_OR = ((a + 0.5) * (dd + 0.5)) / ((b + 0.5) * (c_ + 0.5)),
      fisher_p = ft$p.value)
  }
}
write_csv(bind_rows(layer2_rows), file.path(od, "layer2_herb_to_SHXXT_haldane.csv"))

# ---- itcm_compound_strength_all496（raw模式版本，為對照基準）----
write_csv(tibble(compound = allc, plate = plate[allc], n_sig_fdr05 = unname(nsig[allc]),
                 mean_abs_log2FC = unname(colMeans(abs(L_mat[, allc]), na.rm = TRUE))),
         file.path(od, "itcm_compound_strength_all496.csv"))

message("\n==== 14號 R重現 全部完成 ====")
