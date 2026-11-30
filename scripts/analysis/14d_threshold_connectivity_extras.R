# ==============================================================================
#   方法與14/14c一致（顯著門檻、dedup、empirical p=(r+1)/(N+1)、seed=20261020）。
# ------------------------------------------------------------------------------
# (1) sum_threshold_3class：成分log2FC直接加總，|加總|>log2(1.5)判上/下調否則不變；
#     與實測三類（padj<0.05且|log2FC|>log2(1.5)為上/下調）比 Cohen's kappa；
#     虛無：隨機同數量成分加總 2,000 次。raw/residual/platecenter 三版。
# (2) double_threshold：成分先1.5倍過濾（未達設0；FC 或 FC+FDR<0.05），加總後是否「再」要求
#     |加總|>=log2(1.5) 才算有預測；同批次分層（主）與不分層各 10,000 次。raw/residual 兩版。
# (3) connectivity_weighted：加權方向一致率（以實測|log2FC|為權重）與連結分數
#     （Lamb 2006 KS法，前/後100基因為up/down tag）；單一成分虛無＝其他全部單一成分，
#     多成分虛無＝同批次分層 10,000 次。raw/residual/platecenter 三版。
# 最後與 python 版 csv 逐列比對，輸出 comparison_14d_*.csv。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(tidyr) })

od <- outdir("14_permutation_excl_residual")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"),
                  show_col_types = FALSE)
py_dir <- "14_claudeai_原始交付/results"

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_fdr_path  <- "data/ITCM/ITCM_fdr.txt"
meta_xlsx_path <- "data/ITCM/metadata.xlsx"

N_PERM <- 10000; SEED <- 20261020
LFC <- log2(1.5)

# ---- 讀資料（與14c相同） ----------------------------------------------------
L_dt <- fread(itcm_log2_path); F_dt <- fread(itcm_fdr_path)
meta <- read_excel(meta_xlsx_path, sheet = "Sheet1")
L_mat <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_mat) <- L_dt$gene_id
F_mat <- as.matrix(F_dt[, -1, with = FALSE]); rownames(F_mat) <- F_dt$gene_id
allc <- colnames(L_mat)
plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
byplate_full <- split(allc, plate[allc])

orig <- list(
  Rhubarb  = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"),
  Coptis   = c("S17S8","S6S16","S3S27"),
  skullcap = c("S1","S2S16","S8S25","S5S10","S4S14")
)
m <- map10 %>% filter(!is.na(itcm_treat_col))
cc_herb <- function(h) m %>% filter(herb == h) %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col)
own <- setNames(lapply(names(orig), function(h) union(cc_herb(h), orig[[h]])), names(orig))
allown <- Reduce(union, own)
all23 <- m %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col)

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol), !is.na(stat)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}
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
# 全部基因版（kappa、連結分數需要非顯著基因）
de_prep_all <- function(trt, L) {
  de <- de_all[["excl"]][[paste0("231_new|", trt)]] %>% dedup_by_symbol()
  g <- intersect(de$symbol, rownames(L)); de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  list(g = g, lfc = de$log2FoldChange, stat = de$stat, sig = sig, X = L[g, , drop = FALSE])
}
# 只含顯著基因版（double_threshold）
sig_prep <- function(trt, L) {
  d <- de_prep_all(trt, L)
  list(g = d$g[d$sig], obs_sign = sign(d$lfc[d$sig]), X = d$X[d$sig, , drop = FALSE])
}

pred_all_from_idx <- function(X, idx_mat) {
  k <- nrow(idx_mat); n_perm <- ncol(idx_mat)
  row_pos <- match(idx_mat, colnames(X)); col_idx <- rep(seq_len(n_perm), each = k)
  W_all <- matrix(0, nrow = ncol(X), ncol = n_perm)
  W_all[cbind(as.vector(row_pos), col_idx)] <- 1 / k
  X %*% W_all   # 平均；乘 k 得加總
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

# ==============================================================================
# (1) sum_threshold_3class
# ==============================================================================
message("==== (1) sum_threshold_3class ====")
tests_s3 <- list(
  list(herb = "Coptis",   name = "Berberine",       cols = "S17S8",             ex = own$Coptis),
  list(herb = "Coptis",   name = "黃連3成分加總",     cols = cc_herb("Coptis"),   ex = own$Coptis),
  list(herb = "skullcap", name = "Luteolin",        cols = "S5S10",             ex = own$skullcap),
  list(herb = "skullcap", name = "黃芩10成分加總",    cols = cc_herb("skullcap"), ex = own$skullcap),
  list(herb = "Rhubarb",  name = "大黃10成分加總",    cols = cc_herb("Rhubarb"),  ex = own$Rhubarb),
  list(herb = "SHXXT",    name = "23成分加總",       cols = all23,               ex = allown)
)
cls3 <- function(v) ifelse(v > LFC, 1L, ifelse(v < -LFC, -1L, 0L))
kappa3 <- function(a, b) {
  po <- mean(a == b)
  pe <- sum(vapply(c(-1L, 0L, 1L), function(k) mean(a == k) * mean(b == k), numeric(1)))
  if (pe < 1) (po - pe) / (1 - pe) else 0
}
rows1 <- list()
for (MODE in c("raw", "residual", "platecenter")) {
  L <- version_L(MODE)
  for (t in tests_s3) {
    set.seed(SEED)
    d <- de_prep_all(t$herb, L)
    obs <- ifelse(d$sig, sign(d$lfc), 0L); X <- d$X; s <- obs != 0
    score <- function(pred) {
      p <- cls3(pred); ch <- p != 0
      c(kappa3(obs, p), sum((p == obs) & s) / sum(s), sum(ch),
        sum((p == obs) & s & ch) / max(1, sum(s & ch)))
    }
    real <- score(rowSums(X[, t$cols, drop = FALSE]))
    pool <- setdiff(allc, t$ex); K <- length(t$cols)
    nk <- replicate(2000, kappa3(obs, cls3(rowSums(X[, sample(pool, K), drop = FALSE]))))
    rows1[[length(rows1) + 1]] <- tibble(
      mode = MODE, target = t$herb, predictor = t$name, k = K,
      n_obs_changed = sum(s), n_pred_changed = real[3],
      sigDE_hit_rate = round(real[2], 3), dir_agree_among_pred_changed = round(real[4], 3),
      kappa = round(real[1], 4), null_kappa_median = round(median(nk), 4),
      empirical_p = round((sum(nk >= real[1]) + 1) / 2001, 4))
  }
  message("  mode=", MODE, " 完成")
}
res1 <- bind_rows(rows1)
write_csv(res1, file.path(od, "sum_threshold_3class_excl.csv"))

# ==============================================================================
# (2) double_threshold
# ==============================================================================
message("==== (2) double_threshold ====")
tests_dt <- list(
  list(herb = "Coptis",   name = "黃連3成分",     cols = cc_herb("Coptis"),   ex = own$Coptis),
  list(herb = "skullcap", name = "黃芩10成分",    cols = cc_herb("skullcap"), ex = own$skullcap),
  list(herb = "Rhubarb",  name = "大黃10成分",    cols = cc_herb("Rhubarb"),  ex = own$Rhubarb),
  list(herb = "SHXXT",    name = "23成分等權重",   cols = all23,               ex = allown)
)
# 隨機抽樣的成分索引只和「測試×是否分層」有關，與ITCM版本/門檻無關 → 先抽好重複使用
idx_store <- list()
for (t in tests_dt) {
  pool <- setdiff(allc, t$ex); byplate_pool <- split(pool, plate[pool]); k <- length(t$cols)
  set.seed(SEED); idx_store[[paste(t$name, "strat")]] <- strat_idx_mat(t$cols, pool, byplate_pool, N_PERM)
  set.seed(SEED); idx_store[[paste(t$name, "plain")]] <- matrix(replicate(N_PERM, sample(pool, k)), nrow = k, ncol = N_PERM)
}
rows2 <- list()
for (MODE in c("raw", "residual")) {
  L0 <- if (MODE == "raw") L_mat else sweep(L_mat, 1, rowMeans(L_mat, na.rm = TRUE), "-")
  for (VAR in c("FC", "FC+FDR")) {
    Z <- L0; mask <- abs(L0) < LFC
    if (VAR == "FC+FDR") {
      fm <- !(F_mat[rownames(L0), colnames(L0)] < 0.05); fm[is.na(fm)] <- TRUE
      mask <- mask | fm
    }
    Z[mask] <- 0
    for (t in tests_dt) {
      sp <- sig_prep(t$herb, Z); obs <- sp$obs_sign; X <- sp$X; k <- length(t$cols)
      for (SECOND in c(FALSE, TRUE)) {
        v <- rowSums(X[, t$cols, drop = FALSE]); p <- sign(v)
        if (SECOND) p[abs(v) < LFC] <- 0
        ok <- p != 0
        cov <- mean(ok); conc <- mean(obs[ok] == p[ok]); orr <- haldane_or(obs, p)
        for (STRAT in c(TRUE, FALSE)) {
          Pred_all <- pred_all_from_idx(X, idx_store[[paste(t$name, if (STRAT) "strat" else "plain")]]) * k
          if (SECOND) Pred_all[abs(Pred_all) < LFC] <- 0
          null <- or_colwise(obs, Pred_all)
          rows2[[length(rows2) + 1]] <- tibble(
            mode = MODE, threshold = VAR, second_threshold_on_sum = SECOND, stratified = STRAT,
            target = t$herb, predictor = t$name, coverage = round(cov, 3),
            concordance = round(conc, 3), OR = round(orr, 3),
            empirical_p = round((sum(null >= orr) + 1) / (N_PERM + 1), 4))
        }
      }
    }
    message("  mode=", MODE, " ", VAR, " 完成")
  }
}
res2 <- bind_rows(rows2)
write_csv(res2, file.path(od, "double_threshold_excl.csv"))

# ==============================================================================
# (3) connectivity_weighted
# ==============================================================================
message("==== (3) connectivity_weighted ====")
NTAG <- 100
tests_cw <- list(
  list(herb = "Coptis",   name = "Berberine",     cols = "S17S8",             ex = own$Coptis),
  list(herb = "Coptis",   name = "黃連3成分",       cols = cc_herb("Coptis"),   ex = own$Coptis),
  list(herb = "skullcap", name = "Luteolin",      cols = "S5S10",             ex = own$skullcap),
  list(herb = "skullcap", name = "Baicalin",      cols = "S1",                ex = own$skullcap),
  list(herb = "skullcap", name = "黃芩10成分",      cols = cc_herb("skullcap"), ex = own$skullcap),
  list(herb = "Rhubarb",  name = "大黃10成分",      cols = cc_herb("Rhubarb"),  ex = own$Rhubarb),
  list(herb = "SHXXT",    name = "23成分等權重",     cols = all23,               ex = allown)
)
ks_es <- function(pos, n) {
  v <- sort(pos) + 1; t <- length(v); j <- seq_len(t)
  a <- max(j / t - v / n); b <- max(v / n - (j - 1) / t)
  if (a > b) a else -b
}
rows3 <- list()
for (MODE in c("raw", "residual", "platecenter")) {
  L <- version_L(MODE)
  for (t in tests_cw) {
    set.seed(SEED)
    d <- de_prep_all(t$herb, L); X <- d$X; n <- length(d$g)
    rank_pos <- integer(n); rank_pos[order(-d$stat)] <- 0:(n - 1)   # 0 = 最上調
    s <- d$sig; o <- sign(d$lfc[s]); w <- abs(d$lfc[s])
    stats_fn <- function(pred) {
      wc <- sum(w * (sign(pred[s]) == o)) / sum(w)
      ord <- order(-pred)
      eu <- ks_es(rank_pos[ord[1:NTAG]], n); ed <- ks_es(rank_pos[ord[(n - NTAG + 1):n]], n)
      c(wc, if (sign(eu) == sign(ed)) 0 else eu - ed)
    }
    obs <- stats_fn(rowSums(X[, t$cols, drop = FALSE]))
    pool <- setdiff(allc, t$ex); k <- length(t$cols)
    if (k == 1) {
      nulm <- t(vapply(pool, function(j) stats_fn(X[, j]), numeric(2))); kind <- "all_other_singles"
    } else {
      byplate_pool <- split(pool, plate[pool])
      idx_mat <- strat_idx_mat(t$cols, pool, byplate_pool, N_PERM)
      nulm <- t(vapply(seq_len(N_PERM), function(i) stats_fn(rowSums(X[, idx_mat[, i], drop = FALSE])), numeric(2)))
      kind <- "stratified_10000"
    }
    P <- function(i) round((sum(nulm[, i] >= obs[i]) + 1) / (nrow(nulm) + 1), 4)
    rows3[[length(rows3) + 1]] <- tibble(
      mode = MODE, target = t$herb, predictor = t$name, k = k, null = kind,
      weighted_concordance = round(obs[1], 3), wc_null_median = round(median(nulm[, 1]), 3), wc_p = P(1),
      connectivity = round(obs[2], 3), cs_null_median = round(median(nulm[, 2]), 3), cs_p = P(2))
  }
  message("  mode=", MODE, " 完成")
}
res3 <- bind_rows(rows3)
write_csv(res3, file.path(od, "connectivity_weighted_excl.csv"))

# ==============================================================================
# 與 python 版逐列比對
# ==============================================================================
message("==== 與 python 版比對 ====")
cmp <- function(res, pyfile, keys, det, mc, out) {
  py <- read_csv(file.path(py_dir, pyfile), show_col_types = FALSE)
  chr <- function(df) df %>% mutate(across(any_of(keys), as.character))
  mg <- full_join(chr(res), chr(py), by = keys, suffix = c("_R", "_Py"))
  only_R <- sum(is.na(mg[[paste0(det[1], "_Py")]])); only_Py <- sum(is.na(mg[[paste0(det[1], "_R")]]))
  for (v in c(det, mc)) mg[[paste0("diff_", v)]] <- mg[[paste0(v, "_R")]] - mg[[paste0(v, "_Py")]]
  write_csv(mg, file.path(od, out))
  cat("\n---", out, ": 列數 R=", nrow(res), " Py=", nrow(py), " 僅R=", only_R, " 僅Py=", only_Py, "\n")
  cat("決定性欄位最大|差|:\n"); print(sapply(det, function(v) max(abs(mg[[paste0("diff_", v)]]), na.rm = TRUE)))
  cat("Monte Carlo 欄位最大|差|:\n"); print(sapply(mc, function(v) max(abs(mg[[paste0("diff_", v)]]), na.rm = TRUE)))
  pcols <- grep("p$", mc, value = TRUE)
  for (pc in pcols) {
    rr <- mg[[paste0(pc, "_R")]]; pp <- mg[[paste0(pc, "_Py")]]
    cat(sprintf("  %s：跨過0.05的列數 = %d；|差|>0.02 的列數 = %d\n", pc,
                sum((rr < 0.05) != (pp < 0.05), na.rm = TRUE), sum(abs(rr - pp) > 0.02, na.rm = TRUE)))
  }
  invisible(mg)
}
c1 <- cmp(res1, "sum_threshold_3class_excl.csv", c("mode", "target", "predictor"),
          c("n_obs_changed", "n_pred_changed", "sigDE_hit_rate", "dir_agree_among_pred_changed", "kappa"),
          c("null_kappa_median", "empirical_p"), "comparison_14d_sum_threshold_3class.csv")
c2 <- cmp(res2, "double_threshold_excl.csv",
          c("mode", "threshold", "second_threshold_on_sum", "stratified", "target", "predictor"),
          c("coverage", "concordance", "OR"), "empirical_p", "comparison_14d_double_threshold.csv")
c3 <- cmp(res3, "connectivity_weighted_excl.csv", c("mode", "target", "predictor"),
          c("weighted_concordance", "connectivity"),
          c("wc_null_median", "wc_p", "cs_null_median", "cs_p"), "comparison_14d_connectivity_weighted.csv")
message("\n==== 14d 全部完成 ====")
