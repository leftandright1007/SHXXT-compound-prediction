# ==============================================================================
#   範圍：批次中心化(platecenter)全套重算、逐成分OR(per_compound_or)、
#   Palmatine反向檢查(palmatine_check)、2:1:1配方比例權重第三層(layer3_ratio211)。
#   方法與14號一致（顯著門檻、dedup、Haldane OR、empirical p=(r+1)/(N+1)、
#   N=10000、seed=20261020）；以下函式與14號重複定義（專案既有風格，06/08/11/13
#   號也各自重複定義dedup_by_symbol等小函式，不集中成共用檔）。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(tidyr) })

od <- outdir("14_permutation_excl_residual")  # 與14號共用輸出資料夾，檔名對應python
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"),
                  show_col_types = FALSE)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_fdr_path  <- "data/ITCM/ITCM_fdr.txt"
meta_xlsx_path <- "data/ITCM/metadata.xlsx"

N_PERM <- 10000
set.seed(20261020)

L_dt <- fread(itcm_log2_path); F_dt <- fread(itcm_fdr_path)
meta <- read_excel(meta_xlsx_path, sheet = "Sheet1")
L_mat <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_mat) <- L_dt$gene_id
F_mat <- as.matrix(F_dt[, -1, with = FALSE]); rownames(F_mat) <- F_dt$gene_id
allc <- colnames(L_mat)
plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
name_lookup <- setNames(meta$`Name(ENG)`, meta$`Treat  Sample`)
nsig <- colSums(F_mat[, allc] < 0.05, na.rm = TRUE)

orig <- list(
  Rhubarb  = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"),
  Coptis   = c("S17S8","S6S16","S3S27"),
  skullcap = c("S1","S2S16","S8S25","S5S10","S4S14")
)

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
batch_haldane_single <- function(obs, X, pool) {
  Xp <- X[, pool, drop = FALSE]
  Up <- Xp > 0; Dn <- Xp < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}
perm_null_vectorized <- function(obs, X, k, pool, w = NULL, strat_cols = NULL, byplate = NULL, n_perm = N_PERM) {
  if (is.null(strat_cols)) {
    idx_mat <- replicate(n_perm, sample(pool, k))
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
        used <- c(used, pick); idx_mat[i, j] <- pick
      }
    }
  }
  wk <- if (is.null(w)) rep(1, k) else w
  weight_mat <- if (is.null(w)) matrix(1, k, n_perm) else replicate(n_perm, sample(wk))
  row_pos <- match(idx_mat, colnames(X)); col_idx <- rep(seq_len(n_perm), each = k)
  W_all <- matrix(0, nrow = ncol(X), ncol = n_perm)
  W_all[cbind(as.vector(row_pos), col_idx)] <- as.vector(weight_mat) / sum(wk)
  Pred_all <- X %*% W_all
  Up <- Pred_all > 0; Dn <- Pred_all < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}
summarize_row <- function(tag, target, ver, cols, obs, X, pool, byplate = NULL, w = NULL, strat = FALSE, n_perm = N_PERM) {
  pred_real <- pred_of(X, cols, w)
  fe <- fisher_or_p(obs, pred_real); hreal <- haldane_or(obs, pred_real)
  null <- perm_null_vectorized(obs, X, length(cols), pool, w = w,
                               strat_cols = if (strat) cols else NULL, byplate = byplate, n_perm = n_perm)
  r <- sum(null >= hreal)
  tibble(analysis = tag, target = target, ver = ver, k = length(cols), n_sigDE_used = fe$n,
        concordance = round(fe$conc, 3), fisher_OR = fe$OR, fisher_p = fe$p,
        haldane_OR = hreal, null_median = median(null), null_p95 = quantile(null, 0.95),
        perm_rank_pct = round(mean(null < hreal) * 100, 1),
        empirical_p = (r + 1) / (n_perm + 1), stratified_by_plate = strat)
}
byplate_full <- split(allc, plate[allc])

# ==============================================================================
# A. 批次中心化 (platecenter)：每批扣掉該批成分平均，全套重算 L1/M1-M5/L3
# ==============================================================================
message("==== A. platecenter 全套重算 ====")
L_pc <- L_mat
for (cs in byplate_full) L_pc[, cs] <- sweep(L_mat[, cs, drop = FALSE], 1,
                                             rowMeans(L_mat[, cs, drop = FALSE], na.rm = TRUE), "-")
meanabs_pc <- colMeans(abs(L_pc[, allc]), na.rm = TRUE)

c0 <- read_csv(file.path(outdir("08_prediction_modes"), "compound_content_pct_ccTCM.csv"), show_col_types = FALSE)
n2c <- setNames(meta$`Treat  Sample`, meta$`Name(ENG)`)
cont <- map10 %>% filter(!is.na(itcm_treat_col)) %>% distinct(itcm_treat_col, .keep_all = TRUE) %>%
  { setNames(.$content_mid_pct, .$itcm_treat_col) }
cont_orig <- { v <- setNames(c0$content_mid_pct, n2c[c0$compound]); v[!is.na(names(v)) & !is.na(v)] }

perm_rows <- list(); mode_rows <- list()
for (ver in c("all", "excl")) {
  for (herb in c("Coptis", "skullcap", "Rhubarb")) {
    pr <- prep(ver, herb, L_pc); obs <- pr$obs; X <- pr$X
    cc <- map10 %>% filter(herb == !!herb, matched_by != "no_match") %>%
      distinct(itcm_treat_col) %>% pull(itcm_treat_col); cc <- intersect(cc, allc)
    own <- union(cc, orig[[herb]]); pool_own <- setdiff(allc, own)
    key <- paste("pc", ver, herb)
    perm_rows[[paste0(key, "_eq")]]  <- summarize_row("L1_mode5_ccTCM_equal", herb, ver, cc, obs, X, pool_own)
    perm_rows[[paste0(key, "_eqS")]] <- summarize_row("L1_mode5_ccTCM_equal", herb, ver, cc, obs, X, pool_own,
                                                      byplate = byplate_full, strat = TRUE)
    perm_rows[[paste0(key, "_ctw")]] <- summarize_row("L1_ccTCM_content_weighted", herb, ver, cc, obs, X, pool_own, w = cont[cc])
    perm_rows[[paste0(key, "_ctn")]] <- summarize_row("L1_ccTCM_content_x_nsig", herb, ver, cc, obs, X, pool_own, w = cont[cc] * nsig[cc])

    o <- orig[[herb]]; co <- intersect(o, names(cont_orig))
    defs <- list(
      M1_orig_equal   = list(cols = o,  w = NULL),
      M2_orig_content = list(cols = co, w = cont_orig[co]),
      M3_top_content  = list(cols = co[which.max(cont_orig[co])], w = NULL),
      M4a_top_meanabs = list(cols = o[which.max(meanabs_pc[o])], w = NULL),
      M4b_top_nsig    = list(cols = cc[which.max(nsig[cc])], w = NULL),
      M5_ccTCM_equal  = list(cols = cc, w = NULL)
    )
    for (mn in names(defs)) {
      d <- defs[[mn]]; pred <- pred_of(X, d$cols, d$w); fe <- fisher_or_p(obs, pred)
      single_p <- NA_real_
      if (length(d$cols) == 1) {
        h <- haldane_or(obs, X[, d$cols]); hs <- batch_haldane_single(obs, X, pool_own)
        single_p <- (sum(hs >= h) + 1) / (length(pool_own) + 1)
      }
      mode_rows[[paste("pc", ver, herb, mn)]] <- tibble(herb = herb, ver = ver, mode = mn,
        compounds = paste(name_lookup[d$cols], collapse = ";"), k = length(d$cols),
        fisher_OR = fe$OR, fisher_p = fe$p, concordance = round(fe$conc, 3), log_OR = log(fe$OR),
        single_compound_empirical_p = single_p)
    }
  }
  pr <- prep(ver, "SHXXT", L_pc); obs <- pr$obs; X <- pr$X
  cc_all <- map10 %>% filter(matched_by != "no_match") %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col)
  cc_all <- intersect(cc_all, allc); pool_l3 <- setdiff(allc, cc_all)
  key <- paste("pc", ver, "SHXXT")
  perm_rows[[paste0(key, "_eq")]]  <- summarize_row("L3_equal", "SHXXT", ver, cc_all, obs, X, pool_l3)
  perm_rows[[paste0(key, "_eqS")]] <- summarize_row("L3_equal", "SHXXT", ver, cc_all, obs, X, pool_l3,
                                                    byplate = byplate_full, strat = TRUE)
  perm_rows[[paste0(key, "_ctw")]] <- summarize_row("L3_content_weighted", "SHXXT", ver, cc_all, obs, X, pool_l3, w = cont[cc_all])
  perm_rows[[paste0(key, "_ctn")]] <- summarize_row("L3_content_x_nsig", "SHXXT", ver, cc_all, obs, X, pool_l3, w = cont[cc_all] * nsig[cc_all])
}
write_csv(bind_rows(perm_rows), file.path(od, "permutation_results_platecenter.csv"))
write_csv(bind_rows(mode_rows), file.path(od, "mode_comparison_231only_platecenter.csv"))
message("platecenter 完成：", length(perm_rows), " 筆permutation、", length(mode_rows), " 筆模式比較")

# ==============================================================================
# B. per_compound_or：三味藥 ccTCM 每個成分「單獨」預測該藥材的 OR（raw資料）
# ==============================================================================
message("==== B. per_compound_or ====")
rows_pc <- list()
for (ver in c("all", "excl")) {
  for (herb in c("Coptis", "skullcap", "Rhubarb")) {
    pr <- prep(ver, herb, L_mat); obs <- pr$obs; X <- pr$X
    hs_all <- batch_haldane_single(obs, X, allc)
    sub <- map10 %>% filter(herb == !!herb, !is.na(itcm_treat_col))
    own <- union(unique(sub$itcm_treat_col), orig[[herb]])
    pool_hs <- hs_all[setdiff(allc, own)]
    for (i in seq_len(nrow(sub))) {
      cc1 <- sub$itcm_treat_col[i]
      if (!(cc1 %in% allc)) next
      fe <- fisher_or_p(obs, X[, cc1])
      rows_pc[[length(rows_pc) + 1]] <- tibble(
        ver = ver, herb = herb, compound = sub$compound[i], itcm_name = name_lookup[[cc1]],
        itcm_col = cc1, plate = plate[[cc1]], content_mid_pct = sub$content_mid_pct[i],
        itcm_n_sig_fdr05 = unname(nsig[cc1]), fisher_OR = fe$OR, fisher_p = fe$p,
        concordance = round(fe$conc, 4), haldane_OR = unname(hs_all[cc1]),
        single_compound_empirical_p = (sum(pool_hs >= hs_all[cc1]) + 1) / (length(pool_hs) + 1))
    }
  }
}
write_csv(bind_rows(rows_pc), file.path(od, "per_compound_or.csv"))
message("per_compound_or 完成：", length(rows_pc), " 列")

# ==============================================================================
# C. Palmatine 反向檢查：與 Berberine/Jatrorrhizine 的相似度、變化最大的基因、批次效應
# ==============================================================================
message("==== C. palmatine_check ====")
B <- "S17S8"; Pm <- "S6S16"; J <- "S9S16"
R_resid <- sweep(L_mat, 1, rowMeans(L_mat, na.rm = TRUE), "-")

sim_rows <- list()
for (nm in c("raw", "residual")) {
  Xd <- if (nm == "raw") L_mat else R_resid
  for (pair in list(c(B, Pm), c(B, J), c(Pm, J))) {
    sp <- cor(Xd[, pair[1]], Xd[, pair[2]], method = "spearman")
    sim_rows[[length(sim_rows) + 1]] <- tibble(data = nm,
      pair = paste(name_lookup[[pair[1]]], "vs", name_lookup[[pair[2]]]), spearman = round(sp, 3))
  }
}
rB <- apply(R_resid[, setdiff(allc, B)], 2, function(col) cor(col, R_resid[, B], method = "spearman"))
rank_pm <- sum(rB > rB[[Pm]]) + 1
sim_rows[[length(sim_rows) + 1]] <- tibble(data = "residual",
  pair = "Palmatine 在 495 成分中與 Berberine 相似度排名", spearman = rank_pm)
write_csv(bind_rows(sim_rows), file.path(od, "palmatine_similarity.csv"))

top_rows <- list()
for (c1 in c(B, Pm, J)) {
  v <- L_mat[, c1]; vs <- sort(v, decreasing = TRUE)
  up_genes <- head(vs, 15); dn_genes <- head(sort(v), 15)
  for (lst in list(list(dir = "up", g = up_genes), list(dir = "down", g = dn_genes))) {
    for (gn in names(lst$g)) {
      top_rows[[length(top_rows) + 1]] <- tibble(compound = name_lookup[[c1]],
        concentration = meta$concentration[match(c1, meta$`Treat  Sample`)],
        plate = plate[[c1]], direction = lst$dir, gene = gn, log2FC = round(lst$g[[gn]], 3))
    }
  }
}
write_csv(bind_rows(top_rows), file.path(od, "palmatine_berberine_top_genes.csv"))

pe_rows <- list()
for (c1 in c(Pm, B, J)) {
  p1 <- plate[[c1]]
  same <- setdiff(allc[plate[allc] == p1], c1); oth <- allc[plate[allc] != p1]
  v <- L_mat[, c1]; up <- names(head(sort(v, decreasing = TRUE), 15)); dn <- names(head(sort(v), 15))
  sp_same <- sapply(same, function(x) cor(L_mat[, x], v, method = "spearman"))
  sp_oth  <- sapply(oth,  function(x) cor(L_mat[, x], v, method = "spearman"))
  up_same_vals <- as.vector(L_mat[up, same, drop = FALSE]); up_oth_vals <- as.vector(L_mat[up, oth, drop = FALSE])
  frac_up <- mean(sign(L_mat[up, same, drop = FALSE]) == matrix(sign(v[up]), length(up), length(same)))
  frac_dn <- mean(sign(L_mat[dn, same, drop = FALSE]) == matrix(sign(v[dn]), length(dn), length(same)))
  pe_rows[[length(pe_rows) + 1]] <- tibble(compound = name_lookup[[c1]], plate = p1, n_same_plate = length(same),
    median_spearman_same_plate = round(median(sp_same), 3), median_spearman_other_plates = round(median(sp_oth), 3),
    top15_up_mean_in_same_plate_others = round(mean(up_same_vals), 3),
    top15_up_mean_other_plates = round(mean(up_oth_vals), 3),
    frac_same_sign_top_up_same_plate = round(frac_up, 3), frac_same_sign_top_down_same_plate = round(frac_dn, 3))
}
write_csv(bind_rows(pe_rows), file.path(od, "palmatine_plate_effect.csv"))
message("palmatine_check 完成")

# ==============================================================================
# D. 第三層 2:1:1 配方比例權重（MOHW基準方 大黃:黃連:黃芩=2:1:1）
# ==============================================================================
message("==== D. layer3_ratio211 ====")
ratio <- c(Rhubarb = 0.5, Coptis = 0.25, skullcap = 0.25)
wA_list <- list(); wB_list <- list()
for (h in names(ratio)) {
  sub <- map10 %>% filter(herb == h, !is.na(itcm_treat_col)) %>% distinct(itcm_treat_col, .keep_all = TRUE)
  for (i in seq_len(nrow(sub))) {
    c1 <- sub$itcm_treat_col[i]; ct <- sub$content_mid_pct[i]
    wA_list[[c1]] <- (if (is.null(wA_list[[c1]])) 0 else wA_list[[c1]]) + unname(ratio[h]) / nrow(sub)
    wB_list[[c1]] <- (if (is.null(wB_list[[c1]])) 0 else wB_list[[c1]]) + unname(ratio[h]) * ct
  }
}
wA <- unlist(wA_list); wB <- unlist(wB_list)

for (MODE in c("raw", "residual", "platecenter")) {
  L <- switch(MODE, raw = L_mat, residual = R_resid, platecenter = L_pc)
  l3_rows <- list()
  for (ver in c("all", "excl")) {
    pr <- prep(ver, "SHXXT", L); obs <- pr$obs; X <- pr$X
    for (tg in list(list(tag = "L3_ratio211_herb", w = wA), list(tag = "L3_ratio211_x_content", w = wB))) {
      cols <- names(tg$w); W <- tg$w
      pred <- pred_of(X, cols, W); fe <- fisher_or_p(obs, pred); hreal <- haldane_or(obs, pred)
      pool <- setdiff(allc, cols)
      null <- perm_null_vectorized(obs, X, length(cols), pool, w = W, n_perm = N_PERM)
      r <- sum(null >= hreal)
      l3_rows[[paste(MODE, ver, tg$tag)]] <- tibble(analysis = tg$tag, mode = MODE, ver = ver, k = length(cols),
        n_sigDE_used = fe$n, concordance = round(fe$conc, 3), fisher_OR = fe$OR, fisher_p = fe$p,
        haldane_OR = hreal, null_median = median(null), null_p95 = quantile(null, 0.95),
        empirical_p = (r + 1) / (N_PERM + 1))
    }
  }
  write_csv(bind_rows(l3_rows), file.path(od, paste0("layer3_ratio211_", MODE, ".csv")))
}
message("layer3_ratio211 完成（raw/residual/platecenter 三版）")

message("\n==== 14b 全部完成 ====")
