# ==============================================================================
#     B ：基準（舊 ITCM log2FC，原流程）
#     S1：成分集合與隨機池同時移除 QC 標記或批次內少數子群化合物
#     S2：隨機抽樣依「批次 × 反應強度四分位」分層（強度 = v5 |z|>2 基因比例）
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl) })
od <- outdir("27_itcm_qc_sensitivity")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"), show_col_types = FALSE)
P0 <- "data/ITCM/"
IT <- "data/ITCM_reanalysis/"
L_dt <- fread(paste0(P0, "ITCM_log2.txt")); meta <- read_excel("data/ITCM/metadata.xlsx", sheet = "Sheet1")
L_old <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_old) <- L_dt$gene_id
allc <- colnames(L_old); plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
N_PERM <- 10000; SEED <- 20261020
orig <- list(Rhubarb = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"), Coptis = c("S17S8","S6S16","S3S27"),
             skullcap = c("S1","S2S16","S8S25","S5S10","S4S14"))

# ---- ITCM QC 與 v4、v5 ----
qc <- fread(paste0(IT, "results/qc/ITCM_QC_per_drug.txt"), encoding = "UTF-8")
E <- qc[(!is.na(flags) & flags != "") | in_minority_subcluster == TRUE, treat]
cat("排除集合 E：", length(E), "/", nrow(qc), "\n")
v4_dt <- fread(paste0(IT, "results/v4_limma_loess/ITCM_log2FC_v4_limma_loess.txt"))
L_v4 <- as.matrix(v4_dt[, -1, with = FALSE]); rownames(L_v4) <- v4_dt$gene_id
L_v4 <- L_v4[rownames(L_old), allc]; cat("v4 NA 比例：", round(mean(is.na(L_v4)), 4), "（設為 0）\n"); L_v4[is.na(L_v4)] <- 0
z_dt <- fread(paste0(IT, "results/v5_robust_z/ITCM_z_v5_robust_z.txt"))
Z <- as.matrix(z_dt[, -1, with = FALSE])
strength <- setNames(colMeans(abs(Z) > 2, na.rm = TRUE), colnames(Z))[allc]
sq <- setNames(cut(strength, quantile(strength, 0:4 / 4), include.lowest = TRUE, labels = FALSE), allc)
rm(Z, z_dt, v4_dt); invisible(gc())

dedup <- function(df) df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>% slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
prep <- function(L_mat, ver, trt) { de <- dedup(de_all[[ver]][[paste0("231_new|", trt)]])
  g <- intersect(de$symbol, rownames(L_mat)); de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  list(obs = sign(de$log2FoldChange[sig]), X = L_mat[g[sig], , drop = FALSE]) }
hal_cols <- function(obs, P) { Up <- P > 0; Dn <- P < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE]); c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5)) }
conc <- function(obs, p) { ok <- is.finite(p) & p != 0; mean(sign(p[ok]) == obs[ok]) }
strat_null <- function(obs, X, cols, pool, cand_fun) { k <- length(cols)
  cand_list <- lapply(cols, cand_fun)
  idx <- matrix(NA_character_, k, N_PERM)
  for (j in seq_len(N_PERM)) { used <- character(0)
    for (i in seq_len(k)) { cl <- cand_list[[i]]; cand <- character(0)
      for (lv in cl) { cand <- setdiff(lv, used); if (length(cand)) break }
      if (!length(cand)) cand <- setdiff(pool, used)
      pick <- if (length(cand) == 1) cand else sample(cand, 1); used <- c(used, pick); idx[i, j] <- pick } }
  W <- matrix(0, ncol(X), N_PERM); W[cbind(match(as.vector(idx), colnames(X)), rep(seq_len(N_PERM), each = k))] <- 1 / k
  hal_cols(obs, X %*% W) }

SC <- list(Coptis = c(berberine = "Berberine (single compound)"), skullcap = c(baicalin = "Baicalin (single compound)"),
           Rhubarb = c(catechin = "Catechin (single compound, rhubarb)", emodin = "Emodin (single compound, rhubarb)"))
LAB <- c(Coptis = "Coptis 3-compound mean", skullcap = "Scutellaria 10-compound mean", Rhubarb = "Rhubarb 10-compound mean")

run_scen <- function(scen) {
  L_mat <- if (scen == "S3") L_v4 else L_old
  ok <- if (scen == "S1") setdiff(allc, E) else allc                      # 可用化合物
  byplate <- split(ok, plate[ok])
  cand_fun_for <- function(pool) function(c0) {   # 與 26 相同：同批候選取該批全部（可用）化合物，不先和 pool 取交集
    bp <- byplate[[plate[[c0]]]]; if (is.null(bp)) bp <- character(0)
    if (scen == "S2") list(intersect(bp, names(sq)[sq == sq[[c0]]]), bp) else list(bp) }
  rows <- list()
  for (ver in c("excl", "all")) {
    set.seed(SEED)
    for (herb in c("Coptis", "skullcap", "Rhubarb")) { pr <- prep(L_mat, ver, herb); obs <- pr$obs; X <- pr$X
      cc0 <- intersect(map10 %>% filter(herb == !!herb, matched_by != "no_match") %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col), allc)
      cc <- intersect(cc0, ok)
      pool <- setdiff(ok, union(cc0, orig[[herb]]))
      if (length(cc)) { pred <- rowMeans(X[, cc, drop = FALSE], na.rm = TRUE); h <- hal_cols(obs, matrix(pred))
        nl <- strat_null(obs, X, cc, pool, cand_fun_for(pool))
        rows[[length(rows) + 1]] <- data.table(scenario = scen, ver = ver, test = paste(LAB[herb], "(stratified)"), n_compounds = length(cc), n_DEG = length(obs),
          concordance = conc(obs, pred), OR = h, null_median = median(nl), p = (sum(nl >= h) + 1) / (N_PERM + 1))
      } else rows[[length(rows) + 1]] <- data.table(scenario = scen, ver = ver, test = paste(LAB[herb], "(stratified)"), n_compounds = 0L, n_DEG = length(obs),
          concordance = NA_real_, OR = NA_real_, null_median = NA_real_, p = NA_real_)
      hs_all <- hal_cols(obs, X[, allc]); sub <- map10 %>% filter(herb == !!herb, !is.na(itcm_treat_col))
      pool_s <- setdiff(ok, union(unique(sub$itcm_treat_col), orig[[herb]]))
      for (cp in names(SC[[herb]])) { c1 <- sub$itcm_treat_col[sub$compound == cp][1]
        if (!(c1 %in% ok)) { rows[[length(rows) + 1]] <- data.table(scenario = scen, ver = ver, test = SC[[herb]][[cp]], n_compounds = 0L, n_DEG = length(obs),
            concordance = NA_real_, OR = NA_real_, null_median = NA_real_, p = NA_real_); next }
        ps <- if (scen == "S2") pool_s[sq[pool_s] == sq[[c1]]] else pool_s
        pool_hs <- hs_all[ps]
        rows[[length(rows) + 1]] <- data.table(scenario = scen, ver = ver, test = SC[[herb]][[cp]], n_compounds = 1L, n_DEG = length(obs),
          concordance = conc(obs, X[, c1]), OR = unname(hs_all[c1]), null_median = median(pool_hs), p = (sum(pool_hs >= hs_all[c1]) + 1) / (length(pool_hs) + 1)) } }
    pr <- prep(L_mat, ver, "SHXXT"); obs <- pr$obs; X <- pr$X
    cc0 <- intersect(map10 %>% filter(matched_by != "no_match") %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col), allc)
    cc <- intersect(cc0, ok); pool <- setdiff(ok, cc0)
    pred <- rowMeans(X[, cc, drop = FALSE], na.rm = TRUE); h <- hal_cols(obs, matrix(pred)); nl <- strat_null(obs, X, cc, pool, cand_fun_for(pool))
    rows[[length(rows) + 1]] <- data.table(scenario = scen, ver = ver, test = "23 compounds -> SHXXT, equal weight (stratified)", n_compounds = length(cc), n_DEG = length(obs),
      concordance = conc(obs, pred), OR = h, null_median = median(nl), p = (sum(nl >= h) + 1) / (N_PERM + 1))
    cat(format(Sys.time(), "%H:%M"), "done", scen, ver, "\n") }
  rbindlist(rows) }

res <- rbindlist(lapply(c("B", "S1", "S2", "S3"), run_scen))
res[, p_holm := { v <- rep(NA_real_, .N); ok <- !is.na(p); v[ok] <- p.adjust(p[ok], "holm", n = .N); v }, by = .(scenario, ver)]
fwrite(res, file.path(od, "primary8_itcm_sensitivity.csv"))
fwrite(data.table(treat = allc, excluded_E = allc %in% E, strength_frac_absz_gt2 = strength, strength_quartile = sq, batch = plate[allc]),
       file.path(od, "itcm_compound_E_strength.csv"))
options(width = 220)
print(res[, .(scenario, ver, test, k = n_compounds, n_DEG, conc = round(concordance, 3), OR = round(OR, 2), null = round(null_median, 2), p = signif(p, 3), holm = signif(p_holm, 3))])
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
