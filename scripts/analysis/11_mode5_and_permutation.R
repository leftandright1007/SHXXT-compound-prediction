# ==============================================================================
# 11_mode5_and_permutation.R — 成分->單味藥：第5種模式(ccTCM全成分平均) + 隨機成分
#
# 模式五：用10號腳本建立的「ccTCM全成分對ITCM」清單（不限原本手動挑的15個），
#   等權重平均，跟06-08號的四種模式放在一起比較。
# 隨機成分對照：對每個藥材，從ITCM全部可用成分（扣除該藥材自己已配對到的成分）
#   隨機抽出k個（k=該藥材ccTCM版匹配到的成分數），算等權重平均訊號，跟藥材真實
#   DEG比對出一個OR；重複1000次建立虛無分布，看藥材「自己的」成分平均OR落在這個
#   虛無分布的第幾百分位（經驗p值）。只限231（786-O因Mycoplasma污染不納入）。
#
# 效能注記：permutation迴圈內一律用預先算好的向量＋base R比對，不在迴圈內重複呼叫
# 修正後迴圈本體只剩向量化運算，千次僅需數秒）。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(tidyr) })
set.seed(20261019)

de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
od <- outdir("11_mode5_permutation")
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"),
                  show_col_types = FALSE)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_meta_path <- "data/ITCM/metadata.txt"
itcm_meta <- fread(itcm_meta_path)
treat_col_name <- grep("Treat", names(itcm_meta), value = TRUE)[1]

message("一次性讀入完整 ITCM_log2.txt 供permutation抽樣用（避免重複讀170MB檔）...")
full_log2 <- fread(itcm_log2_path)
gene_ids <- full_log2$gene_id
all_treat_cols <- intersect(unique(na.omit(itcm_meta[[treat_col_name]])), names(full_log2))
message("矩陣中可抽樣的成分欄位數：", length(all_treat_cols))

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

# ---- 預先把DE資料對齊到 gene_ids 向量（只做一次，供permutation重複使用）-------
prep_de_vectors <- function(de_df) {
  d <- de_df %>% filter(!is.na(padj)) %>% dedup_by_symbol()
  idx <- match(d$symbol, gene_ids)
  keep <- !is.na(idx)
  d <- d[keep, ]; idx <- idx[keep]
  up <- rep(FALSE, length(gene_ids)); up[idx] <- d$padj < padj_cut & d$log2FoldChange >  lfc_cut
  dn <- rep(FALSE, length(gene_ids)); dn[idx] <- d$padj < padj_cut & d$log2FoldChange < -lfc_cut
  has_de <- rep(FALSE, length(gene_ids)); has_de[idx] <- TRUE
  list(up = up, dn = dn, has_de = has_de)
}

fast_or_vec <- function(de_vec, pred) {
  ok <- de_vec$has_de & !is.na(pred)
  pred_up <- ok & pred > 0; pred_dn <- ok & pred < 0
  a <- sum(de_vec$up & pred_up); b <- sum(de_vec$up & pred_dn)
  c_ <- sum(de_vec$dn & pred_up); d_ <- sum(de_vec$dn & pred_dn)
  ((a + 0.5) * (d_ + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}

# 精確Fisher（只用於報告真實結果，不用於1000次permutation迴圈）
exact_or_p <- function(de_vec, pred) {
  ok <- de_vec$has_de & !is.na(pred)
  pred_up <- ok & pred > 0; pred_dn <- ok & pred < 0
  tab <- matrix(c(sum(de_vec$up & pred_up), sum(de_vec$up & pred_dn),
                  sum(de_vec$dn & pred_up), sum(de_vec$dn & pred_dn)), 2, byrow = TRUE)
  if (any(rowSums(tab) == 0) || any(colSums(tab) == 0)) return(list(OR = NA_real_, p = NA_real_))
  ft <- fisher.test(tab)
  list(OR = unname(ft$estimate), p = ft$p.value)
}

targets_231 <- list(
  Coptis   = list(`231_new(all)` = de_all$all[["231_new|Coptis"]],
                  `231_new(excl)` = de_all$excl[["231_new|Coptis"]]),
  Rhubarb  = list(`231_new(all)` = de_all$all[["231_new|Rhubarb"]],
                  `231_new(excl)` = de_all$excl[["231_new|Rhubarb"]]),
  skullcap = list(`231_new(all)` = de_all$all[["231_new|skullcap"]],
                  `231_new(excl)` = de_all$excl[["231_new|skullcap"]])
)
de_vectors <- lapply(targets_231, function(ctx_list) lapply(ctx_list, prep_de_vectors))

herbs <- c("Coptis", "Rhubarb", "skullcap")
mode5_results <- list()
perm_results <- list()

for (h in herbs) {
  matched <- map10 %>% filter(herb == h, matched_by != "no_match") %>%
    distinct(itcm_treat_col) %>% pull(itcm_treat_col)
  matched <- intersect(matched, names(full_log2))
  message(h, "：ccTCM版匹配到 ", length(matched), " 個不重複ITCM成分")

  mat_h <- as.matrix(full_log2[, matched, with = FALSE])
  pred5 <- rowMeans(mat_h, na.rm = TRUE)

  for (ctx in names(targets_231[[h]])) {
    ex <- exact_or_p(de_vectors[[h]][[ctx]], pred5)
    mode5_results[[paste(h, ctx)]] <- tibble(herb = h, contrast = ctx,
                                             mode = "模式五_ccTCM全成分平均",
                                             n_compounds = length(matched),
                                             fisher_OR = ex$OR, fisher_p = ex$p)
  }

  # ---- 隨機成分對照（permutation，向量化快速版）------------------------------
  pool <- setdiff(all_treat_cols, matched)
  k <- length(matched)
  n_perm <- 1000
  ctx1 <- names(targets_231[[h]])[1]
  dv1 <- de_vectors[[h]][[ctx1]]
  perm_or <- numeric(n_perm)
  for (p in seq_len(n_perm)) {
    samp_cols <- sample(pool, k)
    mat_p <- as.matrix(full_log2[, samp_cols, with = FALSE])
    pred_p <- rowMeans(mat_p, na.rm = TRUE)
    perm_or[p] <- fast_or_vec(dv1, pred_p)
  }
  real_or_exact <- mode5_results[[paste(h, ctx1)]]$fisher_OR
  real_or_fast <- fast_or_vec(dv1, pred5)
  perm_valid <- perm_or[!is.na(perm_or)]
  emp_p <- mean(perm_valid >= real_or_fast, na.rm = TRUE)
  perm_results[[h]] <- tibble(herb = h, k_compounds = k, n_perm = length(perm_valid),
                              real_OR_exact_fisher = real_or_exact, real_OR_fast_forperm = real_or_fast,
                              perm_OR_median = median(perm_valid),
                              perm_OR_95pct = quantile(perm_valid, 0.95, na.rm = TRUE),
                              empirical_p = emp_p)
  write_csv(tibble(permuted_OR = perm_or), file.path(od, paste0("permutation_null_", h, ".csv")))
  message("  ", h, " permutation 完成（", n_perm, "次）")
}

mode5_df <- bind_rows(mode5_results)
write_csv(mode5_df, file.path(od, "mode5_results.csv"))
perm_df <- bind_rows(perm_results)
write_csv(perm_df, file.path(od, "permutation_summary.csv"))

message("\n==== 11 完成 ====")
print(as.data.frame(mode5_df))
print(as.data.frame(perm_df))
