# ==============================================================================
#   範圍限231（786-O因Mycoplasma污染不納入）
#
# 把三個藥材的全部成分（ccTCM版，10號腳本配對結果）合在一起，當作「整方SHXXT」的
# 成分集合，用三種權重法算出一個「成分預測訊號」，直接對照真實SHXXT DEG（跳過
# 單味藥這一層），並做隨機成分對照（permutation）。
#
#   權重一：等權重——全部成分(ccTCM版匹配到的)平均
#   權重二：ccTCM含量加權——用文獻定量含量中點%當權重
#   權重三：MCF7自身訊號強度加權——用成分在ITCM自己的平均|log2FC|當權重
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table) })
set.seed(20261019)

de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
od <- outdir("13_compound_to_formula")
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"),
                  show_col_types = FALSE)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_meta_path <- "data/ITCM/metadata.txt"
full_log2 <- fread(itcm_log2_path)
itcm_meta <- fread(itcm_meta_path)
treat_col_name <- grep("Treat", names(itcm_meta), value = TRUE)[1]
all_treat_cols <- intersect(unique(na.omit(itcm_meta[[treat_col_name]])), names(full_log2))

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}
gene_ids <- full_log2$gene_id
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
exact_or_p_vec <- function(de_vec, pred) {
  ok <- de_vec$has_de & !is.na(pred)
  pred_up <- ok & pred > 0; pred_dn <- ok & pred < 0
  tab <- matrix(c(sum(de_vec$up & pred_up), sum(de_vec$up & pred_dn),
                  sum(de_vec$dn & pred_up), sum(de_vec$dn & pred_dn)), 2, byrow = TRUE)
  if (any(rowSums(tab) == 0) || any(colSums(tab) == 0)) return(list(OR = NA_real_, p = NA_real_, n_overlap = sum(ok)))
  ft <- fisher.test(tab)
  list(OR = unname(ft$estimate), p = ft$p.value, n_overlap = sum(ok))
}

# ---- 全方成分集合（ccTCM版，三藥材合併去重）-----------------------------------
all_compounds <- map10 %>% filter(matched_by != "no_match") %>%
  distinct(itcm_treat_col, .keep_all = TRUE) %>%
  select(itcm_treat_col, content_mid_pct, herb)
all_compounds <- all_compounds %>% filter(itcm_treat_col %in% names(full_log2))
message("整方成分集合（ccTCM版，去重）：", nrow(all_compounds), " 個成分")
write_csv(all_compounds, file.path(od, "formula_compound_set.csv"))

mat_all <- as.matrix(full_log2[, all_compounds$itcm_treat_col, with = FALSE])
rownames(mat_all) <- full_log2$gene_id

own_strength <- tibble(itcm_treat_col = all_compounds$itcm_treat_col,
                       mean_abs_log2FC = colMeans(abs(mat_all), na.rm = TRUE))
all_compounds <- all_compounds %>% left_join(own_strength, by = "itcm_treat_col")

weight1 <- rep(1, nrow(all_compounds))                      # 等權重
weight2 <- all_compounds$content_mid_pct                    # 含量加權（NA的成分權重視為0）
weight2[is.na(weight2)] <- 0
weight3 <- all_compounds$mean_abs_log2FC                     # MCF7自身訊號強度加權

weighted_sig <- function(w) {
  w <- w / sum(w, na.rm = TRUE)
  wm <- matrix(w, nrow = nrow(mat_all), ncol = length(w), byrow = TRUE)
  wm[is.na(mat_all)] <- NA
  num <- rowSums(mat_all * wm, na.rm = TRUE)
  den <- rowSums(wm, na.rm = TRUE)
  ifelse(den > 0, num / den, NA_real_)   # 向量，與 gene_ids 同序
}

targets_SHXXT <- list(`231_new(all)` = de_all$all[["231_new|SHXXT"]],
                      `231_new(excl)` = de_all$excl[["231_new|SHXXT"]])
de_vectors_SHXXT <- lapply(targets_SHXXT, prep_de_vectors)

weight_results <- bind_rows(lapply(list(
  list(name = "權重一_等權重", w = weight1),
  list(name = "權重二_ccTCM含量加權", w = weight2),
  list(name = "權重三_MCF7自身訊號加權", w = weight3)
), function(wi) {
  pred <- weighted_sig(wi$w)
  bind_rows(lapply(names(targets_SHXXT), function(ctx) {
    r <- exact_or_p_vec(de_vectors_SHXXT[[ctx]], pred)
    tibble(weight_scheme = wi$name, contrast = ctx, n_overlap = r$n_overlap,
           fisher_OR = r$OR, fisher_p = r$p)
  }))
}))
write_csv(weight_results, file.path(od, "weight_scheme_results.csv"))

# ---- 隨機成分對照：跟真正的全方成分集合同樣大小(k)，從全ITCM資料庫隨機抽 -------
k <- nrow(all_compounds)
pool <- setdiff(all_treat_cols, all_compounds$itcm_treat_col)
n_perm <- 1000
perm_or <- numeric(n_perm)
ctx1 <- names(targets_SHXXT)[1]
dv1 <- de_vectors_SHXXT[[ctx1]]
for (p in seq_len(n_perm)) {
  samp_cols <- sample(pool, k)
  mat_p <- as.matrix(full_log2[, samp_cols, with = FALSE])
  pred_p <- rowMeans(mat_p, na.rm = TRUE)
  perm_or[p] <- fast_or_vec(dv1, pred_p)
}
real_or_exact <- weight_results %>% filter(weight_scheme == "權重一_等權重", contrast == ctx1) %>% pull(fisher_OR)
sig_mode1 <- weighted_sig(weight1)
real_or_fast <- fast_or_vec(dv1, sig_mode1)
perm_valid <- perm_or[!is.na(perm_or)]
emp_p <- mean(perm_valid >= real_or_fast, na.rm = TRUE)
perm_summary <- tibble(k_compounds = k, n_perm = length(perm_valid),
                       real_OR_exact_fisher = real_or_exact, real_OR_fast_forperm = real_or_fast,
                       perm_OR_median = median(perm_valid), perm_OR_95pct = quantile(perm_valid, 0.95),
                       empirical_p = emp_p)
write_csv(tibble(permuted_OR = perm_or), file.path(od, "permutation_null_tier3.csv"))
write_csv(perm_summary, file.path(od, "permutation_summary_tier3.csv"))

message("\n==== 13 完成 ====")
print(as.data.frame(weight_results))
print(as.data.frame(perm_summary))
