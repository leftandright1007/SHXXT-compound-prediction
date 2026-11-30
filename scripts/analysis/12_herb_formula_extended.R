# ==============================================================================
#   範圍限231（786-O因Mycoplasma污染不納入主要結論）
#
# 交叉對照版：算出「三藥材 x 三藥材」+「三藥材 x SHXXT」的完整方向一致率/OR矩陣，
#   檢驗「某藥材像SHXXT」是不是比「兩藥材互相像」更強，排除「什麼都跟什麼相關」
#   的共通壓力反應可能性。
# 組合線性模型：SHXXT_log2FC ~ Coptis_log2FC + Rhubarb_log2FC + skullcap_log2FC，
#   逐基因做多元迴歸，看三個單味藥合起來能不能比任一單方更解釋複方效應、各自係數
#   是否顯著。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")

de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
od <- outdir("12_herb_formula_extended")

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

compare_pair <- function(a_df, b_df) {
  a <- a_df %>% filter(!is.na(padj)) %>% dedup_by_symbol() %>%
    select(symbol, a_log2FC = log2FoldChange, a_padj = padj)
  b <- b_df %>% filter(!is.na(padj)) %>% dedup_by_symbol() %>%
    select(symbol, b_log2FC = log2FoldChange, b_padj = padj)
  m <- inner_join(a, b, by = "symbol")
  rho <- suppressWarnings(cor(m$a_log2FC, m$b_log2FC, method = "spearman", use = "complete.obs"))
  a_sig <- m %>% filter(a_padj < padj_cut, abs(a_log2FC) > lfc_cut)
  n_match <- sum(sign(a_sig$a_log2FC) == sign(a_sig$b_log2FC))
  a_up <- m$a_padj < padj_cut & m$a_log2FC >  lfc_cut
  a_dn <- m$a_padj < padj_cut & m$a_log2FC < -lfc_cut
  b_up <- m$b_log2FC > 0; b_dn <- m$b_log2FC < 0
  tab <- matrix(c(sum(a_up & b_up), sum(a_up & b_dn), sum(a_dn & b_up), sum(a_dn & b_dn)), 2, byrow = TRUE)
  ft <- tryCatch(fisher.test(tab), error = function(e) NULL)
  tibble(n_overlap = nrow(m), n_a_sig = nrow(a_sig),
         direction_concordance = ifelse(nrow(a_sig) > 0, round(n_match / nrow(a_sig), 3), NA_real_),
         spearman_rho = round(rho, 4),
         fisher_OR = if (!is.null(ft)) unname(ft$estimate) else NA_real_,
         fisher_p = if (!is.null(ft)) ft$p.value else NA_real_)
}

# ---- 交叉矩陣：四個標的（三藥材 + SHXXT）兩兩比對，231_new(all) ---------------
entities <- list(
  Coptis   = de_all$all[["231_new|Coptis"]],
  Rhubarb  = de_all$all[["231_new|Rhubarb"]],
  skullcap = de_all$all[["231_new|skullcap"]],
  SHXXT    = de_all$all[["231_new|SHXXT"]]
)
pairs <- expand.grid(a = names(entities), b = names(entities), stringsAsFactors = FALSE) %>%
  filter(a != b)
cross_matrix <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
  bind_cols(tibble(a = pairs$a[i], b = pairs$b[i]),
           compare_pair(entities[[pairs$a[i]]], entities[[pairs$b[i]]]))
}))
write_csv(cross_matrix, file.path(od, "cross_matrix_231_all.csv"))

# excl 版也做一次
entities_excl <- list(
  Coptis   = de_all$excl[["231_new|Coptis"]],
  Rhubarb  = de_all$excl[["231_new|Rhubarb"]],
  skullcap = de_all$excl[["231_new|skullcap"]],
  SHXXT    = de_all$excl[["231_new|SHXXT"]]
)
cross_matrix_excl <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
  bind_cols(tibble(a = pairs$a[i], b = pairs$b[i]),
           compare_pair(entities_excl[[pairs$a[i]]], entities_excl[[pairs$b[i]]]))
}))
write_csv(cross_matrix_excl, file.path(od, "cross_matrix_231_excl.csv"))

# ---- 組合線性模型：SHXXT ~ Coptis + Rhubarb + skullcap（逐基因log2FC）----------
fit_combined_lm <- function(ent) {
  base <- ent$SHXXT %>% filter(!is.na(padj)) %>% dedup_by_symbol() %>%
    select(symbol, SHXXT = log2FoldChange)
  for (h in c("Coptis", "Rhubarb", "skullcap")) {
    hd <- ent[[h]] %>% filter(!is.na(padj)) %>% dedup_by_symbol() %>%
      select(symbol, !!h := log2FoldChange)
    base <- base %>% inner_join(hd, by = "symbol")
  }
  fit_full <- lm(SHXXT ~ Coptis + Rhubarb + skullcap, data = base)
  fit_single <- lapply(c("Coptis", "Rhubarb", "skullcap"), function(h) {
    f <- as.formula(paste("SHXXT ~", h))
    lm(f, data = base)
  })
  names(fit_single) <- c("Coptis", "Rhubarb", "skullcap")

  r2_tbl <- tibble(
    model = c("合併(三藥材)", paste0("單獨_", names(fit_single))),
    adj_r2 = c(summary(fit_full)$adj.r.squared,
              vapply(fit_single, function(f) summary(f)$adj.r.squared, numeric(1))),
    n_genes = nrow(base)
  )
  coef_tbl <- broom_like_coef(fit_full)
  list(r2 = r2_tbl, coef = coef_tbl, n_genes = nrow(base))
}
broom_like_coef <- function(fit) {
  s <- summary(fit)$coefficients
  tibble(term = rownames(s), estimate = s[, 1], std_error = s[, 2],
         t_value = s[, 3], p_value = s[, 4])
}

res_all <- fit_combined_lm(entities)
res_excl <- fit_combined_lm(entities_excl)
write_csv(res_all$r2 %>% mutate(set = "all"), file.path(od, "combined_lm_r2_all.csv"))
write_csv(res_all$coef %>% mutate(set = "all"), file.path(od, "combined_lm_coef_all.csv"))
write_csv(res_excl$r2 %>% mutate(set = "excl"), file.path(od, "combined_lm_r2_excl.csv"))
write_csv(res_excl$coef %>% mutate(set = "excl"), file.path(od, "combined_lm_coef_excl.csv"))

message("\n==== 12 完成 ====")
message("--- 交叉矩陣 (231 all) ---")
print(as.data.frame(cross_matrix))
message("--- 組合線性模型 R2 (all) ---")
print(as.data.frame(res_all$r2))
message("--- 組合線性模型係數 (all) ---")
print(as.data.frame(res_all$coef))
message("--- 組合線性模型 R2 (excl) ---")
print(as.data.frame(res_excl$r2))
