# ==============================================================================
#
#   其他模式。07號腳本挑出的「最像的成分」是看過真實DEG之後才回頭挑的（後見之明、
#   獨立標準，重新定義「最強成分」：
#     模式一：等權重平均（沿用06號，所有成分log2FC平均）
#     模式二：含量加權平均（用 ccTCM 資料庫裡的文獻定量含量百分比當權重）
#     模式三：含量最高的單一成分（只用該成分的log2FC，不平均）
#             自己的效應量，例如平均|log2FC|最大，或padj<0.05基因數最多）
#
# 含量資料來源：
#   ccTCM/claud整理_附程式碼/herb_ingredient_cctcm.tsv（文獻定量，prop_in_med欄位）
#     黃連：Berberine 5.3~7.8%(mid 6.55)、Palmatine 1.3~1.9%(mid 1.60)、
#           Tetrahydrocoptisine 無資料(ccTCM只有同科但不同分子的coptisine，不可互代)
#     黃芩：Baicalin 9.4~18.0%(mid 13.70)、Wogonoside 1.3~3.0%(mid 2.15)、
#           Baicalein 0.18~3.10%(mid 1.64)、Luteolin 1.1~1.2%(mid 1.15)、
#           Wogonin 0.05~0.99%(mid 0.52)
#     大黃：Catechin ~1.20%(point)、Resveratrol 無資料（ccTCM只有其醣苷衍生物）、
#           Epicatechin 0.01~1.70%(mid 0.855)、Aloe-emodin 0.02~0.80%(mid 0.41)、
#           Chrysophanol 0.01~0.17%(mid 0.09)、Rhein 0.01~0.10%(mid 0.055)、
#           Emodin 0.01~0.07%(mid 0.04)
# ==============================================================================
source("00_config.R", encoding = "UTF-8")

long_sig <- read_csv(file.path(outdir("06_herb_comparison"), "ITCM_compound_signatures_long.csv"),
                     show_col_types = FALSE)
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
od <- outdir("08_prediction_modes")

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

targets <- list(
  Coptis = list(`786O_new` = de_all$all[["786O_new|Coptis"]],
                `231_new(all)` = de_all$all[["231_new|Coptis"]],
                `231_new(excl)` = de_all$excl[["231_new|Coptis"]]),
  Rhubarb = list(`786O_new` = de_all$all[["786O_new|Rhubarb"]],
                 `231_new(all)` = de_all$all[["231_new|Rhubarb"]],
                 `231_new(excl)` = de_all$excl[["231_new|Rhubarb"]]),
  skullcap = list(`786O_new` = de_all$all[["786O_new|skullcap"]],
                  `231_new(all)` = de_all$all[["231_new|skullcap"]],
                  `231_new(excl)` = de_all$excl[["231_new|skullcap"]])
)

# ---- 文獻定量含量（%），來源 ccTCM，無資料者設NA ------------------------------
content_pct <- tribble(
  ~herb,      ~compound,                  ~content_mid_pct,
  "Coptis",   "Berberine hydrochloride",  6.55,
  "Coptis",   "Palmatine hydrochloride",  1.60,
  "Coptis",   "Tetrahydrocoptisine",      NA_real_,
  "skullcap", "Baicalin",                 13.70,
  "skullcap", "Wogonoside",               2.15,
  "skullcap", "Baicalein",                1.64,
  "skullcap", "Luteolin",                 1.15,
  "skullcap", "Wogonin",                  0.52,
  "Rhubarb",  "(+)-Catechin Hydrate",     1.20,
  "Rhubarb",  "Resveratrol",              NA_real_,
  "Rhubarb",  "EC;Epicatechin",           0.855,
  "Rhubarb",  "Aloeemodin",               0.41,
  "Rhubarb",  "Chrysophanol",             0.09,
  "Rhubarb",  "Rhein",                    0.055,
  "Rhubarb",  "Emodin",                   0.04
)
write_csv(content_pct, file.path(od, "compound_content_pct_ccTCM.csv"))

own_strength <- long_sig %>% filter(!is.na(log2FC)) %>%
  group_by(herb, compound) %>%
  summarise(mean_abs_log2FC = mean(abs(log2FC), na.rm = TRUE),
           n_sig_fdr05 = sum(FDR < 0.05, na.rm = TRUE), .groups = "drop")
write_csv(own_strength, file.path(od, "compound_own_MCF7_strength.csv"))

# ---- 建立四種模式的「藥材預測訊號」 --------------------------------------------
build_mode_signature <- function(h) {
  sig_h <- long_sig %>% filter(herb == h, !is.na(log2FC))

  # 模式一：等權重平均
  mode1 <- sig_h %>% group_by(symbol) %>% summarise(pred = mean(log2FC), .groups = "drop")

  # 模式二：含量加權平均（只用有含量資料的成分；權重=含量中點，正規化後加權平均）
  w <- content_pct %>% filter(herb == h, !is.na(content_mid_pct))
  mode2 <- sig_h %>% inner_join(w %>% select(compound, content_mid_pct), by = "compound") %>%
    group_by(symbol) %>%
    summarise(pred = weighted.mean(log2FC, w = content_mid_pct), .groups = "drop")

  # 模式三：含量最高的單一成分
  top_compound_content <- w %>% slice_max(content_mid_pct, n = 1, with_ties = FALSE) %>% pull(compound)
  mode3 <- sig_h %>% filter(compound == top_compound_content) %>% select(symbol, pred = log2FC)

  # 模式四：MCF7自身訊號最強的單一成分（以mean|log2FC|排序）
  s <- own_strength %>% filter(herb == h) %>% slice_max(mean_abs_log2FC, n = 1, with_ties = FALSE)
  top_compound_own <- s$compound[1]
  mode4 <- sig_h %>% filter(compound == top_compound_own) %>% select(symbol, pred = log2FC)

  list(
    `模式一_等權重平均`               = mode1,
    `模式二_含量加權平均`             = mode2,
    `模式三_含量最高單一成分`         = list(sig = mode3, compound = top_compound_content),
    `模式四_MCF7自身訊號最強單一成分` = list(sig = mode4, compound = top_compound_own)
  )
}

compare_mode <- function(de_df, pred_df) {
  d <- de_df %>% filter(!is.na(padj)) %>% dedup_by_symbol()
  m <- inner_join(d, pred_df %>% filter(!is.na(pred)), by = "symbol")
  rho <- suppressWarnings(cor(m$log2FoldChange, m$pred, method = "spearman", use = "complete.obs"))
  sig_de <- m %>% filter(padj < padj_cut, abs(log2FoldChange) > lfc_cut, pred != 0)
  n_match <- sum(sign(sig_de$log2FoldChange) == sign(sig_de$pred))
  our_up <- m$padj < padj_cut & m$log2FoldChange >  lfc_cut
  our_dn <- m$padj < padj_cut & m$log2FoldChange < -lfc_cut
  pred_up <- m$pred > 0; pred_dn <- m$pred < 0
  ft <- tryCatch(fisher.test(matrix(c(sum(our_up & pred_up), sum(our_up & pred_dn),
                                      sum(our_dn & pred_up), sum(our_dn & pred_dn)), 2, byrow = TRUE)),
                 error = function(e) NULL)
  tibble(n_genes_overlap = nrow(m), n_sig_de_with_prediction = nrow(sig_de),
         direction_concordance = ifelse(nrow(sig_de) > 0, round(n_match / nrow(sig_de), 3), NA_real_),
         spearman_rho = round(rho, 4),
         fisher_p = if (!is.null(ft)) ft$p.value else NA_real_,
         fisher_OR = if (!is.null(ft)) unname(ft$estimate) else NA_real_)
}

all_results <- list()
mode_note <- list()
for (h in names(targets)) {
  modes <- build_mode_signature(h)
  for (mode_name in names(modes)) {
    mm <- modes[[mode_name]]
    if (is.list(mm) && !is.data.frame(mm)) {
      pred_df <- mm$sig
      mode_note[[paste(h, mode_name)]] <- mm$compound
    } else {
      pred_df <- mm
      mode_note[[paste(h, mode_name)]] <- NA_character_
    }
    for (ctx in names(targets[[h]])) {
      res <- compare_mode(targets[[h]][[ctx]], pred_df)
      all_results[[length(all_results) + 1]] <- bind_cols(
        tibble(herb = h, mode = mode_name,
               selected_compound = mode_note[[paste(h, mode_name)]], contrast = ctx), res)
    }
  }
}
result <- bind_rows(all_results)
write_csv(result, file.path(od, "mode_comparison_results.csv"))

message("\n==== 四種預測模式比較（依藥材、依contrast）====")
print(as.data.frame(result %>%
  select(herb, mode, selected_compound, contrast, direction_concordance, fisher_OR, fisher_p, spearman_rho)),
  row.names = FALSE)

# ---- 摘要：每個藥材，哪個模式平均表現最好（以log(OR)平均，跨三個contrast）-----
summary_by_mode <- result %>% filter(!is.na(fisher_OR), fisher_OR > 0) %>%
  group_by(herb, mode, selected_compound) %>%
  summarise(mean_log_OR = mean(log(fisher_OR)), n_contrasts_sig_p05 = sum(fisher_p < 0.05, na.rm = TRUE),
           .groups = "drop") %>%
  arrange(herb, desc(mean_log_OR))
write_csv(summary_by_mode, file.path(od, "mode_ranking_summary.csv"))
message("\n==== 每個藥材四種模式排名（依平均log(OR)，跨786O/231all/231excl）====")
print(as.data.frame(summary_by_mode), row.names = FALSE)

message("\n==== 08 完成：results/08_prediction_modes/ ====")
