# ==============================================================================
#
#   data/ITCM\metadata.txt
#     化合物名稱 -> Treat樣本欄位、Control樣本欄位 的對照表
#   data/ITCM\
#     sur_deg_cat\data_for_pv_20260602\ITCM_data\{ITCM_log2.txt, ITCM_fdr.txt}
#     每個「Treat樣本欄位」已經是該成分 vs 其專屬DMSO對照 算好的 log2FC／FDR
#      因為這是MCF7對成分的擾動訊號，不受下游比對哪個癌症類型影響，故只用一份即可）
#
#   黃連 Coptis   ：Berberine hydrochloride、Palmatine hydrochloride、Tetrahydrocoptisine
#   黃芩 skullcap ：Baicalin、Wogonoside、Baicalein、Luteolin、Wogonin
#   大黃 Rhubarb  ：(+)-Catechin Hydrate、Resveratrol、EC;Epicatechin、Aloeemodin、
#                   Chrysophanol、Rhein、Emodin
#
# 做法：
#   (A) 每個藥材的「預測方向」＝該藥材所有成分log2FC的平均（只用有資料的成分平均，
#       到三個藥材的contrast）。
#   (D) 輸出一份多工作表Excel：每個藥材一個sheet，逐基因列出「各成分的log2FC/FDR、
#       藥材平均預測值」與「各真實DEG contrast的log2FC/padj」並排，方便人工比對。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
.install_if_missing(cran = c("data.table", "writexl"))
suppressPackageStartupMessages({ library(data.table); library(writexl); library(tidyr) })

de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
od <- outdir("06_herb_comparison")
strip_ver <- function(x) sub("\\..*$", "", x)

# ---- 成分-藥材對應（含ITCM metadata裡的確切Treat欄位名）----------------------
compound_map <- tribble(
  ~herb,      ~compound,                     ~treat_col,
  "Coptis",   "Berberine hydrochloride",     "S17S8",
  "Coptis",   "Palmatine hydrochloride",     "S6S16",
  "Coptis",   "Tetrahydrocoptisine",         "S3S27",
  "skullcap", "Baicalin",                    "S1",
  "skullcap", "Wogonoside",                  "S2S16",
  "skullcap", "Baicalein",                   "S8S25",
  "skullcap", "Luteolin",                    "S5S10",
  "skullcap", "Wogonin",                     "S4S14",
  "Rhubarb",  "(+)-Catechin Hydrate",        "S11S20",
  "Rhubarb",  "Resveratrol",                 "S4S3",
  "Rhubarb",  "EC;Epicatechin",              "S15S15",
  "Rhubarb",  "Aloeemodin",                  "S9S4",
  "Rhubarb",  "Chrysophanol",                "S7S15",
  "Rhubarb",  "Rhein",                       "S9S9",
  "Rhubarb",  "Emodin",                      "S9S1"
)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_fdr_path  <- "data/ITCM/ITCM_fdr.txt"
stopifnot(file.exists(itcm_log2_path), file.exists(itcm_fdr_path))

cols_needed <- c("gene_id", compound_map$treat_col)
message("讀取 ITCM_log2.txt（只取需要的欄位）...")
log2_dt <- fread(itcm_log2_path, select = cols_needed)
message("讀取 ITCM_fdr.txt（只取需要的欄位）...")
fdr_dt  <- fread(itcm_fdr_path, select = cols_needed)
stopifnot("ITCM_log2 與 ITCM_fdr 基因順序不一致" = identical(log2_dt$gene_id, fdr_dt$gene_id))

# ---- 整理成長格式：herb, compound, symbol, log2FC, FDR -------------------------
long_sig <- bind_rows(lapply(seq_len(nrow(compound_map)), function(i) {
  cc <- compound_map$treat_col[i]
  tibble(herb = compound_map$herb[i], compound = compound_map$compound[i],
         symbol = log2_dt$gene_id, log2FC = log2_dt[[cc]], FDR = fdr_dt[[cc]])
}))
write_csv(long_sig, file.path(od, "ITCM_compound_signatures_long.csv"))

# ---- 每個藥材：成分平均 = 預測方向 ---------------------------------------------
herb_pred <- long_sig %>% filter(!is.na(log2FC)) %>%
  group_by(herb, symbol) %>%
  summarise(n_compounds = n(), pred_log2FC = mean(log2FC), .groups = "drop")
write_csv(herb_pred, file.path(od, "herb_predicted_signature.csv"))
message("各藥材預測訊號基因數：")
print(herb_pred %>% count(herb))

# ---- 真實DEG目標（herb x stratum x set）---------------------------------------
targets <- list(
  Coptis = list(
    `786O_new`        = de_all$all[["786O_new|Coptis"]],
    `231_new(all)`    = de_all$all[["231_new|Coptis"]],
    `231_new(excl)`   = de_all$excl[["231_new|Coptis"]]
  ),
  Rhubarb = list(
    `786O_new`        = de_all$all[["786O_new|Rhubarb"]],
    `231_new(all)`    = de_all$all[["231_new|Rhubarb"]],
    `231_new(excl)`   = de_all$excl[["231_new|Rhubarb"]]
  ),
  skullcap = list(
    `786O_new`        = de_all$all[["786O_new|skullcap"]],
    `231_new(all)`    = de_all$all[["231_new|skullcap"]],
    `231_new(excl)`   = de_all$excl[["231_new|skullcap"]]
  )
)

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

compare_prediction <- function(de_df, pred_df, min_count = 1) {
  d <- de_df %>% filter(!is.na(padj)) %>% dedup_by_symbol()
  m <- inner_join(d, pred_df %>% filter(n_compounds >= min_count), by = "symbol")
  rho <- suppressWarnings(cor(m$log2FoldChange, m$pred_log2FC, method = "spearman", use = "complete.obs"))
  sig_de <- m %>% filter(padj < padj_cut, abs(log2FoldChange) > lfc_cut, pred_log2FC != 0)
  n_match <- sum(sign(sig_de$log2FoldChange) == sign(sig_de$pred_log2FC))
  our_up <- m$padj < padj_cut & m$log2FoldChange >  lfc_cut
  our_dn <- m$padj < padj_cut & m$log2FoldChange < -lfc_cut
  pred_up <- m$pred_log2FC > 0; pred_dn <- m$pred_log2FC < 0
  ft <- tryCatch(fisher.test(matrix(c(sum(our_up & pred_up), sum(our_up & pred_dn),
                                      sum(our_dn & pred_up), sum(our_dn & pred_dn)), 2, byrow = TRUE)),
                 error = function(e) NULL)
  tibble(n_genes_overlap = nrow(m), n_sig_de_with_prediction = nrow(sig_de),
         n_direction_match = n_match,
         direction_concordance = ifelse(nrow(sig_de) > 0, round(n_match / nrow(sig_de), 3), NA_real_),
         spearman_rho_all_genes = round(rho, 4),
         fisher_p = if (!is.null(ft)) ft$p.value else NA_real_,
         fisher_OR = if (!is.null(ft)) unname(ft$estimate) else NA_real_)
}

pred_summary <- bind_rows(lapply(names(targets), function(h) {
  pred_df <- herb_pred %>% filter(herb == h)
  bind_rows(lapply(names(targets[[h]]), function(ctx) {
    de_df <- targets[[h]][[ctx]]
    bind_cols(tibble(herb = h, contrast = ctx), compare_prediction(de_df, pred_df))
  }))
}))
write_csv(pred_summary, file.path(od, "A_prediction_vs_observed_direction.csv"))

prior_root <- normalizePath(file.path(root, "..", "SHXXT論文1"), winslash = "/", mustWork = TRUE)
f_reg_kirc <- file.path(prior_root, "data_for_pv_20260602_KIRC", "調控需求.xlsx")
f_reg_general <- file.path(prior_root, "data_for_pv_20260602", "調控需求.xlsx")
suppressPackageStartupMessages({ library(readxl) })
cancer_types <- c("BLCA","BRCA","CESC","CHOL","COAD","ESCA","GBM","HNSC","KICH","KIRC",
                  "KIRP","LIHC","LUAD","LUSC","PAAD","PCPG","PRAD","READ","SARC","SKCM",
                  "STAD","THCA","THYM","UCEC")
read_block1 <- function(path, sheet) {
  d <- read_excel(path, sheet = sheet, col_names = FALSE, skip = 2, n_max = Inf, col_types = "text")
  d <- d[, seq_len(2 + length(cancer_types))]
  names(d) <- c("ensg_id", "gene_name", cancer_types)
  d
}
read_kirc_requirement <- function(path, label) {
  reg <- read_block1(path, "調控需求11177"); hr <- read_block1(path, "HR權重11177")
  tibble(symbol = reg[["gene_name"]], kirc_required_dir = reg[["KIRC"]],
         kirc_hr_weight = suppressWarnings(as.numeric(hr[["KIRC"]])), version = label)
}
req_general <- read_kirc_requirement(f_reg_general, "general")
req_kirc_mv <- read_kirc_requirement(f_reg_kirc, "kirc_multivariate")

score_against_requirement <- function(de_df, req_df) {
  d <- de_df %>% filter(!is.na(padj), padj < padj_cut, abs(log2FoldChange) > lfc_cut) %>%
    dedup_by_symbol() %>%
    mutate(obs_dir = ifelse(log2FoldChange > 0, "U", "D"))
  req_df <- req_df %>% filter(!is.na(kirc_required_dir)) %>% distinct(symbol, .keep_all = TRUE)
  m <- inner_join(d, req_df, by = "symbol")
  m$good <- m$obs_dir == m$kirc_required_dir
  m$signed_weight <- ifelse(m$good, m$kirc_hr_weight, -m$kirc_hr_weight)
  tibble(n_sig_de = nrow(d), n_with_requirement = nrow(m),
         n_good = sum(m$good), n_bad = sum(!m$good), score = sum(m$signed_weight, na.rm = TRUE))
}

score_summary <- bind_rows(lapply(names(targets), function(h) {
  bind_rows(lapply(names(targets[[h]]), function(ctx) {
    de_df <- targets[[h]][[ctx]]
    bind_rows(
      bind_cols(tibble(herb = h, contrast = ctx, requirement_version = "general"),
               score_against_requirement(de_df, req_general)),
      bind_cols(tibble(herb = h, contrast = ctx, requirement_version = "kirc_multivariate"),
               score_against_requirement(de_df, req_kirc_mv))
    )
  }))
}))
write_csv(score_summary, file.path(od, "B_KIRC_realignment_score.csv"))

# ---- (D) 拼成逐基因的對照Excel（每個藥材一個sheet）-----------------------------
build_sheet <- function(h) {
  sig_wide <- long_sig %>% filter(herb == h) %>%
    select(compound, symbol, log2FC, FDR) %>%
    pivot_wider(names_from = compound, values_from = c(log2FC, FDR), names_vary = "slowest")
  pred_df <- herb_pred %>% filter(herb == h) %>% select(symbol, n_compounds, pred_log2FC)

  obs_wide <- sig_wide %>% select(symbol) %>% distinct()
  for (ctx in names(targets[[h]])) {
    de_df <- targets[[h]][[ctx]] %>% dedup_by_symbol() %>%
      select(symbol, log2FoldChange, padj) %>%
      rename(!!paste0("obs_log2FC_", ctx) := log2FoldChange,
             !!paste0("obs_padj_", ctx) := padj)
    obs_wide <- obs_wide %>% left_join(de_df, by = "symbol")
  }
  sig_wide %>% left_join(pred_df, by = "symbol") %>% left_join(obs_wide, by = "symbol") %>%
    arrange(desc(abs(pred_log2FC)))
}

sheets <- lapply(c("Coptis", "Rhubarb", "skullcap"), build_sheet)
names(sheets) <- c("Coptis_黃連", "Rhubarb_大黃", "skullcap_黃芩")
sheets[["A_預測vs實測摘要"]] <- pred_summary
sheets[["B_KIRC對齊分數"]] <- score_summary
write_xlsx(sheets, file.path(od, "單味藥_預測vs實測_比對.xlsx"))

message("\n==== 06（單味藥比對）完成：results/06_herb_comparison/ ====")
print(as.data.frame(pred_summary))
print(as.data.frame(score_summary))
