# ==============================================================================
#
# 目的：對 02_DE.R 產生的每個 stratum / contrast 補充：
#   size factor 分布、dispersion 估計圖、p-value 直方圖、MA plot、
#   以及 231：全部樣本 vs 排除後，Coptis vs control 的 DEG 重疊與方向一致率。
#
# 作法：讀回 02_DE.R 已存的結果 CSV 做 p-value 直方圖／MA plot；
#       size factor 與 dispersion 需要 dds 物件，用與 02_DE.R 相同的篩選/設計邏輯
#       重新 fit 一次（只為診斷用，不覆寫 02_DE.R 的結果）。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(dplyr); library(tidyr)
  library(readr); library(tibble)
})

ss  <- get_sample_sheet()
txi <- readRDS(file.path(outdir("rds"), "txi_all.rds"))

sets <- list(all = character())
if (length(exclude_samples) > 0) sets$excl <- exclude_samples

strata_spec <- list(
  `231_new`  = c("SHXXT", "Coptis", "Rhubarb", "skullcap"),
  `786O_new` = c("Coptis", "Rhubarb", "skullcap"),
  `786O_old` = c("SHXXT")
)
herbs <- c("Coptis", "Rhubarb", "skullcap")

batch_bg_n_tested <- 18111
batch_bg_n_sig    <- 4256

# ---- 與 02_DE.R 相同的 dds 建構邏輯（僅供診斷）--------------------------------
fit_dds_stratum <- function(s, trts, drop_ids) {
  d <- ss %>% filter(stratum == s, treatment %in% c("control", trts), !sample_id %in% drop_ids)
  n_per <- table(d$treatment)
  ok <- names(n_per)[n_per >= 2]
  if (!"control" %in% ok) return(NULL)
  d <- d %>% filter(treatment %in% ok)
  lv <- c("control", setdiff(intersect(trts, ok), "control"))
  if (length(lv) < 2) return(NULL)
  d$treatment <- factor(d$treatment, levels = lv)
  cd <- as.data.frame(d %>% select(-file)); rownames(cd) <- cd$sample_id
  dds  <- DESeqDataSetFromTximport(subset_txi(txi, d$sample_id), colData = cd, design = ~ treatment)
  keep <- rowSums(counts(dds) >= 10) >= min(table(d$treatment))
  DESeq(dds[keep, ], quiet = TRUE)
}

fit_dds_interaction <- function(drop_ids) {
  d <- ss %>% filter(batch == "new", treatment %in% c("control", herbs), !sample_id %in% drop_ids) %>%
    mutate(group = paste(cell_short, treatment, sep = "_"))
  n_per <- table(d$group)
  d <- d %>% filter(group %in% names(n_per)[n_per >= 2])
  lv <- sort(unique(d$group)); d$group <- factor(d$group, levels = lv)
  cd <- as.data.frame(d %>% select(-file)); rownames(cd) <- cd$sample_id
  dds  <- DESeqDataSetFromTximport(subset_txi(txi, d$sample_id), colData = cd, design = ~ 0 + group)
  keep <- rowSums(counts(dds) >= 10) >= min(table(d$group))
  DESeq(dds[keep, ], quiet = TRUE)
}

plot_size_factors <- function(dds, grp_col, od, tag) {
  # tximport + avgTxLength 校正時，DESeq2 用 normalizationFactors（基因x樣本矩陣）
  # 取代單一 sizeFactors；用每個樣本 normalizationFactors 的幾何平均數作為代表值。
  sf <- sizeFactors(dds)
  if (is.null(sf)) {
    nf <- normalizationFactors(dds)
    sf <- exp(colMeans(log(nf)))
  }
  df <- tibble(sample_id = names(sf), size_factor = sf) %>%
    left_join(ss %>% select(sample_id, treatment), by = "sample_id")
  med <- median(df$size_factor)
  df$outlier <- df$size_factor > med * 2 | df$size_factor < med / 2
  write_csv(df, file.path(od, paste0("size_factors__", tag, ".csv")))
  p <- ggplot(df, aes(x = reorder(sample_id, size_factor), y = size_factor, fill = treatment)) +
    geom_col() + coord_flip() +
    geom_hline(yintercept = med, linetype = "dashed", color = "black") +
    labs(title = paste0(tag, " — size factor 分布（虛線=中位數）"), x = NULL, y = "size factor") +
    theme_minimal()
  ggsave(file.path(od, paste0("size_factors__", tag, ".png")), p, width = 6, height = 4, dpi = 120)
  df
}

plot_dispersion <- function(dds, od, tag) {
  png(file.path(od, paste0("dispersion__", tag, ".png")), width = 900, height = 700, res = 150)
  plotDispEsts(dds, main = tag)
  dev.off()
}

pval_ma_from_csv <- function(csv_path, od, tag) {
  if (!file.exists(csv_path)) return(NULL)
  r <- read_csv(csv_path, show_col_types = FALSE)
  r$sig <- !is.na(r$padj) & r$padj < padj_cut & abs(r$log2FoldChange) > lfc_cut

  ph <- ggplot(r, aes(x = pvalue)) +
    geom_histogram(breaks = seq(0, 1, 0.02), fill = "steelblue", color = "white") +
    labs(title = paste0(tag, " — p-value 直方圖"), x = "p value", y = "count") +
    theme_minimal()
  ggsave(file.path(od, paste0("pval_hist__", tag, ".png")), ph, width = 5, height = 4, dpi = 120)

  ma <- ggplot(r, aes(x = baseMean, y = log2FoldChange, color = sig)) +
    geom_point(alpha = 0.4, size = 0.6) + scale_x_log10() +
    geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey70"), guide = "none") +
    labs(title = paste0(tag, " — MA plot"), x = "baseMean (log10)", y = "log2FoldChange") +
    theme_minimal()
  ggsave(file.path(od, paste0("MA__", tag, ".png")), ma, width = 5, height = 4, dpi = 120)

  p_no_na <- r$pvalue[!is.na(r$pvalue)]
  tibble(
    tag = tag,
    n_tested = sum(!is.na(r$padj)),
    n_sig    = sum(r$sig, na.rm = TRUE),
    mean_pvalue = mean(p_no_na),
    frac_p_lt_05 = mean(p_no_na < 0.05),
    # 粗略形狀判斷：均勻分布時 mean_pvalue≈0.5；偏向 1 或明顯 U 型都標記待人工看圖
    shape_flag = case_when(
      mean_pvalue > 0.55 ~ "偏向1，可能模型有問題，需人工核對",
      mean_pvalue < 0.15 ~ "整體極低，多數基因顯著，需人工核對是否合理",
      TRUE ~ "大致正常（近似平坦，靠0處有尖峰）"
    )
  )
}

diag_summary <- list()

for (set_name in names(sets)) {
  drop_ids <- sets[[set_name]]
  for (s in names(strata_spec)) {
    dds <- fit_dds_stratum(s, strata_spec[[s]], drop_ids)
    if (is.null(dds)) next
    od <- outdir("02_DE", "diagnostics", set_name, s)
    tag_dds <- paste(set_name, s, sep = "__")
    plot_size_factors(dds, "treatment", od, tag_dds)
    plot_dispersion(dds, od, tag_dds)

    lv <- levels(dds$treatment)
    for (t in lv[-1]) {
      contrast_key <- paste0(t, "_vs_control")
      csv_path <- file.path(outdir("02_DE", set_name), paste0(s, "__", t, ".csv"))
      tag <- paste(set_name, s, contrast_key, sep = "__")
      row <- pval_ma_from_csv(csv_path, od, tag)
      if (!is.null(row)) {
        row$set <- set_name; row$stratum <- s; row$contrast <- contrast_key
        diag_summary[[tag]] <- row
      }
    }
  }

  # 新批交互作用：size factor / dispersion 另存一份
  dds_i <- fit_dds_interaction(drop_ids)
  od_i <- outdir("02_DE", "diagnostics", set_name, "new_interaction")
  tag_i <- paste(set_name, "new_interaction", sep = "__")
  plot_size_factors(dds_i, "group", od_i, tag_i)
  plot_dispersion(dds_i, od_i, tag_i)
  for (h in herbs) {
    contrast_key <- paste0("interaction_786O_vs_231_", h)
    csv_path <- file.path(outdir("02_DE", set_name), paste0("new_interaction__", h, ".csv"))
    tag <- paste(set_name, "new_interaction", contrast_key, sep = "__")
    row <- pval_ma_from_csv(csv_path, od_i, tag)
    if (!is.null(row)) {
      row$set <- set_name; row$stratum <- "new_interaction"; row$contrast <- contrast_key
      diag_summary[[tag]] <- row
    }
  }
}

diag_df <- bind_rows(diag_summary) %>%
  mutate(batch_bg_n_tested = batch_bg_n_tested, batch_bg_n_sig = batch_bg_n_sig,
         batch_bg_pct = round(batch_bg_n_sig / batch_bg_n_tested * 100, 1),
         n_sig_pct = round(n_sig / n_tested * 100, 1)) %>%
  select(set, stratum, contrast, n_tested, n_sig, n_sig_pct,
         batch_bg_n_tested, batch_bg_n_sig, batch_bg_pct,
         mean_pvalue, frac_p_lt_05, shape_flag)
write_csv(diag_df, file.path(outdir("02_DE"), "DE_diagnostics_summary.csv"))
print(as.data.frame(diag_df))

# ---- 231：全部樣本 vs 排除後，Coptis vs control 的 DEG 重疊與方向一致率 -------
if ("excl" %in% names(sets)) {
  f_all  <- file.path(outdir("02_DE", "all"),  "231_new__Coptis.csv")
  f_excl <- file.path(outdir("02_DE", "excl"), "231_new__Coptis.csv")
  if (file.exists(f_all) && file.exists(f_excl)) {
    r_all  <- read_csv(f_all,  show_col_types = FALSE) %>%
      dplyr::filter(!is.na(padj), padj < padj_cut, abs(log2FoldChange) > lfc_cut) %>%
      dplyr::select(gene_id, symbol, log2FoldChange) %>% dplyr::rename(lfc_all = log2FoldChange)
    r_excl <- read_csv(f_excl, show_col_types = FALSE) %>%
      dplyr::filter(!is.na(padj), padj < padj_cut, abs(log2FoldChange) > lfc_cut) %>%
      dplyr::select(gene_id, symbol, log2FoldChange) %>% dplyr::rename(lfc_excl = log2FoldChange)

    both <- dplyr::inner_join(r_all, r_excl, by = c("gene_id", "symbol"))
    only_all  <- dplyr::anti_join(r_all,  r_excl, by = "gene_id")
    only_excl <- dplyr::anti_join(r_excl, r_all,  by = "gene_id")
    concord <- mean(sign(both$lfc_all) == sign(both$lfc_excl))

    overlap_summary <- tibble(
      comparison = "231_new Coptis_vs_control：全部樣本 vs 排除後",
      n_sig_all  = nrow(r_all),
      n_sig_excl = nrow(r_excl),
      n_overlap  = nrow(both),
      n_only_all = nrow(only_all),
      n_only_excl = nrow(only_excl),
      jaccard = round(nrow(both) / (nrow(r_all) + nrow(r_excl) - nrow(both)), 3),
      direction_concordance_in_overlap = round(concord, 3)
    )
    write_csv(overlap_summary, file.path(outdir("02_DE"), "231_Coptis_all_vs_excl_overlap.csv"))
    print(as.data.frame(overlap_summary))
  } else {
    message("找不到 231_new Coptis_vs_control 的 all/excl 結果 CSV，略過重疊比較")
  }
}

message("\n==== 02b 完成：results/02_DE/diagnostics/、DE_diagnostics_summary.csv、231_Coptis_all_vs_excl_overlap.csv ====")
