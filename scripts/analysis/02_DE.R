# ==============================================================================
# 02_DE.R — 差異表現（DESeq2）
#
# 設計原則：
#   * 每個「細胞株 x 批次」各自用自己的 control，不跨批次混進同一個模型
#       231_new  : SHXXT / Coptis / Rhubarb / skullcap vs control
#       786O_new : Coptis / Rhubarb / skullcap vs control
#       786O_old : SHXXT vs control
#   * 細胞株 x 單味藥 交互作用：只用新批（兩株細胞的單味藥同批），不含 SHXXT
#   * SHXXT 的細胞株比較無法與批次分開（786-O 的 SHXXT 只在舊批），這裡不做交互作用
#   * exclude_samples 有填時，自動多跑一版「excl」做敏感度分析
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(DESeq2) })

ss       <- get_sample_sheet()
txi      <- readRDS(file.path(outdir("rds"), "txi_all.rds"))
gene_map <- readRDS(file.path(outdir("rds"), "gene_map.rds"))

sets <- list(all = character())
if (length(exclude_samples) > 0) {
  stopifnot("exclude_samples 內有不存在的樣本 ID" = all(exclude_samples %in% ss$sample_id))
  sets$excl <- exclude_samples
}

strata_spec <- list(
  `231_new`  = c("SHXXT", "Coptis", "Rhubarb", "skullcap"),
  `786O_new` = c("Coptis", "Rhubarb", "skullcap"),
  `786O_old` = c("SHXXT")
)
herbs <- c("Coptis", "Rhubarb", "skullcap")

annotate_res <- function(df) {
  df %>% left_join(gene_map, by = "gene_id") %>% relocate(symbol, .after = gene_id)
}

# ---- A. 每個 stratum 各自對 control ------------------------------------------
fit_stratum <- function(s, trts, drop_ids) {
  d <- ss %>% filter(stratum == s, treatment %in% c("control", trts), !sample_id %in% drop_ids)
  n_per <- table(d$treatment)
  ok <- names(n_per)[n_per >= 2]
  if (!"control" %in% ok) { warning(s, ": control 少於 2 個樣本，略過"); return(NULL) }
  d <- d %>% filter(treatment %in% ok)
  lv <- c("control", setdiff(intersect(trts, ok), "control"))
  if (length(lv) < 2) return(NULL)
  d$treatment <- factor(d$treatment, levels = lv)
  cd <- as.data.frame(d %>% select(-file)); rownames(cd) <- cd$sample_id

  dds  <- DESeqDataSetFromTximport(subset_txi(txi, d$sample_id), colData = cd, design = ~ treatment)
  keep <- rowSums(counts(dds) >= 10) >= min(table(d$treatment))
  dds  <- DESeq(dds[keep, ], quiet = TRUE)

  res <- lapply(lv[-1], function(t) {
    coef <- paste0("treatment_", t, "_vs_control")
    r    <- results(dds, name = coef, alpha = padj_cut)
    shr  <- tryCatch(lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE),
                     error = function(e) lfcShrink(dds, coef = coef, type = "normal", quiet = TRUE))
    o <- as.data.frame(r) %>% rownames_to_column("gene_id")
    o$log2FC_shrunk <- shr$log2FoldChange[match(o$gene_id, rownames(shr))]
    o <- annotate_res(o)
    o$stratum <- s; o$treatment <- t; o$contrast <- paste0(t, "_vs_control")
    o
  })
  names(res) <- paste(s, lv[-1], sep = "|")
  v <- vst(dds, blind = TRUE)
  list(res = res, vst = list(mat = assay(v), coldata = cd), samples = d)
}

# ---- B. 新批：細胞株 x 單味藥 交互作用 ---------------------------------------
fit_interaction <- function(drop_ids) {
  d <- ss %>% filter(batch == "new", treatment %in% c("control", herbs), !sample_id %in% drop_ids) %>%
    mutate(group = paste(cell_short, treatment, sep = "_"))
  n_per <- table(d$group)
  d <- d %>% filter(group %in% names(n_per)[n_per >= 2])
  lv <- sort(unique(d$group)); d$group <- factor(d$group, levels = lv)
  cd <- as.data.frame(d %>% select(-file)); rownames(cd) <- cd$sample_id

  dds  <- DESeqDataSetFromTximport(subset_txi(txi, d$sample_id), colData = cd, design = ~ 0 + group)
  keep <- rowSums(counts(dds) >= 10) >= min(table(d$group))
  dds  <- DESeq(dds[keep, ], quiet = TRUE)
  cn   <- resultsNames(dds)

  mk_contrast <- function(plus, minus) {
    need <- paste0("group", c(plus, minus))
    if (!all(need %in% cn)) return(NULL)
    v <- setNames(numeric(length(cn)), cn)
    v[paste0("group", plus)]  <- v[paste0("group", plus)] + 1
    v[paste0("group", minus)] <- v[paste0("group", minus)] - 1
    v
  }
  res <- list()
  for (h in herbs) {
    # (786-O 藥 - 786-O ctrl) - (231 藥 - 231 ctrl)；正值 = 786-O 反應更強
    v <- mk_contrast(plus  = c(paste0("786O_", h), "231_control"),
                     minus = c("786O_control", paste0("231_", h)))
    if (is.null(v)) next
    o <- as.data.frame(results(dds, contrast = v, alpha = padj_cut)) %>% rownames_to_column("gene_id")
    o$log2FC_shrunk <- NA_real_
    o <- annotate_res(o)
    o$stratum <- "new_interaction"; o$treatment <- h; o$contrast <- paste0("interaction_786O_vs_231_", h)
    res[[paste("new_interaction", h, sep = "|")]] <- o
  }
  list(res = res, samples = d)
}

# ---- 執行 --------------------------------------------------------------------
de_all <- list(); vst_all <- list(); summ <- list()
for (set_name in names(sets)) {
  drop_ids <- sets[[set_name]]
  message("\n===== 分析版本：", set_name, "（排除 ", length(drop_ids), " 個樣本）=====")
  de_all[[set_name]] <- list(); vst_all[[set_name]] <- list()
  used <- list()

  for (s in names(strata_spec)) {
    message("  stratum ", s)
    f <- fit_stratum(s, strata_spec[[s]], drop_ids)
    if (is.null(f)) next
    de_all[[set_name]]  <- c(de_all[[set_name]], f$res)
    vst_all[[set_name]][[s]] <- f$vst
    used[[s]] <- f$samples %>% select(sample_id, stratum, treatment)
  }
  message("  new-batch interaction")
  fi <- fit_interaction(drop_ids)
  de_all[[set_name]] <- c(de_all[[set_name]], fi$res)
  used[["interaction"]] <- fi$samples %>% select(sample_id, stratum, treatment)

  od <- outdir("02_DE", set_name)
  for (k in names(de_all[[set_name]])) {
    df <- de_all[[set_name]][[k]]
    write_csv(df, file.path(od, paste0(gsub("\\|", "__", k), ".csv")))
  }
  write_csv(bind_rows(used), file.path(od, "samples_used.csv"))

  summ[[set_name]] <- bind_rows(lapply(de_all[[set_name]], function(df) {
    tibble(set = set_name, stratum = df$stratum[1], treatment = df$treatment[1],
           n_tested = sum(!is.na(df$padj)),
           n_up   = sum(df$padj < padj_cut & df$log2FoldChange >  lfc_cut, na.rm = TRUE),
           n_down = sum(df$padj < padj_cut & df$log2FoldChange < -lfc_cut, na.rm = TRUE))
  }))
}
summ_all <- bind_rows(summ)
write_csv(summ_all, file.path(outdir("02_DE"), "DE_summary.csv"))
print(as.data.frame(summ_all))

saveRDS(de_all,  file.path(outdir("rds"), "de_all.rds"))
saveRDS(vst_all, file.path(outdir("rds"), "vst_all.rds"))
message("\n==== 02 完成：results/02_DE/ ====")
message("提醒：786O_old 的 SHXXT 與 786O_new 的單味藥來自不同批次，比較請用 04 腳本的 cross_batch 標記解讀。")
