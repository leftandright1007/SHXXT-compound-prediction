# ==============================================================================
# 01_import_QC.R — 匯入 quant.genes.sf、計數層級 QC、PCA、批次檢查、離群旗標
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(ggrepel); library(pheatmap); library(tidyr)
})
out <- outdir("01_QC")

ss <- get_sample_sheet()
stopifnot("樣本數應為 33（231:15、786 新批:12、786 舊批:6），請檢查資料夾" = nrow(ss) == 33)
print(table(ss$stratum, ss$treatment))

# ---- 1. 匯入 DRAGEN quant.genes.sf -------------------------------------------
import_genes_sf <- function(ss) {
  first <- read_tsv(ss$file[1], show_col_types = FALSE, progress = FALSE)
  need  <- c("Name", "Length", "EffectiveLength", "TPM", "NumReads")
  if (!all(need %in% names(first))) {
    stop("quant.genes.sf 欄位與預期不同，實際欄位：", paste(names(first), collapse = ", "))
  }
  ids <- first$Name
  stopifnot("基因 ID 有重複" = !anyDuplicated(ids))
  n <- nrow(ss)
  mk <- function() matrix(NA_real_, nrow = length(ids), ncol = n, dimnames = list(ids, ss$sample_id))
  cnt <- mk(); tpm <- mk(); len <- mk()
  for (i in seq_len(n)) {
    x <- read_tsv(ss$file[i], show_col_types = FALSE, progress = FALSE)
    m <- match(ids, x$Name)
    if (anyNA(m)) stop("樣本 ", ss$sample_id[i], " 的基因清單與第一個樣本不同（GENCODE 版本不一致？）")
    cnt[, i] <- x$NumReads[m]; tpm[, i] <- x$TPM[m]; len[, i] <- x$EffectiveLength[m]
  }
  # tximport 需要正的長度：把 <=0 或 NA 換成該基因其他樣本的平均長度（全 0 則設 1）
  len[len <= 0] <- NA
  gm <- rowMeans(len, na.rm = TRUE); gm[is.nan(gm)] <- 1
  idx <- which(is.na(len), arr.ind = TRUE)
  if (nrow(idx)) len[idx] <- gm[idx[, 1]]
  list(counts = cnt, abundance = tpm, length = len, countsFromAbundance = "no")
}
txi <- import_genes_sf(ss)
message("匯入完成：", nrow(txi$counts), " 個基因 x ", ncol(txi$counts), " 個樣本")

gene_map <- get_gene_map(rownames(txi$counts))
saveRDS(txi, file.path(outdir("rds"), "txi_all.rds"))
saveRDS(gene_map, file.path(outdir("rds"), "gene_map.rds"))

# ---- 2. 合併定序方 QC + 計數層級指標 -----------------------------------------
qc <- read_vendor_qc()
if (!is.null(qc)) ss <- ss %>% left_join(qc, by = "stem")
ss <- add_qc_flags(ss)
ss$lib_M          <- unname(colSums(txi$counts)[ss$sample_id]) / 1e6
ss$genes_detected <- unname(colSums(txi$counts > 0)[ss$sample_id])
ss$genes_ge10     <- unname(colSums(txi$counts >= 10)[ss$sample_id])

# ---- 3. VST + PCA + 相關性 ---------------------------------------------------
cd <- as.data.frame(ss %>% select(-file)); rownames(cd) <- cd$sample_id
cd$treatment <- factor(cd$treatment, levels = c("control", "SHXXT", "Coptis", "Rhubarb", "skullcap"))
dds <- DESeqDataSetFromTximport(txi, colData = cd, design = ~ 1)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
message("過濾後保留基因數：", nrow(dds))
vsd <- vst(dds, blind = TRUE)

pca_of <- function(mat, ntop = 2000) {
  rv  <- apply(mat, 1, var)
  top <- order(rv, decreasing = TRUE)[seq_len(min(ntop, nrow(mat)))]
  p   <- prcomp(t(mat[top, ]), scale. = FALSE)
  list(df = data.frame(p$x[, 1:2, drop = FALSE], sample_id = rownames(p$x)),
       var = round(100 * p$sdev^2 / sum(p$sdev^2), 1))
}
plot_pca <- function(pc, meta, color, shape = NULL, title = "") {
  d <- left_join(pc$df, meta, by = "sample_id")
  g <- ggplot(d, aes(PC1, PC2, color = .data[[color]]))
  g <- if (is.null(shape)) g + geom_point(size = 3) else g + geom_point(size = 3, aes(shape = .data[[shape]]))
  g + geom_text_repel(aes(label = sample_id), size = 2.5, max.overlaps = Inf, show.legend = FALSE) +
    labs(x = paste0("PC1 (", pc$var[1], "%)"), y = paste0("PC2 (", pc$var[2], "%)"), title = title) +
    theme_bw()
}
meta <- cd %>% select(sample_id, cell, batch, stratum, treatment)

pc_all <- pca_of(assay(vsd))
ggsave(file.path(out, "PCA_all_samples.png"),
       plot_pca(pc_all, meta, "stratum", "treatment", "PCA — all samples (vst, top 2000 var genes)"),
       width = 10, height = 7, dpi = 200)

for (s in unique(ss$stratum)) {
  idx <- ss$stratum == s
  v_s <- vst(dds[, idx], blind = TRUE)
  pc  <- pca_of(assay(v_s), ntop = 1000)
  ggsave(file.path(out, paste0("PCA_", s, ".png")),
         plot_pca(pc, meta, "treatment", NULL, paste("PCA —", s)),
         width = 8, height = 6, dpi = 200)
}

cm <- cor(assay(vsd), method = "spearman")
ann <- data.frame(cell = cd$cell, batch = cd$batch, treatment = cd$treatment, row.names = cd$sample_id)
pheatmap(cm, annotation_col = ann, border_color = NA, fontsize = 7,
         filename = file.path(out, "sample_correlation_heatmap.png"), width = 11, height = 10)

# 相關性離群：三重複中，「另兩者彼此的相關性」減去「此樣本與另兩者的平均相關性」
grp <- paste(ss$stratum, ss$treatment)
gap <- setNames(rep(NA_real_, nrow(ss)), ss$sample_id)
for (g in unique(grp)) {
  ids <- ss$sample_id[grp == g]
  if (length(ids) == 3) {
    for (i in ids) {
      o <- setdiff(ids, i)
      gap[i] <- cm[o[1], o[2]] - mean(cm[i, o])
    }
  }
}
ss$cor_gap  <- unname(gap[ss$sample_id])
ss$cor_flag <- ss$cor_gap > cor_delta
ss$exclude_candidate <- (ss$qc_flag %in% TRUE) & (ss$cor_flag %in% TRUE)
# 組別層級：整組都有 QC 旗標 = 系統性問題（例：786-O 黃芩），不是單一樣本離群，只標示、不排除
ss <- ss %>% group_by(stratum, treatment) %>%
  mutate(group_all_qc_flagged = all(qc_flag %in% TRUE)) %>% ungroup()

flags <- ss %>% select(sample_id, stratum, treatment, rep, mapped_pct, rrna_pct, unacc_pct, insert_len,
                       lib_M, genes_ge10, qc_flag, cor_gap, cor_flag, exclude_candidate, group_all_qc_flagged)
write_csv(flags, file.path(out, "sample_flags.csv"))
write_csv(ss %>% select(-file), file.path(out, "sample_qc_table.csv"))

# ---- 5. 定序方 QC 組成圖（mapped / rRNA / 其他）------------------------------
if (!all(is.na(ss$mapped_pct))) {
  comp <- ss %>% select(sample_id, stratum, mapped_pct, rrna_pct, unacc_pct) %>%
    pivot_longer(c(mapped_pct, rrna_pct, unacc_pct), names_to = "component", values_to = "pct") %>%
    mutate(component = factor(component, levels = c("mapped_pct", "rrna_pct", "unacc_pct"),
                              labels = c("mapped", "rRNA", "unmapped/other")))
  p <- ggplot(comp, aes(sample_id, pct, fill = component)) + geom_col() +
    facet_grid(. ~ stratum, scales = "free_x", space = "free_x") +
    theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    labs(y = "% of total reads", title = "Vendor QC: read composition")
  ggsave(file.path(out, "vendor_QC_composition.png"), p, width = 13, height = 5, dpi = 200)
}

# ---- 6. 786-O 新舊兩批 control 的批次效應檢查 --------------------------------
ctl <- cd %>% filter(cell == "786-O", treatment == "control")
ctl$batch <- factor(ctl$batch, levels = c("new", "old"))
dds_c <- DESeqDataSetFromTximport(subset_txi(txi, ctl$sample_id), colData = ctl, design = ~ batch)
dds_c <- dds_c[rowSums(counts(dds_c) >= 10) >= 3, ]
dds_c <- DESeq(dds_c, quiet = TRUE)
rc <- as.data.frame(results(dds_c, name = "batch_old_vs_new"))
batch_summary <- tibble(
  n_genes_tested   = sum(!is.na(rc$padj)),
  n_padj05         = sum(rc$padj < 0.05, na.rm = TRUE),
  n_padj05_lfc1    = sum(rc$padj < 0.05 & abs(rc$log2FoldChange) > 1, na.rm = TRUE),
  median_abs_lfc   = median(abs(rc$log2FoldChange), na.rm = TRUE)
)
write_csv(batch_summary, file.path(out, "batch_effect_786O_controls.csv"))
print(batch_summary)
v_c <- vst(dds_c, blind = TRUE)
ggsave(file.path(out, "PCA_786O_controls_new_vs_old.png"),
       plot_pca(pca_of(assay(v_c), 1000), meta, "batch", NULL, "786-O controls: new vs old batch"),
       width = 7, height = 5.5, dpi = 200)

# ---- 7. 摘要 -----------------------------------------------------------------
message("\n==== 01 完成 ====")
message("請檢查 results/01_QC/：PCA_*.png、sample_correlation_heatmap.png、batch_effect_786O_controls.csv")
message("排除候選（QC 旗標 且 相關性離群）：",
        ifelse(any(ss$exclude_candidate), paste(ss$sample_id[ss$exclude_candidate], collapse = ", "), "無"))
message("整組系統性 QC 旗標：",
        ifelse(any(ss$group_all_qc_flagged),
               paste(unique(paste(ss$stratum, ss$treatment)[ss$group_all_qc_flagged]), collapse = "; "), "無"))
message("確認後，請在 00_config.R 的 exclude_samples 填入要做敏感度分析的樣本，再執行 02_DE.R")
