# ==============================================================================
#
# 目的：
#   (i) 釐清 786O_new_skullcap 那 ~35%「既非 mapped 也非 rRNA」的 reads 是什麼
#   (ii) 231_new_control_3、231_new_Coptis_3 是否有 RNA 降解跡象（3' 偏向）
#
#   786-O-control-1（786-O對照）、786-O-skullcap-1/2/3（整組QC旗標）
#
# 檔案格式（先讀過才寫的解析邏輯，不是假設）：
#   *.mapping_metrics.csv / *.trimmer_metrics.csv / *.fastqc_metrics.csv / *.quant_metrics.csv
#     都是「SECTION,SUBSECTION,METRIC,VALUE[,PCT]」的長格式（逗號分隔、無引號、每列欄位數不固定）
#   *.quant.transcript_coverage.txt：tab分隔，欄位 Percentile, Coverage（1~100，5'->3'方向的相對覆蓋度）
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(ggplot2); library(tidyr) })

mm_dir <- file.path(root, "mapping_metrics")
stopifnot("找不到 mapping_metrics/ 資料夾" = dir.exists(mm_dir))

samples <- tibble(
  stem  = c("231-control-1", "231-control-3", "231-Coptis-3",
            "786-O-control-1", "786-O-skullcap-1", "786-O-skullcap-2", "786-O-skullcap-3"),
  group = c("786-O-control", "231-control", "231-Coptis",
            "786-O-control", "786-O-skullcap", "786-O-skullcap", "786-O-skullcap"),
  role  = c("231_control(對照)", "231_control_3(排除候選)", "231_Coptis_3(排除候選)",
            "786O_control(對照)", "786O_skullcap(整組旗標)", "786O_skullcap(整組旗標)", "786O_skullcap(整組旗標)")
)
# 231-control-1 實際放在 231-control/ 資料夾（與 231-control-3 同資料夾）
samples$group[samples$stem == "231-control-1"] <- "231-control"

find_file <- function(stem, suffix) {
  f <- list.files(mm_dir, pattern = paste0("^", stem, "\\.", suffix, "$"),
                  recursive = TRUE, full.names = TRUE)
  if (length(f) != 1) stop("找不到（或找到多個） ", stem, ".", suffix, "：共 ", length(f), " 個")
  f
}

# ---- 通用解析器：SECTION,SUBSECTION,METRIC,VALUE[,PCT] ------------------------
parse_dragen_long <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  parts <- strsplit(lines, ",", fixed = TRUE)
  tibble(
    section    = vapply(parts, `[`, "", 1),
    subsection = vapply(parts, function(x) if (length(x) >= 2) x[2] else "", ""),
    metric     = vapply(parts, function(x) if (length(x) >= 3) x[3] else "", ""),
    value      = vapply(parts, function(x) if (length(x) >= 4) x[4] else NA_character_, NA_character_),
    pct        = vapply(parts, function(x) if (length(x) >= 5) x[5] else NA_character_, NA_character_)
  )
}
get_val <- function(df, sec, met, subsection = "") {
  v <- df$value[df$section == sec & df$metric == met & df$subsection == subsection]
  if (length(v) == 0) return(NA_real_)
  suppressWarnings(as.numeric(v[1]))
}
get_pct <- function(df, sec, met, subsection = "") {
  v <- df$pct[df$section == sec & df$metric == met & df$subsection == subsection]
  if (length(v) == 0) return(NA_real_)
  suppressWarnings(as.numeric(v[1]))
}

od <- outdir("01b_diagnostics")

# ==== (A) reads 去向：mapping_metrics.csv（SUMMARY 區塊）=======================
reads_fate <- bind_rows(lapply(seq_len(nrow(samples)), function(i) {
  st <- samples$stem[i]
  f  <- find_file(st, "mapping_metrics.csv")
  d  <- parse_dragen_long(f) %>% filter(section == "MAPPING/ALIGNING SUMMARY", subsection == "")
  tibble(
    stem = st, role = samples$role[i],
    total_input_reads = get_val(d, "MAPPING/ALIGNING SUMMARY", "Total input reads"),
    mapped_pct        = get_pct(d, "MAPPING/ALIGNING SUMMARY", "Mapped reads"),
    filtered_rRNA_pct = get_pct(d, "MAPPING/ALIGNING SUMMARY", "Filtered rRNA reads"),
    pure_unmapped_pct = get_pct(d, "MAPPING/ALIGNING SUMMARY",
                                "Unmapped reads adjusted for filtered and excluded mapping"),
    multi_mapped_pct  = get_pct(d, "MAPPING/ALIGNING SUMMARY", "Reads mapping to multiple locations"),
    dup_pct           = get_pct(d, "MAPPING/ALIGNING SUMMARY", "Number of duplicate marked reads"),
    insert_len_mean   = get_val(d, "MAPPING/ALIGNING SUMMARY", "Insert length: mean"),
    q30_pct           = get_pct(d, "MAPPING/ALIGNING SUMMARY", "Q30 bases")
  )
}))
write_csv(reads_fate, file.path(od, "reads_fate_table.csv"))

# ==== (B) trimmer_metrics.csv：接頭/poly-G 修剪 ================================
trimmer_summary <- bind_rows(lapply(seq_len(nrow(samples)), function(i) {
  st <- samples$stem[i]
  f  <- find_file(st, "trimmer_metrics.csv")
  d  <- parse_dragen_long(f)
  tibble(
    stem = st, role = samples$role[i],
    total_input_reads_pretrim = get_val(d, "TRIMMER STATISTICS", "Total input reads"),
    avg_input_read_len        = get_val(d, "TRIMMER STATISTICS", "Average input read length"),
    total_trimmed_reads_pct   = get_pct(d, "TRIMMER STATISTICS", "Total trimmed reads"),
    total_filtered_reads_pct  = get_pct(d, "TRIMMER STATISTICS", "Total filtered reads"),
    polyG_softtrim_R1_pct     = get_pct(d, "TRIMMER STATISTICS", "Poly-G soft trimmed reads unfiltered R1 3prime"),
    polyG_softtrim_R2_pct     = get_pct(d, "TRIMMER STATISTICS", "Poly-G soft trimmed reads unfiltered R2 3prime")
  )
}))
write_csv(trimmer_summary, file.path(od, "trimmer_summary.csv"))

# ==== (C) fastqc_metrics.csv：GC content、接頭序列起點數 =======================
fastqc_summary <- bind_rows(lapply(seq_len(nrow(samples)), function(i) {
  st <- samples$stem[i]
  f  <- find_file(st, "fastqc_metrics.csv")
  d  <- parse_dragen_long(f)
  gc <- d %>% filter(section == "READ GC CONTENT", subsection == "Read1") %>%
    mutate(gc_pct = as.numeric(sub("^([0-9]+)% GC Reads$", "\\1", metric)),
           n = as.numeric(value)) %>% filter(!is.na(gc_pct), !is.na(n))
  mean_gc <- if (nrow(gc) > 0) sum(gc$gc_pct * gc$n) / sum(gc$n) else NA_real_
  adapter_starts <- d %>% filter(section == "SEQUENCE POSITIONS") %>%
    mutate(n = as.numeric(value)) %>% summarise(n = sum(n, na.rm = TRUE)) %>% pull(n)
  total_reads_r1 <- d %>% filter(section == "READ LENGTHS", subsection == "Read1") %>%
    mutate(n = as.numeric(value)) %>% summarise(n = sum(n, na.rm = TRUE)) %>% pull(n)
  tibble(stem = st, role = samples$role[i], mean_gc_pct_R1 = round(mean_gc, 2),
         adapter_seq_start_count_total = adapter_starts,
         adapter_seq_start_pct_of_R1 = round(100 * adapter_starts / total_reads_r1, 4))
}))
write_csv(fastqc_summary, file.path(od, "fastqc_summary.csv"))

# ==== (D) quant_metrics.csv：已比對片段的基因體位置分布、5'/3' 偏向 ============
quant_summary <- bind_rows(lapply(seq_len(nrow(samples)), function(i) {
  st <- samples$stem[i]
  f  <- find_file(st, "quant_metrics.csv")
  d  <- parse_dragen_long(f)
  tibble(
    stem = st, role = samples$role[i],
    median_5prime_bias = get_val(d, "RNA QUANTIFICATION STATISTICS", "Median 5' coverage bias"),
    median_3prime_bias = get_val(d, "RNA QUANTIFICATION STATISTICS", "Median 3' coverage bias"),
    transcript_fragments_pct = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Reverse transcript fragments"),
    unknown_transcript_pct   = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Unknown transcript fragments"),
    intron_fragments_pct     = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Intron fragments"),
    intergenic_fragments_pct = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Intergenic fragments"),
    n_genes_cov_gt1x_pct     = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Number of genes with coverage > 1x")
  )
}))
write_csv(quant_summary, file.path(od, "quant_metrics_summary.csv"))

# ==== (E) transcript_coverage.txt：5'->3' 覆蓋度曲線 ===========================
cov <- bind_rows(lapply(seq_len(nrow(samples)), function(i) {
  st <- samples$stem[i]
  f  <- find_file(st, "quant.transcript_coverage.txt")
  d  <- read_tsv(f, show_col_types = FALSE)
  d$stem <- st; d$role <- samples$role[i]
  d
}))
write_csv(cov, file.path(od, "transcript_coverage_all.csv"))

p <- ggplot(cov, aes(Percentile, Coverage, color = role, group = stem)) +
  geom_line(linewidth = 0.9) + theme_bw() +
  labs(x = "轉錄本相對位置百分位（1=5' 端, 100=3' 端）", y = "相對覆蓋度",
       title = "Transcript body coverage (5' -> 3')：問題樣本 vs 對照") +
  theme(legend.position = "bottom")
ggsave(file.path(od, "transcript_coverage_curves.png"), p, width = 8, height = 5.5, dpi = 200)

message("\n==== 01b 完成：results/01b_diagnostics/ ====")
print(as.data.frame(reads_fate))
print(as.data.frame(quant_summary))
