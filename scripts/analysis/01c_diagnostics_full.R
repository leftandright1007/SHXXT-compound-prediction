# ==============================================================================
#
#   231 的 15 個、786-O 的 12 個），可以把同一套診斷邏輯套用到全部樣本，回答：
#   (i) 786O_new_skullcap 的「~35%既非mapped也非rRNA」是否為該組獨有，還是786-O新批
#       整體都偏高、只是skullcap最極端？
#   (ii) 231_new_Coptis_3 的短讀長(76bp)、231_new_control_3 的高rRNA，是否在其他231
#        樣本也有輕微程度，還是真的只有這兩個樣本異常？
#
# 僅讀取既定5種小型文字檔（mapping_metrics/trimmer_metrics/fastqc_metrics/
# quant_metrics/quant.transcript_coverage.txt），不讀取/不修改 BAM、VCF 等大型原始檔
#
# 解析邏輯沿用 01b_diagnostics.R 已驗證過的通用 parser。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(ggplot2); library(tidyr) })

dragen_dir <- "data/DRAGEN_output"
stopifnot("找不到 data/DRAGEN_output" = dir.exists(dragen_dir))

ss <- get_sample_sheet() %>% filter(batch == "new") %>%
  select(sample_id, stem, cell_short, stratum, treatment, rep)
stopifnot("新批樣本數應為27" = nrow(ss) == 27)

find_file <- function(stem, suffix) {
  f <- file.path(dragen_dir, stem, paste0(stem, ".", suffix))
  if (!file.exists(f)) stop("找不到 ", f)
  f
}

# ---- 通用解析器（與01b相同邏輯）：SECTION,SUBSECTION,METRIC,VALUE[,PCT] --------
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

od <- outdir("01c_diagnostics_full")

# ==== (A) reads 去向 ============================================================
reads_fate <- bind_rows(lapply(seq_len(nrow(ss)), function(i) {
  st <- ss$stem[i]
  d  <- parse_dragen_long(find_file(st, "mapping_metrics.csv")) %>%
    filter(section == "MAPPING/ALIGNING SUMMARY", subsection == "")
  tibble(
    stem = st, stratum = ss$stratum[i], treatment = ss$treatment[i], rep = ss$rep[i],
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
write_csv(reads_fate, file.path(od, "reads_fate_table_full.csv"))

# ==== (B) trimmer_metrics.csv ===================================================
trimmer_summary <- bind_rows(lapply(seq_len(nrow(ss)), function(i) {
  st <- ss$stem[i]
  d  <- parse_dragen_long(find_file(st, "trimmer_metrics.csv"))
  tibble(stem = st, stratum = ss$stratum[i], treatment = ss$treatment[i], rep = ss$rep[i],
         avg_input_read_len   = get_val(d, "TRIMMER STATISTICS", "Average input read length"),
         total_trimmed_reads_pct = get_pct(d, "TRIMMER STATISTICS", "Total trimmed reads"),
         polyG_softtrim_R1_pct = get_pct(d, "TRIMMER STATISTICS",
                                         "Poly-G soft trimmed reads unfiltered R1 3prime"),
         polyG_softtrim_R2_pct = get_pct(d, "TRIMMER STATISTICS",
                                         "Poly-G soft trimmed reads unfiltered R2 3prime"))
}))
write_csv(trimmer_summary, file.path(od, "trimmer_summary_full.csv"))

# ==== (C) fastqc_metrics.csv ====================================================
fastqc_summary <- bind_rows(lapply(seq_len(nrow(ss)), function(i) {
  st <- ss$stem[i]
  d  <- parse_dragen_long(find_file(st, "fastqc_metrics.csv"))
  gc <- d %>% filter(section == "READ GC CONTENT", subsection == "Read1") %>%
    mutate(gc_pct = as.numeric(sub("^([0-9]+)% GC Reads$", "\\1", metric)),
           n = as.numeric(value)) %>% filter(!is.na(gc_pct), !is.na(n))
  mean_gc <- if (nrow(gc) > 0) sum(gc$gc_pct * gc$n) / sum(gc$n) else NA_real_
  adapter_starts <- d %>% filter(section == "SEQUENCE POSITIONS") %>%
    mutate(n = as.numeric(value)) %>% summarise(n = sum(n, na.rm = TRUE)) %>% pull(n)
  total_reads_r1 <- d %>% filter(section == "READ LENGTHS", subsection == "Read1") %>%
    mutate(n = as.numeric(value)) %>% summarise(n = sum(n, na.rm = TRUE)) %>% pull(n)
  tibble(stem = st, stratum = ss$stratum[i], treatment = ss$treatment[i], rep = ss$rep[i],
         mean_gc_pct_R1 = round(mean_gc, 2),
         adapter_seq_start_pct_of_R1 = round(100 * adapter_starts / total_reads_r1, 4))
}))
write_csv(fastqc_summary, file.path(od, "fastqc_summary_full.csv"))

# ==== (D) quant_metrics.csv ======================================================
quant_summary <- bind_rows(lapply(seq_len(nrow(ss)), function(i) {
  st <- ss$stem[i]
  d  <- parse_dragen_long(find_file(st, "quant_metrics.csv"))
  tibble(stem = st, stratum = ss$stratum[i], treatment = ss$treatment[i], rep = ss$rep[i],
         median_5prime_bias = get_val(d, "RNA QUANTIFICATION STATISTICS", "Median 5' coverage bias"),
         median_3prime_bias = get_val(d, "RNA QUANTIFICATION STATISTICS", "Median 3' coverage bias"),
         unknown_transcript_pct = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Unknown transcript fragments"),
         intron_fragments_pct  = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Intron fragments"),
         intergenic_fragments_pct = get_pct(d, "RNA QUANTIFICATION STATISTICS", "Intergenic fragments"))
}))
write_csv(quant_summary, file.path(od, "quant_metrics_summary_full.csv"))

# ==== (E) transcript_coverage.txt ===============================================
cov <- bind_rows(lapply(seq_len(nrow(ss)), function(i) {
  st <- ss$stem[i]
  d  <- read_tsv(find_file(st, "quant.transcript_coverage.txt"), show_col_types = FALSE)
  d$stem <- st; d$stratum <- ss$stratum[i]; d$treatment <- ss$treatment[i]; d$rep <- ss$rep[i]
  d
}))
write_csv(cov, file.path(od, "transcript_coverage_full.csv"))

p <- ggplot(cov, aes(Percentile, Coverage, group = stem, color = treatment)) +
  geom_line(alpha = 0.8) + facet_wrap(~stratum) + theme_bw() +
  labs(x = "轉錄本相對位置百分位（1=5' 端, 100=3' 端）", y = "相對覆蓋度",
       title = "新批(NSR26150)全部27樣本 5'->3' 覆蓋度") +
  theme(legend.position = "bottom")
ggsave(file.path(od, "transcript_coverage_all27.png"), p, width = 10, height = 5, dpi = 200)

# ==== (F) 彙整表：方便一眼比較是否「整組偏高」或「個別樣本異常」 ================
overview <- reads_fate %>%
  left_join(trimmer_summary %>% select(stem, avg_input_read_len), by = "stem") %>%
  left_join(fastqc_summary %>% select(stem, mean_gc_pct_R1, adapter_seq_start_pct_of_R1), by = "stem") %>%
  left_join(quant_summary %>% select(stem, intron_fragments_pct, intergenic_fragments_pct), by = "stem") %>%
  arrange(stratum, treatment, rep)
write_csv(overview, file.path(od, "overview_all27.csv"))

message("\n==== 01c 完成：results/01c_diagnostics_full/ ====")
print(as.data.frame(overview %>% select(stem, stratum, treatment, mapped_pct, filtered_rRNA_pct,
                                        pure_unmapped_pct, avg_input_read_len, mean_gc_pct_R1)))
