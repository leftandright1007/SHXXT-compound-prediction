suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
od <- "results/18_kraken2"
files <- list.files(file.path(od, "kraken"), pattern = "^231-.*\\.k2report$", full.names = TRUE)
stopifnot(length(files) == 15)

# report 欄位（--report-minimizer-data）：百分比、clade 讀數、taxon 讀數、minimizer 數、distinct minimizer 數、rank、taxid、名稱
read_k2 <- function(f) {
  x <- read_tsv(f, col_names = c("pct", "clade", "taxon", "minim", "dminim", "rank", "taxid", "name"),
                col_types = "cddddcic", trim_ws = FALSE, progress = FALSE)  # 百分比欄有前導空白，讀成文字（未使用）
  x$name <- trimws(x$name)
  x
}
get <- function(x, id) { v <- x$clade[x$taxid == id]; if (length(v)) v[1] else 0 }
TAX <- c(unclassified = 0, root = 1, human = 9606, bacteria = 2, mycoplasmatota = 544448,
         m_hyorhinis = 2100, viruses = 10239, fungi = 4751, borreliella = 64895)

k2 <- bind_rows(lapply(files, function(f) {
  x <- read_k2(f); s <- sub("\\.k2report$", "", basename(f))
  # 門的名稱依資料庫版本可能是 Mycoplasmatota 或 Tenericutes；以 taxid 為準並記下名稱
  phy <- x$name[x$taxid == 544448]
  tibble(stem = s,
         analyzed_pairs = get(x, 0) + get(x, 1),
         unclassified = get(x, 0), human = get(x, 9606), bacteria = get(x, 2),
         mycoplasmatota = get(x, 544448), m_hyorhinis = get(x, 2100),
         viruses = get(x, 10239), fungi = get(x, 4751), borreliella = get(x, 64895),
         phylum_name_in_db = if (length(phy)) phy[1] else NA_character_)
}))

# 分母：DRAGEN mapping metrics 的總讀數（sample_qc_table.csv，01_import_QC.R 產生）。總讀對 = total_reads / 2（雙端）
qc <- read_csv("results/01_QC/sample_qc_table.csv", show_col_types = FALSE) %>%
  filter(cell_short == "231", batch == "new") %>% select(stem, sample_id, total_reads)
out <- k2 %>% left_join(qc, by = "stem") %>%
  mutate(total_read_pairs = total_reads / 2,
         myco_pct_of_total_pairs = 100 * mycoplasmatota / total_read_pairs,
         hyorhinis_pct_of_total_pairs = 100 * m_hyorhinis / total_read_pairs,
         bacteria_pct_of_analyzed = 100 * bacteria / analyzed_pairs)
stopifnot(!anyNA(out$total_reads))
write_csv(out, file.path(od, "kraken2_231_summary_R.csv"))
print(as.data.frame(out %>% select(stem, total_read_pairs, analyzed_pairs, mycoplasmatota, m_hyorhinis, myco_pct_of_total_pairs, borreliella, phylum_name_in_db)), row.names = FALSE)

ca <- read_csv("../../data/kraken2/k2_231_summary.csv", show_col_types = FALSE) %>% rename_with(~ paste0("ca_", .x))
cmp <- out %>% inner_join(ca, by = c("stem" = "ca_sample")) %>%
  transmute(stem, analyzed_ok = analyzed_pairs == ca_analyzed, uncl_ok = unclassified == ca_uncl, human_ok = human == ca_human,
            bact_ok = bacteria == ca_bact, myco_ok = mycoplasmatota == ca_myco_phylum, hyo_ok = m_hyorhinis == ca_hyorhinis,
            vir_ok = viruses == ca_viruses, fungi_ok = fungi == ca_fungi)
stopifnot(nrow(cmp) == 15)
print(as.data.frame(cmp), row.names = FALSE)
cat("all fields identical to claude.ai summary:", all(as.matrix(cmp[, -1])), "\n")
cat(sprintf("Mycoplasmatota range %d–%d pairs; max %.4f%% of total read pairs (%s)\n",
            min(out$mycoplasmatota), max(out$mycoplasmatota), max(out$myco_pct_of_total_pairs),
            out$stem[which.max(out$myco_pct_of_total_pairs)]))
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
