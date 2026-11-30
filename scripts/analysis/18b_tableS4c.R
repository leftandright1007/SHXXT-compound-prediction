# ==============================================================================
#   輸入：results/18_kraken2/kraken2_231_summary_R.csv（18_kraken2_231_check.R 產生）
#   只整理已算好的數字，不做任何新計算以外的判讀。
# ==============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })
k2 <- read_csv("results/18_kraken2/kraken2_231_summary_R.csv", show_col_types = FALSE)
s4 <- read_csv("../../論文初稿/tables/TableS4A_sequencing_QC_15samples.csv", show_col_types = FALSE) %>%
  select(sample, group, rep)
stopifnot(nrow(s4) == 15, setequal(s4$sample, k2$stem))
out <- s4 %>% left_join(k2, by = c("sample" = "stem")) %>%
  transmute(sample, group, rep,
            total_read_pairs,
            unaligned_pairs_classified = analyzed_pairs,
            mycoplasmatota_pairs = mycoplasmatota,
            M_hyorhinis_pairs = m_hyorhinis,
            mycoplasmatota_pct_of_total_pairs = signif(myco_pct_of_total_pairs, 3),
            M_hyorhinis_pct_of_total_pairs = signif(hyorhinis_pct_of_total_pairs, 3))
write_csv(out, "../../論文初稿/tables/TableS4B_mycoplasma_kraken2_15samples.csv")
print(as.data.frame(out), row.names = FALSE)
