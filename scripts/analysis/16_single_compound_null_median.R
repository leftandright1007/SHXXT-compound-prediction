# ==============================================================================
#   定義與 14_permutation_excl_residual.R 的單一成分經驗 p 完全相同：
#   虛無分布 = 扣除該藥材自身成分後，其他每一個 ITCM 單一成分對該藥材 DEG 的 Haldane OR。
#   範圍：原始 ITCM；QC 通過（excl）與全樣本（all）兩個資料集。
# ==============================================================================
# 不 source 00_config.R：它在 R 4.6.1 會嘗試安裝本腳本用不到的套件；只取同樣的門檻與路徑函式
suppressPackageStartupMessages({ library(dplyr); library(readr); library(data.table) })
padj_cut <- 0.05; lfc_cut <- log2(1.5)                  # 與 00_config.R 第 58–59 行相同
outdir <- function(...) { p <- file.path("results", ...); dir.create(p, recursive = TRUE, showWarnings = FALSE); p }

od <- outdir("16_single_compound_null_median")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"), show_col_types = FALSE)
pco <- read_csv(file.path(outdir("14_permutation_excl_residual"), "per_compound_or.csv"), show_col_types = FALSE)

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
L_dt <- fread(itcm_log2_path)
L <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L) <- L_dt$gene_id
allc <- colnames(L)

# 與 14 號相同的自身成分定義（ccTCM 配對成分 ∪ 原始成分清單）
orig <- list(
  Rhubarb  = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"),
  Coptis   = c("S17S8","S6S16","S3S27"),
  skullcap = c("S1","S2S16","S8S25","S5S10","S4S14")
)
dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}
prep <- function(ver, trt) {
  de <- de_all[[ver]][[paste0("231_new|", trt)]] %>% dedup_by_symbol()
  g <- intersect(de$symbol, rownames(L))
  de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  list(obs = sign(de$log2FoldChange[sig]), X = L[g[sig], , drop = FALSE])
}
batch_haldane_single <- function(obs, X, pool) {
  Xp <- X[, pool, drop = FALSE]
  Up <- Xp > 0; Dn <- Xp < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE])
  c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5))
}

targets <- tibble(herb = c("Coptis", "skullcap", "Rhubarb", "Rhubarb"),
                  compound = c("berberine", "baicalin", "catechin", "emodin"))
rows <- list()
for (ver in c("excl", "all")) {
  for (i in seq_len(nrow(targets))) {
    herb <- targets$herb[i]; cmp <- targets$compound[i]
    col <- pco$itcm_col[pco$ver == ver & pco$herb == herb & pco$compound == cmp]
    stopifnot(length(col) == 1)
    pr <- prep(ver, herb)
    cc <- intersect(map10 %>% filter(herb == !!herb, matched_by != "no_match") %>%
                      distinct(itcm_treat_col) %>% pull(itcm_treat_col), allc)
    pool_own <- setdiff(allc, union(cc, orig[[herb]]))
    h  <- batch_haldane_single(pr$obs, pr$X, col)
    hs <- batch_haldane_single(pr$obs, pr$X, pool_own)
    p_new <- (sum(hs >= h) + 1) / (length(pool_own) + 1)
    p_old <- pco$single_compound_empirical_p[pco$ver == ver & pco$herb == herb & pco$compound == cmp]
    rows[[paste(ver, cmp)]] <- tibble(ver = ver, herb = herb, compound = cmp, n_null = length(pool_own),
                                      haldane_OR = unname(h), null_median = median(hs),
                                      null_p95 = unname(quantile(hs, 0.95)),
                                      empirical_p = p_new, empirical_p_14 = p_old)
  }
}
res <- bind_rows(rows)
print(res)
stopifnot(all(abs(res$empirical_p - res$empirical_p_14) < 1e-12))
write_csv(res, file.path(od, "single_compound_null_median.csv"))
message("寫出：", file.path(od, "single_compound_null_median.csv"))
