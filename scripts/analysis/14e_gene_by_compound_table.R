# ==============================================================================
#   輸出 results/14_permutation_excl_residual/基因x成分總表_excl_R.xlsx，並與python版逐格比對。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(writexl) })

od <- outdir("14_permutation_excl_residual")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"), show_col_types = FALSE)
py_xlsx <- "14_claudeai_原始交付/results/基因x成分總表_excl.xlsx"

itcm_log2_path <- "data/ITCM/ITCM_log2.txt"
itcm_fdr_path  <- "data/ITCM/ITCM_fdr.txt"
meta_xlsx_path <- "data/ITCM/metadata.xlsx"
LFC <- log2(1.5)

L_dt <- fread(itcm_log2_path); F_dt <- fread(itcm_fdr_path)
meta <- read_excel(meta_xlsx_path, sheet = "Sheet1")
L <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L) <- L_dt$gene_id
Fm <- as.matrix(F_dt[, -1, with = FALSE]); rownames(Fm) <- F_dt$gene_id
R <- sweep(L, 1, rowMeans(L, na.rm = TRUE), "-")
m <- map10 %>% filter(!is.na(itcm_treat_col))

# python 的 dict(zip(...)) 對重複鍵取「最後一個」
last_by <- function(keys, vals) { d <- !duplicated(keys, fromLast = TRUE); setNames(vals[d], keys[d]) }
c2n <- last_by(meta$`Treat  Sample`, meta$`Name(ENG)`)
cont <- last_by(m$itcm_treat_col, m$content_mid_pct)
herbof <- last_by(m$itcm_treat_col, m$herb)
ratio <- c(Rhubarb = 0.5, Coptis = 0.25, skullcap = 0.25)

fmt_pct <- function(x) format(x, trim = TRUE, scientific = FALSE, digits = 15)  # 6.55 -> "6.55"、0.3 -> "0.3"

dedup_by_symbol <- function(df) {
  df %>% filter(!is.na(symbol), !is.na(stat)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

sheets <- list()
for (trt in c("Coptis", "skullcap", "Rhubarb", "SHXXT")) {
  de <- de_all[["excl"]][[paste0("231_new|", trt)]] %>% dedup_by_symbol()
  g <- intersect(de$symbol, rownames(L)); de <- de[match(g, de$symbol), ]
  cols <- if (trt == "SHXXT") unique(m$itcm_treat_col) else unique(m$itcm_treat_col[m$herb == trt])
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  lfc <- de$log2FoldChange; s <- sign(lfc)
  df <- tibble(gene = g)
  df[[paste0(trt, "_log2FC")]] <- round(lfc, 3)
  df[[paste0(trt, "_padj")]] <- de$padj
  df[[paste0(trt, "_顯著(padj<0.05且>1.5倍)")]] <- ifelse(sig, ifelse(lfc > 0, "上調", "下調"), "")
  for (c1 in cols) df[[paste0(c2n[[c1]], "（含量", fmt_pct(cont[[c1]]), "%）")]] <- round(L[g, c1], 3)
  w <- unname(cont[cols]); X <- L[g, cols, drop = FALSE]; XR <- R[g, cols, drop = FALSE]
  df[["加總_等權重"]] <- round(rowSums(X), 3)
  df[["加總_含量加權"]] <- round(as.numeric(sweep(X, 2, w / sum(w) * length(cols), "*") %>% rowSums()), 3)
  df[["加總_扣共通反應_等權重"]] <- round(rowSums(XR), 3)
  XT <- X; XT[abs(X) < LFC] <- 0; df[["加總_1.5倍門檻(未達設0)"]] <- round(rowSums(XT), 3)
  XTF <- X; XTF[!(abs(X) >= LFC & Fm[g, cols, drop = FALSE] < 0.05)] <- 0
  df[["加總_1.5倍門檻+FDR<0.05"]] <- round(rowSums(XTF), 3)
  if (trt == "SHXXT") {
    hv <- unname(herbof[cols]); wr <- vapply(seq_along(cols), function(i) ratio[[hv[i]]] / sum(hv == hv[i]), numeric(1))
    df[["加總_2:1:1"]] <- round(as.numeric(sweep(X, 2, wr / sum(wr) * length(cols), "*") %>% rowSums()), 3)
  }
  for (k in grep("^加總", names(df), value = TRUE)) {
    v <- df[[k]]
    df[[sub("加總", "方向一致", k)]] <- ifelse(sig, ifelse(v == 0, "無預測", ifelse(sign(v) == s, "一致", "相反")), "")
  }
  df <- df[order(df[[paste0(trt, "_padj")]], na.last = TRUE), ]
  sheets[[trt]] <- df
  message(trt, " ", nrow(df), " genes; sig ", sum(sig))
}
sheets[["說明"]] <- tibble(說明 = c(
  "每列一個基因（ITCM 與 231 都有的基因）；231 數字為 excl 版 DESeq2",
  "成分欄＝該成分在 ITCM（MCF-7，10 µM）的 log2FC；括號為 ccTCM 含量 content_mid_pct",
  "加總_等權重＝成分 log2FC 直接相加；含量加權＝依含量比例分配後相加（總權重＝成分數，與等權重同尺度）",
  "加總_扣共通反應＝每個基因先減去全部 496 成分的平均再相加；SHXXT 另有 2:1:1（衛福部基準方）",
  "1.5倍門檻＝成分 |log2FC|<0.585 設為 0 再相加；加總為 0 的基因方向一致欄填「無預測」",
  "方向一致欄只填在顯著基因上：加總的正負號與藥材 log2FC 相同＝一致",
  "注意：方向一致率必須跟隨機成分比較才有意義（見 README）"))
out_x <- file.path(od, "基因x成分總表_excl_R.xlsx")
write_xlsx(sheets, out_x)
message("已寫出 ", out_x)

# ---- 與 python 版逐格比對 -----------------------------------------------------
message("==== 與 python 版比對 ====")
cmp_rows <- list()
for (sh in c("Coptis", "skullcap", "Rhubarb", "SHXXT")) {
  a <- sheets[[sh]]; b <- read_excel(py_xlsx, sheet = sh)
  same_cols <- identical(names(a), names(b))
  ab <- a %>% mutate(.k = gene) ; bb <- b %>% mutate(.k = gene)
  common <- intersect(ab$.k, bb$.k)
  A <- ab[match(common, ab$.k), ]; B <- bb[match(common, bb$.k), ]
  for (nm in intersect(names(a), names(b))) {
    if (is.numeric(A[[nm]]) && is.numeric(B[[nm]])) {
      dd <- abs(A[[nm]] - B[[nm]])
      cmp_rows[[length(cmp_rows) + 1]] <- tibble(sheet = sh, column = nm, type = "numeric",
        n_compared = sum(!is.na(dd)), n_diff_gt_0.0011 = sum(dd > 0.0011, na.rm = TRUE), max_abs_diff = suppressWarnings(max(dd, na.rm = TRUE)))
    } else {
      x <- as.character(A[[nm]]); y <- as.character(B[[nm]]); x[is.na(x)] <- ""; y[is.na(y)] <- ""
      cmp_rows[[length(cmp_rows) + 1]] <- tibble(sheet = sh, column = nm, type = "text",
        n_compared = length(x), n_diff_gt_0.0011 = sum(x != y), max_abs_diff = NA_real_)
    }
  }
  cat(sprintf("%-9s R: %d 列 x %d 欄；Py: %d 列 x %d 欄；欄名完全相同=%s；共有基因=%d\n",
              sh, nrow(a), ncol(a), nrow(b), ncol(b), same_cols, length(common)))
  cat("   僅R欄:", paste(setdiff(names(a), names(b)), collapse = " | "), "\n   僅Py欄:", paste(setdiff(names(b), names(a)), collapse = " | "), "\n")
}
cmp <- bind_rows(cmp_rows)
write_csv(cmp, file.path(od, "comparison_14e_gene_by_compound.csv"))
cat("\n有差異的欄位（數值差>0.0011 或 文字不同）:\n"); print(cmp %>% filter(n_diff_gt_0.0011 > 0), n = 50)
cat("\n全部欄位數:", nrow(cmp), "；有差異欄位數:", sum(cmp$n_diff_gt_0.0011 > 0), "\n")
