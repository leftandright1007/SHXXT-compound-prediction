# ==============================================================================
# 00_config.R — 共用設定、樣本表、工具函式
#
# 使用方式：
#   setwd(".")
#   依序執行 01 -> 02 -> 03 -> 04（每支腳本開頭都會自動 source 本檔）
#
# 需要的資料夾（都在 setwd 的路徑下）：
#   SHXXT_231_quant / SHXXT_786_quant / SHXXT_786_quant_舊（舊批資料夾用模式比對，不必在程式裡打中文）
#   QC/  （選用）放定序方的 QC：新批 *RNAseq_QC_summary.xlsx、舊批 *_QC_report.xls
# ==============================================================================
options(stringsAsFactors = FALSE)

# ---- 套件 --------------------------------------------------------------------
.install_if_missing <- function(cran = character(), bioc = character()) {
  miss_c <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss_c)) install.packages(miss_c)
  miss_b <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss_b)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(miss_b, ask = FALSE, update = FALSE)
  }
}
.install_if_missing(
  cran = c("readr", "dplyr", "tidyr", "tibble", "ggplot2", "ggrepel",
           "pheatmap", "readxl", "msigdbr"),
  bioc = c("DESeq2", "apeglm", "fgsea", "org.Hs.eg.db", "AnnotationDbi")
)
suppressPackageStartupMessages({ library(dplyr); library(tibble); library(readr) })

# ---- 路徑 --------------------------------------------------------------------
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
dir_231     <- file.path(root, "SHXXT_231_quant")
dir_786_new <- file.path(root, "SHXXT_786_quant")
.d <- list.dirs(root, recursive = FALSE, full.names = TRUE)
dir_786_old <- .d[grepl("^SHXXT_786_quant_.+", basename(.d))]
stopifnot("找不到 SHXXT_231_quant，請確認 setwd 路徑" = dir.exists(dir_231),
          "找不到 SHXXT_786_quant，請確認 setwd 路徑" = dir.exists(dir_786_new),
          "找不到（或找到多個）舊批 786 資料夾" = length(dir_786_old) == 1)

qc_dir <- file.path(root, "QC")   # 選用；沒有這個資料夾就略過定序方 QC

outdir <- function(...) {
  p <- file.path(root, "results", ...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

qc_thr <- list(
  mapped_pct_min      = 70,   # mapped % 低於此值 -> QC 旗標
  unaccounted_pct_max = 20,   # 既非 mapped 也非 rRNA 的比例高於此值 -> 旗標
  rrna_pct_max        = 30,   # rRNA % 高於此值 -> 旗標
  insert_min          = 100   # 平均 insert length 低於此值（疑似降解）-> 旗標
)
cor_delta  <- 0.02   # 三重複中，某樣本與另兩者的相關性，比另兩者彼此的相關性低超過此值 -> 相關性離群
padj_cut   <- 0.05
lfc_cut    <- log2(1.5)

# 排除樣本：01 跑完、看過 results/01_QC/sample_flags.csv 之後才填。
# 例：exclude_samples <- c("231_new_control_3")
# 留空 = 只跑「全部樣本」版本；有填 = 自動再跑一版「排除後」做敏感度分析
exclude_samples <- c("231_new_control_3", "231_new_Coptis_3")

# ---- 樣本表 ------------------------------------------------------------------
build_sample_sheet <- function() {
  mk <- function(dir, batch) {
    f <- list.files(dir, pattern = "\\.quant\\.genes\\.sf$", full.names = TRUE)
    tibble(file = f, stem = sub("\\.quant\\.genes\\.sf$", "", basename(f)), batch = batch)
  }
  lut <- c(ctrl = "control", control = "control", coptis = "Coptis",
           rhubarb = "Rhubarb", skullcap = "skullcap", shxxt = "SHXXT")
  ss <- bind_rows(mk(dir_231, "new"), mk(dir_786_new, "new"), mk(dir_786_old, "old")) %>%
    mutate(
      cell_short    = ifelse(grepl("^231", stem), "231", "786O"),
      cell          = ifelse(cell_short == "231", "MDA-MB-231", "786-O"),
      rest          = sub("^(231|786-O|786O)-", "", stem),
      treatment_raw = sub("-[0-9]+$", "", rest),
      rep           = as.integer(sub(".*-([0-9]+)$", "\\1", rest)),
      treatment     = unname(lut[tolower(treatment_raw)])
    )
  if (anyNA(ss$treatment)) {
    stop("有無法辨識的處理組名稱：", paste(unique(ss$treatment_raw[is.na(ss$treatment)]), collapse = ", "))
  }
  ss %>%
    mutate(stratum   = paste(cell_short, batch, sep = "_"),      # 231_new / 786O_new / 786O_old
           sample_id = paste(cell_short, batch, treatment, rep, sep = "_")) %>%
    select(sample_id, stem, cell, cell_short, batch, stratum, treatment, rep, file) %>%
    arrange(stratum, factor(treatment, levels = c("control", "SHXXT", "Coptis", "Rhubarb", "skullcap")), rep)
}

# 產生（或讀回）可手動編輯的樣本表：劑量、時間、收集方式之後可直接在 csv 補
get_sample_sheet <- function() {
  editable <- c("dose_ug_ml_recalled", "dose_verified", "time_h_recalled",
                "harvest_includes_floating", "note")
  path <- file.path(root, "sample_sheet.csv")
  ss <- build_sample_sheet()
  if (file.exists(path)) {
    old <- read_csv(path, show_col_types = FALSE)
    keep <- intersect(editable, names(old))
    ss <- ss %>% left_join(old %>% select(sample_id, all_of(keep)), by = "sample_id")
    for (cc in setdiff(editable, names(ss))) ss[[cc]] <- NA
  } else {
    ss <- ss %>% mutate(
      dose_ug_ml_recalled       = case_when(treatment == "control" ~ 0,
                                            treatment == "Rhubarb" ~ 500,
                                            TRUE ~ 1000),
      dose_verified             = FALSE,
      time_h_recalled           = 24,
      harvest_includes_floating = NA,                              # TRUE/FALSE，之後補
      note                      = ""
    )
    write_csv(ss %>% select(-file), path)
    message("已建立 sample_sheet.csv（劑量為記憶值、未核對），可直接編輯補上正確資訊")
  }
  ss
}

# ---- 工具函式 ----------------------------------------------------------------
subset_txi <- function(txi, ids) {
  txi$counts    <- txi$counts[, ids, drop = FALSE]
  txi$abundance <- txi$abundance[, ids, drop = FALSE]
  txi$length    <- txi$length[, ids, drop = FALSE]
  txi
}

# Ensembl ID（GENCODE，帶版本號）-> gene symbol
get_gene_map <- function(ids) {
  base <- sub("\\..*$", "", ids)   # 去掉 .版本號 與 _PAR_Y 後綴
  if (!all(grepl("^ENSG", base))) {
    message("基因 ID 不是 ENSG 格式，直接視為 symbol")
    return(tibble(gene_id = ids, symbol = ids))
  }
  sym <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(base),
                               keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
  tibble(gene_id = ids, symbol = unname(sym[base])) %>%
    mutate(symbol = ifelse(is.na(symbol), gene_id, symbol))
}

# ---- 定序方 QC（選用）-------------------------------------------------------
read_vendor_qc <- function() {
  if (!dir.exists(qc_dir)) { message("找不到 QC 資料夾，略過定序方 QC"); return(NULL) }
  out <- list()
  # 新批：彙整 xlsx（第 2 個工作表是長表）
  fx <- list.files(qc_dir, pattern = "RNAseq_QC_summary\\.xlsx$", full.names = TRUE, recursive = TRUE)
  if (length(fx) >= 1) {
    x <- readxl::read_excel(fx[1], sheet = 2)
    out[[1]] <- tibble(stem = x[["Sample ID"]],
                       total_reads = x[["Total Reads"]], mapped_reads = x[["Mapped Reads"]],
                       rrna_reads = x[["Filtered rRNA Reads"]], insert_len = x[["Mean Insert length"]])
  }
  # 舊批：每個樣本一個 tab 分隔文字檔（副檔名 .xls）
  fo <- list.files(qc_dir, pattern = "_QC_report\\.xls$", full.names = TRUE, recursive = TRUE)
  if (length(fo) >= 1) {
    out[[2]] <- bind_rows(lapply(fo, function(f) {
      v <- read_tsv(f, col_names = c("metric", "value"), col_types = "cc", show_col_types = FALSE)
      num <- function(m) suppressWarnings(as.numeric(v$value[v$metric == m]))
      tibble(stem = v$value[v$metric == "Sample ID"],
             total_reads = num("Total Reads"), mapped_reads = num("Mapped Reads"),
             rrna_reads = num("Filtered rRNA Reads"), insert_len = num("Mean Insert length"))
    }))
  }
  if (!length(out)) { message("QC 資料夾內沒有找到可讀的檔案"); return(NULL) }
  bind_rows(out) %>%
    mutate(mapped_pct = mapped_reads / total_reads * 100,
           rrna_pct   = rrna_reads / total_reads * 100,
           unacc_pct  = pmax(0, 100 - mapped_pct - rrna_pct)) %>%
    distinct(stem, .keep_all = TRUE)
}

add_qc_flags <- function(ss) {
  for (cc in c("mapped_pct", "rrna_pct", "unacc_pct", "insert_len")) {
    if (!cc %in% names(ss)) ss[[cc]] <- NA_real_
  }
  ss %>% mutate(
    qc_flag = mapped_pct < qc_thr$mapped_pct_min | unacc_pct > qc_thr$unaccounted_pct_max |
              rrna_pct > qc_thr$rrna_pct_max | insert_len < qc_thr$insert_min
  )
}

message("00_config.R 載入完成；根目錄：", root)
