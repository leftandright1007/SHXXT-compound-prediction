# ==============================================================================
#   與正本 2.7 相同：依 DESeq2 Wald stat 排序（同基因符號取 |stat| 最大）、fgseaMultilevel、minSize 15、maxSize 500、seed 1。
#   輸出：各處理顯著（padj < 0.05）正負數；SHXXT 與各單藥全部 NES 的 Pearson r；顯著集合重疊。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(fgsea); library(msigdbr) })
od <- "results/21_multiscale"; dir.create(od, showWarnings = FALSE, recursive = TRUE)
de_all <- readRDS("results/rds/de_all.rds")
gs_get <- function(col, sub) { x <- tryCatch(msigdbr(species = "Homo sapiens", collection = col, subcollection = sub),
                                             error = function(e) msigdbr(species = "Homo sapiens", category = col, subcategory = sub))
  x <- as.data.table(x); split(x$gene_symbol, x$gs_name) }
scales <- list(GO_BP = gs_get("C5", "GO:BP"), KEGG = gs_get("C2", "CP:KEGG_LEGACY"))
cat("gene sets:", sapply(scales, length), "\n")
trt <- c("SHXXT", "Rhubarb", "Coptis", "skullcap")
res <- list()
for (ver in c("excl", "all")) for (t in trt) {
  d <- as.data.table(de_all[[ver]][[paste0("231_new|", t)]])[!is.na(symbol) & !is.na(stat)][order(-abs(stat))][, .SD[1], by = symbol]
  r <- setNames(d$stat, d$symbol)
  for (s in names(scales)) { set.seed(1)
    f <- as.data.table(fgseaMultilevel(scales[[s]], r, minSize = 15, maxSize = 500))[, .(pathway, NES, padj, size)]
    f[, `:=`(ver = ver, treatment = t, scale = s)]; res[[paste(ver, t, s)]] <- f } }
res <- rbindlist(res); fwrite(res, file.path(od, "multiscale_NES_padj.csv.gz"))
# (a) 顯著數；(b) 與 SHXXT 的 Pearson r（全部 NES）；(d) 顯著集合與 SHXXT 的重疊、同號比例
sumtab <- res[, .(n_sig_up = sum(padj < 0.05 & NES > 0, na.rm = TRUE), n_sig_down = sum(padj < 0.05 & NES < 0, na.rm = TRUE)), by = .(ver, scale, treatment)]
cor_tab <- rbindlist(lapply(split(res, by = c("ver", "scale")), function(x) { w <- dcast(x, pathway ~ treatment, value.var = "NES")
  ws <- dcast(x, pathway ~ treatment, value.var = "padj")
  rbindlist(lapply(setdiff(trt, "SHXXT"), function(h) { both <- ws$SHXXT < 0.05 & ws[[h]] < 0.05
    data.table(ver = x$ver[1], scale = x$scale[1], herb = h, pearson_r_all_NES = cor(w$SHXXT, w[[h]], use = "complete.obs"),
      n_sig_both = sum(both, na.rm = TRUE), n_same_sign = sum(both & sign(w$SHXXT) == sign(w[[h]]), na.rm = TRUE)) })) }))
fwrite(sumtab, file.path(od, "multiscale_n_sig.csv")); fwrite(cor_tab, file.path(od, "multiscale_cor_vs_SHXXT.csv"))
options(width = 200); print(dcast(sumtab[ver == "excl"], scale + treatment ~ ., value.var = c("n_sig_up", "n_sig_down")))
print(cor_tab[, .(ver, scale, herb, r = round(pearson_r_all_NES, 3), n_sig_both, n_same_sign)])
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
