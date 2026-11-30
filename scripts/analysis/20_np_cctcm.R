# ==============================================================================
#   NP 只有靶點、沒有方向，因此不能做方向一致性；改問「藥材成分的靶點是否集中在該藥材的 DEG」。
#   NP-1 單味藥：藥材全部 ccTCM 成分的靶點（聯集）中，屬於該藥材 DEG 的比例；
#        比較 (a) 超幾何檢定（一般 NP 研究的做法）與 (b) 隨機成分基準：自其他 ccTCM 成分中抽相同數量、
#        依靶點數分層（十分位）配對，取靶點聯集，10,000 次，經驗 p。
#   NP-2 通路：靶點富集的 Hallmark 基因集（超幾何 BH < 0.05）與實測 GSEA 顯著基因集（padj < 0.05）的重疊；同樣以隨機成分為基準。
#   NP-3 複方：三味藥各自的靶點，對 SHXXT DEG 的集中程度，看 NP 是否能指出大黃。
#   基因宇集：該處理在 DESeq2 有 padj 的基因（QC 通過資料集，依基因符號去重複）。DEG 門檻同本研究。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
#   NP_DB = ccTCM（預設）| batman_known（文獻已知靶點）| batman_pred（預測靶點，confidence_score >= 0.8，事先設定）
DB <- Sys.getenv("NP_DB", "ccTCM")
od <- if (DB == "ccTCM") "results/20_np_cctcm" else paste0("results/20_np_", DB); dir.create(od, showWarnings = FALSE, recursive = TRUE)
PADJ <- 0.05; LFC <- log2(1.5); N_PERM <- 10000; set.seed(20261103)
cd <- "ccTCM/claud整理_附程式碼"
if (DB == "ccTCM") {
  tg <- fread(file.path(cd, "ingredient_target_cctcm.tsv"), encoding = "UTF-8")[Gene_Symbol != "" & !is.na(PubChem_CID)]
  hi <- fread(file.path(cd, "herb_ingredient_cctcm.tsv"), encoding = "UTF-8")
  herb_py <- c(Rhubarb = "Rhei Radix Et Rhizoma", Coptis = "Coptidis Rhizoma", skullcap = "Scutellariae Radix")   # Herb_Pinyin 含聲調符號，改以英文藥材名對應
} else {
  bd <- "data/BATMAN-TCM"   # 唯讀使用，不複製
  tg <- if (DB == "batman_known") fread(file.path(bd, "ingredient_target_known.tsv"), select = c("PubChem_CID", "Gene_Symbol")) else
        fread(file.path(bd, "ingredient_target_predicted.tsv"), select = c("PubChem_CID", "Gene_Symbol", "confidence_score"))[confidence_score >= 0.8]
  tg <- tg[!is.na(Gene_Symbol) & Gene_Symbol != "" & !is.na(PubChem_CID)]
  hi <- fread(file.path(bd, "herb_ingredient_batman.tsv"), select = c("Pinyin.Name", "PubChem_CID"))
  setnames(hi, "Pinyin.Name", "Herb_Name_EN")
  herb_py <- c(Rhubarb = "DA HUANG", Coptis = "HUANG LIAN", skullcap = "HUANG QIN")
}
cat("DB =", DB, "\n")
de_all <- readRDS("results/rds/de_all.rds")
de <- function(t) { d <- as.data.table(de_all[["excl"]][[paste0("231_new|", t)]])
  d[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = symbol] }
D <- lapply(c(herb_py, SHXXT = NA)[c("Rhubarb", "Coptis", "skullcap", "SHXXT")], function(x) NULL)
for (t in names(D)) D[[t]] <- de(t)
univ <- Reduce(union, lapply(D, `[[`, "symbol"))
tg <- unique(tg[Gene_Symbol %in% univ, .(cid = as.character(PubChem_CID), g = Gene_Symbol)])
cids <- sort(unique(tg$cid)); genes <- sort(unique(tg$g))
M <- sparseMatrix(i = match(tg$cid, cids), j = match(tg$g, genes), x = 1, dims = c(length(cids), length(genes)), dimnames = list(cids, genes))
ntg <- rowSums(M); bins <- cut(rank(ntg, ties.method = "first"), 10, labels = FALSE); names(bins) <- cids
own <- lapply(herb_py, function(p) intersect(as.character(unique(hi[Herb_Name_EN == p]$PubChem_CID)), cids))
cat("ccTCM ingredients with targets in universe:", length(cids), "; genes:", length(genes), "\n")
print(sapply(own, length))

draw <- function(sel, pool) { idx <- integer(0)   # 依靶點數十分位配對抽樣
  for (b in unique(bins[sel])) { need <- sum(bins[sel] == b); cand <- setdiff(pool[bins[pool] == b], names(idx))
    idx <- c(idx, setNames(rep(1L, need), sample(cand, need))) }; names(idx) }
union_targets <- function(sel) genes[colSums(M[sel, , drop = FALSE]) > 0]
stat_np1 <- function(T, d) { u <- intersect(T, d$symbol); sum(u %in% d$symbol[d$padj < PADJ & abs(d$log2FoldChange) > LFC]) / length(u) }

# ---------------- NP-1 / NP-3
np <- list()
for (h in names(herb_py)) { sel <- own[[h]]; pool <- setdiff(cids, unlist(own)); T <- union_targets(sel)
  nulls <- replicate(N_PERM, union_targets(draw(sel, pool)), simplify = FALSE)
  for (t in c(h, "SHXXT")) { d <- D[[t]]; degs <- d$symbol[d$padj < PADJ & abs(d$log2FoldChange) > LFC]
    u <- intersect(T, d$symbol); k <- sum(u %in% degs); obs <- k / length(u)
    hyper_p <- phyper(k - 1, length(degs), nrow(d) - length(degs), length(u), lower.tail = FALSE)
    nv <- vapply(nulls, stat_np1, 0, d = d)
    np[[length(np) + 1]] <- data.table(analysis = if (t == h) "NP-1 herb" else "NP-3 SHXXT", herb_targets = h, DEG_of = t,
      n_ingredients = length(sel), n_targets = length(u), n_target_DEG = k, frac_DEG_in_targets = obs,
      frac_DEG_background = length(degs) / nrow(d), hypergeom_p = hyper_p,
      random_median = median(nv), random_p95 = quantile(nv, .95), empirical_p = (sum(nv >= obs) + 1) / (N_PERM + 1)) } }
np <- rbindlist(np); fwrite(np, file.path(od, "NP1_NP3_target_DEG_enrichment.csv"))
options(width = 220); print(np[, .(analysis, herb_targets, DEG_of, n_ingredients, n_targets, frac = round(frac_DEG_in_targets, 3),
  bg = round(frac_DEG_background, 3), hyper_p = signif(hypergeom_p, 2), rand_med = round(random_median, 3), emp_p = signif(empirical_p, 2))])

# ---------------- NP-2（Hallmark；需要 msigdbr）
if (requireNamespace("msigdbr", quietly = TRUE)) {
  hs <- as.data.table(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"))[, .(gs_name, gene_symbol)]
  gs <- split(hs$gene_symbol, hs$gs_name)
  meas <- fread("results/03_signatures/excl/hallmark_GSEA_all.csv")[stratum == "231_new"]
  trt_lab <- c(Rhubarb = "Rhubarb", Coptis = "Coptis", skullcap = "skullcap")
  enr <- function(T, uni) { p <- vapply(gs, function(s) { s <- intersect(s, uni); phyper(sum(T %in% s) - 1, length(s), length(uni) - length(s), length(T), lower.tail = FALSE) }, 0)
    names(p)[p.adjust(p, "BH") < 0.05] }
  np2 <- list()
  for (h in names(herb_py)) { sel <- own[[h]]; pool <- setdiff(cids, unlist(own)); uni <- D[[h]]$symbol
    sig <- meas[treatment == trt_lab[[h]] & padj < 0.05]$pathway
    ov <- function(T) { P <- enr(intersect(T, uni), uni); c(n_pred = length(P), n_hit = sum(P %in% sig)) }
    o <- ov(union_targets(sel)); nn <- t(replicate(2000, ov(union_targets(draw(sel, pool)))))   # 2,000 次（逐基因集超幾何較慢）
    np2[[h]] <- data.table(herb = h, n_measured_sig = length(sig), n_predicted = o[[1]], n_predicted_and_measured = o[[2]],
      precision = o[[2]] / max(o[[1]], 1), random_median_hit = median(nn[, 2]), empirical_p_hit = (sum(nn[, 2] >= o[[2]]) + 1) / (nrow(nn) + 1)) }
  np2 <- rbindlist(np2); fwrite(np2, file.path(od, "NP2_hallmark_overlap.csv")); print(np2)
} else cat("msigdbr not installed: NP-2 skipped\n")
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
