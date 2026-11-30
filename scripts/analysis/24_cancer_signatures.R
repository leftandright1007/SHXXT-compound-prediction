# ==============================================================================
#   分數 = NES(腫瘤上調基因) − NES(腫瘤下調基因)，依本研究各處理 vs 對照的 Wald stat；負值＝處理的變化與腫瘤特徵相反。
#   顯著性：baseMean 十分位配對的隨機基因組 1,000 對（雙尾經驗 p），BH 跨全部檢定。
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
#   CS_EXCLUDE = none（預設）| prolif_hypoxia：自癌症特徵候選基因中排除 Hallmark E2F_TARGETS、G2M_CHECKPOINT、MITOTIC_SPINDLE、HYPOXIA 的基因後再取前 250
EXC <- Sys.getenv("CS_EXCLUDE", "none")
PROG <- Sys.getenv("CS_PROG", "padj")
od <- if (EXC == "none") "results/24_cancer_signatures" else paste0("results/24_cancer_signatures_excl_", EXC)
if (PROG != "padj") od <- paste0(od, "_prog_", PROG); dir.create(od, showWarnings = FALSE, recursive = TRUE)
EXC_SETS <- list(prolif_hypoxia = c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_HYPOXIA"),
  inflam = c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
             "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_COMPLEMENT"))
exc_genes <- character(0)
if (EXC != "none") { hs <- data.table::as.data.table(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"))
  exc_genes <- unique(hs[gs_name %in% EXC_SETS[[EXC]]]$gene_symbol)
  cat("excluded genes:", length(exc_genes), "\n") }
TC <- "data/TCGA"
cancers <- c("BRCA", "KIRC", "LIHC", "COAD", "LUAD"); trt <- c("SHXXT", "Rhubarb", "Coptis", "skullcap")
N_RAND <- 1000; TOP <- 250; MINN <- 15; set.seed(20261104)
de_all <- readRDS("results/rds/de_all.rds")
D <- lapply(setNames(trt, trt), function(t) { d <- as.data.table(de_all[["excl"]][[paste0("231_new|", t)]])
  d[!is.na(symbol) & !is.na(padj)][order(-abs(stat))][, .SD[1], by = symbol] })
univ <- Reduce(intersect, lapply(D, `[[`, "symbol"))                     # 四個處理都有 padj 的基因
bm <- D$SHXXT[match(univ, symbol), baseMean]; dec <- setNames(cut(rank(bm, ties.method = "first"), 10, labels = FALSE), univ)
ranks <- lapply(D, function(d) { d <- d[symbol %in% univ]; setNames(d$stat, d$symbol) })
rand_like <- function(g) { out <- character(0); for (b in unique(dec[g])) { n <- sum(dec[g] == b); out <- c(out, sample(setdiff(names(dec)[dec == b], out), n)) }; out }

sig <- list(); excl <- list()
for (cc in cancers) {
  x <- fread(file.path(TC, paste0("tcga_all_sur_deg_pvalue_", cc, ".txt")))
  setnames(x, c(paste0(cc, "_hr")), "hr")
  x <- x[!is.na(DEG_padj) & DEG_padj != "NA"][, DEG_padj := as.numeric(DEG_padj)][order(-abs(DEG_FC))][, .SD[1], by = gene_name]
  x[, hr_padj := suppressWarnings(as.numeric(hr_padj))]
  PTH <- 0.05
  if (PROG == "nominal01") { x[, hr_padj := suppressWarnings(as.numeric(get(paste0(cc, "_hr_pv"))))]; PTH <- 0.01 }   # 敏感度版：未校正 hr_pv < 0.01
  defs <- list(
    tumor = list(up = x[DEG_padj < 0.05 & DEG_FC > 0], down = x[DEG_padj < 0.05 & DEG_FC < 0]),
    prognostic = list(up = x[DEG_padj < 0.05 & DEG_FC > 0 & hr > 1 & !is.na(hr_padj) & hr_padj < PTH],
                      down = x[DEG_padj < 0.05 & DEG_FC < 0 & hr < 1 & !is.na(hr_padj) & hr_padj < PTH]))
  for (s in names(defs)) for (dirn in c("up", "down")) { g <- defs[[s]][[dirn]]
    all_g <- g$gene_name; g <- g[gene_name %in% univ & !(gene_name %in% exc_genes)][order(-abs(DEG_FC))]
    keep <- head(g$gene_name, TOP)
    excl[[length(excl) + 1]] <- data.table(cancer = cc, signature = s, side = dirn, n_TCGA = length(all_g), n_in_universe = nrow(g), n_used = length(keep))
    sig[[paste(cc, s, dirn)]] <- keep }
}
excl <- rbindlist(excl); fwrite(excl, file.path(od, "signature_sizes.csv")); print(excl); saveRDS(sig, file.path(od, "signatures.rds"))

res <- list()
for (cc in cancers) for (s in c("tumor", "prognostic")) {
  up <- sig[[paste(cc, s, "up")]]; dn <- sig[[paste(cc, s, "down")]]
  if (length(up) < MINN || length(dn) < MINN) { res[[length(res) + 1]] <- data.table(cancer = cc, signature = s, treatment = trt, note = "too few genes; listed only"); next }
  rs <- lapply(seq_len(N_RAND), function(i) list(up = rand_like(up), dn = rand_like(dn)))
  sets <- c(list(UP = up, DN = dn), setNames(lapply(rs, `[[`, "up"), paste0("rUP", seq_len(N_RAND))), setNames(lapply(rs, `[[`, "dn"), paste0("rDN", seq_len(N_RAND))))
  for (t in trt) { set.seed(1)
    f <- as.data.table(fgseaMultilevel(sets, ranks[[t]], minSize = MINN, maxSize = max(lengths(sets)) + 1))
    nes <- setNames(f$NES, f$pathway); pj <- setNames(f$padj, f$pathway)
    obs <- nes["UP"] - nes["DN"]; rnd <- nes[paste0("rUP", seq_len(N_RAND))] - nes[paste0("rDN", seq_len(N_RAND))]
    res[[length(res) + 1]] <- data.table(cancer = cc, signature = s, treatment = t, n_up = length(up), n_down = length(dn),
      NES_up = nes["UP"], NES_down = nes["DN"], score = obs, padj_up_fgsea = pj["UP"], padj_down_fgsea = pj["DN"],
      random_median = median(rnd, na.rm = TRUE), random_p025 = quantile(rnd, .025, na.rm = TRUE), random_p975 = quantile(rnd, .975, na.rm = TRUE),
      empirical_p = (sum(abs(rnd) >= abs(obs), na.rm = TRUE) + 1) / (sum(!is.na(rnd)) + 1)) } }
res <- rbindlist(res, fill = TRUE); res[!is.na(empirical_p), empirical_fdr := p.adjust(empirical_p, "BH")]
if (!"note" %in% names(res)) res[, note := NA_character_]
fwrite(res, file.path(od, "cancer_signature_scores.csv"))
options(width = 220)
print(res[, .(cancer, signature, treatment, n_up, n_down, NES_up = round(NES_up, 2), NES_down = round(NES_down, 2), score = round(score, 2),
              rand = paste0(round(random_p025, 2), "~", round(random_p975, 2)), p = signif(empirical_p, 2), fdr = signif(empirical_fdr, 2), note)])
# 預後特徵基因表
gt <- rbindlist(lapply(cancers, function(cc) rbindlist(lapply(c("up", "down"), function(dirn) { g <- sig[[paste(cc, "prognostic", dirn)]]
  if (!length(g)) return(NULL)
  rbindlist(lapply(trt, function(t) { d <- D[[t]][match(g, symbol)]
    data.table(cancer = cc, side = ifelse(dirn == "up", "risk-up (tumor up, HR>1)", "protective-down (tumor down, HR<1)"), gene = g, treatment = t,
               log2FC = d$log2FoldChange, padj = d$padj, opposite_to_tumor = if (dirn == "up") d$log2FoldChange < 0 else d$log2FoldChange > 0) })) }))))
fwrite(gt, file.path(od, "prognostic_gene_table.csv"))
print(gt[!is.na(padj) & padj < 0.05, .(n_sig = .N, n_opposite = sum(opposite_to_tumor)), by = .(cancer, side, treatment)])
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
