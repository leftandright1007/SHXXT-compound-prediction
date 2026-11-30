# ==============================================================================
#   移除 7 個 Hallmark 發炎相關集的基因後，重算 Table 3 的 8 項主要檢定與 Table 2/S7 的單味藥 <-> SHXXT 一致率與 OR。
#   函式與定義照抄 14_permutation_excl_residual.R（L1、L3、分層隨機）與 14b_platecenter_extras.R（單一成分經驗 p）。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(readxl) })
od <- outdir("26_inflam_sensitivity")
de_all <- readRDS(file.path(outdir("rds"), "de_all.rds"))
map10 <- read_csv(file.path(outdir("10_cctcm_coverage"), "三味藥成分_ccTCM對照ITCM.csv"), show_col_types = FALSE)
P0 <- "data/ITCM/"
L_dt <- fread(paste0(P0, "ITCM_log2.txt")); meta <- read_excel("data/ITCM/metadata.xlsx", sheet = "Sheet1")
L_mat <- as.matrix(L_dt[, -1, with = FALSE]); rownames(L_mat) <- L_dt$gene_id
allc <- colnames(L_mat); plate <- setNames(meta$`Control Sample`, meta$`Treat  Sample`)
byplate_full <- split(allc, plate[allc]); N_PERM <- 10000
orig <- list(Rhubarb = c("S11S20","S4S3","S15S15","S9S4","S7S15","S9S9","S9S1"), Coptis = c("S17S8","S6S16","S3S27"),
             skullcap = c("S1","S2S16","S8S25","S5S10","S4S14"))
hs <- as.data.table(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"))
INF <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_IL6_JAK_STAT3_SIGNALING","HALLMARK_INTERFERON_ALPHA_RESPONSE",
         "HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_ALLOGRAFT_REJECTION","HALLMARK_COMPLEMENT")
EXG <- list(none = character(0), inflam = unique(hs[gs_name %in% INF]$gene_symbol)); cat("inflam genes:", length(EXG$inflam), "\n")

dedup <- function(df) df %>% filter(!is.na(symbol)) %>% group_by(symbol) %>% slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
prep <- function(ver, trt, ex) { de <- dedup(de_all[[ver]][[paste0("231_new|", trt)]]) %>% filter(!(symbol %in% ex))
  g <- intersect(de$symbol, rownames(L_mat)); de <- de[match(g, de$symbol), ]
  sig <- !is.na(de$padj) & de$padj < padj_cut & abs(de$log2FoldChange) > lfc_cut
  list(obs = sign(de$log2FoldChange[sig]), X = L_mat[g[sig], , drop = FALSE]) }
hal_cols <- function(obs, P) { Up <- P > 0; Dn <- P < 0
  a <- colSums(Up[obs > 0, , drop = FALSE]); b <- colSums(Dn[obs > 0, , drop = FALSE]); c_ <- colSums(Up[obs < 0, , drop = FALSE]); d <- colSums(Dn[obs < 0, , drop = FALSE])
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c_ + 0.5)) }
conc <- function(obs, p) { ok <- is.finite(p) & p != 0; mean(sign(p[ok]) == obs[ok]) }
strat_null <- function(obs, X, cols, pool) { k <- length(cols)
  cand_list <- lapply(cols, function(c0) { cand <- byplate_full[[plate[[c0]]]]; if (is.null(cand) || !length(cand)) pool else cand })
  idx <- matrix(NA_character_, k, N_PERM)
  for (j in seq_len(N_PERM)) { used <- character(0)
    for (i in seq_len(k)) { cand <- setdiff(cand_list[[i]], used); if (!length(cand)) cand <- setdiff(pool, used)
      pick <- if (length(cand) == 1) cand else sample(cand, 1); used <- c(used, pick); idx[i, j] <- pick } }
  W <- matrix(0, ncol(X), N_PERM); W[cbind(match(as.vector(idx), colnames(X)), rep(seq_len(N_PERM), each = k))] <- 1 / k
  hal_cols(obs, X %*% W) }

rows <- list(); set.seed(20261105)
for (EX in names(EXG)) for (ver in c("excl", "all")) {
  for (herb in c("Coptis", "skullcap", "Rhubarb")) { pr <- prep(ver, herb, EXG[[EX]]); obs <- pr$obs; X <- pr$X
    cc <- intersect(map10 %>% filter(herb == !!herb, matched_by != "no_match") %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col), allc)
    pool <- setdiff(allc, union(cc, orig[[herb]]))
    pred <- rowMeans(X[, cc, drop = FALSE], na.rm = TRUE); h <- hal_cols(obs, matrix(pred)); nl <- strat_null(obs, X, cc, pool)
    lab <- c(Coptis = "Coptis 3-compound mean", skullcap = "Scutellaria 10-compound mean", Rhubarb = "Rhubarb 10-compound mean")[herb]
    rows[[length(rows) + 1]] <- data.table(exclude = EX, ver = ver, test = paste(lab, "(stratified)"), n_DEG = length(obs), concordance = conc(obs, pred),
      OR = h, null_median = median(nl), p = (sum(nl >= h) + 1) / (N_PERM + 1))
    # 單一成分（14b 定義：pool 排除該藥材全部 ccTCM 對應欄與原 orig 欄）
    hs_all <- hal_cols(obs, X[, allc]); sub <- map10 %>% filter(herb == !!herb, !is.na(itcm_treat_col))
    pool_hs <- hs_all[setdiff(allc, union(unique(sub$itcm_treat_col), orig[[herb]]))]
    sc <- list(Coptis = c(berberine = "Berberine (single compound)"), skullcap = c(baicalin = "Baicalin (single compound)"),
               Rhubarb = c(catechin = "Catechin (single compound, rhubarb)", emodin = "Emodin (single compound, rhubarb)"))[[herb]]
    for (cp in names(sc)) { c1 <- sub$itcm_treat_col[sub$compound == cp][1]
      rows[[length(rows) + 1]] <- data.table(exclude = EX, ver = ver, test = sc[[cp]], n_DEG = length(obs), concordance = conc(obs, X[, c1]),
        OR = unname(hs_all[c1]), null_median = median(pool_hs), p = (sum(pool_hs >= hs_all[c1]) + 1) / (length(pool_hs) + 1)) } }
  pr <- prep(ver, "SHXXT", EXG[[EX]]); obs <- pr$obs; X <- pr$X
  cc <- intersect(map10 %>% filter(matched_by != "no_match") %>% distinct(itcm_treat_col) %>% pull(itcm_treat_col), allc)
  pred <- rowMeans(X[, cc, drop = FALSE], na.rm = TRUE); h <- hal_cols(obs, matrix(pred)); nl <- strat_null(obs, X, cc, setdiff(allc, cc))
  rows[[length(rows) + 1]] <- data.table(exclude = EX, ver = ver, test = "23 compounds -> SHXXT, equal weight (stratified)", n_DEG = length(obs),
    concordance = conc(obs, pred), OR = h, null_median = median(nl), p = (sum(nl >= h) + 1) / (N_PERM + 1))
  cat("done", EX, ver, "\n") }
l1 <- rbindlist(rows)[, p_holm := p.adjust(p, "holm"), by = .(exclude, ver)]
fwrite(l1, file.path(od, "layer1_primary8_inflam.csv"))

# ---- 第 2 層（Table 2/S7 定義）----
trt <- c("SHXXT", "Rhubarb", "Coptis", "skullcap"); l2 <- list()
for (EX in names(EXG)) for (ver in c("excl", "all")) { D <- lapply(setNames(trt, trt), function(t) dedup(de_all[[ver]][[paste0("231_new|", t)]]) %>% filter(!is.na(padj), !(symbol %in% EXG[[EX]])))
  for (h in c("Rhubarb", "Coptis", "skullcap")) for (dir in c("herb->SHXXT", "SHXXT->herb")) { a <- if (dir == "herb->SHXXT") h else "SHXXT"; b <- setdiff(c(h, "SHXXT"), a)
    m <- inner_join(D[[a]] %>% select(symbol, a_l = log2FoldChange, a_p = padj), D[[b]] %>% select(symbol, b_l = log2FoldChange), by = "symbol")
    up <- m$a_p < 0.05 & m$a_l > log2(1.5); dn <- m$a_p < 0.05 & m$a_l < -log2(1.5)
    tab <- matrix(c(sum(up & m$b_l > 0), sum(up & m$b_l < 0), sum(dn & m$b_l > 0), sum(dn & m$b_l < 0)), 2, byrow = TRUE)
    l2[[length(l2) + 1]] <- data.table(exclude = EX, ver = ver, herb = h, direction = dir, n_DEG = sum(tab), n_opposite = tab[1, 2] + tab[2, 1],
      concordance_pct = round(100 * (tab[1, 1] + tab[2, 2]) / sum(tab), 1), OR_fisher = unname(fisher.test(tab)$estimate)) } }
l2 <- rbindlist(l2); fwrite(l2, file.path(od, "layer2_herb_SHXXT_inflam.csv"))
options(width = 200); print(l1[, .(exclude, ver, test, n_DEG, conc = round(concordance, 3), OR = round(OR, 2), null = round(null_median, 2), p = signif(p, 3), holm = signif(p_holm, 3))])
print(l2)
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
