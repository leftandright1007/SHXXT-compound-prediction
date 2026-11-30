# ==============================================================================
# 03_signatures.R — 用轉錄體判斷「細胞實際狀態」與通路訊號
#   (a) Hallmark GSEA（凋亡、p53、UPR、缺氧、細胞週期、PI3K-AKT、KRAS…）
#   (b) 關鍵基因（PIK3CA/KRAS/RAF1 等）的 log2FC
#   (c) 每個樣本的 Hallmark 活性分數（stratum 內 z-score 平均）
#   (d) PROGENy 通路活性（選用，需要網路與 decoupleR）
# 用途：對照 MTT 與流式，看 RNA 層級的死亡/壓力訊號是否支持哪一個檢測。
# 注意：若 RNA 只收貼附細胞，已脫落的死亡細胞不在樣本內；訊號弱不等於沒有死亡。
# ==============================================================================
source("00_config.R", encoding = "UTF-8")
suppressPackageStartupMessages({
  library(fgsea); library(pheatmap); library(ggplot2); library(tidyr)
})

ss      <- get_sample_sheet()
de_all  <- readRDS(file.path(outdir("rds"), "de_all.rds"))
vst_all <- readRDS(file.path(outdir("rds"), "vst_all.rds"))
gene_map <- readRDS(file.path(outdir("rds"), "gene_map.rds"))

# ---- Hallmark 基因集 ---------------------------------------------------------
get_hallmark <- function() {
  gmt <- list.files(file.path(root, "ref"), pattern = "^h\\.all.*symbols\\.gmt$", full.names = TRUE)
  if (length(gmt) >= 1) {
    message("使用本機 GMT：", basename(gmt[1]))
    return(fgsea::gmtPathways(gmt[1]))
  }
  m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
                error = function(e) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "H"),
                                             error = function(e2) NULL))
  if (is.null(m)) stop("msigdbr 取得 Hallmark 失敗。請到 MSigDB 下載 h.all.v*.Hs.symbols.gmt，",
                       "放在 ", file.path(root, "ref"), " 後重跑。")
  split(m$gene_symbol, m$gs_name)
}
H <- get_hallmark()

sel <- paste0("HALLMARK_", c("APOPTOSIS", "P53_PATHWAY", "UNFOLDED_PROTEIN_RESPONSE", "HYPOXIA",
                             "G2M_CHECKPOINT", "E2F_TARGETS", "MYC_TARGETS_V1",
                             "PI3K_AKT_MTOR_SIGNALING", "KRAS_SIGNALING_UP", "KRAS_SIGNALING_DN",
                             "TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE",
                             "REACTIVE_OXYGEN_SPECIES_PATHWAY", "DNA_REPAIR",
                             "OXIDATIVE_PHOSPHORYLATION", "EPITHELIAL_MESENCHYMAL_TRANSITION"))
sel <- intersect(sel, names(H))

collapse_stat <- function(df) {
  df %>% filter(!is.na(stat), !is.na(symbol)) %>% group_by(symbol) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup()
}

key_genes <- c("PIK3CA", "KRAS", "RAF1", "BRAF", "AKT1", "MTOR", "PTEN", "MAPK1", "MAPK3",
               "TP53", "MDM2", "CDKN1A", "BAX", "BCL2", "CASP3", "DDIT3", "ATF4", "HMOX1")

sig_score_sets <- intersect(paste0("HALLMARK_", c("APOPTOSIS", "P53_PATHWAY", "UNFOLDED_PROTEIN_RESPONSE",
                                                  "HYPOXIA", "G2M_CHECKPOINT", "E2F_TARGETS",
                                                  "PI3K_AKT_MTOR_SIGNALING")), names(H))

for (set_name in names(de_all)) {
  message("\n===== 版本：", set_name, " =====")
  od  <- outdir("03_signatures", set_name)
  res <- de_all[[set_name]]

  # (a) GSEA ------------------------------------------------------------------
  set.seed(1)
  gsea <- bind_rows(lapply(names(res), function(k) {
    st <- collapse_stat(res[[k]])
    ranks <- setNames(st$stat, st$symbol)
    fg <- fgsea::fgseaMultilevel(H, ranks, minSize = 15, maxSize = 500)
    tibble(key = k, stratum = res[[k]]$stratum[1], treatment = res[[k]]$treatment[1],
           pathway = fg$pathway, NES = fg$NES, pval = fg$pval, padj = fg$padj, size = fg$size)
  }))
  write_csv(gsea, file.path(od, "hallmark_GSEA_all.csv"))

  nes <- gsea %>% filter(pathway %in% sel) %>%
    mutate(col = paste(stratum, treatment, sep = ":")) %>%
    select(pathway, col, NES) %>% pivot_wider(names_from = col, values_from = NES)
  nes_m <- as.matrix(nes[, -1]); rownames(nes_m) <- sub("HALLMARK_", "", nes$pathway)
  padj_m <- gsea %>% filter(pathway %in% sel) %>%
    mutate(col = paste(stratum, treatment, sep = ":")) %>%
    select(pathway, col, padj) %>% pivot_wider(names_from = col, values_from = padj)
  padj_m <- as.matrix(padj_m[match(nes$pathway, padj_m$pathway), -1])[, colnames(nes_m), drop = FALSE]
  star <- matrix(ifelse(!is.na(padj_m) & padj_m < 0.05, "*", ""), nrow = nrow(nes_m),
                 dimnames = dimnames(nes_m))
  lim <- max(abs(nes_m), na.rm = TRUE)
  pheatmap(nes_m, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = star,
           number_color = "black", fontsize_number = 12, na_col = "grey85",
           color = colorRampPalette(c("navy", "white", "firebrick"))(100),
           breaks = seq(-lim, lim, length.out = 101), angle_col = 45,
           main = paste0("Hallmark NES (", set_name, ";  * = padj<0.05)"),
           filename = file.path(od, "hallmark_NES_heatmap.png"), width = 10, height = 6)

  # (b) 關鍵基因 --------------------------------------------------------------
  kg <- bind_rows(res) %>% filter(symbol %in% key_genes) %>%
    group_by(stratum, treatment, symbol) %>% slice_min(padj, n = 1, with_ties = FALSE) %>% ungroup() %>%
    select(stratum, treatment, symbol, baseMean, log2FoldChange, log2FC_shrunk, padj)
  write_csv(kg, file.path(od, "key_genes_log2FC.csv"))

  # (c) 每個樣本的活性分數 ------------------------------------------------------
  sc <- bind_rows(lapply(names(vst_all[[set_name]]), function(s) {
    v   <- vst_all[[set_name]][[s]]
    sym <- gene_map$symbol[match(rownames(v$mat), gene_map$gene_id)]
    m   <- v$mat[!duplicated(sym) & !is.na(sym), , drop = FALSE]
    rownames(m) <- sym[!duplicated(sym) & !is.na(sym)]
    z <- t(scale(t(m)))                       # 基因在此 stratum 內 z-score
    z <- z[rowSums(is.na(z)) == 0, , drop = FALSE]
    bind_rows(lapply(sig_score_sets, function(p) {
      g <- intersect(H[[p]], rownames(z))
      tibble(sample_id = colnames(z), signature = sub("HALLMARK_", "", p),
             score = colMeans(z[g, , drop = FALSE]), n_genes = length(g))
    })) %>% mutate(stratum = s)
  })) %>% left_join(ss %>% select(sample_id, treatment, rep), by = "sample_id")
  write_csv(sc, file.path(od, "sample_signature_scores.csv"))
  sc$treatment <- factor(sc$treatment, levels = c("control", "SHXXT", "Coptis", "Rhubarb", "skullcap"))
  p <- ggplot(sc, aes(treatment, score, color = treatment)) +
    geom_point(size = 2.5, position = position_jitter(width = 0.1, height = 0, seed = 1)) +
    facet_grid(signature ~ stratum, scales = "free") + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
    labs(y = "mean z-score (within stratum)",
         title = "Per-sample Hallmark activity (z-scores are comparable within a column only)")
  ggsave(file.path(od, "sample_signature_scores.png"), p, width = 9, height = 12, dpi = 200)

  # (d) PROGENy（選用）--------------------------------------------------------
  tryCatch({
    .install_if_missing(bioc = "decoupleR")
    net <- decoupleR::get_progeny(organism = "human", top = 500)
    long <- bind_rows(lapply(names(res), function(k) {
      collapse_stat(res[[k]]) %>% transmute(symbol, stat, col = paste(res[[k]]$stratum[1], res[[k]]$treatment[1], sep = ":"))
    }))
    wide <- long %>% pivot_wider(names_from = col, values_from = stat)
    mat  <- as.matrix(wide[, -1]); rownames(mat) <- wide$symbol; mat[is.na(mat)] <- 0
    acts <- decoupleR::run_mlm(mat = mat, net = net, .source = "source", .target = "target",
                               .mor = "weight", minsize = 5)
    write_csv(acts, file.path(od, "progeny_activity.csv"))
    am <- acts %>% filter(statistic == "mlm") %>% select(source, condition, score) %>%
      pivot_wider(names_from = condition, values_from = score)
    amm <- as.matrix(am[, -1]); rownames(amm) <- am$source
    lim2 <- max(abs(amm), na.rm = TRUE)
    pheatmap(amm, cluster_rows = FALSE, cluster_cols = FALSE, angle_col = 45,
             color = colorRampPalette(c("navy", "white", "firebrick"))(100),
             breaks = seq(-lim2, lim2, length.out = 101),
             main = paste0("PROGENy pathway activity (", set_name, ")"),
             filename = file.path(od, "progeny_heatmap.png"), width = 9, height = 5)
  }, error = function(e) message("PROGENy 步驟略過：", conditionMessage(e)))
}
message("\n==== 03 完成：results/03_signatures/ ====")
