# 15_lincs.R — MCF-7 與 MDA-MB-231 的跨細胞株一致性（LINCS L1000, GSE70138 Level 5）
# gctx 需經 ASCII 路徑連結讀取：mklink /J data/LINCS <lincs_raw>
suppressPackageStartupMessages({
  library(cmapR); library(dplyr); library(ggplot2); library(pheatmap)
})
set.seed(20261026)
out <- "results/15_lincs"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
gctx <- "data/LINCS/GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx"
if (!file.exists(gctx)) stop("找不到 gctx；請先執行 mklink /J data/LINCS <lincs_raw 資料夾>")
N_PERM <- 10000

sig <- read.delim(gzfile("ref/lincs/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz"), stringsAsFactors = FALSE)
gi  <- read.delim(gzfile("ref/lincs/GSE92742_Broad_LINCS_gene_info.txt.gz"), stringsAsFactors = FALSE)
lm_ids <- as.character(gi$pr_gene_id[gi$pr_is_lm == 1])
rid <- cmapR::read_gctx_ids(gctx, dim = "row")
stopifnot(all(lm_ids %in% rid))
cat("landmark genes:", length(lm_ids), "\n")

read_sigs <- function(ids) {
  ids <- unique(ids)
  m <- cmapR::parse_gctx(gctx, cid = ids, rid = lm_ids)@mat
  m[, ids, drop = FALSE]
}
dose_num <- function(x) as.numeric(sub(" .*", "", x))

# ============ 分析 A：同化合物、同劑量、MCF7 vs MDAMB231 ============
cp <- sig %>% filter(pert_type == "trt_cp")
shared <- intersect(cp$pert_id[cp$cell_id == "MCF7"], cp$pert_id[cp$cell_id == "MDAMB231"])
cat("shared compounds (GSE70138):", length(shared), "\n")

# 各細胞株各時間點「全部 trt_cp」signature 的強度（前 25% 門檻用）
strength_ref <- function(cell, time) {
  s <- cp %>% filter(cell_id == cell, pert_itime == time)
  m <- read_sigs(s$sig_id)
  v <- colMeans(abs(m))
  list(v = v, q75 = unname(quantile(v, 0.75)))
}

perm_test <- function(R, ia, ib, same_dose, K, nperm = N_PERM) {
  stat <- function(ibp) {
    mk <- outer(ia, ibp, "==") & same_dose
    if (!any(mk)) NA_real_ else mean(R[mk])
  }
  obs <- stat(ib)
  nul <- replicate(nperm, stat(sample(K)[ib]))
  c(observed = obs, null_mean = mean(nul, na.rm = TRUE),
    null_p95 = unname(quantile(nul, 0.95, na.rm = TRUE)),
    p_perm = (1 + sum(nul >= obs, na.rm = TRUE)) / (1 + sum(!is.na(nul))))
}

run_A <- function(time) {
  cat("\n--- 分析 A：", time, "---\n")
  s <- cp %>% filter(pert_itime == time, pert_id %in% shared, cell_id %in% c("MCF7", "MDAMB231"))
  M <- read_sigs(s$sig_id)
  str_ref <- list(MCF7 = strength_ref("MCF7", time), MDAMB231 = strength_ref("MDAMB231", time))
  a <- s %>% filter(cell_id == "MCF7");     b <- s %>% filter(cell_id == "MDAMB231")
  a$strength <- colMeans(abs(M[, a$sig_id])); b$strength <- colMeans(abs(M[, b$sig_id]))
  a$active <- a$strength >= str_ref$MCF7$q75; b$active <- b$strength >= str_ref$MDAMB231$q75
  R <- cor(M[, a$sig_id], M[, b$sig_id], method = "spearman")
  same_dose <- outer(a$pert_idose, b$pert_idose, "==")
  same_cpd  <- outer(a$pert_id, b$pert_id, "==")
  cpds <- sort(unique(s$pert_id)); K <- length(cpds)
  ia <- match(a$pert_id, cpds); ib <- match(b$pert_id, cpds)

  pairs <- data.frame(
    rho = as.vector(R), cpd_a = rep(a$pert_id, times = ncol(R)), cpd_b = rep(b$pert_id, each = nrow(R)),
    dose_a = rep(a$pert_idose, times = ncol(R)), same_dose = as.vector(same_dose),
    same_cpd = as.vector(same_cpd),
    act_both = as.vector(outer(a$active, b$active, "&")),
    name = rep(a$pert_iname, times = ncol(R)), stringsAsFactors = FALSE)
  matched <- pairs %>% filter(same_cpd, same_dose)
  nullp   <- pairs %>% filter(!same_cpd, same_dose)

  # 上限參考：同細胞株、同化合物、相鄰標準劑量
  std <- c(0.04, 0.12, 0.37, 1.11, 3.33, 10)
  adj <- function(df, cell) {
    df <- df[dose_num(df$pert_idose) %in% std, ]
    unlist(lapply(split(df, df$pert_id), function(d) {
      d$k <- match(dose_num(d$pert_idose), std)
      C <- cor(M[, d$sig_id, drop = FALSE], method = "spearman")
      v <- c()
      for (i in seq_len(nrow(d))) for (j in seq_len(nrow(d))) if (d$k[j] == d$k[i] + 1) v <- c(v, C[i, j])
      v
    }))
  }
  ub_a <- adj(a, "MCF7"); ub_b <- adj(b, "MDAMB231")

  res <- list()
  add <- function(label, idx_a, idx_b, mask_pairs) {
    tt <- perm_test(R[idx_a, idx_b, drop = FALSE], ia[idx_a], ib[idx_b], same_dose[idx_a, idx_b, drop = FALSE], K)
    res[[length(res) + 1]] <<- data.frame(time = time, subset = label,
      n_matched_pairs = sum(mask_pairs$m), n_null_pairs = sum(mask_pairs$n),
      matched_median_rho = median(mask_pairs$mr), null_median_rho = median(mask_pairs$nr),
      null_p95_pair = unname(quantile(mask_pairs$nr, 0.95)),
      frac_matched_above_null_p95 = mean(mask_pairs$mr > quantile(mask_pairs$nr, 0.95)),
      wilcox_p_descriptive = suppressWarnings(wilcox.test(mask_pairs$mr, mask_pairs$nr)$p.value),
      as.data.frame(as.list(tt)), row.names = NULL)
  }
  pk <- function(m, n) list(m = rep(TRUE, length(m)), n = rep(TRUE, length(n)), mr = m, nr = n)
  # 全部
  add("all_doses", seq_len(nrow(a)), seq_len(nrow(b)), pk(matched$rho, nullp$rho))
  # 僅 10 µM
  ia10 <- which(a$pert_idose == "10.0 um"); ib10 <- which(b$pert_idose == "10.0 um")
  m10 <- matched %>% filter(dose_a == "10.0 um"); n10 <- nullp %>% filter(dose_a == "10.0 um")
  add("dose_10uM", ia10, ib10, pk(m10$rho, n10$rho))
  # 活性配對（雙方 mean|z| 在各自細胞株前 25%）
  iaA <- which(a$active); ibA <- which(b$active)
  mA <- matched %>% filter(act_both); nA <- nullp %>% filter(act_both)
  if (nrow(mA) > 0) add("active_pairs_top25pct", iaA, ibA, pk(mA$rho, nA$rho))

  ub <- data.frame(time = time,
    upper_bound_MCF7_adjacent_dose_median = median(ub_a), n_MCF7 = length(ub_a),
    upper_bound_MDAMB231_adjacent_dose_median = median(ub_b), n_231 = length(ub_b))
  write.csv(matched, file.path(out, paste0("A_matched_pairs_", gsub(" ", "", time), ".csv")), row.names = FALSE)
  write.csv(ub, file.path(out, paste0("A_upper_bound_", gsub(" ", "", time), ".csv")), row.names = FALSE)
  tg <- gsub(" ", "", time)
  write.csv(nullp[, c("rho", "dose_a", "act_both")], file.path(out, paste0("A_null_pairs_", tg, ".csv")), row.names = FALSE)
  write.csv(rbind(data.frame(cell = "MCF7", rho = unname(ub_a)), data.frame(cell = "MDAMB231", rho = unname(ub_b))),
            file.path(out, paste0("A_upper_bound_values_", tg, ".csv")), row.names = FALSE)

  # 圖
  dd <- bind_rows(
    data.frame(g = "Same compound, same dose\nMCF7 vs 231", rho = matched$rho),
    data.frame(g = "Different compounds\nMCF7 vs 231", rho = sample(nullp$rho, min(nrow(nullp), 20000))),
    data.frame(g = "Within MCF7\nadjacent doses", rho = ub_a),
    data.frame(g = "Within 231\nadjacent doses", rho = ub_b))
  dd$g <- factor(dd$g, levels = unique(dd$g))
  p <- ggplot(dd, aes(g, rho)) + geom_violin(fill = "grey85", scale = "width") +
    geom_boxplot(width = 0.15, outlier.size = 0.4) + theme_bw() +
    labs(x = NULL, y = "Spearman rho (978 landmark genes)", title = paste0("LINCS GSE70138, ", time))
  ggsave(file.path(out, paste0("A_violin_", gsub(" ", "", time), ".png")), p, width = 7, height = 4.5, dpi = 150)
  do.call(rbind, res) |> cbind(ub[, -1], row.names = NULL)
}
A <- bind_rows(run_A("24 h"), run_A("3 h"))
write.csv(A, file.path(out, "A_summary.csv"), row.names = FALSE)
print(A, width = 250)

cat("\n--- 分析 B ---\n")
ours <- c("berberine", "luteolin", "baicalin", "chrysin", "cianidanol", "epigallocatechin-gallate-(-)")
s10 <- cp %>% filter(pert_itime == "24 h", pert_idose == "10.0 um")
lines_ok <- s10 %>% filter(tolower(pert_iname) %in% ours) %>% pull(cell_id) %>% unique()
lines_ok <- union("MCF7", lines_ok)
s10 <- s10 %>% filter(cell_id %in% lines_ok)
cat("細胞株:", paste(lines_ok, collapse = ","), " signatures:", nrow(s10), "\n")
MB <- read_sigs(s10$sig_id)
res_b <- list()
for (cn in ours) {
  sm <- s10 %>% filter(cell_id == "MCF7", tolower(pert_iname) == cn)
  for (L in setdiff(lines_ok, "MCF7")) {
    sl <- s10 %>% filter(cell_id == L)
    sc <- sl %>% filter(tolower(pert_iname) == cn)
    if (nrow(sm) == 0 || nrow(sc) == 0) { res_b[[length(res_b) + 1]] <- data.frame(compound = cn, cell = L, rho = NA, p_emp = NA, pct = NA, n_null = NA); next }
    so <- sl %>% filter(tolower(pert_iname) != cn)
    Rm <- cor(MB[, sm$sig_id, drop = FALSE], MB[, sc$sig_id, drop = FALSE], method = "spearman")
    Rn <- cor(MB[, sm$sig_id, drop = FALSE], MB[, so$sig_id, drop = FALSE], method = "spearman")
    rho <- mean(Rm); nul <- as.vector(Rn)
    res_b[[length(res_b) + 1]] <- data.frame(compound = cn, cell = L, rho = rho,
      p_emp = (1 + sum(nul >= rho)) / (1 + length(nul)), pct = mean(nul < rho), n_null = length(nul))
  }
}
B <- bind_rows(res_b)
write.csv(B, file.path(out, "B_ours_MCF7_vs_other_cells.csv"), row.names = FALSE)
print(B)
Bm <- tidyr::pivot_wider(B[, c("compound", "cell", "rho")], names_from = cell, values_from = rho)
Bmat <- as.matrix(Bm[, -1]); rownames(Bmat) <- Bm$compound
png(file.path(out, "B_heatmap.png"), width = 1100, height = 650, res = 150)
pheatmap(Bmat, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = TRUE, number_format = "%.2f",
         na_col = "grey90", main = "MCF7 vs other cell lines: same-compound Spearman rho (24 h, 10 uM)")
dev.off()
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\n完成。輸出於", out, "\n")
