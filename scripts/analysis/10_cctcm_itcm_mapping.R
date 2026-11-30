# ==============================================================================
#
# 目的：ccTCM 的 herb_ingredient_cctcm.tsv 列出三味藥「全部」文獻定量過的成分
#   的鹽類/中英文寫法常不一致），CID 對不上時再嘗試名稱比對（小寫、去除
#   hydrate/hydrochloride等後綴），兩者都比不上則標記為「ITCM無資料」。
#
# 輸出：
#   results/10_cctcm_coverage/三味藥成分_ccTCM對照ITCM.csv（逐成分列）
#   results/10_cctcm_coverage/coverage_ratio_by_herb.csv（每藥材的含量涵蓋率）
# ==============================================================================
source("00_config.R", encoding = "UTF-8")

od <- outdir("10_cctcm_coverage")

cctcm_path <- file.path(root, "ccTCM", "claud整理_附程式碼", "herb_ingredient_cctcm.tsv")
itcm_meta_path <- "data/ITCM/metadata.txt"
stopifnot(file.exists(cctcm_path), file.exists(itcm_meta_path))

cctcm <- read_tsv(cctcm_path, show_col_types = FALSE)
itcm_meta <- read_tsv(itcm_meta_path, show_col_types = FALSE)
names(itcm_meta) <- make.names(names(itcm_meta))
# 欄位：NO, Name.ENG., Name.CHN., Pubchem.Cid, Molecular.Formula, Treat..Sample, Control.Sample

herb_keys <- tibble(
  herb = c("Coptis", "skullcap", "Rhubarb"),
  herb_cn = c("黃連", "黃芩", "大黃"),
  cctcm_herb_key = c("ccTCM000197", "ccTCM000199", "ccTCM000083")
)

# ---- 解析 prop_in_med 範圍字串（如 "5.3~7.8%" 或 "~1.20%"）成中點數值 ----------
parse_pct_mid <- function(x) {
  x <- gsub("%", "", x)
  x <- trimws(x)
  # 形如 "5.3~7.8" -> 取兩端平均；形如 "~1.20" 或單一數字 -> 直接用該值
  has_range <- grepl("~", x) & !grepl("^~", x)
  out <- rep(NA_real_, length(x))
  for (i in seq_along(x)) {
    xi <- x[i]
    if (is.na(xi) || xi == "") next
    if (grepl("^~", xi)) {
      out[i] <- suppressWarnings(as.numeric(sub("^~", "", xi)))
    } else if (grepl("~", xi)) {
      parts <- suppressWarnings(as.numeric(strsplit(xi, "~")[[1]]))
      if (length(parts) == 2 && all(!is.na(parts))) out[i] <- mean(parts)
    } else {
      out[i] <- suppressWarnings(as.numeric(xi))
    }
  }
  out
}

norm_name <- function(x) {
  x <- tolower(x)
  x <- gsub("\\(\\+\\)-|\\(-\\)-", "", x)
  x <- gsub("hydrochloride|hydrate|\\s+", "", x)
  x <- gsub("[^a-z0-9]", "", x)
  x
}

cctcm_three <- cctcm %>% filter(Herb_Key %in% herb_keys$cctcm_herb_key) %>%
  left_join(herb_keys, by = c("Herb_Key" = "cctcm_herb_key")) %>%
  mutate(content_mid_pct = parse_pct_mid(prop_in_med),
         cid = suppressWarnings(as.numeric(PubChem_CID)),
         name_norm = norm_name(Ingredient_Name_EN))

itcm_meta2 <- itcm_meta %>%
  transmute(itcm_compound = .data[[grep("^Name", names(itcm_meta), value = TRUE)[1]]],
           itcm_cid = suppressWarnings(as.numeric(.data[[grep("Pubchem", names(itcm_meta), value = TRUE)[1]]])),
           treat_col = .data[[grep("Treat", names(itcm_meta), value = TRUE)[1]]],
           control_col = .data[[grep("Control", names(itcm_meta), value = TRUE)[1]]],
           name_norm = norm_name(itcm_compound))

# 先以CID比對
by_cid <- cctcm_three %>% left_join(
  itcm_meta2 %>% select(itcm_cid, itcm_compound_cid = itcm_compound,
                        treat_col_cid = treat_col, control_col_cid = control_col),
  by = c("cid" = "itcm_cid"), relationship = "many-to-many"
)
# 名稱比對作為CID對不上時的備援
by_name <- cctcm_three %>% left_join(
  itcm_meta2 %>% select(name_norm, itcm_compound_name = itcm_compound,
                        treat_col_name = treat_col, control_col_name = control_col),
  by = "name_norm", relationship = "many-to-many"
)

mapping <- cctcm_three %>%
  left_join(by_cid %>% select(Herb_Key, Ingredient_Name_EN, PubChem_CID,
                              itcm_compound_cid, treat_col_cid) %>% distinct(),
           by = c("Herb_Key", "Ingredient_Name_EN", "PubChem_CID")) %>%
  left_join(by_name %>% select(Herb_Key, Ingredient_Name_EN, PubChem_CID,
                               itcm_compound_name, treat_col_name) %>% distinct(),
           by = c("Herb_Key", "Ingredient_Name_EN", "PubChem_CID")) %>%
  mutate(
    matched_by = case_when(
      !is.na(treat_col_cid) ~ "CID",
      is.na(treat_col_cid) & !is.na(treat_col_name) ~ "name",
      TRUE ~ "no_match"
    ),
    itcm_compound = coalesce(itcm_compound_cid, itcm_compound_name),
    itcm_treat_col = coalesce(treat_col_cid, treat_col_name)
  ) %>%
  select(herb, herb_cn, compound = Ingredient_Name_EN, pubchem_cid = PubChem_CID,
         content_pct_raw = prop_in_med, content_mid_pct, literature_id, literature,
         matched_by, itcm_compound, itcm_treat_col) %>%
  distinct(herb, compound, pubchem_cid, .keep_all = TRUE)

write_csv(mapping, file.path(od, "三味藥成分_ccTCM對照ITCM.csv"))

# ---- 涵蓋率：有ITCM資料的成分，含量(中點%)加總 / 全部成分含量加總 -------------
coverage <- mapping %>% filter(!is.na(content_mid_pct)) %>%
  group_by(herb) %>%
  summarise(n_total_compounds = n(),
           n_matched_itcm = sum(matched_by != "no_match"),
           total_content_pct = sum(content_mid_pct),
           matched_content_pct = sum(content_mid_pct[matched_by != "no_match"]),
           coverage_ratio = round(matched_content_pct / total_content_pct, 4), .groups = "drop")
write_csv(coverage, file.path(od, "coverage_ratio_by_herb.csv"))

message("==== 10 完成 ====")
print(as.data.frame(mapping %>% select(herb, compound, matched_by, content_mid_pct)))
print(as.data.frame(coverage))
