# 不改原腳本、不重算：把 make_figures_tables.R 與 make_extension_figs_tables.R 的輸出路徑換到暫存資料夾後執行，
# 並覆寫 ggsave／png，使每張圖另外輸出：
#   * 向量 PDF（cairo_pdf，字型內嵌）
#   * 500 dpi TIFF（LZW）
# Figure 2 為熱圖（pheatmap，png 裝置）＋ 2B–C 拼接，依 make_figure2_combined.R 的版面以 500 dpi 重做（像素參數 × 5/3），只出 TIFF。
# 用法：Rscript export_figs_500dpi.R <暫存資料夾>
args <- commandArgs(trailingOnly = TRUE); TMP <- normalizePath(args[1], winslash = "/", mustWork = FALSE)
ROOT <- "output"
for (d in c("figures", "tables", "tables_submission", "scripts")) dir.create(file.path(TMP, d), recursive = TRUE, showWarnings = FALSE)

ggsave <- function(filename, plot = ggplot2::last_plot(), width, height, dpi = 300, bg = "white", ...) {
  base <- tools::file_path_sans_ext(filename)
  if (grepl("FigureS3", filename)) plot <- plot + ggplot2::guides(linewidth = ggplot2::guide_legend(order = 1), colour = ggplot2::guide_legend(order = 2))
  ggplot2::ggsave(paste0(base, ".png"), plot, width = width, height = height, dpi = dpi, bg = bg, ...)
  ggplot2::ggsave(paste0(base, ".pdf"), plot, width = width, height = height, bg = bg, device = cairo_pdf, ...)
  ggplot2::ggsave(paste0(base, "_500.tif"), plot, width = width, height = height, dpi = 500, bg = bg, compression = "lzw", ...)
  message("saved: ", basename(base))
}
png <- function(filename, width, height, units = "px", res = NA, ...) {
  grDevices::png(sub("\\.png$", "_500.png", filename), width = width, height = height, units = units, res = 500, ...)
}
run <- function(script) {
  txt <- readLines(file.path(ROOT, "scripts", script), encoding = "UTF-8", warn = FALSE)
  txt <- gsub(ROOT, TMP, txt, fixed = TRUE)
  eval(parse(text = txt, encoding = "UTF-8"), envir = globalenv())
}
run("make_figures_tables.R")
run("make_extension_figs_tables.R")

# Figure 2（500 dpi）：版面同 make_figure2_combined.R
suppressPackageStartupMessages(library(magick))
FIG <- file.path(TMP, "figures"); k <- 5 / 3
a  <- image_read(file.path(FIG, "Figure2A_hallmark_heatmap_500.png"))
bc <- image_read(file.path(FIG, "Figure2BC_herb_to_formula_500.tif"))
ia <- image_info(a); ib <- image_info(bc); print(ia[, c("width", "height")]); print(ib[, c("width", "height")])
stopifnot(ia$width == 2600, ia$height == 4500, ib$width == 5500, ib$height == 2300)
TITLE_H <- round(80 * k); BORDER <- round(70 * k)
a <- image_crop(a, sprintf("%dx%d+0+%d", ia$width, ia$height - TITLE_H, TITLE_H))
a <- image_border(a, "white", sprintf("0x%d", BORDER))
a <- image_crop(a, sprintf("%dx%d+0+0", ia$width, ia$height - TITLE_H + BORDER))
a <- image_annotate(a, "A", size = round(66 * k), weight = 700, location = sprintf("+%d+%d", round(20 * k), round(5 * k)), font = "Arial")
b <- image_crop(bc, sprintf("%dx%d+0+0", ib$width / 2, ib$height))
c <- image_crop(bc, sprintf("%dx%d+%d+0", ib$width / 2, ib$height, ib$width / 2))
right <- image_append(c(b, c), stack = TRUE)
h <- max(image_info(a)$height, image_info(right)$height)
pad <- function(im) image_extent(im, sprintf("%dx%d", image_info(im)$width, h), gravity = "north", color = "white")
out <- image_append(c(pad(a), image_blank(round(40 * k), h, "white"), pad(right)))
out <- image_background(out, "white")
image_write(out, file.path(FIG, "Figure2_combined_500.tif"), format = "tiff", density = 500, compression = "LZW")
print(image_info(out))
