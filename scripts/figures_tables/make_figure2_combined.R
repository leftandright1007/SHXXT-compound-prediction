#   只拼接 make_figures_tables.R 已輸出的 PNG，不重算任何數字。
#   版面：左 A（熱圖，去掉被裁切的標題列），右上 B、右下 C（由 2BC 圖從中線切開，原圖以 plot_grid 等寬排列）。
suppressPackageStartupMessages(library(magick))
FIG <- "output/figures"
a  <- image_read(file.path(FIG, "Figure2A_hallmark_heatmap.png"))
bc <- image_read(file.path(FIG, "Figure2BC_herb_to_formula.png"))
ia <- image_info(a); ib <- image_info(bc)
stopifnot(ia$width == 1560, ia$height == 2700, ib$width == 3300, ib$height == 1380)
TITLE_H <- as.integer(Sys.getenv("TITLE_H", "80"))   # 熱圖原標題（左側被裁切）所在的列高
a <- image_crop(a, sprintf("%dx%d+0+%d", ia$width, ia$height - TITLE_H, TITLE_H))
a <- image_border(a, "white", "0x70")                  # 上方留白放 A 標籤
a <- image_crop(a, sprintf("%dx%d+0+0", ia$width, ia$height - TITLE_H + 70))   # 去掉底部多出的留白
a <- image_annotate(a, "A", size = 66, weight = 700, location = "+20+5", font = "Arial")
b <- image_crop(bc, sprintf("%dx%d+0+0", ib$width / 2, ib$height))
c <- image_crop(bc, sprintf("%dx%d+%d+0", ib$width / 2, ib$height, ib$width / 2))
right <- image_append(c(b, c), stack = TRUE)
h <- max(image_info(a)$height, image_info(right)$height)
pad <- function(im) image_extent(im, sprintf("%dx%d", image_info(im)$width, h), gravity = "north", color = "white")
out <- image_append(c(pad(a), image_blank(40, h, "white"), pad(right)))
out <- image_background(out, "white")
image_write(out, file.path(FIG, "Figure2_combined.png"), format = "png", density = 300)
print(image_info(out))
