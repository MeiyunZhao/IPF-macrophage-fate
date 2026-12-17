## ============================================================
## 39_Fig1_assemble.R
## Fig 1：A 研究设计图   B UMAP（按数据集）   C UMAP（按疾病）
## ============================================================
if (!requireNamespace("png", quietly = TRUE)) install.packages("png")
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
# Run from the project root (folder containing data/ and results/)

## ---------- A：读入设计图 ----------
fa <- "results/Fig1A_study_design.png"
if (!file.exists(fa)) stop("请先把 Fig1A_study_design.png 放进 results 文件夹")
pA <- wrap_elements(full = grid::rasterGrob(png::readPNG(fa), interpolate = TRUE))

## ---------- B、C：整合 UMAP ----------
hm <- readRDS("data/human_myeloid_annotated.rds")
cat("细胞数：", ncol(hm), "\n"); print(table(hm$dataset, hm$disease))
base <- theme_classic(base_size = 8)
um <- function(by, cols) {
  DimPlot(hm, group.by = by, shuffle = TRUE, raster = TRUE, raster.dpi = c(1200, 1200)) +
    scale_colour_manual(values = cols) +
    guides(colour = guide_legend(override.aes = list(size = 2.5))) +
    labs(title = NULL, x = "UMAP 1", y = "UMAP 2") + base +
    theme(legend.position = "bottom", legend.text = element_text(size = 7))
}
pB <- um("dataset", c(GSE136831 = "#3B6EA5", GSE135893 = "#E69F00"))
pC <- um("disease", c(Control = "#9E9E9E", IPF = "#C0392B"))

## ---------- 组合与保存 ----------
fig1 <- pA / (pB | pC) + plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
w <- 180 / 25.4; h <- 200 / 25.4
ggsave("results/Fig1.pdf",  fig1, width = w, height = h)
ggsave("results/Fig1.png",  fig1, width = w, height = h, dpi = 300)
ggsave("results/Fig1.tiff", fig1, width = w, height = h, dpi = 300, compression = "lzw")
cat("完成：results/Fig1.pdf / .png / .tiff\n")
