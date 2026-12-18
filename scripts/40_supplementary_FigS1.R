# =====================================================================
# 第四十课（上）：Supplementary Figure S1 —— 整合质量与 QC
# 只读取已有结果，不重新计算统计量
# =====================================================================
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
setwd("D:/lung_fibrosis_project")

# ---- A. 找已有的 marker 文件（下一课做补充表要用）----
cat("\n=== 候选 marker 文件 ===\n")
print(list.files(c("results", "data"), pattern = "marker", ignore.case = TRUE,
                 full.names = TRUE, recursive = TRUE))

# ---- B. 读入 metadata（只要细胞信息，不要表达矩阵）----
md <- readRDS("data/human_myeloid_annotated.rds")@meta.data
gc()
lv <- paste0("C", sort(unique(as.integer(as.character(md$seurat_clusters)))))
md$cl <- factor(paste0("C", md$seurat_clusters), levels = lv)
dcols <- c(GSE135893 = "#E69F00", GSE136831 = "#3B6EA5")   # 和 Fig 1 配色一致
th <- theme_classic(base_size = 8) +
  theme(legend.position = "top", legend.key.size = unit(3, "mm"),
        plot.tag = element_text(face = "bold", size = 11))

# (A) 每个 cluster 中来自 GSE135893 的比例；虚线 = 全部细胞中的总体比例
ov <- mean(md$dataset == "GSE135893")
dA <- md %>% count(cl, dataset) %>% group_by(cl) %>% mutate(f = n / sum(n)) %>%
  ungroup() %>% filter(dataset == "GSE135893")
pA <- ggplot(dA, aes(cl, f)) + geom_col(fill = dcols["GSE135893"], width = 0.75) +
  geom_hline(yintercept = ov, linetype = 2) +
  labs(x = NULL, y = "Fraction of cells\nfrom GSE135893",
       subtitle = sprintf("Dashed line: overall fraction (%.1f%%)", 100 * ov)) + th

# (B) 每个 cluster 的细胞数（按数据集，对数坐标）
dB <- md %>% count(cl, dataset)
pB <- ggplot(dB, aes(cl, n, fill = dataset)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_y_log10(labels = scales::comma) + scale_fill_manual(values = dcols, name = NULL) +
  labs(x = NULL, y = "Cells (log scale)") + th

# (C) 每个 cluster 中贡献 ≥10 个细胞的供者数
dC <- md %>% count(cl, dataset, sample) %>% filter(n >= 10) %>%
  count(cl, dataset, name = "donors") %>%
  complete(cl, dataset, fill = list(donors = 0))      # 没有供者的补 0，柱宽保持一致
pC <- ggplot(dC, aes(cl, donors, fill = dataset)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = dcols, guide = "none") +  # 图例 B 面板已有，这里去掉
  labs(x = NULL, y = "Donors with ≥10 cells") + th

# (D) 统一阈值后的 QC 指标分布
dD <- md %>% select(dataset, nFeature_RNA, nCount_RNA, percent.mt) %>%
  mutate(nCount_RNA = log10(nCount_RNA)) %>%
  pivot_longer(-dataset) %>%
  mutate(name = factor(name, levels = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                       labels = c("Detected genes", "log10 UMIs", "Mitochondrial %")))
pD <- ggplot(dD, aes(dataset, value, fill = dataset)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  facet_wrap(~ name, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = dcols, guide = "none") +
  labs(x = NULL, y = NULL) + th + theme(strip.background = element_blank())

# ---- C. 拼图并保存 ----
fS1 <- (pA / pB / pC / pD) + plot_annotation(tag_levels = "A")
# PDF 用 cairo_pdf：能正确显示 "≥"，并嵌入字体（JTM 要求）；宽度 170 mm = JTM 通栏
ggsave("results/FigS1_integration_QC.pdf", fS1,
       width = 170, height = 220, units = "mm", device = cairo_pdf)
ggsave("results/FigS1_integration_QC.png", fS1,
       width = 170, height = 220, units = "mm", dpi = 300)

cat("\n总体 GSE135893 比例：", round(ov, 3), "\n")
cat("各 cluster 的 GSE135893 比例：\n")
print(dA %>% transmute(cl, n, frac = round(f, 3)), n = 20)
cat("\n===== 第四十课（上）完成 =====\n")