## ============================================================
## 34_Fig4_assemble.R
## Fig 4：小鼠轨迹与命运分叉
##   A = 拟时序   B = 两条分支（按细胞类型）
##   C = 分支差异火山图   D = 每只小鼠两条分支的 C4 评分（配对）
## ============================================================
suppressPackageStartupMessages({
  library(monocle3); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(ggrepel)
})
# Run from the project root (folder containing data/ and results/)
cds <- readRDS("data/mouse_monocle3_cds_refined.rds")
cd  <- as.data.frame(colData(cds))
cd$day <- as.numeric(gsub("\\D", "", as.character(cd$time)))
base <- theme_classic(base_size = 8)

## ---------- A：拟时序 ----------
pA <- plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE,
                 label_leaves = FALSE, label_branch_points = FALSE, label_roots = FALSE,
                 cell_size = 0.4, trajectory_graph_segment_size = 0.6) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = "Pseudotime") + base +
  theme(legend.key.height = unit(0.35, "cm"), legend.title = element_text(size = 7))

## ---------- B：两条分支 ----------
colData(cds)$branch <- factor(ifelse(cd$cell.type == "Resolution macrophages", "Non-alveolar (resolution Mac)",
                                     ifelse(cd$cell.type == "AM (Bleo)", "Alveolar (AM, bleomycin)", "Other")),
                              levels = c("Alveolar (AM, bleomycin)", "Non-alveolar (resolution Mac)", "Other"))
pB <- plot_cells(cds, color_cells_by = "branch", label_cell_groups = FALSE,
                 label_leaves = FALSE, label_branch_points = FALSE, label_roots = FALSE,
                 cell_size = 0.4, trajectory_graph_segment_size = 0.6) +
  scale_colour_manual(values = c("Alveolar (AM, bleomycin)" = "#3B6EA5",
                                 "Non-alveolar (resolution Mac)" = "#C0392B", Other = "grey85")) +
  guides(colour = guide_legend(override.aes = list(size = 2))) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = NULL) + base +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 6.5))

## ---------- C：分支差异火山图 ----------
de <- read.csv("results/mouse_fate_branch_DE.csv")
cat("差异表列名：", paste(names(de), collapse = ", "), "\n"); print(head(de, 3))
gcol <- intersect(c("gene", "Gene", "symbol", "X"), names(de))[1]
fcol <- grep("log2|logFC|lfc", names(de), ignore.case = TRUE, value = TRUE)[1]
pcol <- grep("adj|fdr", names(de), ignore.case = TRUE, value = TRUE)[1]
cat("使用列：基因 =", gcol, "；倍数 =", fcol, "；校正 P =", pcol, "\n")
de$g <- de[[gcol]]; de$lfc <- de[[fcol]]; de$padj <- de[[pcol]]
pos_is_res <- de$lfc[de$g == "Mmp12"][1] > 0
cat("正方向代表：", ifelse(pos_is_res, "非肺泡支（Resolution）", "肺泡支（AM）"), "\n")
de$dir <- with(de, ifelse(padj < 0.05 & lfc > 1, "pos", ifelse(padj < 0.05 & lfc < -1, "neg", "ns")))
cat("padj<0.05 且 |log2FC|>1：正方向", sum(de$dir == "pos"), "个；负方向", sum(de$dir == "neg"),
    "个（稿件：非肺泡支 88，肺泡支 162）\n")
lab_res <- ifelse(pos_is_res, "pos", "neg"); lab_am <- ifelse(pos_is_res, "neg", "pos")
de$dir2 <- recode(de$dir, !!lab_res := "Up in non-alveolar", !!lab_am := "Up in alveolar", ns = "NS")
key <- c("Mmp12", "Apoe", "Cd36", "Trem2", "Gpnmb", "Folr2", "Car4", "Marco", "Ffar2", "Ear1", "Chil3")
pC <- ggplot(de, aes(lfc, -log10(padj), colour = dir2)) +
  geom_point(size = 0.6, alpha = 0.7) +
  geom_text_repel(data = subset(de, g %in% key & dir != "ns"), aes(label = g), size = 2.3,
                  colour = "black", fontface = "italic", max.overlaps = 30, min.segment.length = 0) +
  scale_colour_manual(values = c("Up in non-alveolar" = "#C0392B", "Up in alveolar" = "#3B6EA5", NS = "grey80")) +
  labs(x = "log2 fold change", y = expression(-log[10]~adjusted~P), colour = NULL) + base +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5))

## ---------- D：每只小鼠两条分支的 C4 评分 ----------
pm <- cd %>% filter(day >= 14, cell.type %in% c("Resolution macrophages", "AM (Bleo)")) %>%
  group_by(identifier, cell.type) %>% summarise(s = mean(C4sig1), .groups = "drop") %>%
  mutate(br = ifelse(cell.type == "Resolution macrophages", "Res", "AM")) %>%
  select(mouse = identifier, br, s) %>%
  pivot_wider(names_from = br, values_from = s) %>% na.omit()
pt_t <- t.test(pm$Res, pm$AM, paired = TRUE)$p.value
pt_w <- wilcox.test(pm$Res, pm$AM, paired = TRUE, exact = FALSE)$p.value
cat(sprintf("\n配对小鼠数 %d；C4 评分 非肺泡 %.3f vs 肺泡 %.3f；配对 t 检验 P = %.2g；配对 Wilcoxon P = %.2g\n",
            nrow(pm), mean(pm$Res), mean(pm$AM), pt_t, pt_w))
cat("（稿件：10 只小鼠，0.211 vs 0.179，P = 0.015）\n")
pl <- pm %>% pivot_longer(c(AM, Res), names_to = "br", values_to = "s") %>%
  mutate(br = factor(br, levels = c("AM", "Res"), labels = c("Alveolar", "Non-alveolar")))
pD <- ggplot(pl, aes(br, s)) +
  geom_line(aes(group = mouse), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(colour = br), size = 1.8) +
  scale_colour_manual(values = c(Alveolar = "#3B6EA5", "Non-alveolar" = "#C0392B"), guide = "none") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.3, size = 2.4,
           label = sprintf("paired t-test P = %.2g\n(n = %d mice, d14-28)", pt_t, nrow(pm))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "Mean C4 score per mouse") + base

## ---------- 组合与保存 ----------
fig4 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.1, 1), widths = c(1, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
w <- 180 / 25.4; h <- 170 / 25.4
ggsave("results/Fig4.pdf",  fig4, width = w, height = h)
ggsave("results/Fig4.png",  fig4, width = w, height = h, dpi = 300)
ggsave("results/Fig4.tiff", fig4, width = w, height = h, dpi = 300, compression = "lzw")
cat("\n完成：results/Fig4.pdf / .png / .tiff\n")
