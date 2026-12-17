## ============================================================
## 33_Fig3_assemble.R
## Fig 3：C4 特征在博来霉素时间序列中的变化
##   A = 按时间点（细胞分布 + 每只小鼠均值），统计以小鼠为单位
##   B = 细胞类型 × 时间点的平均 C4 评分热图
## 输出：results/Fig3.pdf / .png / .tiff
## ============================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2); library(patchwork) })
# Run from the project root (folder containing data/ and results/)

mm <- readRDS("data/GSE141259_myeloid_scored.rds")
md <- mm@meta.data
md$time <- as.character(md$time)

## 时间点排序：PBS 在前，其余按天数
tl  <- unique(md$time)
num <- suppressWarnings(as.numeric(gsub("\\D", "", tl)))
num[grepl("PBS", tl, ignore.case = TRUE)] <- -1
tl  <- tl[order(num)]
md$time <- factor(md$time, levels = tl)
cat("时间点：\n"); print(table(md$time))
cat("\n每个时间点的小鼠数：\n"); print(tapply(md$identifier, md$time, function(x) length(unique(x))))

## ---------- 统计 ----------
ms <- md %>% group_by(identifier, time) %>% summarise(score = mean(C4sig1), n = n(), .groups = "drop")
pbs <- tl[1]; d7 <- tl[grepl("7", tl)][1]
cat("\n== 每个时间点的平均评分 ==\n")
print(md %>% group_by(time) %>% summarise(cell_mean = round(mean(C4sig1), 3), n_cells = n()) %>%
        left_join(ms %>% group_by(time) %>% summarise(mouse_mean = round(mean(score), 3), n_mice = n()), by = "time"))
kw_cell  <- kruskal.test(C4sig1 ~ time, data = md)$p.value
kw_mouse <- kruskal.test(score ~ time, data = ms)$p.value
w7_cell  <- wilcox.test(md$C4sig1[md$time == d7], md$C4sig1[md$time == pbs], exact = FALSE)$p.value
w7_mouse <- wilcox.test(ms$score[ms$time == d7], ms$score[ms$time == pbs], exact = FALSE)$p.value
cat(sprintf("\nKruskal-Wallis：按细胞 P = %.2g ；按小鼠 P = %.2g\n", kw_cell, kw_mouse))
cat(sprintf("%s vs %s Wilcoxon：按细胞 P = %.2g ；按小鼠 P = %.2g\n", d7, pbs, w7_cell, w7_mouse))

## ---------- 面板 A ----------
base <- theme_classic(base_size = 8)
pA <- ggplot(md, aes(time, C4sig1)) +
  geom_violin(fill = "grey90", colour = NA, scale = "width", width = 0.8) +
  geom_point(data = ms, aes(time, score), colour = "#C0392B", size = 1.4,
             position = position_jitter(width = 0.12, seed = 1)) +
  stat_summary(data = ms, aes(time, score, group = 1), fun = mean, geom = "line",
               colour = "#C0392B", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  annotate("text", x = 1, y = max(md$C4sig1) * 0.98, hjust = 0, size = 2.4,
           label = sprintf("Kruskal-Wallis P = %.2g (mice)", kw_mouse)) +
  labs(x = NULL, y = "C4 signature score") + base +
  theme(axis.text.x = element_text(size = 7))

## ---------- 面板 B ----------
ct_keep <- md %>% count(cell.type) %>% filter(n >= 50) %>% pull(cell.type)
hm <- md %>% filter(cell.type %in% ct_keep) %>% group_by(cell.type, time) %>%
  summarise(m = mean(C4sig1), n = n(), .groups = "drop") %>% filter(n >= 10)
ord <- md %>% filter(cell.type %in% ct_keep) %>% group_by(cell.type) %>%
  summarise(o = mean(C4sig1)) %>% arrange(o) %>% pull(cell.type)
cat("\n== 各细胞类型的平均评分（从高到低）==\n")
print(md %>% filter(cell.type %in% ct_keep) %>% group_by(cell.type) %>%
        summarise(mean = round(mean(C4sig1), 3), n = n()) %>% arrange(desc(mean)))
hm$cell.type <- factor(hm$cell.type, levels = ord)
hm <- tidyr::complete(hm, cell.type, time)
pB <- ggplot(hm, aes(time, cell.type, fill = m)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       name = "Mean C4\nscore", na.value = "grey85") +
  labs(x = NULL, y = NULL) + base +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 6.5),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6))

## ---------- 组合与保存 ----------
fig3 <- (pA | pB) + plot_layout(widths = c(1, 1.3)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
w <- 180 / 25.4; h <- 85 / 25.4
ggsave("results/Fig3.pdf",  fig3, width = w, height = h)
ggsave("results/Fig3.png",  fig3, width = w, height = h, dpi = 300)
ggsave("results/Fig3.tiff", fig3, width = w, height = h, dpi = 300, compression = "lzw")
cat("\n完成：results/Fig3.pdf / .png / .tiff\n")
