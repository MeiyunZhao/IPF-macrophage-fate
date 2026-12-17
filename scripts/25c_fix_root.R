# ===== 第二十五课 C：用单一起点节点重新计算拟时序 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(monocle3); library(dplyr); library(ggplot2) })

cds <- readRDS("data/mouse_monocle3_cds_refined.rds")
root_cells <- colnames(cds)[colData(cds)$cell.type == "Recruited macrophages" & colData(cds)$grouping == "d3"]

# 每个细胞最近的轨迹节点
closest <- as.matrix(cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex)
closest <- closest[colnames(cds), , drop = FALSE]
tab <- sort(table(closest[root_cells, 1]), decreasing = TRUE)
cat("上一版：466 个起点细胞对应了", length(tab), "个不同的轨迹节点（都被当作起点）\n")
cat("包含起点细胞最多的前 5 个节点（节点编号: 细胞数）:\n"); print(head(tab, 5))

node_names <- igraph::V(principal_graph(cds)[["UMAP"]])$name
root_node  <- node_names[as.numeric(names(tab)[1])]
cat(sprintf("采用唯一起点节点: %s（包含 %d / %d 个起点细胞，占 %.0f%%）\n",
            root_node, tab[1], length(root_cells), 100 * tab[1] / length(root_cells)))

cds <- order_cells(cds, root_pr_nodes = root_node)
pt  <- pseudotime(cds)
cat("拟时序为有限值的细胞:", sum(is.finite(pt)), "/", length(pt), "\n")

day_map <- c(d3 = 3, d7 = 7, d10 = 10, d14 = 14, d21 = 21, d28 = 28)
df <- data.frame(pt = pt, day = unname(day_map[as.character(colData(cds)$grouping)]),
                 time = factor(colData(cds)$grouping, levels = names(day_map)),
                 cell.type = colData(cds)$cell.type, C4 = colData(cds)$C4sig1) %>% filter(is.finite(pt))
r1 <- cor.test(df$pt, df$day, method = "spearman", exact = FALSE)
r2 <- cor.test(df$pt, df$C4,  method = "spearman", exact = FALSE)
cat(sprintf("\n拟时序 vs 真实天数: rho = %.3f（第一版 0.335，上一版 0.101）\n", r1$estimate))
cat(sprintf("拟时序 vs C4 得分:  rho = %.3f\n", r2$estimate))
cat("\n各时间点拟时序中位数（应随天数增加）:\n")
print(df %>% group_by(time) %>% summarise(n = n(), median_pt = round(median(pt), 2)))
cat("\n各细胞类型拟时序中位数:\n")
print(df %>% group_by(cell.type) %>% summarise(n = n(), median_pt = round(median(pt), 2), .groups = "drop") %>%
        arrange(median_pt), n = Inf)

p72b <- plot_cells(cds, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE,
                   cell_size = 0.5) + ggtitle(sprintf("Pseudotime, single root node (rho with real day = %.2f)", r1$estimate))
ggsave("results/72b_mouse_traj2_pseudotime_fixed.png", p72b, width = 8, height = 6.5, dpi = 200)
p74 <- ggplot(df, aes(x = pt, y = C4)) +
  geom_point(aes(colour = time), size = 0.4, alpha = 0.4) +
  geom_smooth(colour = "black") +
  labs(x = "Pseudotime", y = "Human C4 signature score", colour = "Time",
       title = sprintf("C4 signature along corrected pseudotime (rho = %.2f)", r2$estimate)) +
  theme_classic(base_size = 12) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
ggsave("results/74_mouse_C4_vs_pseudotime_fixed.png", p74, width = 8, height = 5.5, dpi = 200)

saveRDS(cds, "data/mouse_monocle3_cds_refined.rds")
cat("\n===== 第二十五课 C 完成 =====\n")
