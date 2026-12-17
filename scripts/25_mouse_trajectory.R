# ===== 第二十五课：小鼠单核/巨噬细胞轨迹（Monocle3）+ 全基因组轨迹基因筛选 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(monocle3); library(Seurat); library(dplyr); library(ggplot2) })
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

# ---------------------------------------------------------------
step("1/6 构建 Monocle3 对象")
mm   <- readRDS("data/GSE141259_myeloid_scored.rds")
cnt  <- LayerData(mm, assay = "RNA", layer = "counts")
meta <- mm@meta.data
cds  <- new_cell_data_set(cnt, cell_metadata = meta,
                          gene_metadata = data.frame(gene_short_name = rownames(cnt), row.names = rownames(cnt)))
cat("细胞:", ncol(cds), " 基因:", nrow(cds), "\n")
# 注意：不按小鼠个体做批次校正，因为每只小鼠只对应一个时间点，校正个体会抹掉时间效应

# ---------------------------------------------------------------
step("2/6 降维、聚类、学习轨迹")
cds <- preprocess_cds(cds, num_dim = 30)
cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "PCA")
cds <- cluster_cells(cds, random_seed = 42)
cds <- learn_graph(cds, use_partition = FALSE)

# ---------------------------------------------------------------
step("3/6 设定起点（d3 的募集巨噬细胞）并计算拟时序")
root <- colnames(cds)[colData(cds)$cell.type == "Recruited macrophages" & colData(cds)$grouping == "d3"]
cat("起点细胞数:", length(root), "\n")
stopifnot(length(root) > 50)
cds <- order_cells(cds, root_cells = root)
pt <- pseudotime(cds)
cat("拟时序为有限值的细胞:", sum(is.finite(pt)), "/", length(pt), "\n")

# ---------------------------------------------------------------
step("4/6 验证：拟时序与真实时间是否一致（只看博来霉素组）")
day_map <- c(PBS = 0, d3 = 3, d7 = 7, d10 = 10, d14 = 14, d21 = 21, d28 = 28)
df <- data.frame(cell = colnames(cds), pt = pt,
                 day = unname(day_map[as.character(colData(cds)$grouping)]),
                 time = factor(colData(cds)$grouping, levels = names(day_map)),
                 cell.type = colData(cds)$cell.type,
                 C4 = colData(cds)$C4sig1)
bleo <- df %>% filter(day > 0, is.finite(pt))
ct <- cor.test(bleo$pt, bleo$day, method = "spearman", exact = FALSE)
cat(sprintf("拟时序 vs 真实天数（Spearman）: rho = %.3f, P = %.2g, n = %d 个细胞\n", ct$estimate, ct$p.value, nrow(bleo)))
cat("\n各时间点的拟时序中位数:\n")
print(df %>% filter(is.finite(pt)) %>% group_by(time) %>% summarise(n = n(), median_pt = round(median(pt), 2)))
cat("\n各细胞类型的拟时序中位数（从早到晚）:\n")
print(df %>% filter(is.finite(pt)) %>% group_by(cell.type) %>%
        summarise(n = n(), median_pt = round(median(pt), 2), .groups = "drop") %>% arrange(median_pt), n = Inf)
ct2 <- cor.test(df$pt[is.finite(df$pt)], df$C4[is.finite(df$pt)], method = "spearman", exact = FALSE)
cat(sprintf("\nC4 特征得分 vs 拟时序（Spearman）: rho = %.3f, P = %.2g\n", ct2$estimate, ct2$p.value))

# ---------------------------------------------------------------
step("5/6 作图（图 67–70）")
th <- theme(legend.position = "right")
p67 <- plot_cells(cds, color_cells_by = "cell.type", label_cell_groups = FALSE, label_leaves = FALSE,
                  label_branch_points = FALSE, cell_size = 0.4) + ggtitle("Mouse myeloid trajectory: cell type") + th
p68 <- plot_cells(cds, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE,
                  cell_size = 0.4) + ggtitle("Pseudotime (root = d3 recruited macrophages)")
p69 <- plot_cells(cds, color_cells_by = "grouping", label_cell_groups = FALSE, label_leaves = FALSE,
                  label_branch_points = FALSE, cell_size = 0.4) + ggtitle("Real time point") + th
ggsave("results/67_mouse_traj_celltype.png", p67, width = 9, height = 6.5, dpi = 200)
ggsave("results/68_mouse_traj_pseudotime.png", p68, width = 8, height = 6.5, dpi = 200)
ggsave("results/69_mouse_traj_realtime.png", p69, width = 8.5, height = 6.5, dpi = 200)
p70 <- ggplot(df %>% filter(is.finite(pt)), aes(x = pt, y = C4)) +
  geom_point(aes(colour = time), size = 0.4, alpha = 0.4) +
  geom_smooth(colour = "black", se = TRUE) +
  labs(x = "Pseudotime", y = "Human C4 signature score",
       title = sprintf("C4 signature along pseudotime (Spearman rho = %.2f)", ct2$estimate), colour = "Time") +
  theme_classic(base_size = 12) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
ggsave("results/70_mouse_C4_vs_pseudotime.png", p70, width = 8, height = 5.5, dpi = 200)

# ---------------------------------------------------------------
step("6/6 全基因组筛选沿轨迹变化的基因（graph_test，最耗时）")
expressed <- Matrix::rowMeans(cnt > 0) >= 0.05
cat("在 ≥ 5% 细胞中表达的基因:", sum(expressed), "（只检验这些基因以节省时间）\n")
gt <- graph_test(cds[expressed, ], neighbor_graph = "principal_graph", cores = 1, verbose = FALSE)
gt <- gt %>% filter(q_value < 0.05) %>% arrange(desc(morans_I))
cat("沿轨迹显著变化的基因（q < 0.05）:", nrow(gt), "\n")
cat("Moran's I 最高的 30 个:", paste(head(gt$gene_short_name, 30), collapse = ", "), "\n")
write.csv(gt, "results/mouse_trajectory_genes.csv", row.names = FALSE)

# 与人类 C4 全部显著 marker（转换为小鼠写法）取交集
mk <- read.csv("results/human_cluster_markers_v4.csv")
c4_h <- mk %>% filter(cluster == 4) %>% pull(gene)
c4_m <- paste0(substr(c4_h, 1, 1), tolower(substring(c4_h, 2)))
top_traj <- head(gt$gene_short_name, 500)
ov <- intersect(top_traj, c4_m)
cat(sprintf("\n人类 C4 marker 共 %d 个；其中出现在小鼠轨迹前 500 基因中的有 %d 个:\n", length(c4_h), length(ov)))
cat(paste(ov, collapse = ", "), "\n")
write.csv(data.frame(mouse_gene = ov), "results/C4_markers_in_mouse_trajectory.csv", row.names = FALSE)

saveRDS(cds, "data/mouse_monocle3_cds.rds")
cat("\n===== 第二十五课完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
