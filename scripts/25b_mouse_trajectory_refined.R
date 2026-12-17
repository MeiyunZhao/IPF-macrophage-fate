# ===== 第二十五课 B：修正后的小鼠轨迹（仅单核来源细胞 + 剔除污染基因 + 重叠显著性检验）=====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(monocle3); library(dplyr); library(ggplot2) })
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

# ---------------------------------------------------------------
step("1/6 只保留博来霉素组的单核来源细胞")
cds0 <- readRDS("data/mouse_monocle3_cds.rds")
drop_types <- c("AM (PBS)", "Non-classical monocytes (Ly6c2-)")
keep <- colData(cds0)$grouping != "PBS" & !(colData(cds0)$cell.type %in% drop_types)
cds <- cds0[, keep]
rm(cds0); gc()
cat("保留细胞:", ncol(cds), "\n"); print(table(colData(cds)$cell.type, colData(cds)$grouping))

# ---------------------------------------------------------------
step("2/6 剔除上皮污染基因与线粒体基因")
cnt <- SummarizedExperiment::assay(cds, "counts")
genes <- rownames(cds)
ambient <- grepl("^Sftp|^Scgb|^Napsa$|^Ager$|^Lyz1$|^Wfdc2$|^Wfdc17$|^Cbr2$|^Hb[ab]-|^mt-", genes)
cat("剔除的污染/线粒体基因:", sum(ambient), "个，例如", paste(head(genes[ambient], 12), collapse = ", "), "\n")
expressed <- Matrix::rowMeans(cnt > 0) >= 0.05
use <- genes[expressed & !ambient]
cat("用于降维和检验的基因:", length(use), "\n")

# ---------------------------------------------------------------
step("3/6 降维与轨迹（抑制环路）")
cds <- preprocess_cds(cds, num_dim = 30, use_genes = use)
cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "PCA")
cds <- cluster_cells(cds, random_seed = 42)
cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE,
                   learn_graph_control = list(minimal_branch_len = 15))
root <- colnames(cds)[colData(cds)$cell.type == "Recruited macrophages" & colData(cds)$grouping == "d3"]
cat("起点细胞数:", length(root), "\n")
cds <- order_cells(cds, root_cells = root)
pt <- pseudotime(cds)
cat("拟时序为有限值的细胞:", sum(is.finite(pt)), "/", length(pt), "\n")

# ---------------------------------------------------------------
step("4/6 验证")
day_map <- c(d3 = 3, d7 = 7, d10 = 10, d14 = 14, d21 = 21, d28 = 28)
df <- data.frame(pt = pt, day = unname(day_map[as.character(colData(cds)$grouping)]),
                 time = factor(colData(cds)$grouping, levels = names(day_map)),
                 cell.type = colData(cds)$cell.type, C4 = colData(cds)$C4sig1) %>% filter(is.finite(pt))
r1 <- cor.test(df$pt, df$day, method = "spearman", exact = FALSE)
r2 <- cor.test(df$pt, df$C4,  method = "spearman", exact = FALSE)
cat(sprintf("拟时序 vs 真实天数: rho = %.3f（修正前 0.335）\n", r1$estimate))
cat(sprintf("拟时序 vs C4 得分:  rho = %.3f（修正前 0.255）\n", r2$estimate))
cat("\n各时间点拟时序中位数:\n"); print(df %>% group_by(time) %>% summarise(n = n(), median_pt = round(median(pt), 2)))
cat("\n各细胞类型拟时序中位数:\n")
print(df %>% group_by(cell.type) %>% summarise(n = n(), median_pt = round(median(pt), 2), .groups = "drop") %>% arrange(median_pt), n = Inf)

p71 <- plot_cells(cds, color_cells_by = "cell.type", label_cell_groups = FALSE, label_leaves = TRUE,
                  label_branch_points = TRUE, cell_size = 0.5) + ggtitle("Refined trajectory: cell type")
p72 <- plot_cells(cds, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE,
                  cell_size = 0.5) + ggtitle(sprintf("Pseudotime (rho with real day = %.2f)", r1$estimate))
p73 <- plot_cells(cds, color_cells_by = "grouping", label_cell_groups = FALSE, label_leaves = FALSE,
                  label_branch_points = FALSE, cell_size = 0.5) + ggtitle("Real time point")
ggsave("results/71_mouse_traj2_celltype.png", p71, width = 9, height = 6.5, dpi = 200)
ggsave("results/72_mouse_traj2_pseudotime.png", p72, width = 8, height = 6.5, dpi = 200)
ggsave("results/73_mouse_traj2_realtime.png", p73, width = 8.5, height = 6.5, dpi = 200)

# ---------------------------------------------------------------
step("5/6 全基因组轨迹基因（按 Moran's I 排序）")
gt <- graph_test(cds[use, ], neighbor_graph = "principal_graph", cores = 1, verbose = FALSE)
gt <- gt %>% filter(is.finite(morans_I)) %>% arrange(desc(morans_I))
cat("检验基因:", nrow(gt), "  q < 0.05:", sum(gt$q_value < 0.05), "\n")
cat("Moran's I 前 40:", paste(head(gt$gene_short_name, 40), collapse = ", "), "\n")
write.csv(gt, "results/mouse_trajectory_genes_refined.csv", row.names = FALSE)

# ---------------------------------------------------------------
step("6/6 人类 C4 marker 与小鼠轨迹基因的重叠是否超过随机预期（超几何检验）")
mk <- read.csv("results/human_cluster_markers_v4.csv")
c4_m <- unique(paste0(substr(mk$gene[mk$cluster == 4], 1, 1), tolower(substring(mk$gene[mk$cluster == 4], 2))))
universe <- gt$gene_short_name
K <- sum(c4_m %in% universe)          # 检验基因中属于 C4 marker 的数量
N <- length(universe); n <- 500
top <- head(universe, n)
x <- sum(top %in% c4_m)
p_hyper <- phyper(x - 1, K, N - K, n, lower.tail = FALSE)
cat(sprintf("检验基因总数 N = %d；其中属于 C4 marker 的 K = %d\n", N, K))
cat(sprintf("前 %d 个轨迹基因中属于 C4 的: %d 个（随机预期 %.1f 个）| 富集倍数 %.2f | 超几何 P = %.2g\n",
            n, x, n * K / N, x / (n * K / N), p_hyper))
cat("重叠基因:", paste(top[top %in% c4_m], collapse = ", "), "\n")
write.csv(data.frame(gene = top[top %in% c4_m]), "results/C4_markers_in_mouse_trajectory_refined.csv", row.names = FALSE)

saveRDS(cds, "data/mouse_monocle3_cds_refined.rds")
cat("\n===== 第二十五课 B 完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
