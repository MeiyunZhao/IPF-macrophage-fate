# ===== 第二十三课：无偏筛选 IPF 相关的关键亚群（两套数据分别验证）=====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(dplyr); library(tidyr); library(ggplot2)
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

hm <- readRDS("data/human_myeloid_final.rds")
ds_specific <- c("6", "10")        # v4 中的单一数据集聚类，只在 GSE136831 中评估

# ---------------------------------------------------------------
step("1/5 计算每个样本中各聚类的比例（排除细胞数 < 100 的样本）")
md <- hm@meta.data %>% filter(!sample_lowN)
tab <- table(md$sample, md$seurat_clusters)
prop <- as.data.frame.matrix(tab / rowSums(tab))
prop$sample <- rownames(prop)
info <- md %>% distinct(sample, dataset, disease)
df <- prop %>% pivot_longer(-sample, names_to = "cluster", values_to = "prop") %>%
  left_join(info, by = "sample")
cat("纳入样本数:\n"); print(table(info$dataset, info$disease))
write.csv(df, "results/human_cluster_proportions_per_sample.csv", row.names = FALSE)

# ---------------------------------------------------------------
step("2/5 两套数据分别检验 IPF vs Control")
test_one <- function(d) {
  df %>% filter(dataset == d) %>% group_by(cluster) %>%
    summarise(mean_IPF  = mean(prop[disease == "IPF"]),
              mean_Ctrl = mean(prop[disease == "Control"]),
              log2FC = log2((mean_IPF + 1e-4) / (mean_Ctrl + 1e-4)),
              p = wilcox.test(prop[disease == "IPF"], prop[disease == "Control"], exact = FALSE)$p.value,
              .groups = "drop") %>%
    mutate(FDR = p.adjust(p, method = "BH"))
}
rB <- test_one("GSE136831"); rA <- test_one("GSE135893")
res <- rB %>% select(cluster, log2FC_B = log2FC, p_B = p, FDR_B = FDR, mean_IPF_B = mean_IPF, mean_Ctrl_B = mean_Ctrl) %>%
  left_join(rA %>% select(cluster, log2FC_A = log2FC, p_A = p), by = "cluster") %>%
  mutate(ds_specific = cluster %in% ds_specific,
         status = case_when(
           ds_specific & FDR_B < 0.05 ~ ifelse(log2FC_B > 0, "IPF↑（仅 GSE136831）", "IPF↓（仅 GSE136831）"),
           !ds_specific & FDR_B < 0.05 & p_A < 0.05 & sign(log2FC_A) == sign(log2FC_B) ~
             ifelse(log2FC_B > 0, "IPF↑ 两套数据均成立", "IPF↓ 两套数据均成立"),
           FDR_B < 0.05 ~ "仅 GSE136831 显著",
           TRUE ~ "无差异")) %>%
  arrange(desc(log2FC_B))
res_print <- res %>% mutate(across(c(log2FC_B, log2FC_A), ~ round(.x, 2)),
                            across(c(p_B, FDR_B, p_A), ~ signif(.x, 2)),
                            across(c(mean_IPF_B, mean_Ctrl_B), ~ round(100 * .x, 1)))
print(as.data.frame(res_print %>% select(cluster, mean_IPF_B, mean_Ctrl_B, log2FC_B, FDR_B, log2FC_A, p_A, status)),
      row.names = FALSE)
cat("（mean_IPF_B / mean_Ctrl_B 为 GSE136831 中的平均比例，单位 %）\n")
write.csv(res, "results/human_cluster_DA_replication.csv", row.names = FALSE)

# ---------------------------------------------------------------
step("3/5 作图：各聚类比例箱线图（图 61）与两套数据重复性散点图（图 62）")
df$cluster <- factor(df$cluster, levels = levels(hm$seurat_clusters))
p61 <- ggplot(df, aes(x = dataset, y = 100 * prop, fill = disease)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.7) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.6, alpha = 0.6) +
  facet_wrap(~ cluster, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(Control = "#2ECC71", IPF = "#E74C3C")) +
  labs(x = NULL, y = "Proportion of myeloid cells per sample (%)") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")
ggsave("results/61_cluster_proportion_boxplot.png", p61, width = 14, height = 9, dpi = 200)

rp <- res %>% filter(!ds_specific)
p62 <- ggplot(rp, aes(x = log2FC_B, y = log2FC_A)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(aes(colour = status), size = 3) +
  geom_text(aes(label = cluster), vjust = -1, size = 3.5) +
  labs(x = "log2FC IPF vs Control (GSE136831, n = 60)", y = "log2FC IPF vs Control (GSE135893, n = 22)",
       title = "Replication of cluster abundance changes across datasets", colour = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave("results/62_DA_replication_scatter.png", p62, width = 8, height = 7, dpi = 200)
cat(sprintf("两套数据 log2FC 的相关性（Spearman）: rho = %.2f\n",
            cor(rp$log2FC_A, rp$log2FC_B, method = "spearman")))

# ---------------------------------------------------------------
step("4/5 各聚类 marker 基因（每类最多抽 1500 个细胞）")
Idents(hm) <- "seurat_clusters"
mk <- FindAllMarkers(hm, only.pos = TRUE, max.cells.per.ident = 1500,
                     logfc.threshold = 0.5, min.pct = 0.25, verbose = FALSE)
mk <- mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>% arrange(desc(avg_log2FC), .by_group = TRUE)
write.csv(mk, "results/human_cluster_markers_v4.csv", row.names = FALSE)
top <- mk %>% slice_head(n = 10) %>% summarise(top10 = paste(gene, collapse = ", "))
top <- top %>% left_join(res %>% select(cluster, status), by = "cluster")
for (i in seq_len(nrow(top))) cat(sprintf("聚类 %-3s [%s]\n   %s\n", top$cluster[i], top$status[i], top$top10[i]))

# ---------------------------------------------------------------
step("5/5 marker 点图（图 63）")
top3 <- mk %>% slice_head(n = 3) %>% pull(gene) %>% unique()
p63 <- DotPlot(hm, features = top3, group.by = "seurat_clusters") + RotatedAxis() +
  labs(title = "Top 3 markers per cluster (data-driven)", x = NULL, y = "Cluster")
ggsave("results/63_cluster_markers_dotplot.png", p63, width = 16, height = 7, dpi = 200)

cat("\n===== 第二十三课完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
