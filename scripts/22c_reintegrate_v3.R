# ===== 第二十二课 C：剔除数据集偏好基因后重新整合 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(Matrix); library(ggplot2); library(harmony); library(patchwork)
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

hm <- readRDS("data/human_myeloid_integrated_v2.rds")
hm$cluster_v2 <- hm$seurat_clusters          # 保留 v2 聚类编号，便于对照

# ---------------------------------------------------------------
step("1/6 各聚类质控指标（看 6/10/11 是否为低质量细胞）")
qc <- aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ cluster_v2, data = hm@meta.data, FUN = median)
qc$suspect <- ifelse(qc$cluster_v2 %in% c("6", "10", "11"), "<-- 待查", "")
print(qc, row.names = FALSE)

# ---------------------------------------------------------------
step("2/6 找出两个数据集检出率相差 3 倍以上的高变基因")
hvg <- VariableFeatures(hm)
cnt <- LayerData(hm, assay = "RNA", layer = "counts")[hvg, ]
in_A <- hm$dataset == "GSE135893"
pctA <- Matrix::rowMeans(cnt[, in_A]  > 0)
pctB <- Matrix::rowMeans(cnt[, !in_A] > 0)
rm(cnt); gc()
ratio <- log2((pctB + 0.01) / (pctA + 0.01))       # 正值 = GSE136831 中检出率更高
biased <- abs(ratio) > log2(3)
cat("高变基因总数:", length(hvg), " 数据集偏好基因:", sum(biased), "\n")
cat("GSE136831 偏好（前 20）:", paste(head(names(sort(ratio[biased], decreasing = TRUE)), 20), collapse = ", "), "\n")
cat("GSE135893 偏好（前 20）:", paste(head(names(sort(ratio[biased])), 20), collapse = ", "), "\n")
cat("核对：JARID2 / SIPA1L1 / LSAMP 是否被标记为偏好基因:",
    paste(c("JARID2", "SIPA1L1", "LSAMP"), c("JARID2", "SIPA1L1", "LSAMP") %in% names(ratio)[biased], sep = "=", collapse = "  "), "\n")
write.csv(data.frame(gene = hvg, pct_GSE135893 = round(pctA, 3), pct_GSE136831 = round(pctB, 3),
                     log2ratio = round(ratio, 2), removed = biased),
          "results/human_hvg_dataset_bias.csv", row.names = FALSE)
hvg2 <- hvg[!biased]
cat("保留用于整合的基因:", length(hvg2), "\n")
stopifnot(length(hvg2) >= 1000)

# ---------------------------------------------------------------
step("3/6 按数据集分别缩放，PCA")
hm[["RNA"]] <- split(hm[["RNA"]], f = hm$dataset)
VariableFeatures(hm) <- hvg2
hm <- ScaleData(hm, features = hvg2, verbose = FALSE)
hm <- RunPCA(hm, features = hvg2, npcs = 50, verbose = FALSE)
cat("新 PC1 在两个数据集中的中位数:\n"); print(tapply(Embeddings(hm, "pca")[, 1], hm$dataset, median))

# ---------------------------------------------------------------
step("4/6 Harmony（数据集 + 样本）")
hm <- RunHarmony(hm, group.by.vars = c("dataset", "sample"), theta = c(3, 2),
                 dims.use = 1:30, verbose = TRUE)
hm <- JoinLayers(hm)

# ---------------------------------------------------------------
step("5/6 UMAP 与聚类")
hm <- RunUMAP(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindNeighbors(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindClusters(hm, resolution = 0.5, verbose = FALSE)

# ---------------------------------------------------------------
step("6/6 评估整合效果")
expected <- mean(hm$dataset == "GSE135893")
tab  <- table(hm$seurat_clusters, hm$dataset)
frac <- prop.table(tab, 1)[, "GSE135893"]
res <- data.frame(cluster = rownames(tab), n = as.vector(rowSums(tab)),
                  GSE135893_pct = round(100 * frac, 1),
                  n_samples = as.vector(tapply(hm$sample, hm$seurat_clusters, function(x) length(unique(x)))))
res$mixed <- ifelse(frac > expected / 3 & frac < 1 - (1 - expected) / 3, "✓ 混合", "✗ 单一数据集")
cat(sprintf("期望比例 %.1f%%\n", 100 * expected)); print(res, row.names = FALSE)
cat(sprintf("\n混合良好的聚类所含细胞占比: %.1f%%（v2 为 87.7%%）\n",
            100 * sum(res$n[res$mixed == "✓ 混合"]) / sum(res$n)))
write.csv(res, "results/human_integration_v3_mixing.csv", row.names = FALSE)

cat("\n原 v2 聚类 6/10/11 的细胞现在分到了哪些新聚类（行 = v2，列 = v3，%）:\n")
sub <- hm$cluster_v2 %in% c("6", "10", "11")
print(round(100 * prop.table(table(droplevels(hm$cluster_v2[sub]), hm$seurat_clusters[sub]), 1), 1))

p1 <- DimPlot(hm, group.by = "dataset", shuffle = TRUE, raster = TRUE) + ggtitle("By dataset")
p2 <- DimPlot(hm, group.by = "disease", shuffle = TRUE, raster = TRUE) + ggtitle("By disease")
p3 <- DimPlot(hm, group.by = "orig_celltype", split.by = "dataset", raster = TRUE) + ggtitle("Original annotation, split by dataset")
p4 <- DimPlot(hm, group.by = "seurat_clusters", label = TRUE, raster = TRUE) + NoLegend() + ggtitle("Clusters (v3)")
ggsave("results/59_human_integrated_v3_UMAP.png", (p1 | p2) / p3 / p4, width = 16, height = 20, dpi = 150)

saveRDS(hm, "data/human_myeloid_integrated_v3.rds")
cat("✓ 已保存 data/human_myeloid_integrated_v3.rds（v1、v2 均保留）\n")
cat("\n===== 第二十二课 C 完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
