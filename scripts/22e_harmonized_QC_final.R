# ===== 第二十二课 E：统一质控阈值后做最终整合（v4）=====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(Matrix); library(ggplot2); library(harmony); library(patchwork)
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

hm <- readRDS("data/human_myeloid_integrated_v3.rds")
hm$cluster_v3 <- hm$seurat_clusters

# ---------------------------------------------------------------
step("1/7 统一质控：基因数 ≥ 900、UMI ≥ 1350、线粒体 < 20%（两套数据相同）")
cat("质控前:\n"); print(table(hm$dataset, hm$disease))
hm <- subset(hm, subset = nFeature_RNA >= 900 & nCount_RNA >= 1350 & percent.mt < 20)
cat("质控后:\n"); print(table(hm$dataset, hm$disease))
n_ps <- table(hm$sample)
hm$sample_lowN <- hm$sample %in% names(n_ps)[n_ps < 100]
cat("细胞数 < 100 的样本:", paste(names(n_ps)[n_ps < 100], collapse = ", "), "\n")

# ---------------------------------------------------------------
step("2/7 按数据集分别标准化、挑选高变基因")
hm[["RNA"]] <- split(hm[["RNA"]], f = hm$dataset)
hm <- NormalizeData(hm, verbose = FALSE)
hm <- FindVariableFeatures(hm, nfeatures = 3000, verbose = FALSE)
hvg <- VariableFeatures(hm)
hvg <- hvg[!grepl("^MT-|^RP[SL]\\d|^MALAT1$|^NEAT1$|^XIST$|^HB[AB]$|^HBA[12]$", hvg)]

# ---------------------------------------------------------------
step("3/7 剔除数据集偏好基因（检出率相差 > 3 倍）")
hm_j <- JoinLayers(hm)
cnt  <- LayerData(hm_j, assay = "RNA", layer = "counts")[hvg, ]
inA  <- hm_j$dataset == "GSE135893"
ratio <- log2((Matrix::rowMeans(cnt[, !inA] > 0) + 0.01) / (Matrix::rowMeans(cnt[, inA] > 0) + 0.01))
rm(cnt, hm_j); gc()
biased <- abs(ratio) > log2(3)
hvg2 <- hvg[!biased]
cat("高变基因:", length(hvg), " 剔除偏好基因:", sum(biased), " 最终使用:", length(hvg2), "\n")
VariableFeatures(hm) <- hvg2

# ---------------------------------------------------------------
step("4/7 缩放与 PCA")
hm <- ScaleData(hm, features = hvg2, verbose = FALSE)
hm <- RunPCA(hm, features = hvg2, npcs = 50, verbose = FALSE)
cat("PC1 中位数:\n"); print(tapply(Embeddings(hm, "pca")[, 1], hm$dataset, median))

# ---------------------------------------------------------------
step("5/7 Harmony（数据集 + 样本）")
hm <- RunHarmony(hm, group.by.vars = c("dataset", "sample"), theta = c(3, 2),
                 dims.use = 1:30, verbose = TRUE)
hm <- JoinLayers(hm)

# ---------------------------------------------------------------
step("6/7 UMAP 与聚类")
hm <- RunUMAP(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindNeighbors(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindClusters(hm, resolution = 0.5, verbose = FALSE)

# ---------------------------------------------------------------
step("7/7 评估、标注与保存")
expected <- mean(hm$dataset == "GSE135893")
tab  <- table(hm$seurat_clusters, hm$dataset)
frac <- prop.table(tab, 1)[, "GSE135893"]
res <- data.frame(cluster = rownames(tab), n = as.vector(rowSums(tab)),
                  GSE135893_pct = round(100 * frac, 1),
                  n_samples_A = as.vector(tapply(hm$sample[hm$dataset == "GSE135893"],
                                                 hm$seurat_clusters[hm$dataset == "GSE135893"], function(x) length(unique(x)))),
                  n_samples_B = as.vector(tapply(hm$sample[hm$dataset == "GSE136831"],
                                                 hm$seurat_clusters[hm$dataset == "GSE136831"], function(x) length(unique(x)))))
res$mixed <- ifelse(frac > expected / 3 & frac < 1 - (1 - expected) / 3, "混合", "单一数据集")
cat(sprintf("期望比例 %.1f%%\n", 100 * expected)); print(res, row.names = FALSE)
cat(sprintf("\n混合良好的聚类所含细胞占比: %.1f%%\n",
            100 * sum(res$n[res$mixed == "混合"]) / sum(res$n)))
hm$dataset_specific_cluster <- hm$seurat_clusters %in% res$cluster[res$mixed == "单一数据集"]
write.csv(res, "results/human_integration_v4_mixing.csv", row.names = FALSE)

p1 <- DimPlot(hm, group.by = "dataset", shuffle = TRUE, raster = TRUE) + ggtitle("By dataset")
p2 <- DimPlot(hm, group.by = "disease", shuffle = TRUE, raster = TRUE) + ggtitle("By disease")
p3 <- DimPlot(hm, group.by = "orig_celltype", split.by = "dataset", raster = TRUE) + ggtitle("Original annotation, split by dataset")
p4 <- DimPlot(hm, group.by = "seurat_clusters", label = TRUE, raster = TRUE) + NoLegend() + ggtitle("Clusters (v4, final)")
ggsave("results/60_human_integrated_v4_UMAP.png", (p1 | p2) / p3 / p4, width = 16, height = 20, dpi = 150)

saveRDS(hm, "data/human_myeloid_final.rds")
cat("✓ 已保存 data/human_myeloid_final.rds（这是后续所有人类数据分析的起点）\n")
cat("\n===== 第二十二课 E 完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
