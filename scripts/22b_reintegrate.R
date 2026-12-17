# ===== 第二十二课 B：诊断批次效应并重新整合 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(Matrix); library(ggplot2); library(harmony); library(patchwork)
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

hm <- readRDS("data/human_myeloid_integrated.rds")

# ===============================================================
step("诊断 1/3：两套数据是否都是原始整数计数")
cnt <- LayerData(hm, assay = "RNA", layer = "counts")
for (d in c("GSE135893", "GSE136831")) {
  idx <- which(hm$dataset == d)[1:2000]
  x <- cnt[, idx]@x
  cat(sprintf("  %s: 全为整数 = %s | 最大值 = %.0f\n", d, all(x == round(x)), max(x)))
}
rm(cnt); gc()

step("诊断 2/3：测序深度（中位数）")
print(aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ dataset, data = hm@meta.data, FUN = median))

step("诊断 3/3：PC1 是否就是“数据集”轴")
pc1 <- Embeddings(hm, "pca")[, 1]
print(tapply(pc1, hm$dataset, median))
ld <- sort(Loadings(hm, "pca")[, 1])
cat("PC1 负向前 15 基因:", paste(names(head(ld, 15)), collapse = ", "), "\n")
cat("PC1 正向前 15 基因:", paste(names(tail(ld, 15)), collapse = ", "), "\n")

# ===============================================================
step("重新整合 1/5：按数据集拆分，分别标准化并挑选高变基因")
hm[["RNA"]] <- split(hm[["RNA"]], f = hm$dataset)
hm <- NormalizeData(hm, verbose = FALSE)
hm <- FindVariableFeatures(hm, nfeatures = 3000, verbose = FALSE)   # 每个数据集分别挑，再合并排序
hvg <- VariableFeatures(hm)
tech <- grepl("^MT-|^RP[SL]\\d|^MALAT1$|^NEAT1$|^XIST$|^HB[AB]$|^HBA[12]$", hvg)
cat("剔除技术性基因:", sum(tech), "个，例如", paste(head(hvg[tech], 8), collapse = ", "), "\n")
hvg <- hvg[!tech]
VariableFeatures(hm) <- hvg
cat("最终用于 PCA 的高变基因:", length(hvg), "\n")

step("重新整合 2/5：缩放与 PCA")
hm <- ScaleData(hm, features = hvg, verbose = FALSE)
hm <- RunPCA(hm, features = hvg, npcs = 50, verbose = FALSE)

step("重新整合 3/5：Harmony（同时校正数据集与样本）")
hm <- RunHarmony(hm, group.by.vars = c("dataset", "sample"), theta = c(3, 2),
                 dims.use = 1:30, verbose = TRUE)

step("重新整合 4/5：合并图层、UMAP 与聚类")
hm <- JoinLayers(hm)                  # 后续差异分析需要合并后的图层
hm <- RunUMAP(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindNeighbors(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindClusters(hm, resolution = 0.5, verbose = FALSE)

step("重新整合 5/5：评估整合效果")
expected <- mean(hm$dataset == "GSE135893")
tab <- table(hm$seurat_clusters, hm$dataset)
frac <- prop.table(tab, 1)[, "GSE135893"]
cat(sprintf("GSE135893 占全部细胞的 %.1f%%（混合良好的聚类应接近这个比例）\n", 100 * expected))
res <- data.frame(cluster = rownames(tab), n = as.vector(rowSums(tab)),
                  GSE135893_pct = round(100 * frac, 1))
res$mixed <- ifelse(frac > expected / 3 & frac < 1 - (1 - expected) / 3, "✓ 混合", "✗ 单一数据集")
print(res, row.names = FALSE)
cat(sprintf("\n混合良好的聚类所含细胞占比: %.1f%%\n",
            100 * sum(res$n[res$mixed == "✓ 混合"]) / sum(res$n)))
write.csv(res, "results/human_integration_v2_mixing.csv", row.names = FALSE)

p1 <- DimPlot(hm, group.by = "dataset", shuffle = TRUE, raster = TRUE) + ggtitle("By dataset")
p2 <- DimPlot(hm, group.by = "disease", shuffle = TRUE, raster = TRUE) + ggtitle("By disease")
p3 <- DimPlot(hm, group.by = "orig_celltype", split.by = "dataset", raster = TRUE) +
  ggtitle("Original annotation, split by dataset")
p4 <- DimPlot(hm, group.by = "seurat_clusters", label = TRUE, raster = TRUE) + NoLegend() + ggtitle("Clusters")
ggsave("results/58_human_integrated_v2_UMAP.png", (p1 | p2) / p3 / p4,
       width = 16, height = 20, dpi = 150)

saveRDS(hm, "data/human_myeloid_integrated_v2.rds")
cat("✓ 已保存 data/human_myeloid_integrated_v2.rds（旧版本保留未删除）\n")
cat("\n===== 第二十二课 B 完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
