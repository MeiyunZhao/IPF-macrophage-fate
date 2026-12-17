# ===== 第二十二课：整合 GSE135893 + GSE136831 的人单核/巨噬细胞 =====
# 预计用时：40–90 分钟（Harmony 和 UMAP 最耗时，每步结束都会显示用时）
# 预计内存峰值：12–15 GB

rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(Matrix); library(ggplot2); library(dplyr)
if (!requireNamespace("harmony", quietly = TRUE)) install.packages("harmony")
library(harmony)
set.seed(42)

t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

# ---------------------------------------------------------------
step("1/8 从 GSE135893 提取 IPF/Control 的单核/巨噬细胞")
obj1 <- readRDS("data/seurat_QC.rds")
DefaultAssay(obj1) <- "RNA"
cat("metadata 列名:", paste(colnames(obj1@meta.data), collapse = ", "), "\n")
stopifnot(all(c("celltype", "Diagnosis", "Sample_Name") %in% colnames(obj1@meta.data)))
obj1 <- JoinLayers(obj1)

keep1 <- obj1$celltype %in% c("Macrophages", "Proliferating Macrophages", "Monocytes") &
  obj1$Diagnosis %in% c("IPF", "Control")
cat("GSE135893 保留细胞:", sum(keep1), "\n")
counts1 <- LayerData(obj1, assay = "RNA", layer = "counts")[, keep1]
meta1 <- data.frame(dataset = "GSE135893",
                    sample  = paste0("GSE135893_", obj1$Sample_Name[keep1]),
                    disease = obj1$Diagnosis[keep1],
                    orig_celltype = obj1$celltype[keep1],
                    row.names = colnames(counts1))
rm(obj1); gc()

# ---------------------------------------------------------------
step("2/8 读取 GSE136831 单核/巨噬细胞")
obj2 <- readRDS("data/GSE136831_myeloid.rds")
counts2 <- LayerData(obj2, assay = "RNA", layer = "counts")
meta2 <- data.frame(dataset = "GSE136831",
                    sample  = paste0("GSE136831_", obj2$Subject_Identity),
                    disease = obj2$Disease_Identity,
                    orig_celltype = obj2$Manuscript_Identity,
                    row.names = colnames(counts2))
rm(obj2); gc()

# ---------------------------------------------------------------
step("3/8 取共同基因并合并")
common <- intersect(rownames(counts1), rownames(counts2))
cat("GSE135893 基因:", nrow(counts1), " GSE136831 基因:", nrow(counts2), " 共同基因:", length(common), "\n")
stopifnot(length(common) > 15000)
stopifnot(!any(colnames(counts1) %in% colnames(counts2)))   # 条码不能重名
counts <- cbind(counts1[common, ], counts2[common, ])
meta   <- rbind(meta1, meta2)
rm(counts1, counts2); gc()

hm <- CreateSeuratObject(counts = counts, meta.data = meta, min.cells = 3, min.features = 0)
rm(counts); gc()
cat("合并后:", ncol(hm), "细胞 ×", nrow(hm), "基因\n")
print(table(hm$dataset, hm$disease))

# ---------------------------------------------------------------
step("4/8 统一质控（nFeature 200–5000，线粒体 < 20%，与方案一致）")
hm[["percent.mt"]] <- PercentageFeatureSet(hm, pattern = "^MT-")
cat("质控前各数据集细胞数:\n"); print(table(hm$dataset))
hm <- subset(hm, subset = nFeature_RNA >= 200 & nFeature_RNA <= 5000 & percent.mt < 20)
cat("质控后各数据集细胞数:\n"); print(table(hm$dataset))

# 每个样本的细胞数；少于 100 个的样本做标记（不删除，比例分析时排除）
n_per_sample <- table(hm$sample)
hm$sample_lowN <- hm$sample %in% names(n_per_sample)[n_per_sample < 100]
cat("细胞数 < 100 的样本:", paste(names(n_per_sample)[n_per_sample < 100], collapse = ", "), "\n")

# ---------------------------------------------------------------
step("5/8 标准化、高变基因、PCA")
hm <- NormalizeData(hm, verbose = FALSE)
hm <- FindVariableFeatures(hm, nfeatures = 2000, verbose = FALSE)
hm <- ScaleData(hm, verbose = FALSE)            # 只对 2000 个高变基因缩放，节省内存
hm <- RunPCA(hm, npcs = 50, verbose = FALSE)
png("results/56_human_elbow.png", width = 800, height = 600, res = 120)
print(ElbowPlot(hm, ndims = 50)); dev.off()

# ---------------------------------------------------------------
step("6/8 Harmony 批次校正（按样本校正，最耗时的一步）")
hm <- RunHarmony(hm, group.by.vars = "sample", dims.use = 1:30, verbose = TRUE)

# ---------------------------------------------------------------
step("7/8 UMAP 与聚类")
hm <- RunUMAP(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindNeighbors(hm, reduction = "harmony", dims = 1:30, verbose = FALSE)
hm <- FindClusters(hm, resolution = 0.5, verbose = FALSE)
cat("聚类数:", length(levels(hm$seurat_clusters)), "\n")

# ---------------------------------------------------------------
step("8/8 作图与保存")
p1 <- DimPlot(hm, group.by = "dataset", shuffle = TRUE, raster = TRUE) + ggtitle("By dataset")
p2 <- DimPlot(hm, group.by = "disease", shuffle = TRUE, raster = TRUE) + ggtitle("By disease")
p3 <- DimPlot(hm, group.by = "orig_celltype", shuffle = TRUE, raster = TRUE) + ggtitle("Original annotation")
p4 <- DimPlot(hm, group.by = "seurat_clusters", label = TRUE, raster = TRUE) + NoLegend() + ggtitle("Clusters")
ggsave("results/57_human_integrated_UMAP.png", (p1 | p2) / (p3 | p4), width = 16, height = 13, dpi = 150)

# 整合质量检查：每个聚类中两个数据集各占多少
tab_ds <- prop.table(table(hm$seurat_clusters, hm$dataset), 1)
cat("\n各聚类中两个数据集的占比（理想情况下多数聚类两者都有）:\n"); print(round(tab_ds, 2))
write.csv(as.data.frame.matrix(table(hm$seurat_clusters, hm$dataset)),
          "results/human_cluster_by_dataset.csv")

saveRDS(hm, "data/human_myeloid_integrated.rds")
cat("✓ 已保存 data/human_myeloid_integrated.rds\n")

cat("\n===== 第二十二课完成 =====\n")
cat("总用时:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
