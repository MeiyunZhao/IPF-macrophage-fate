# ============================================
# 第五课：质量控制（QC）与细胞过滤
#
# 本课目标：
#   1. 计算线粒体基因比例（判断细胞是否破损）
#   2. 可视化 QC 指标分布
#   3. 过滤低质量细胞
#   4. 仅保留原作者注释过的细胞
#
# 预计运行时间：2-3 分钟
# ============================================

# --- 第 1 步：加载 R 包 ---
library(Seurat)
library(tidyverse)

# --- 第 2 步：确认数据 ---
cat("当前 Seurat 对象:\n")
seurat_obj
cat("\n")

# --- 第 3 步：计算线粒体基因比例 ---
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  seurat_obj, pattern = "^MT-"
)
cat("线粒体基因比例计算完成\n")
cat("线粒体比例范围:", 
    round(min(seurat_obj$percent.mt), 2), "% ~", 
    round(max(seurat_obj$percent.mt), 2), "%\n")

# --- 第 4 步：绘制过滤前 QC 小提琴图 ---
cat("\n正在绘制 QC 图...\n")

png("results/01_QC_violin_before.png", width = 1200, height = 500, res = 150)
VlnPlot(seurat_obj, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        ncol = 3, pt.size = 0)
dev.off()
cat("QC 小提琴图已保存: results/01_QC_violin_before.png\n")

# --- 第 5 步：过滤前统计 ---
cat("\n===== 过滤前统计 =====\n")
cat("总细胞数:", ncol(seurat_obj), "\n")
cat("nFeature_RNA 中位数:", median(seurat_obj$nFeature_RNA), "\n")
cat("nCount_RNA 中位数:", median(seurat_obj$nCount_RNA), "\n")
cat("percent.mt 中位数:", round(median(seurat_obj$percent.mt), 2), "%\n")

# --- 第 6 步：过滤低质量细胞 ---
cat("\n正在过滤...\n")
before_count <- ncol(seurat_obj)

seurat_obj <- subset(seurat_obj,
                     subset = nFeature_RNA >= 200 & 
                       nFeature_RNA <= 5000 & 
                       percent.mt < 20
)

after_count <- ncol(seurat_obj)
cat("过滤前:", before_count, "个细胞\n")
cat("过滤后:", after_count, "个细胞\n")
cat("去除了:", before_count - after_count, "个细胞 (",
    round((before_count - after_count) / before_count * 100, 1), "%)\n")

# --- 第 7 步：只保留有注释的细胞 ---
has_annotation <- !is.na(seurat_obj$celltype)
cat("\n有细胞类型注释的细胞:", sum(has_annotation), "\n")
cat("无注释的细胞:", sum(!has_annotation), "\n")

seurat_obj <- subset(seurat_obj, 
                     cells = colnames(seurat_obj)[has_annotation])
cat("保留注释细胞后:", ncol(seurat_obj), "个细胞\n")

# --- 第 8 步：绘制过滤后 QC 图 ---
png("results/02_QC_violin_after.png", width = 1200, height = 500, res = 150)
VlnPlot(seurat_obj,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        ncol = 3, pt.size = 0)
dev.off()
cat("过滤后 QC 图已保存: results/02_QC_violin_after.png\n")

# --- 第 9 步：细胞类型分布 ---
cat("\n===== 细胞类型分布 =====\n")
cell_counts <- sort(table(seurat_obj$celltype), decreasing = TRUE)
print(cell_counts)

# --- 第 10 步：保存对象（预计 1-2 分钟）---
cat("\n正在保存 Seurat 对象，预计 1-2 分钟...\n")
start_time <- Sys.time()
saveRDS(seurat_obj, file = "data/seurat_QC.rds")
end_time <- Sys.time()
cat("保存完成！耗时:", round(difftime(end_time, start_time, units = "secs")), "秒\n")

cat("\n===== 第五课完成 =====\n")
cat("最终保留细胞数:", ncol(seurat_obj), "\n")
cat("基因数:", nrow(seurat_obj), "\n")
