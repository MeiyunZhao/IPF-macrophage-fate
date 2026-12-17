# ============================================
# 第四课：读取 GSE135893 数据并创建 Seurat 对象
# 
# 本课目标：
#   1. 将 GEO 下载的计数矩阵读入 R
#   2. 创建 Seurat 对象（单细胞分析的核心数据结构）
#   3. 添加元数据（样本信息、疾病分组等）
#   4. 初步查看数据基本情况
#
# 数据集：GSE135893（Habermann et al., 2020, Sci Adv）
#   - IPF 患者 20 例 + 对照 10 例
#   - 肺组织单细胞 RNA 测序
# ============================================

# --- 第 1 步：加载所需的 R 包 ---
library(Seurat)
library(Matrix)
library(tidyverse)

# --- 第 2 步：设置工作目录 ---
# Run from the project root (folder containing data/ and results/)

# --- 第 3 步：读取计数矩阵（预计 1-2 分钟） ---
cat("正在读取计数矩阵，预计 1-2 分钟...\n")
start_time <- Sys.time()

matrix_data <- ReadMtx(
  mtx = "data/GSE135893/GSE135893_matrix.mtx.gz",
  cells = "data/GSE135893/GSE135893_barcodes.tsv.gz",
  features = "data/GSE135893/GSE135893_genes.tsv.gz",
  feature.column = 1
)

end_time <- Sys.time()
cat("读取完成！耗时:", round(difftime(end_time, start_time, units = "secs")), "秒\n")
cat("基因数:", nrow(matrix_data), "\n")
cat("细胞数:", ncol(matrix_data), "\n")

# --- 第 4 步：创建 Seurat 对象（预计 30 秒） ---
cat("\n正在创建 Seurat 对象...\n")
start_time <- Sys.time()

seurat_obj <- CreateSeuratObject(
  counts = matrix_data,
  project = "IPF_GSE135893",
  min.cells = 3,
  min.features = 200
)

end_time <- Sys.time()
cat("Seurat 对象创建完成！耗时:", round(difftime(end_time, start_time, units = "secs")), "秒\n")
seurat_obj

# --- 第 5 步：读取元数据 ---
metadata <- read.csv(
  "data/GSE135893/GSE135893_IPF_metadata.csv.gz",
  row.names = 1
)
cat("\n元数据维度:", dim(metadata), "\n")
cat("元数据列名:\n")
print(colnames(metadata))

# --- 第 6 步：将元数据添加到 Seurat 对象 ---
common_cells <- intersect(rownames(metadata), colnames(seurat_obj))
cat("\n元数据与 Seurat 对象共有细胞数:", length(common_cells), "\n")
seurat_obj <- AddMetaData(seurat_obj, metadata = metadata)

# --- 第 7 步：查看最终结果 ---
cat("\n===== 最终 Seurat 对象 =====\n")
seurat_obj
cat("\n元数据前 5 行:\n")
head(seurat_obj@meta.data, 5)
