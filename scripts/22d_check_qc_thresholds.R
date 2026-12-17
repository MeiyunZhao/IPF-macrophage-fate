# ===== 第二十二课 D：检查两套数据的预处理标准是否一致 =====
# Run from the project root (folder containing data/ and results/)
library(Seurat)
hm <- readRDS("data/human_myeloid_integrated_v3.rds")
md <- hm@meta.data

q <- function(x) round(quantile(x, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1)), 1)
for (d in c("GSE135893", "GSE136831")) {
  m <- md[md$dataset == d, ]
  cat("\n=====", d, "=====\n")
  cat("nFeature_RNA:\n"); print(q(m$nFeature_RNA))
  cat("nCount_RNA:\n");   print(q(m$nCount_RNA))
  cat("percent.mt:\n");   print(q(m$percent.mt))
}

# 用 GSE135893 的实际范围作为“原作者阈值”的估计
A <- md[md$dataset == "GSE135893", ]
thr <- c(minFeature = min(A$nFeature_RNA), maxFeature = max(A$nFeature_RNA),
         minCount = min(A$nCount_RNA), maxMT = max(A$percent.mt))
cat("\n由 GSE135893 推断的阈值:\n"); print(thr)

fail <- md$nFeature_RNA < thr["minFeature"] | md$nFeature_RNA > thr["maxFeature"] |
  md$nCount_RNA   < thr["minCount"]   | md$percent.mt   > thr["maxMT"]
B <- md$dataset == "GSE136831"
cat(sprintf("\nGSE136831 中不满足这些阈值的细胞: %d / %d (%.1f%%)\n",
            sum(fail & B), sum(B), 100 * mean(fail[B])))

cat("\n按 v3 聚类统计：GSE136831 细胞中会被筛掉的比例\n")
out <- data.frame(
  cluster = levels(md$seurat_clusters),
  n_GSE136831 = as.vector(table(md$seurat_clusters[B])),
  pct_fail    = round(100 * tapply(fail[B], md$seurat_clusters[B], mean), 1))
out$note <- ifelse(out$cluster %in% c("5", "11", "12"), "<-- 单一数据集聚类", "")
print(out, row.names = FALSE)
