# ===== 第二十一课：从 GSE141259（小鼠）和 GSE136831（人）中提取单核/巨噬细胞 =====
# 预计用时：小鼠 1–3 分钟；人 15–45 分钟（分块读取 6.9 亿个非零值，进度行会显示实际剩余时间）
# 说明：同时保留单核细胞，因为它们是命运轨迹的起点

rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Matrix)
library(Seurat)
t0 <- Sys.time()
cat("开始时间:", format(t0, "%H:%M:%S"), "\n")

# ================================================================
# 第一部分：GSE141259 小鼠博来霉素（数据小，直接读取）
# ================================================================
cat("\n========== [1/2] GSE141259 小鼠 ==========\n")
dir_m <- "data/GSE141259"

genes_m    <- readLines(gzfile(file.path(dir_m, "GSE141259_WholeLung_genes.txt.gz")))
barcodes_m <- readLines(gzfile(file.path(dir_m, "GSE141259_WholeLung_barcodes.txt.gz")))
meta_m     <- read.csv(gzfile(file.path(dir_m, "GSE141259_WholeLung_cellinfo.csv.gz")),
                       row.names = 1, check.names = FALSE)
cat("基因数:", length(genes_m), " 细胞条码数:", length(barcodes_m), " metadata行数:", nrow(meta_m), "\n")

cat("读取计数矩阵...\n")
mat_m <- readMM(gzfile(file.path(dir_m, "GSE141259_WholeLung_rawcounts.mtx.gz")))
mat_m <- as(mat_m, "CsparseMatrix")
cat("矩阵维度:", nrow(mat_m), "基因 ×", ncol(mat_m), "细胞\n")

# 严格核对：矩阵行=基因，列=细胞，条码能在 metadata 中全部找到
stopifnot(nrow(mat_m) == length(genes_m), ncol(mat_m) == length(barcodes_m))
stopifnot(all(barcodes_m %in% rownames(meta_m)))
cat("✓ 维度与条码核对通过\n")

rownames(mat_m) <- make.unique(genes_m)
colnames(mat_m) <- barcodes_m
meta_m <- meta_m[barcodes_m, ]

keep_m <- meta_m$metacelltype %in% c("macrophages", "monocytes")
cat("保留单核/巨噬细胞:", sum(keep_m), "个\n")

seu_m <- CreateSeuratObject(counts = mat_m[, keep_m], meta.data = meta_m[keep_m, ],
                            project = "GSE141259", min.cells = 0, min.features = 0)
seu_m$species <- "mouse"
cat("\n细胞类型 × 时间点:\n")
print(table(seu_m$cell.type, seu_m$grouping))

saveRDS(seu_m, "data/GSE141259_myeloid.rds")
cat("✓ 已保存 data/GSE141259_myeloid.rds\n")
rm(mat_m, seu_m, meta_m); gc()

# ================================================================
# 第二部分：GSE136831 人 IPF（数据大，分块流式读取）
# ================================================================
cat("\n========== [2/2] GSE136831 人 ==========\n")
dir_h <- "data/GSE136831"

# --- 读取完整 metadata，先看清全部分组和细胞类型 ---
meta_h <- read.delim(gzfile(file.path(dir_h, "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz")),
                     check.names = FALSE)
cat("metadata 总行数:", nrow(meta_h), "\n")
cat("\n疾病分组（完整）:\n"); print(table(meta_h$Disease_Identity))
cat("\n含 Macrophage/Monocyte 字样的细胞类型（完整）:\n")
print(table(grep("Macrophage|Monocyte", meta_h$Manuscript_Identity, value = TRUE, ignore.case = TRUE)))

barcodes_h <- readLines(gzfile(file.path(dir_h, "GSE136831_AllCells.cellBarcodes.txt.gz")))
genes_h    <- read.delim(gzfile(file.path(dir_h, "GSE136831_AllCells.GeneIDs.txt.gz")), check.names = FALSE)
cat("\n细胞条码数:", length(barcodes_h), " 基因数:", nrow(genes_h), "\n")

# --- 确定要保留的细胞：只要 IPF 和 Control（排除 COPD），只要单核/巨噬细胞 ---
keep_labels <- c("Macrophage", "Macrophage_Alveolar", "cMonocyte", "ncMonocyte")
mi <- match(barcodes_h, meta_h$CellBarcode_Identity)
cat("条码在 metadata 中找不到的数量:", sum(is.na(mi)), "\n")
keep_flag <- !is.na(mi) &
  meta_h$Disease_Identity[mi]    %in% c("IPF", "Control") &
  meta_h$Manuscript_Identity[mi] %in% keep_labels
n_keep <- sum(keep_flag)
cat("将保留细胞:", n_keep, "个\n")
new_index <- integer(length(barcodes_h))
new_index[keep_flag] <- seq_len(n_keep)

# --- 分块读取 mtx：每次读 2000 万行，只留下要保留的细胞 ---
mtx_path <- file.path(dir_h, "GSE136831_RawCounts_Sparse.mtx.gz")
con  <- gzfile(mtx_path, "r")
hdr  <- readLines(con, n = 2)                       # 第1行是格式说明，第2行是 行数 列数 非零值数
dims <- as.numeric(strsplit(trimws(hdr[2]), " +")[[1]])
stopifnot(dims[1] == nrow(genes_h), dims[2] == length(barcodes_h))
cat("✓ 矩阵维度核对通过:", dims[1], "基因 ×", dims[2], "细胞，非零值", format(dims[3], big.mark = ","), "\n\n")

total <- dims[3]; chunk <- 2e7; done <- 0; k <- 0
ii <- list(); jj <- list(); xx <- list()
t_read <- Sys.time()
repeat {
  r <- scan(con, what = list(0L, 0L, 0L), nmax = chunk, quiet = TRUE)
  n <- length(r[[1]])
  if (n == 0) break
  sel <- keep_flag[r[[2]]]
  k <- k + 1
  ii[[k]] <- r[[1]][sel]
  jj[[k]] <- new_index[r[[2]][sel]]
  xx[[k]] <- r[[3]][sel]
  done <- done + n
  el  <- as.numeric(difftime(Sys.time(), t_read, units = "mins"))
  cat(sprintf("  [%5.1f%%] 已读 %.2f / %.2f 亿 | 已用 %.1f 分钟 | 预计剩余 %.1f 分钟\n",
              100 * done / total, done / 1e8, total / 1e8, el, el / done * (total - done)))
  rm(r, sel)
}
close(con)
stopifnot(done == total)
cat("✓ 全部非零值读取完毕\n")

cat("组装稀疏矩阵...\n")
counts_h <- sparseMatrix(i = unlist(ii), j = unlist(jj), x = as.numeric(unlist(xx)),
                         dims = c(nrow(genes_h), n_keep))
rm(ii, jj, xx); gc()

# 基因名：优先用 HGNC 名称，空缺时用 Ensembl ID，重复的自动加后缀
sym <- as.character(genes_h[[2]])
sym[is.na(sym) | sym == ""] <- as.character(genes_h[[1]])[is.na(sym) | sym == ""]
rownames(counts_h) <- make.unique(sym)
colnames(counts_h) <- barcodes_h[keep_flag]

meta_sub <- meta_h[mi[keep_flag], ]
rownames(meta_sub) <- colnames(counts_h)

seu_h <- CreateSeuratObject(counts = counts_h, meta.data = meta_sub,
                            project = "GSE136831", min.cells = 0, min.features = 0)
seu_h$species <- "human"
cat("\n细胞类型 × 疾病:\n"); print(table(seu_h$Manuscript_Identity, seu_h$Disease_Identity))
cat("\n每个受试者的细胞数:\n"); print(table(seu_h$Subject_Identity, seu_h$Disease_Identity))

saveRDS(seu_h, "data/GSE136831_myeloid.rds")
cat("✓ 已保存 data/GSE136831_myeloid.rds\n")

cat("\n===== 第二十一课完成 =====\n")
cat("总用时:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
