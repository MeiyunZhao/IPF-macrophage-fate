# ===== 第三十课 A：下载 bulk 队列（series matrix + 平台注释）并查看结构 =====
# Run from the project root (folder containing data/ and results/)
if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery", update = FALSE, ask = FALSE)
suppressPackageStartupMessages(library(GEOquery))
options(timeout = 3600)
dir.create("data/bulk", showWarnings = FALSE, recursive = TRUE)

for (g in c("GSE47460", "GSE32537", "GSE70866")) {
  cat("\n\n########################", g, "########################\n")
  es <- tryCatch(getGEO(g, GSEMatrix = TRUE, destdir = "data/bulk", returnType = "ExpressionSet"),
                 error = function(e) { cat("✗ 下载失败:", conditionMessage(e), "\n"); NULL })
  if (is.null(es)) next
  saveRDS(es, file.path("data/bulk", paste0(g, "_eset.rds")))
  for (i in seq_along(es)) {
    e <- es[[i]]; pd <- pData(e)
    cat(sprintf("\n--- %s | 平台 %s | %d 个探针 × %d 个样本 ---\n", names(es)[i], annotation(e), nrow(e), ncol(e)))
    cat("表达值范围:", round(range(exprs(e), na.rm = TRUE), 2), "（最大值 < 20 通常说明已经 log2 转换）\n")
    cat("平台注释列:", paste(head(colnames(fData(e)), 15), collapse = " | "), "\n")
    ch <- grep(":ch1$", colnames(pd), value = TRUE)
    for (cn in ch) {
      u <- unique(pd[[cn]])
      if (length(u) <= 12) { cat("\n[", cn, "]\n"); print(table(pd[[cn]], useNA = "ifany")) }
      else cat("\n[", cn, "]", length(u), "种取值，例如:", paste(head(u, 4), collapse = " ; "), "\n")
    }
  }
}
cat("\n===== 第三十课 A 完成 =====\n")
