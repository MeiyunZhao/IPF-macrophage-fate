# =====================================================================
# 第四十三课（中）：断点续传下载 GSE82158 的表达数据
# 中断了不要紧，重新运行会从断点继续
# =====================================================================
setwd("D:/lung_fibrosis_project")
dir.create("data/GSE82158", recursive = TRUE, showWarnings = FALSE)
options(timeout = 7200)

base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE82nnn/GSE82158/suppl/"

# ---- 1) 列出补充文件 ----
h  <- paste(readLines(base, warn = FALSE), collapse = "\n")
fn <- unique(regmatches(h, gregexpr('(?<=href=")GSE82158[^"]+', h, perl = TRUE))[[1]])
fn <- fn[!grepl("/$", fn)]
cat("补充文件：\n"); print(fn)

# ---- 2) 逐个下载，自动重试、断点续传 ----
for (f in fn) {
  dest <- file.path("data/GSE82158", f)
  url  <- paste0(base, f)
  prev <- -1
  for (k in 1:60) {
    cat(sprintf("\n[%s] 第 %d 次尝试，当前 %.2f MB\n", f, k,
                if (file.exists(dest)) file.size(dest) / 1024^2 else 0))
    suppressWarnings(system2("curl",
                             c("-L", "-C", "-", "--retry", "3", "--retry-delay", "5", "--progress-bar",
                               "-o", shQuote(dest), shQuote(url))))
    sz <- if (file.exists(dest)) file.size(dest) else 0
    if (sz > 0 && sz == prev) break        # 大小不再增加 = 下完了
    prev <- sz
  }
  cat(sprintf("\n✓ %s 完成，%.2f MB\n", f, file.size(dest) / 1024^2))
}
cat("\n===== 下载完毕 =====\n")