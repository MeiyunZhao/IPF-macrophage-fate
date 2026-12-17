# ===== 第二十八课 A（修订）：直接从 dorothea 源码包中读取调控网络，无需安装 =====
# Run from the project root (folder containing data/ and results/)
library(dplyr)
options(timeout = 600)

# 1. 把源码包下载到项目文件夹（不放在临时文件夹，以免重启后丢失）
dir.create("data/dorothea_src", showWarnings = FALSE, recursive = TRUE)
dp <- download.packages("dorothea", destdir = "data/dorothea_src", type = "source",
                        repos = "https://bioconductor.org/packages/3.22/data/experiment")
cat("已下载:", dp[1, 2], "\n")

# 2. 解压，找到数据文件
untar(dp[1, 2], exdir = "data/dorothea_src")
files <- list.files("data/dorothea_src/dorothea/data", full.names = TRUE)
cat("数据文件:\n"); print(basename(files))

# 3. 读取（.rda / .RData 用 load，.rds 用 readRDS）
env <- new.env()
for (f in files) {
  if (grepl("\\.rds$", f, ignore.case = TRUE)) {
    assign(sub("\\.rds$", "", basename(f), ignore.case = TRUE), readRDS(f), envir = env)
  } else load(f, envir = env)
}
cat("读到的对象:", paste(ls(env), collapse = ", "), "\n")
stopifnot(all(c("dorothea_hs", "dorothea_mm") %in% ls(env)))

# 4. 整理成统一格式（tf, target, mor），只保留可信度 A–C
version <- sub("^dorothea_(.*)\\.tar\\.gz$", "\\1", basename(dp[1, 2]))
prep <- function(d) d %>% filter(confidence %in% c("A", "B", "C")) %>%
  select(tf, target, mor) %>% distinct(tf, target, .keep_all = TRUE)
nets <- list(h = prep(env$dorothea_hs), m = prep(env$dorothea_mm),
             source = paste0("DoRothEA v", version, " (confidence A-C)"))

cat(sprintf("\n✓ 调控网络来源: %s\n  人类: %d 个 TF，%d 条调控关系\n  小鼠: %d 个 TF，%d 条调控关系\n",
            nets$source, n_distinct(nets$h$tf), nrow(nets$h), n_distinct(nets$m$tf), nrow(nets$m)))
print(head(nets$h))
saveRDS(nets, "data/TF_network.rds")
cat("✓ 已保存 data/TF_network.rds\n")
