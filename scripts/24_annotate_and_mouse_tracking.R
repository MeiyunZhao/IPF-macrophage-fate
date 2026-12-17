# ===== 第二十四课：亚群命名 + 在小鼠博来霉素时间序列中追踪聚类 4 特征 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(dplyr); library(ggplot2)
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

# ---------------------------------------------------------------
step("1/5 人类数据：按 marker 命名亚群，剔除 T/NK 混入（聚类 14）")
hm <- readRDS("data/human_myeloid_final.rds")
labels <- c("0"  = "C0_FABP4+ alveolar Mac",      "1"  = "C1_RETN+APOE+CCL18+ Mac",
            "2"  = "C2_CCL2+TIMP1+ Mac",          "3"  = "C3_FOLR2+LGMN+ Mac",
            "4"  = "C4_CHI3L1+CHIT1+SPP1+ Mac",   "5"  = "C5_CLEC10A+F13A1+",
            "6"  = "C6_dataset-specific",         "7"  = "C7_S100A8/9+ cMono",
            "8"  = "C8_LILRA+ ncMono",            "9"  = "C9_MKI67+ proliferating",
            "10" = "C10_dataset-specific",        "11" = "C11_CXCL9/10+ IFN Mac",
            "12" = "C12_MT-high",                 "13" = "C13_HSP-high stress",
            "14" = "C14_T/NK contamination")
stopifnot(all(levels(hm$seurat_clusters) %in% names(labels)))
hm$subtype <- factor(unname(labels[as.character(hm$seurat_clusters)]), levels = unname(labels))
cat("剔除前:", ncol(hm), "细胞\n")
hm <- subset(hm, subset = seurat_clusters != "14")
hm$subtype <- droplevels(hm$subtype)
cat("剔除聚类 14 后:", ncol(hm), "细胞\n")
saveRDS(hm, "data/human_myeloid_annotated.rds")
p64 <- DimPlot(hm, group.by = "subtype", label = TRUE, repel = TRUE, raster = TRUE, label.size = 3) +
  ggtitle("Human myeloid subtypes (data-driven names)")
ggsave("results/64_human_subtypes_UMAP.png", p64, width = 13, height = 8, dpi = 200)
rm(hm); gc()

# ---------------------------------------------------------------
step("2/5 取聚类 4 的前 30 个 marker（数据得出），转换为小鼠同源基因")
mk <- read.csv("results/human_cluster_markers_v4.csv")
sig_h <- mk %>% filter(cluster == 4) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 30) %>% pull(gene)
cat("人类签名（30 个）:", paste(sig_h, collapse = ", "), "\n")

mm <- readRDS("data/GSE141259_myeloid.rds")
mm <- NormalizeData(mm, verbose = FALSE)
if (requireNamespace("babelgene", quietly = TRUE)) {
  orth <- babelgene::orthologs(genes = sig_h, species = "mouse", human = TRUE)
  sig_m <- unique(orth$symbol)
  cat("同源转换方式: babelgene 数据库\n")
} else {
  sig_m <- unique(paste0(substr(sig_h, 1, 1), tolower(substring(sig_h, 2))))
  cat("同源转换方式: 大小写转换（babelgene 未安装，部分基因可能对应不上）\n")
}
sig_m <- intersect(sig_m, rownames(mm))
cat("在小鼠数据中找到的同源基因:", length(sig_m), "个:", paste(sig_m, collapse = ", "), "\n")
stopifnot(length(sig_m) >= 10)

# ---------------------------------------------------------------
step("3/5 给每个小鼠细胞打分")
mm <- AddModuleScore(mm, features = list(sig_m), name = "C4sig", seed = 42)
time_levels <- c("PBS", "d3", "d7", "d10", "d14", "d21", "d28")
mm$time <- factor(mm$grouping, levels = time_levels)
stopifnot(!any(is.na(mm$time)))

# 以小鼠个体为单位取平均（避免把细胞当作独立样本）
per_mouse <- mm@meta.data %>% group_by(identifier, time) %>%
  summarise(score = mean(C4sig1), n_cells = n(), .groups = "drop")
cat("\n每个时间点的小鼠数量:\n"); print(table(per_mouse$time))
cat("\n各时间点签名得分（以小鼠为单位的均值 ± 标准差）:\n")
print(per_mouse %>% group_by(time) %>% summarise(n_mice = n(), mean = round(mean(score), 3),
                                                 sd = round(sd(score), 3)), n = Inf)
kw <- kruskal.test(score ~ time, data = per_mouse)
cat(sprintf("\nKruskal-Wallis（各时间点之间有无差异）: P = %.2g\n", kw$p.value))
cat("各时间点 vs PBS（Wilcoxon，每组小鼠数少，仅作参考）:\n")
for (tp in time_levels[-1]) {
  p <- wilcox.test(per_mouse$score[per_mouse$time == tp], per_mouse$score[per_mouse$time == "PBS"], exact = FALSE)$p.value
  cat(sprintf("  %-4s vs PBS: P = %.3f\n", tp, p))
}
write.csv(per_mouse, "results/mouse_C4signature_per_mouse.csv", row.names = FALSE)

# ---------------------------------------------------------------
step("4/5 哪类小鼠细胞携带这个特征")
ct <- mm@meta.data %>% group_by(cell.type) %>%
  summarise(n = n(), mean_score = round(mean(C4sig1), 3), .groups = "drop") %>% arrange(desc(mean_score))
print(as.data.frame(ct), row.names = FALSE)
heat <- mm@meta.data %>% group_by(cell.type, time) %>%
  summarise(score = mean(C4sig1), n = n(), .groups = "drop") %>% filter(n >= 10)

# ---------------------------------------------------------------
step("5/5 作图（图 65、66）")
p65 <- ggplot(per_mouse, aes(x = time, y = score)) +
  geom_boxplot(outlier.shape = NA, fill = "#F5B7B1") +
  geom_jitter(width = 0.15, size = 2) +
  labs(x = "Time after bleomycin", y = "Human C4 signature score (mean per mouse)",
       title = sprintf("C4 (CHI3L1+CHIT1+SPP1+) signature over bleomycin time course\nKruskal-Wallis P = %.2g", kw$p.value)) +
  theme_classic(base_size = 12)
ggsave("results/65_mouse_C4signature_timecourse.png", p65, width = 8, height = 5.5, dpi = 200)

p66 <- ggplot(heat, aes(x = time, y = reorder(cell.type, score), fill = score)) +
  geom_tile(colour = "white") + geom_text(aes(label = n), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(x = "Time after bleomycin", y = NULL, fill = "Score",
       title = "C4 signature by mouse cell type and time (numbers = cell count, ≥10 shown)") +
  theme_minimal(base_size = 11)
ggsave("results/66_mouse_C4signature_celltype_time.png", p66, width = 9, height = 5.5, dpi = 200)

saveRDS(mm, "data/GSE141259_myeloid_scored.rds")
cat("\n===== 第二十四课完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
