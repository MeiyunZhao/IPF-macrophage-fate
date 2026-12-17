# =====================================================================
# 第四十三课（下）：在谱系示踪数据（GSE82158）中检验 C4 特征
# 主要分析：屏蔽式嵌合小鼠 MoAM（单核来源） vs TRAM（组织驻留）
# 补充分析：对照基因型 Siglec F low vs high 分选的肺泡巨噬细胞
# =====================================================================
setwd("D:/lung_fibrosis_project")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("org.Mm.eg.db", quietly = TRUE))
  BiocManager::install("org.Mm.eg.db", ask = FALSE, update = FALSE)
suppressPackageStartupMessages(library(org.Mm.eg.db))

# ---- 1) 特征基因：C4 和 C0，人类符号转小鼠符号 ----
bv <- readRDS("data/bulk_validation.rds")
mk <- read.csv("results/human_cluster_markers_v4.csv")
top30 <- function(cl) {
  x <- mk[mk$cluster %in% c(cl, as.character(cl)) & mk$p_val_adj < 0.05 & mk$avg_log2FC > 0, ]
  head(x$gene[order(-x$avg_log2FC)], 30)
}
to_mouse <- function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2)))
m4 <- to_mouse(bv$sig); m0 <- to_mouse(top30(0))

# ---- 2) 读取矩阵：Ensembl → 基因符号，取 log2 ----
load_mat <- function(f) {
  d   <- read.delim(file.path("data/GSE82158", f), check.names = FALSE)
  ens <- as.character(d[[1]]); m <- as.matrix(d[, -1]); rownames(m) <- ens
  sym <- suppressMessages(mapIds(org.Mm.eg.db, keys = ens, keytype = "ENSEMBL",
                                 column = "SYMBOL", multiVals = "first"))
  ok <- !is.na(sym) & sym != ""; m <- m[ok, , drop = FALSE]; sym <- sym[ok]
  o  <- order(rowMeans(m), decreasing = TRUE)          # 同一基因保留平均表达最高的那条
  m  <- m[o, , drop = FALSE]; sym <- sym[o]
  keep <- !duplicated(sym); m <- m[keep, , drop = FALSE]; rownames(m) <- sym[keep]
  log2(m + 1)
}
score <- function(m, genes) {
  g <- intersect(genes, rownames(m))
  g <- g[apply(m[g, , drop = FALSE], 1, sd) > 0]
  cat("  用到的基因数：", length(g), "/", length(genes), "\n")
  colMeans(t(scale(t(m[g, , drop = FALSE]))), na.rm = TRUE)
}
cmp <- function(s, grp, lab) {
  a <- s[grp == levels(grp)[1]]; b <- s[grp == levels(grp)[2]]
  cat(sprintf("  %s：%s %.3f (n=%d) vs %s %.3f (n=%d) | 差值 %.3f | t 检验 P=%.4f | Wilcoxon P=%.4f\n",
              lab, levels(grp)[1], mean(a), length(a), levels(grp)[2], mean(b), length(b),
              mean(a) - mean(b), t.test(a, b)$p.value,
              suppressWarnings(wilcox.test(a, b)$p.value)))
  invisible(data.frame(comparison = lab, mean1 = mean(a), mean2 = mean(b),
                       diff = mean(a) - mean(b), P_t = t.test(a, b)$p.value,
                       P_wilcox = suppressWarnings(wilcox.test(a, b)$p.value)))
}

# ---- 3) 主要分析：屏蔽式嵌合小鼠（谱系由同源标记决定）----
cat("\n===== A. 屏蔽式嵌合小鼠：MoAM vs TRAM =====\n")
A   <- load_mat("GSE82158_shielded_chimera_norm_counts.txt.gz")
gA  <- factor(ifelse(grepl("MoAM", colnames(A)), "MoAM", "TRAM"), levels = c("MoAM", "TRAM"))
cat("C4 特征：\n"); a4 <- score(A, m4)
cat("C0 特征：\n"); a0 <- score(A, m0)
print(data.frame(sample = colnames(A), group = gA,
                 C4 = round(a4, 3), C0 = round(a0, 3)), row.names = FALSE)
rA <- rbind(cmp(a4, gA, "C4 特征（嵌合）"), cmp(a0, gA, "C0 特征（嵌合）"))
cat("  配对 t 检验（假设 _1.._4 为同一只小鼠）：C4 P =",
    signif(t.test(a4[gA == "MoAM"], a4[gA == "TRAM"], paired = TRUE)$p.value, 3), "\n")

# ---- 4) 补充分析：对照基因型 Siglec F low vs high ----
cat("\n===== B. 对照基因型（C8flx）：Siglec F low vs high =====\n")
B   <- load_mat("GSE82158_macrophage_ontogeny_norm_counts.txt.gz")
sel <- grepl("^C8flx_Sf(low|hi)_D(14|19)_", colnames(B))
Bs  <- B[, sel, drop = FALSE]
gB  <- factor(ifelse(grepl("Sflow", colnames(Bs)), "SiglecF-low", "SiglecF-high"),
              levels = c("SiglecF-low", "SiglecF-high"))
cat("样本数：", table(gB), "\n")
cat("C4 特征：\n"); b4 <- score(Bs, m4)
cat("C0 特征：\n"); b0 <- score(Bs, m0)
rB <- rbind(cmp(b4, gB, "C4 特征（分选）"), cmp(b0, gB, "C0 特征（分选）"))

write.csv(rbind(rA, rB), "results/lineage_tracing_C4_score.csv", row.names = FALSE)
write.csv(data.frame(sample = colnames(A), group = gA, C4 = a4, C0 = a0),
          "results/lineage_tracing_chimera_scores.csv", row.names = FALSE)
cat("\n===== 第四十三课（下）完成 =====\n")