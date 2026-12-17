# =============================================================
# 43d_lineage_consistency.R  （修正版）
# 第43课收尾：确认 Siglec F 低表达组的 C4 升高不是靠少数基因
# =============================================================

setwd("D:/lung_fibrosis_project")
suppressMessages({ library(org.Mm.eg.db); library(AnnotationDbi) })

to_mouse <- function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2)))

load_mat <- function(f) {
  d   <- read.delim(file.path("data/GSE82158", f), check.names = FALSE)
  ens <- as.character(d[[1]])
  mm  <- as.matrix(d[, -1]); rownames(mm) <- ens
  sym <- mapIds(org.Mm.eg.db, keys = ens, keytype = "ENSEMBL",
                column = "SYMBOL", multiVals = "first")
  ok  <- !is.na(sym); mm <- mm[ok, ]; sym <- sym[ok]
  o   <- order(rowMeans(mm), decreasing = TRUE)
  mm  <- mm[o, ]; sym <- sym[o]
  dup <- duplicated(sym)
  mm  <- mm[!dup, ]; rownames(mm) <- sym[!dup]
  log2(mm + 1)
}

## ---------- 1. 读入矩阵，按字段精确分组 ----------
m  <- load_mat("GSE82158_macrophage_ontogeny_norm_counts.txt.gz")
cn <- colnames(m)
cat("矩阵:", nrow(m), "个基因 ×", ncol(m), "个样本\n")

p    <- strsplit(cn, "_")
geno <- sapply(p, `[`, 1)     # 基因型
ctyp <- sapply(p, `[`, 2)     # 细胞类型
day  <- sapply(p, `[`, 3)     # 时间点

cat("\n-- 实验设计（对照基因型 C8flx）--\n")
print(table(ctyp[geno == "C8flx"], day[geno == "C8flx"]))

keep <- geno == "C8flx" & day %in% c("D14", "D19")   # 精确匹配，排除带 Cre 的基因型
lo   <- cn[keep & ctyp == "Sflow"]
hi   <- cn[keep & ctyp == "Sfhi"]

cat("\nSiglec F 低表达组 n =", length(lo), "\n"); print(lo)
cat("Siglec F 高表达组 n =", length(hi), "\n"); print(hi)
if (length(lo) != 9 || length(hi) != 9) {
  cat("\n!! 分组数仍和 43c 的 9 vs 9 对不上，把上面的设计表发给我\n")
  stop("分组重建失败")
}

## ---------- 2. C4 特征基因 ----------
bv   <- readRDS("data/bulk_validation.rds")
sig  <- to_mouse(bv$sig)
g    <- intersect(sig, rownames(m))
sub0 <- m[g, c(lo, hi), drop = FALSE]
g    <- g[apply(sub0, 1, sd) > 0]
sub  <- m[g, c(lo, hi), drop = FALSE]
nl   <- length(lo); nh <- length(hi)
cat("\nC4 特征共", length(sig), "个基因，本数据中可用", length(g), "个\n")

## ---------- 3. 自查：重现 43c 的组均值 ----------
sc <- colMeans(t(scale(t(sub))), na.rm = TRUE)
cat("\n自查 — 低表达组均值:", round(mean(sc[lo]), 3),
    "  高表达组均值:", round(mean(sc[hi]), 3),
    "   (43c 的结果是 0.231 / -0.231)\n")
cat("        整体 t 检验 P =", signif(t.test(sc[lo], sc[hi])$p.value, 3), "\n")

## ---------- 4. 逐基因方向一致性 ----------
res <- data.frame(gene = g,
                  mean_lo = rowMeans(m[g, lo, drop = FALSE]),
                  mean_hi = rowMeans(m[g, hi, drop = FALSE]),
                  stringsAsFactors = FALSE)
res$diff <- res$mean_lo - res$mean_hi
res$P    <- apply(sub, 1, function(x) t.test(x[1:nl], x[(nl + 1):(nl + nh)])$p.value)
res$FDR  <- p.adjust(res$P, "BH")
res      <- res[order(-res$diff), ]

n_up <- sum(res$diff > 0)
cat("\n==== 逐基因一致性 ====\n")
cat(n_up, "/", nrow(res), "个基因在 Siglec F 低表达组更高   二项检验 P =",
    signif(binom.test(n_up, nrow(res), 0.5)$p.value, 3), "\n")
cat("单基因 FDR < 0.05 的个数:", sum(res$FDR < 0.05), "\n")

## ---------- 5. 留一基因法 ----------
loo <- sapply(g, function(gi) {
  s <- colMeans(t(scale(t(m[setdiff(g, gi), c(lo, hi), drop = FALSE]))), na.rm = TRUE)
  t.test(s[lo], s[hi])$p.value
})
cat("\n==== 留一基因法 ====\n")
cat("去掉任意一个基因后，P 值范围:", signif(min(loo), 3), "~", signif(max(loo), 3), "\n")
cat("最不利情况：去掉", names(which.max(loo)), "后 P =", signif(max(loo), 3), "\n")

## ---------- 6. 输出 ----------
write.csv(res, "results/lineage_tracing_gene_consistency.csv", row.names = FALSE)
cat("\n==== 差异最大的 10 个基因 ====\n")
print(data.frame(gene = head(res$gene, 10),
                 diff = round(head(res$diff, 10), 3),
                 P    = signif(head(res$P, 10), 3),
                 FDR  = signif(head(res$FDR, 10), 3)), row.names = FALSE)
cat("\n已保存: results/lineage_tracing_gene_consistency.csv\n")