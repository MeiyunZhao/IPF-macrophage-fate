# ===== 第二十六课：两条命运分支（Resolution vs AM (Bleo)）的配对伪 bulk 差异分析 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
library(Seurat); library(Matrix); library(dplyr); library(ggplot2)

mm <- readRDS("data/GSE141259_myeloid_scored.rds")
A <- "Resolution macrophages"; B <- "AM (Bleo)"

# --- 1. 后期两类终点细胞，按小鼠统计 ---
late <- mm$grouping %in% c("d14", "d21", "d28") & mm$cell.type %in% c(A, B)
md <- mm@meta.data[late, ]
n_tab <- table(md$identifier, md$cell.type)
cat("每只小鼠两类细胞的数量:\n"); print(n_tab)
ok <- rownames(n_tab)[n_tab[, A] >= 20 & n_tab[, B] >= 20]
cat("两类细胞都 ≥ 20 个、纳入配对分析的小鼠:", length(ok), "只\n")
stopifnot(length(ok) >= 4)

# --- 2. 先看两条分支的 C4 得分（以小鼠为单位配对比较）---
c4 <- md %>% filter(identifier %in% ok) %>% group_by(identifier, cell.type) %>%
  summarise(C4 = mean(C4sig1), .groups = "drop") %>% tidyr::pivot_wider(names_from = cell.type, values_from = C4)
pc4 <- t.test(c4[[A]], c4[[B]], paired = TRUE)$p.value
cat(sprintf("\nC4 得分（小鼠均值）: %s = %.3f, %s = %.3f, 配对 t 检验 P = %.3g\n",
            A, mean(c4[[A]]), B, mean(c4[[B]]), pc4))

# --- 3. 伪 bulk：每只小鼠 × 每类细胞 的计数加总 ---
cells <- rownames(md)[md$identifier %in% ok]
f <- factor(paste(md[cells, "identifier"], md[cells, "cell.type"], sep = "|"))
mod <- Matrix::sparse.model.matrix(~ 0 + f); colnames(mod) <- levels(f)
cnt <- LayerData(mm, assay = "RNA", layer = "counts")
pb  <- as.matrix(cnt[, cells] %*% mod)
cpm <- t(t(pb) / colSums(pb) * 1e6)
logcpm <- log2(cpm + 1)

ambient <- grepl("^Sftp|^Scgb|^Napsa$|^Ager$|^Lyz1$|^Wfdc2$|^Wfdc17$|^Cbr2$|^Hb[ab]-|^mt-", rownames(pb))
keep_g <- rowSums(cpm >= 10) >= ncol(pb) / 2 & !ambient
cat("检验基因数（CPM ≥ 10 且非污染基因）:", sum(keep_g), "\n")

# --- 4. 配对比较：每只小鼠 Resolution − AM(Bleo) ---
d <- logcpm[keep_g, paste(ok, A, sep = "|"), drop = FALSE] - logcpm[keep_g, paste(ok, B, sep = "|"), drop = FALSE]
p <- apply(d, 1, function(x) tryCatch(t.test(x)$p.value, error = function(e) NA_real_))
res <- data.frame(gene = rownames(d), log2FC = rowMeans(d), p = p) %>%
  mutate(FDR = p.adjust(p, "BH"),
         direction = case_when(FDR < 0.05 & log2FC >  1 ~ "Up in Resolution",
                               FDR < 0.05 & log2FC < -1 ~ "Up in AM (Bleo)",
                               TRUE ~ "NS")) %>% arrange(desc(log2FC))
cat("\n差异基因数（FDR < 0.05 且 |log2FC| > 1）:\n"); print(table(res$direction))
cat("\nResolution 方向前 25:", paste(head(res$gene[res$direction == "Up in Resolution"], 25), collapse = ", "), "\n")
cat("AM (Bleo) 方向前 25:", paste(head(rev(res$gene[res$direction == "Up in AM (Bleo)"]), 25), collapse = ", "), "\n")
write.csv(res, "results/mouse_fate_branch_DE.csv", row.names = FALSE)

# --- 5. 人类 C4 marker 在哪个方向富集（超几何检验）---
mk <- read.csv("results/human_cluster_markers_v4.csv")
c4_h <- unique(mk$gene[mk$cluster == 4])
res$human <- toupper(res$gene)                    # 小鼠基因名转大写，近似对应人类基因名
N <- nrow(res); K <- sum(res$human %in% c4_h)
cat(sprintf("\n检验基因 N = %d，其中属于人类 C4 marker 的 K = %d\n", N, K))
for (dir in c("Up in Resolution", "Up in AM (Bleo)")) {
  sel <- res$direction == dir; n <- sum(sel); x <- sum(res$human[sel] %in% c4_h)
  pv <- phyper(x - 1, K, N - K, n, lower.tail = FALSE)
  cat(sprintf("  %-17s: %4d 个基因中含 C4 marker %3d 个（随机预期 %.1f）| 富集 %.2f 倍 | P = %.2g\n",
              dir, n, x, n * K / N, ifelse(n > 0, x / (n * K / N), NA), pv))
  cat("     重叠:", paste(res$gene[sel & res$human %in% c4_h], collapse = ", "), "\n")
}

# --- 6. 火山图（图 75）---
lab <- res %>% filter(direction != "NS") %>% group_by(direction) %>% slice_max(abs(log2FC), n = 12)
p75 <- ggplot(res, aes(log2FC, -log10(p), colour = direction)) +
  geom_point(size = 0.8, alpha = 0.7) +
  geom_text(data = lab, aes(label = gene), size = 3, vjust = -0.6, show.legend = FALSE) +
  scale_colour_manual(values = c("Up in Resolution" = "#C0392B", "Up in AM (Bleo)" = "#2471A3", NS = "grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey60") +
  labs(title = sprintf("Fate branches d14–d28: Resolution vs AM (Bleo), paired pseudo-bulk (n = %d mice)", length(ok)),
       x = "log2FC (Resolution − AM (Bleo))", y = "-log10 P", colour = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave("results/75_fate_branch_volcano.png", p75, width = 9, height = 7, dpi = 200)
cat("\n===== 第二十六课完成 =====\n")
