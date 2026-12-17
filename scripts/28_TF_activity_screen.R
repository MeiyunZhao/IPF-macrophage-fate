# ===== 第二十八课：转录因子活性无偏筛选（DoRothEA 全部 TF，人类两套数据 + 小鼠分支）=====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr); library(ggplot2) })
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

# ---------------------------------------------------------------
step("1/6 读取 DoRothEA 调控网络（可信度 A–C）")
nets <- readRDS("data/TF_network.rds")
net_h <- nets$h; net_m <- nets$m
cat("调控网络来源:", nets$source, "\n")
cat(sprintf("人类: %d 个 TF，%d 条调控关系 | 小鼠: %d 个 TF，%d 条调控关系\n",
            n_distinct(net_h$tf), nrow(net_h), n_distinct(net_m$tf), nrow(net_m)))

# 单变量线性模型：基因统计量 ~ 该 TF 的调控权重（靶基因 = ±1，其余 = 0）
run_ulm <- function(stat, net, min_targets = 10) {
  genes <- names(stat)
  out <- lapply(split(net, net$tf), function(x) {
    x <- x[x$target %in% genes, ]
    if (nrow(x) < min_targets) return(NULL)
    w <- setNames(numeric(length(genes)), genes); w[x$target] <- x$mor
    cf <- summary(lm(stat ~ w))$coefficients
    data.frame(tf = x$tf[1], n_targets = nrow(x), score = cf["w", "t value"], p = cf["w", "Pr(>|t|)"])
  })
  out <- do.call(rbind, out); out$FDR <- p.adjust(out$p, "BH"); out
}
paired_t <- function(d) { s <- rowMeans(d) / (apply(d, 1, sd) / sqrt(ncol(d))); s[is.finite(s)] }

# ---------------------------------------------------------------
step("2/6 人类：C4 vs 其他巨噬细胞 的配对伪 bulk（与第 27 课相同的分组）")
hm <- readRDS("data/human_myeloid_annotated.rds")
md <- hm@meta.data
md$grp <- ifelse(md$seurat_clusters == "4", "C4",
                 ifelse(md$seurat_clusters %in% c("0", "1", "2", "3", "5", "11"), "REF", NA))
md <- md[!is.na(md$grp), ]
n_tab <- table(md$sample, md$grp)
ok <- rownames(n_tab)[n_tab[, "C4"] >= 20 & n_tab[, "REF"] >= 20]
info <- md %>% distinct(sample, dataset) %>% filter(sample %in% ok)
cells <- rownames(md)[md$sample %in% ok]
f <- factor(paste(md[cells, "sample"], md[cells, "grp"], sep = "|"))
mod <- Matrix::sparse.model.matrix(~ 0 + f); colnames(mod) <- levels(f)
pb <- as.matrix(LayerData(hm, assay = "RNA", layer = "counts")[, cells] %*% mod)
rm(hm); gc()
cpm <- t(t(pb) / colSums(pb) * 1e6); logcpm <- log2(cpm + 1)

human_stat <- function(ds) {
  s <- info$sample[info$dataset == ds]
  c4 <- paste(s, "C4", sep = "|"); rf <- paste(s, "REF", sep = "|")
  keep <- rowSums(cpm[, c(c4, rf)] >= 1) >= length(s)
  st <- paired_t(logcpm[keep, c4] - logcpm[keep, rf])
  cat(sprintf("  %s: %d 个配对样本，%d 个基因\n", ds, length(s), length(st))); st
}
stA <- human_stat("GSE135893"); stB <- human_stat("GSE136831")

# ---------------------------------------------------------------
step("3/6 小鼠：Resolution（对应 C4）vs AM (Bleo)，以小鼠为单位配对（与第 26 课相同）")
mm <- readRDS("data/GSE141259_myeloid_scored.rds")
A <- "Resolution macrophages"; B <- "AM (Bleo)"
mmd <- mm@meta.data[mm$grouping %in% c("d14", "d21", "d28") & mm$cell.type %in% c(A, B), ]
nt <- table(mmd$identifier, mmd$cell.type)
okm <- rownames(nt)[nt[, A] >= 20 & nt[, B] >= 20]
cm <- rownames(mmd)[mmd$identifier %in% okm]
fm <- factor(paste(mmd[cm, "identifier"], mmd[cm, "cell.type"], sep = "|"))
modm <- Matrix::sparse.model.matrix(~ 0 + fm); colnames(modm) <- levels(fm)
pbm <- as.matrix(LayerData(mm, assay = "RNA", layer = "counts")[, cm] %*% modm)
rm(mm); gc()
cpmm <- t(t(pbm) / colSums(pbm) * 1e6); lcm <- log2(cpmm + 1)
amb <- grepl("^Sftp|^Scgb|^Napsa$|^Ager$|^Lyz1$|^Wfdc2$|^Wfdc17$|^Cbr2$|^Hb[ab]-|^mt-", rownames(pbm))
keepm <- rowSums(cpmm >= 1) >= ncol(pbm) / 2 & !amb
stM <- paired_t(lcm[keepm, paste(okm, A, sep = "|")] - lcm[keepm, paste(okm, B, sep = "|")])
cat(sprintf("  小鼠: %d 只配对，%d 个基因\n", length(okm), length(stM)))

# ---------------------------------------------------------------
step("4/6 推断 TF 活性（正值 = 在 C4 / Resolution 分支中更活跃）")
tA <- run_ulm(stA, net_h); tB <- run_ulm(stB, net_h); tM <- run_ulm(stM, net_m)
tM$tf_h <- toupper(tM$tf)
cat(sprintf("检验的 TF 数: GSE135893 %d，GSE136831 %d，小鼠 %d\n", nrow(tA), nrow(tB), nrow(tM)))

comb <- tB %>% select(tf, n_targets, score_B = score, FDR_B = FDR) %>%
  inner_join(tA %>% select(tf, score_A = score, FDR_A = FDR), by = "tf") %>%
  left_join(tM %>% select(tf_h, score_M = score, FDR_M = FDR), by = c("tf" = "tf_h")) %>%
  mutate(expr_B = round(unname(stB[tf]), 2), expr_A = round(unname(stA[tf]), 2),   # TF 自身表达的配对 t 值（参考）
         human_rep = FDR_B < 0.05 & FDR_A < 0.05 & sign(score_B) == sign(score_A),
         cross_species = human_rep & !is.na(FDR_M) & FDR_M < 0.05 & sign(score_M) == sign(score_B)) %>%
  arrange(desc(cross_species), desc(human_rep), desc(abs(score_B + score_A)))
cat(sprintf("\n人类两套数据均显著且同向: %d 个 TF（C4 中更活跃 %d，更不活跃 %d）\n",
            sum(comb$human_rep), sum(comb$human_rep & comb$score_B > 0), sum(comb$human_rep & comb$score_B < 0)))
cat(sprintf("其中小鼠分支也同向显著（三重验证）: %d 个\n", sum(comb$cross_species)))
cat(sprintf("人类 vs 小鼠 TF 活性的整体相关（Spearman）: rho = %.2f（共同 TF %d 个）\n",
            cor(comb$score_B, comb$score_M, method = "spearman", use = "complete.obs"), sum(!is.na(comb$score_M))))
write.csv(comb, "results/TF_activity_C4_screen.csv", row.names = FALSE)

pr <- function(x) print(x %>% transmute(tf, n_targets, score_B = round(score_B, 1), score_A = round(score_A, 1),
                                        score_M = round(score_M, 1), FDR_M = signif(FDR_M, 2), expr_B, expr_A), row.names = FALSE)
cat("\n=== 三重验证的 TF ===\n"); pr(comb %>% filter(cross_species))
cat("\n=== 仅人类两套数据验证的 TF（前 20）===\n"); pr(comb %>% filter(human_rep, !cross_species) %>% head(20))

# ---------------------------------------------------------------
step("5/6 作图（图 78、79）")
lab <- comb %>% filter(human_rep) %>% slice_max(abs(score_A + score_B), n = 20)
p78 <- ggplot(comb, aes(score_B, score_A)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(aes(colour = ifelse(cross_species, "Human ×2 + mouse", ifelse(human_rep, "Human ×2", "Not replicated"))),
             size = 1.6, alpha = 0.8) +
  geom_text(data = lab, aes(label = tf), size = 3, vjust = -0.7) +
  scale_colour_manual(values = c("Human ×2 + mouse" = "#C0392B", "Human ×2" = "#E59866", "Not replicated" = "grey75")) +
  labs(x = "TF activity score, GSE136831", y = "TF activity score, GSE135893", colour = NULL,
       title = "TF activity in C4 vs other macrophages (DoRothEA A–C, ulm)") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave("results/78_TF_activity_replication.png", p78, width = 8, height = 7.5, dpi = 200)

top <- comb %>% filter(human_rep) %>% slice_max(abs(score_A + score_B), n = 25)
hl <- bind_rows(top %>% transmute(tf, cross_species, set = "Human GSE136831", score = score_B),
                top %>% transmute(tf, cross_species, set = "Human GSE135893", score = score_A),
                top %>% transmute(tf, cross_species, set = "Mouse branch", score = score_M)) %>%
  mutate(tf = factor(tf, levels = rev(top$tf[order(top$score_B)])),
         set = factor(set, levels = c("Human GSE136831", "Human GSE135893", "Mouse branch")))
p79 <- ggplot(hl, aes(set, tf, fill = score)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(is.na(score), "NA", round(score, 1))), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey90") +
  labs(x = NULL, y = NULL, fill = "Activity", title = "Top replicated TFs (positive = higher in C4 / C4-like branch)") +
  theme_minimal(base_size = 10)
ggsave("results/79_TF_activity_heatmap.png", p79, width = 7, height = 8, dpi = 200)

# ---------------------------------------------------------------
step("6/6 完成")
cat("\n===== 第二十八课完成 =====\n总用时:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
