# ===== 第二十七课：C4 vs 其他巨噬细胞 —— 全 GO 通路 GSEA + 翻译后修饰（PTM）无偏筛选 =====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(ggplot2)
  library(clusterProfiler); library(org.Hs.eg.db)
})
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

# ---------------------------------------------------------------
step("1/5 定义比较组：C4 vs 其他巨噬细胞（排除单核、增殖、单一数据集、应激聚类）")
hm <- readRDS("data/human_myeloid_annotated.rds")
ref_cl <- c("0", "1", "2", "3", "5", "11")
hm$grp <- ifelse(hm$seurat_clusters == "4", "C4",
                 ifelse(hm$seurat_clusters %in% ref_cl, "REF", NA))
md <- hm@meta.data %>% filter(!is.na(grp))
n_tab <- table(md$sample, md$grp)
ok <- rownames(n_tab)[n_tab[, "C4"] >= 20 & n_tab[, "REF"] >= 20]
info <- md %>% distinct(sample, dataset, disease) %>% filter(sample %in% ok)
cat("C4 与 REF 都 ≥ 20 个细胞的样本:\n"); print(table(info$dataset, info$disease))

# ---------------------------------------------------------------
step("2/5 伪 bulk（样本 × 组）")
cells <- rownames(md)[md$sample %in% ok]
f <- factor(paste(md[cells, "sample"], md[cells, "grp"], sep = "|"))
mod <- Matrix::sparse.model.matrix(~ 0 + f); colnames(mod) <- levels(f)
cnt <- LayerData(hm, assay = "RNA", layer = "counts")
pb  <- as.matrix(cnt[, cells] %*% mod)
rm(cnt, hm); gc()
cpm <- t(t(pb) / colSums(pb) * 1e6); logcpm <- log2(cpm + 1)

# ---------------------------------------------------------------
step("3/5 每套数据分别：配对排序统计量 + GO BP 全通路 GSEA")
run_gsea <- function(ds) {
  s <- info$sample[info$dataset == ds]
  cols_c4 <- paste(s, "C4", sep = "|"); cols_rf <- paste(s, "REF", sep = "|")
  keep <- rowSums(cpm[, c(cols_c4, cols_rf)] >= 10) >= length(s)
  d <- logcpm[keep, cols_c4] - logcpm[keep, cols_rf]
  tstat <- rowMeans(d) / (apply(d, 1, sd) / sqrt(ncol(d)))
  tstat <- sort(tstat[is.finite(tstat)], decreasing = TRUE)
  cat(sprintf("  %s: %d 个配对样本，%d 个基因参与排序\n", ds, length(s), length(tstat)))
  g <- gseGO(geneList = tstat, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
             minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1, eps = 0, seed = TRUE, verbose = FALSE)
  as.data.frame(g) %>% dplyr::select(ID, Description, setSize, NES, p.adjust)
}
gA <- run_gsea("GSE135893"); gB <- run_gsea("GSE136831")
gs <- inner_join(gB, gA, by = c("ID", "Description"), suffix = c("_B", "_A")) %>%
  mutate(replicated = p.adjust_B < 0.05 & p.adjust_A < 0.05 & sign(NES_B) == sign(NES_A))
cat(sprintf("两套数据都检验到的通路: %d；两套数据均显著且方向一致: %d（上调 %d，下调 %d）\n",
            nrow(gs), sum(gs$replicated), sum(gs$replicated & gs$NES_B > 0), sum(gs$replicated & gs$NES_B < 0)))
write.csv(gs, "results/C4_GSEA_GOBP_replication.csv", row.names = FALSE)

top_up <- gs %>% filter(replicated, NES_B > 0) %>% arrange(desc(NES_B + NES_A)) %>% head(20)
top_dn <- gs %>% filter(replicated, NES_B < 0) %>% arrange(NES_B + NES_A) %>% head(15)
cat("\n两套数据均显著上调的前 20 条通路（C4 > 其他巨噬细胞）:\n")
print(top_up %>% transmute(Description, NES_B = round(NES_B, 2), NES_A = round(NES_A, 2)), row.names = FALSE)
cat("\n两套数据均显著下调的前 15 条通路:\n")
print(top_dn %>% transmute(Description, NES_B = round(NES_B, 2), NES_A = round(NES_A, 2)), row.names = FALSE)

# ---------------------------------------------------------------
step("4/5 翻译后修饰（PTM）通路无偏排序")
ptm_pat <- paste0("palmitoyl|myristoyl|prenyl|lipidation|ubiquitin|sumoyl|neddyl|ISG15|glycosyl|GlcNAc|",
                  "acetylation|deacetylation|methylation|demethylation|phosphorylation|dephosphorylation|",
                  "succinyl|lactyl|crotonyl|citrullin|ADP-ribosyl|hydroxylation|S-nitrosyl|carbonyl")
ptm <- gs %>% filter(grepl(ptm_pat, Description, ignore.case = TRUE), grepl("protein|peptidyl|histone", Description, ignore.case = TRUE)) %>%
  mutate(class = case_when(
    grepl("palmitoyl|myristoyl|prenyl|lipidation", Description, TRUE) ~ "Lipidation（含棕榈酰化）",
    grepl("ubiquitin|sumoyl|neddyl|ISG15", Description, TRUE) ~ "Ubiquitin-like",
    grepl("glycosyl|GlcNAc", Description, TRUE) ~ "Glycosylation",
    grepl("acetyl", Description, TRUE) ~ "Acetylation",
    grepl("methyl", Description, TRUE) ~ "Methylation",
    grepl("phosphoryl", Description, TRUE) ~ "Phosphorylation",
    TRUE ~ "Other (succinyl/lactyl/crotonyl/...)"),
    score = (sign(NES_B) * -log10(p.adjust_B) + sign(NES_A) * -log10(p.adjust_A)) / 2) %>%
  arrange(desc(replicated), desc(abs(score)))
cat("检验到的 PTM 相关通路:", nrow(ptm), " 其中两套数据均显著且方向一致:", sum(ptm$replicated), "\n\n")
print(ptm %>% head(30) %>% transmute(class, Description, NES_B = round(NES_B, 2), FDR_B = signif(p.adjust_B, 2),
                                     NES_A = round(NES_A, 2), FDR_A = signif(p.adjust_A, 2), replicated), row.names = FALSE)
cat("\n棕榈酰化相关通路的具体结果:\n")
print(ptm %>% filter(grepl("palmitoyl", Description, TRUE)) %>%
        transmute(Description, NES_B = round(NES_B, 2), FDR_B = signif(p.adjust_B, 2),
                  NES_A = round(NES_A, 2), FDR_A = signif(p.adjust_A, 2), replicated), row.names = FALSE)
cat("\n各类 PTM 中两套数据均显著的通路数:\n"); print(table(ptm$class, ptm$replicated))
write.csv(ptm, "results/C4_PTM_pathway_screen.csv", row.names = FALSE)

# ---------------------------------------------------------------
step("5/5 作图（图 76、77）")
p76 <- ggplot(gs, aes(NES_B, NES_A)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(aes(colour = replicated), size = 0.7, alpha = 0.6) +
  scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "#C0392B"), labels = c("Not replicated", "Replicated (FDR<0.05 both)")) +
  labs(x = "NES, GSE136831", y = "NES, GSE135893", colour = NULL,
       title = sprintf("GO BP GSEA, C4 vs other macrophages (r = %.2f)", cor(gs$NES_A, gs$NES_B))) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave("results/76_C4_GSEA_replication.png", p76, width = 7, height = 7, dpi = 200)

pp <- ptm %>% head(25) %>% mutate(Description = factor(Description, levels = rev(unique(Description))))
pl <- bind_rows(pp %>% transmute(Description, class, dataset = "GSE136831", NES = NES_B, FDR = p.adjust_B),
                pp %>% transmute(Description, class, dataset = "GSE135893", NES = NES_A, FDR = p.adjust_A))
p77 <- ggplot(pl, aes(dataset, Description, colour = NES, size = -log10(FDR))) + geom_point() +
  scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  facet_grid(class ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, title = "PTM-related GO terms: C4 vs other macrophages") +
  theme_bw(base_size = 9) + theme(strip.text.y = element_text(angle = 0))
ggsave("results/77_C4_PTM_screen.png", p77, width = 10, height = 9, dpi = 200)

cat("\n===== 第二十七课完成 =====\n总用时:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
