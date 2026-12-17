# ===== 第二十七课 B：放宽基因过滤的 PTM 敏感性分析 =====
run_gsea_loose <- function(ds) {
  s <- info$sample[info$dataset == ds]
  cols_c4 <- paste(s, "C4", sep = "|"); cols_rf <- paste(s, "REF", sep = "|")
  keep <- rowSums(cpm[, c(cols_c4, cols_rf)] >= 1) >= length(s)      # 放宽：CPM ≥ 1，满足一半的伪 bulk 即可
  d <- logcpm[keep, cols_c4] - logcpm[keep, cols_rf]
  tstat <- rowMeans(d) / (apply(d, 1, sd) / sqrt(ncol(d)))
  tstat <- sort(tstat[is.finite(tstat)], decreasing = TRUE)
  cat(sprintf("  %s: %d 个基因参与排序（严格过滤时为 %s）\n", ds, length(tstat),
              ifelse(ds == "GSE135893", "6484", "7498")))
  zd <- grep("^ZDHHC|^LYPLA|^ABHD17|^PPT1$|^PPT2$", names(tstat), value = TRUE)
  cat("  其中棕榈酰化 / 去棕榈酰化酶基因:", length(zd), "个:", paste(zd, collapse = ", "), "\n")
  g <- gseGO(geneList = tstat, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
             minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1, eps = 0, seed = TRUE, verbose = FALSE)
  as.data.frame(g) %>% dplyr::select(ID, Description, setSize, NES, p.adjust)
}
set.seed(42)
lA <- run_gsea_loose("GSE135893"); lB <- run_gsea_loose("GSE136831")
ls_all <- inner_join(lB, lA, by = c("ID", "Description"), suffix = c("_B", "_A")) %>%
  mutate(replicated = p.adjust_B < 0.05 & p.adjust_A < 0.05 & sign(NES_B) == sign(NES_A))

ptm2 <- ls_all %>% filter(grepl(ptm_pat, Description, ignore.case = TRUE),
                          grepl("protein|peptidyl|histone", Description, ignore.case = TRUE)) %>%
  arrange(desc(replicated), p.adjust_B + p.adjust_A)
cat("\n放宽后检验到的 PTM 通路:", nrow(ptm2), " 两套数据均显著且方向一致:", sum(ptm2$replicated), "\n")
cat("\n棕榈酰化 / 脂质化相关通路:\n")
print(ptm2 %>% filter(grepl("palmitoyl|lipidation|myristoyl|prenyl", Description, TRUE)) %>%
        transmute(Description, setSize_B, NES_B = round(NES_B, 2), FDR_B = signif(p.adjust_B, 2),
                  NES_A = round(NES_A, 2), FDR_A = signif(p.adjust_A, 2), replicated), row.names = FALSE)
cat("\nPTM 通路前 15（按两套数据的 FDR 之和排序）:\n")
print(ptm2 %>% head(15) %>% transmute(Description, NES_B = round(NES_B, 2), FDR_B = signif(p.adjust_B, 2),
                                      NES_A = round(NES_A, 2), FDR_A = signif(p.adjust_A, 2), replicated), row.names = FALSE)
cat(sprintf("\n整体：放宽后两套数据均显著的通路 %d 条（严格过滤时 199 条）\n", sum(ls_all$replicated)))
write.csv(ptm2, "results/C4_PTM_pathway_screen_loose.csv", row.names = FALSE)
