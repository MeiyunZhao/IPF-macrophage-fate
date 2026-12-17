# =====================================================================
# 第四十课（下）：Supplementary Tables → results/Supplementary_Tables.xlsx
# 只汇总已有结果，不重新计算
# =====================================================================
# Run from the project root (folder containing data/ and results/)
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")

# ---- 先核对 marker 文件 ----
mk <- read.csv("results/human_cluster_markers_v4.csv", check.names = FALSE)
cat("marker 表列名：", paste(names(mk), collapse = ", "), "\n")
cat("总行数：", nrow(mk), "\n各 cluster 的 marker 数：\n"); print(table(mk$cluster))
if (all(c("p_val_adj", "avg_log2FC") %in% names(mk))) {
  c4 <- mk[mk$cluster %in% c(4, "4") & mk$p_val_adj < 0.05 & mk$avg_log2FC > 0, ]
  cat("\nC4 显著上调 marker 数（应为 326）：", nrow(c4), "\n")
}

# ---- 要汇总的表：工作表名, 文件, 说明 ----
tabs <- list(
  list("S1_cluster_markers",  "results/human_cluster_markers_v4.csv",
       "Cluster markers of the integrated human mononuclear phagocyte atlas (Seurat FindAllMarkers, Wilcoxon)."),
  list("S3_DA_clusters",      "results/Fig2_DA_recomputed_noC14.csv",
       "Per-donor cluster proportions, IPF vs control, both cohorts (Wilcoxon, BH)."),
  list("S4_GSEA_GOBP",        "results/C4_GSEA_GOBP_replication.csv",
       "Pseudo-bulk GSEA (GO BP), C4 vs reference macrophages. _A = GSE135893, _B = GSE136831."),
  list("S5_PTM_screen",       "results/C4_PTM_pathway_screen_loose.csv",
       "Post-translational modification pathways extracted from the GSEA results."),
  list("S6_TF_activity",      "results/TF_activity_C4_screen.csv",
       "DoRothEA/ulm TF activity. _A = GSE135893, _B = GSE136831, _M = mouse (positive = higher in Resolution branch)."),
  list("S7_CellChat_LR",      "results/cellchat_C4_LR_replication.csv",
       "Ligand-receptor pairs sent by C4 in both cohorts; C4_specific = >=1.5x the maximum of other macrophage clusters in both cohorts."),
  list("S8_mouse_branch_DE",  "results/mouse_fate_branch_DE.csv",
       "Pseudo-bulk DE, Resolution vs AM (Bleo) branch, day>=14 (positive log2FC = higher in Resolution)."),
  list("S9_signature_specificity", "results/bulk_signature_specificity.csv",
       "Diagnostic AUC and mortality HR (per SD, stratified by centre, +/- GAP) for C4 and other cluster signatures."),
  list("S10_random_signatures", "results/bulk_random_signature_HR.csv",
       "Mortality HRs for 1,000 random 30-gene signatures (GSE70866)."),
  list("S11_MR_all_proteins", "results/MR/MR_proteome_cisPQTL_IPF.csv",
       "Cis-pQTL MR of 1,748 plasma proteins (UKB-PPP) on IPF (FinnGen R13)."),
  list("S12_MR_instruments",  "results/MR/MR_instruments_harmonised.csv",
       "Harmonised cis-pQTL instruments."),
  list("S13_MR_region_check", "results/MR/MR_region_lead_check.csv",
       "Regional lead-signal check (+/-500 kb) for MR hits.")
)

wb <- openxlsx::createWorkbook()
hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDE6F0")
readme <- data.frame(Sheet = character(), Description = character(), Rows = integer())
add_sheet <- function(name, d, desc) {
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, d, headerStyle = hs)
  openxlsx::freezePane(wb, name, firstRow = TRUE)
  readme[nrow(readme) + 1, ] <<- list(name, desc, nrow(d))
  cat(sprintf("  ✓ %-26s %6d 行\n", name, nrow(d)))
}

cat("\n=== 写入工作表 ===\n")
for (t in tabs) {
  if (!file.exists(t[[2]])) { cat("  ✗ 缺少文件：", t[[2]], "\n"); next }
  add_sheet(t[[1]], read.csv(t[[2]], check.names = FALSE), t[[3]])
  if (t[[1]] == "S1_cluster_markers") {          # S2 紧跟在 S1 后面
    sig <- readRDS("data/bulk_validation.rds")$sig
    add_sheet("S2_C4_signature", data.frame(rank = seq_along(sig), gene = sig),
              "The 30-gene C4 signature used in mouse, bulk and MR analyses.")
  }
}

openxlsx::addWorksheet(wb, "README")
openxlsx::writeData(wb, "README", readme, headerStyle = hs)
openxlsx::setColWidths(wb, "README", cols = 1:3, widths = c(28, 110, 8))
n <- length(names(wb))
openxlsx::worksheetOrder(wb) <- c(n, seq_len(n - 1))   # README 放第一页
openxlsx::saveWorkbook(wb, "results/Supplementary_Tables.xlsx", overwrite = TRUE)
cat("\n===== 第四十课（下）完成：results/Supplementary_Tables.xlsx =====\n")
