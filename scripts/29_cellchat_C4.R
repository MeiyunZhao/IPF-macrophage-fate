# ===== 第二十九课：C4 特有的细胞通讯（仅 IPF；两套数据分别做 CellChat 并取交集）=====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr); library(ggplot2); library(CellChat) })
set.seed(42)
t0 <- Sys.time()
step <- function(msg) cat(sprintf("\n[%s | 已用 %.1f 分钟] %s\n", format(Sys.time(), "%H:%M:%S"),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))
N_MAX <- 500
ds_sample <- function(cells, groups, n = N_MAX)
  unlist(lapply(split(cells, groups), function(x) if (length(x) > n) sample(x, n) else x), use.names = FALSE)

mac_groups <- c("C4_CHIT1Mac", "C0_AlvMac", "C1_Mac", "C2_Mac", "C3_FOLR2Mac", "OtherMac")
targets    <- c("Fibroblast", "Myofibroblast", "AT1", "AT2", "AbBasaloid", "Basal", "Endothelial")

# ---------------------------------------------------------------
step("1/7 髓系细胞：来自整合对象，仅 IPF，按亚群分组后抽样")
hm <- readRDS("data/human_myeloid_annotated.rds")
mye_map <- c("0" = "C0_AlvMac", "1" = "C1_Mac", "2" = "C2_Mac", "3" = "C3_FOLR2Mac", "4" = "C4_CHIT1Mac",
             "5" = "OtherMac", "9" = "OtherMac", "11" = "OtherMac", "12" = "OtherMac", "13" = "OtherMac",
             "7" = "Mono", "8" = "Mono")          # C6、C10（单一数据集聚类）不纳入
md <- hm@meta.data
md$group <- unname(mye_map[as.character(md$seurat_clusters)])
cnt_h <- LayerData(hm, assay = "RNA", layer = "counts")
mye <- list()
for (d in c("GSE135893", "GSE136831")) {
  sel <- rownames(md)[md$dataset == d & md$disease == "IPF" & !is.na(md$group)]
  cells <- ds_sample(sel, md[sel, "group"])
  mye[[d]] <- list(counts = cnt_h[, cells], group = md[cells, "group"])
  cat(d, "髓系细胞:\n"); print(table(mye[[d]]$group))
}
rm(hm, md, cnt_h); gc()

# ---------------------------------------------------------------
step("2/7 GSE135893 非髓系细胞（仅 IPF）")
obj1 <- readRDS("data/seurat_QC.rds"); DefaultAssay(obj1) <- "RNA"; obj1 <- JoinLayers(obj1)
map1 <- c("Fibroblasts" = "Fibroblast", "HAS1 High Fibroblasts" = "Fibroblast", "PLIN2+ Fibroblasts" = "Fibroblast",
          "Myofibroblasts" = "Myofibroblast", "AT1" = "AT1", "AT2" = "AT2", "KRT5-/KRT17+" = "AbBasaloid",
          "Basal" = "Basal", "Endothelial Cells" = "Endothelial")
g1 <- setNames(unname(map1[as.character(obj1$celltype)]), colnames(obj1))
sel1 <- colnames(obj1)[!is.na(g1) & obj1$Diagnosis == "IPF"]
cells1 <- ds_sample(sel1, g1[sel1])
nm1 <- list(counts = LayerData(obj1, assay = "RNA", layer = "counts")[, cells1], group = unname(g1[cells1]))
print(table(nm1$group))
rm(obj1); gc()

# ---------------------------------------------------------------
step("3/7 GSE136831 非髓系细胞（仅 IPF；先按 metadata 抽样，再分块读取矩阵，约 6 分钟）")
dir_h <- "data/GSE136831"
meta_h <- read.delim(gzfile(file.path(dir_h, "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz")), check.names = FALSE)
barcodes_h <- readLines(gzfile(file.path(dir_h, "GSE136831_AllCells.cellBarcodes.txt.gz")))
genes_h <- read.delim(gzfile(file.path(dir_h, "GSE136831_AllCells.GeneIDs.txt.gz")), check.names = FALSE)
map2 <- c("Fibroblast" = "Fibroblast", "Myofibroblast" = "Myofibroblast", "ATI" = "AT1", "ATII" = "AT2",
          "Aberrant_Basaloid" = "AbBasaloid", "Basal" = "Basal", "VE_Arterial" = "Endothelial",
          "VE_Capillary_A" = "Endothelial", "VE_Capillary_B" = "Endothelial", "VE_Peribronchial" = "Endothelial",
          "VE_Venous" = "Endothelial")
meta_h$group <- unname(map2[meta_h$Manuscript_Identity])
cand <- meta_h %>% filter(Disease_Identity == "IPF", !is.na(group), nGene >= 900, nUMI >= 1350)   # 与第 22 课 E 相同的阈值
cat("候选细胞（质控后）:\n"); print(table(cand$group))
pick <- ds_sample(cand$CellBarcode_Identity, cand$group)
keep_flag <- barcodes_h %in% pick
n_keep <- sum(keep_flag); new_index <- integer(length(barcodes_h)); new_index[keep_flag] <- seq_len(n_keep)

con <- gzfile(file.path(dir_h, "GSE136831_RawCounts_Sparse.mtx.gz"), "r")
hdr <- readLines(con, n = 2); dims <- as.numeric(strsplit(trimws(hdr[2]), " +")[[1]])
stopifnot(dims[1] == nrow(genes_h), dims[2] == length(barcodes_h))
done <- 0; k <- 0; ii <- list(); jj <- list(); xx <- list(); tr <- Sys.time()
repeat {
  r <- scan(con, what = list(0L, 0L, 0L), nmax = 2e7, quiet = TRUE); n <- length(r[[1]]); if (n == 0) break
  sel <- keep_flag[r[[2]]]; k <- k + 1
  ii[[k]] <- r[[1]][sel]; jj[[k]] <- new_index[r[[2]][sel]]; xx[[k]] <- r[[3]][sel]; done <- done + n
  el <- as.numeric(difftime(Sys.time(), tr, units = "mins"))
  cat(sprintf("  [%5.1f%%] 已用 %.1f 分钟，预计剩余 %.1f 分钟\n", 100 * done / dims[3], el, el / done * (dims[3] - done)))
}
close(con); stopifnot(done == dims[3])
counts2 <- sparseMatrix(i = unlist(ii), j = unlist(jj), x = as.numeric(unlist(xx)), dims = c(nrow(genes_h), n_keep))
rm(ii, jj, xx); gc()
sym <- as.character(genes_h[[2]]); sym[is.na(sym) | sym == ""] <- as.character(genes_h[[1]])[is.na(sym) | sym == ""]
rownames(counts2) <- make.unique(sym); colnames(counts2) <- barcodes_h[keep_flag]
grp2 <- meta_h$group[match(colnames(counts2), meta_h$CellBarcode_Identity)]
pmt <- 100 * Matrix::colSums(counts2[grepl("^MT-", rownames(counts2)), ]) / Matrix::colSums(counts2)
nm2 <- list(counts = counts2[, pmt < 20], group = grp2[pmt < 20])
cat("GSE136831 非髓系细胞（线粒体 < 20%）:\n"); print(table(nm2$group))
rm(counts2, meta_h); gc()

# ---------------------------------------------------------------
step("4/7 合并（取共同基因）并分别运行 CellChat")
build <- function(m, n) {
  g <- intersect(rownames(m$counts), rownames(n$counts))
  list(counts = cbind(m$counts[g, ], n$counts[g, ]), group = c(m$group, n$group))
}
dsets <- list(GSE135893 = build(mye$GSE135893, nm1), GSE136831 = build(mye$GSE136831, nm2))
rm(mye, nm1, nm2); gc()

db <- subsetDB(CellChatDB.human, search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"), key = "annotation")
lv <- c(mac_groups, "Mono", targets)
run_cc <- function(x, label) {
  cat(sprintf("\n  --- CellChat: %s（%d 个细胞，%d 个基因）---\n", label, ncol(x$counts), nrow(x$counts)))
  seu <- NormalizeData(CreateSeuratObject(x$counts), verbose = FALSE)
  dat <- LayerData(seu, layer = "data")
  meta <- data.frame(group = factor(x$group, levels = intersect(lv, unique(x$group))), row.names = colnames(dat))
  cc <- createCellChat(object = dat, meta = meta, group.by = "group")
  cc@DB <- db
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean")
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, sprintf("data/cellchat_C4_%s.rds", label))
  cc
}
ccs <- list()
for (d in names(dsets)) { ccs[[d]] <- run_cc(dsets[[d]], d); step(paste(d, "CellChat 完成")) }

# ---------------------------------------------------------------
step("5/7 提取巨噬细胞 → 目标细胞的配体-受体对，判断哪些是 C4 特有的")
spec_one <- function(cc, d) {
  tg <- intersect(targets, levels(cc@idents)); sc <- intersect(mac_groups, levels(cc@idents))
  subsetCommunication(cc, sources.use = sc, targets.use = tg, thresh = 0.05) %>%
    group_by(target, interaction_name, interaction_name_2, pathway_name) %>%
    summarise(prob_C4 = sum(prob[source == "C4_CHIT1Mac"]),
              other_max = max(c(0, prob[source != "C4_CHIT1Mac"])), .groups = "drop") %>%
    mutate(dataset = d)
}
sp <- bind_rows(lapply(names(ccs), function(d) spec_one(ccs[[d]], d)))
wide <- sp %>% select(dataset, target, interaction_name, interaction_name_2, pathway_name, prob_C4, other_max) %>%
  tidyr::pivot_wider(names_from = dataset, values_from = c(prob_C4, other_max), values_fill = 0)
wide <- wide %>% mutate(
  in_C4_both  = prob_C4_GSE135893 > 0 & prob_C4_GSE136831 > 0,
  C4_specific = in_C4_both & prob_C4_GSE135893 > other_max_GSE135893 & prob_C4_GSE136831 > other_max_GSE136831,
  min_prob    = pmin(prob_C4_GSE135893, prob_C4_GSE136831)) %>% arrange(desc(C4_specific), desc(min_prob))
cat(sprintf("C4 → 目标细胞的配体-受体对：两套数据都显著 %d 个；其中 C4 强于所有其他巨噬亚群（C4 特有）%d 个\n",
            sum(wide$in_C4_both), sum(wide$C4_specific)))
write.csv(wide, "results/cellchat_C4_LR_replication.csv", row.names = FALSE)

show <- function(tg) {
  x <- wide %>% filter(C4_specific, target %in% tg) %>% head(20)
  if (nrow(x) == 0) { cat("  （无）\n"); return(invisible()) }
  print(x %>% transmute(target, LR = interaction_name_2, pathway = pathway_name,
                        C4_A = signif(prob_C4_GSE135893, 2), other_A = signif(other_max_GSE135893, 2),
                        C4_B = signif(prob_C4_GSE136831, 2), other_B = signif(other_max_GSE136831, 2)), row.names = FALSE)
}
cat("\n=== C4 特有、两套数据重复：→ 成纤维细胞 / 肌成纤维细胞 ===\n"); show(c("Fibroblast", "Myofibroblast"))
cat("\n=== C4 特有、两套数据重复：→ 上皮细胞（AT1/AT2/异常基底样/基底）===\n"); show(c("AT1", "AT2", "AbBasaloid", "Basal"))
cat("\n=== C4 特有、两套数据重复：→ 内皮细胞 ===\n"); show("Endothelial")
cat("\n这些 C4 特有信号涉及的通路（按配体-受体对数）:\n")
print(wide %>% filter(C4_specific) %>% count(pathway_name, sort = TRUE) %>% head(15))

# ---------------------------------------------------------------
step("6/7 作图（图 80、81）")
top <- wide %>% filter(C4_specific) %>% group_by(interaction_name_2) %>%
  summarise(m = max(min_prob), .groups = "drop") %>% slice_max(m, n = 30) %>% pull(interaction_name_2)
if (length(top) > 0) {
  pd <- sp %>% filter(interaction_name_2 %in% top, prob_C4 > 0) %>%
    mutate(interaction_name_2 = factor(interaction_name_2, levels = rev(top)),
           target = factor(target, levels = targets))
  p80 <- ggplot(pd, aes(target, interaction_name_2, size = prob_C4, colour = log2((prob_C4 + 1e-4) / (other_max + 1e-4)))) +
    geom_point() + facet_wrap(~ dataset) +
    scale_colour_gradient(low = "#F5B7B1", high = "#922B21", name = "log2(C4 / max other Mac)") +
    labs(x = NULL, y = NULL, size = "Prob (C4)", title = "C4-specific signals replicated in both IPF cohorts") +
    theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  ggsave("results/80_cellchat_C4_specific_LR.png", p80, width = 11, height = 9, dpi = 200)
}
pw <- bind_rows(lapply(names(ccs), function(d) {
  tg <- intersect(c("Fibroblast", "Myofibroblast"), levels(ccs[[d]]@idents))
  subsetCommunication(ccs[[d]], sources.use = intersect(mac_groups, levels(ccs[[d]]@idents)), targets.use = tg) %>%
    group_by(source, pathway_name) %>% summarise(strength = sum(prob), .groups = "drop") %>% mutate(dataset = d)
}))
top_pw <- pw %>% filter(source == "C4_CHIT1Mac") %>% group_by(pathway_name) %>% summarise(s = sum(strength)) %>%
  slice_max(s, n = 15) %>% pull(pathway_name)
p81 <- ggplot(pw %>% filter(pathway_name %in% top_pw) %>%
                mutate(pathway_name = factor(pathway_name, levels = rev(top_pw)), source = factor(source, levels = mac_groups)),
              aes(source, pathway_name, fill = strength)) +
  geom_tile(colour = "white") + facet_wrap(~ dataset) +
  scale_fill_gradient(low = "white", high = "#922B21") +
  labs(x = "Sender (macrophage subtype)", y = NULL, fill = "Strength",
       title = "Macrophage → fibroblast/myofibroblast signalling by pathway (IPF)") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave("results/81_cellchat_mac_to_fibro_pathways.png", p81, width = 10, height = 6, dpi = 200)

step("7/7 完成")
cat("\n===== 第二十九课完成 =====\n总用时:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
