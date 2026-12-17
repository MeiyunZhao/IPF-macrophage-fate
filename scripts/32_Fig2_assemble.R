## ============================================================
## 32_Fig2_assemble.R
## Fig 2：剔除 C14 后重新计算差异丰度，并重新绘制、组合 4 个面板
## 输出：results/Fig2.pdf / Fig2.png / Fig2.tiff（300 dpi）
## ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(ggrepel)
})
# Run from the project root (folder containing data/ and results/)

## ---------- [1/5] 读取对象，整理亚群名称 ----------
cat("[1/5] 读取 human_myeloid_annotated.rds ...\n")
hm <- readRDS("data/human_myeloid_annotated.rds")
md <- hm@meta.data
lab_col <- names(md)[sapply(md, function(v) any(grepl("CHI3L1\\+CHIT1", as.character(v))))][1]
if (is.na(lab_col)) stop("找不到亚群名称列")
md$cl <- paste0("C", as.character(md$seurat_clusters))
lev  <- paste0("C", sort(unique(as.integer(sub("C", "", md$cl)))))
nm   <- md %>% distinct(cl, lab = as.character(.data[[lab_col]])) %>% distinct(cl, .keep_all = TRUE)
full <- setNames(sub("^C\\d+_", "", nm$lab), nm$cl)[lev]
hm$cl <- factor(md$cl, levels = lev)
cat("  细胞数:", ncol(hm), "；亚群:", paste(lev, collapse = " "), "\n")

## ---------- [2/5] 重新计算差异丰度（按样本） ----------
cat("[2/5] 差异丰度 ...\n")
cnt <- md %>% count(sample, dataset, disease, cl) %>%
  complete(nesting(sample, dataset, disease), cl = lev, fill = list(n = 0)) %>%
  group_by(sample) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
wp <- function(a, b) tryCatch(wilcox.test(a, b, exact = FALSE)$p.value, error = function(e) NA)
da <- cnt %>% group_by(dataset, cl) %>%
  summarise(mean_ipf = mean(pct[disease == "IPF"]), mean_ctl = mean(pct[disease == "Control"]),
            p = wp(pct[disease == "IPF"], pct[disease == "Control"]), .groups = "drop") %>%
  group_by(dataset) %>%
  mutate(fdr = p.adjust(p, "BH"), log2fc = log2((mean_ipf + 0.01) / (mean_ctl + 0.01))) %>% ungroup()
wide <- da %>% select(dataset, cl, mean_ipf, mean_ctl, log2fc, p, fdr) %>%
  pivot_wider(names_from = dataset, values_from = c(mean_ipf, mean_ctl, log2fc, p, fdr)) %>%
  filter(!cl %in% c("C6", "C10")) %>%
  mutate(replicated = fdr_GSE136831 < 0.05 & p_GSE135893 < 0.05 &
           sign(log2fc_GSE136831) == sign(log2fc_GSE135893))
write.csv(wide, "results/Fig2_DA_recomputed_noC14.csv", row.names = FALSE)
options(width = 200)
print(wide %>% transmute(cl, IPF_B = round(mean_ipf_GSE136831, 1), Ctl_B = round(mean_ctl_GSE136831, 1),
                         FC_B = round(log2fc_GSE136831, 2), FDR_B = signif(fdr_GSE136831, 2),
                         FC_A = round(log2fc_GSE135893, 2), P_A = signif(p_GSE135893, 2), replicated))
cat("  Spearman rho（两数据集 log2FC）:",
    round(cor(wide$log2fc_GSE136831, wide$log2fc_GSE135893, method = "spearman"), 2), "\n")

## ---------- [3/5] 各面板 ----------
cat("[3/5] 绘制面板 ...\n")
pal <- setNames(scales::hue_pal()(length(lev)), lev)
base <- theme_classic(base_size = 8)

pA <- DimPlot(hm, group.by = "cl", label = TRUE, label.size = 2.6, repel = TRUE,
              raster = TRUE, raster.dpi = c(1200, 1200)) +
  scale_colour_manual(values = pal, labels = paste(lev, full)) +
  guides(colour = guide_legend(override.aes = list(size = 2), ncol = 1)) +
  labs(title = NULL, x = "UMAP 1", y = "UMAP 2") + base +
  theme(legend.text = element_text(size = 6.5), legend.key.size = unit(0.32, "cm"))

key <- c("C4", "C9", "C3", "C1", "C0")
bd  <- cnt %>% filter(cl %in% key) %>%
  mutate(cl = factor(cl, levels = key), dataset = factor(dataset, levels = c("GSE136831", "GSE135893")),
         disease = factor(disease, levels = c("Control", "IPF")))
plab <- da %>% filter(cl %in% key) %>%
  mutate(cl = factor(cl, levels = key), dataset = factor(dataset, levels = c("GSE136831", "GSE135893")),
         txt = ifelse(dataset == "GSE136831", sprintf("FDR\n%.2g", fdr), sprintf("P\n%.2g", p))) %>%
  left_join(bd %>% group_by(cl) %>% summarise(y = max(pct) * 1.12), by = "cl")
strip_lab <- c(C4 = "C4\nCHI3L1+CHIT1+", C9 = "C9\nMKI67+", C3 = "C3\nFOLR2+LGMN+",
               C1 = "C1\nRETN+APOE+",   C0 = "C0\nFABP4+ alveolar")
pB <- ggplot(bd, aes(dataset, pct, fill = disease)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.3, position = position_dodge(0.75)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75), size = 0.4, alpha = 0.6) +
  geom_text(data = plab, aes(dataset, y, label = txt), inherit.aes = FALSE, size = 1.9, lineheight = 0.85) +
  facet_wrap(~ cl, nrow = 1, scales = "free_y", labeller = as_labeller(strip_lab)) +
  scale_x_discrete(labels = c(GSE136831 = "GSE\n136831", GSE135893 = "GSE\n135893")) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  scale_fill_manual(values = c(Control = "#9E9E9E", IPF = "#C0392B")) +
  labs(x = NULL, y = "% of mononuclear\nphagocytes per donor", fill = NULL) + base +
  theme(strip.background = element_blank(), strip.text = element_text(size = 6, face = "bold"),
        axis.text.x = element_text(size = 6, lineheight = 0.85), legend.position = "top",
        legend.key.size = unit(0.3, "cm"))

pC <- ggplot(wide, aes(log2fc_GSE136831, log2fc_GSE135893)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_abline(linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(aes(colour = replicated), size = 2) +
  geom_text_repel(aes(label = cl), size = 2.6, min.segment.length = 0) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey60"),
                      labels = c(`TRUE` = "Replicated", `FALSE` = "Not replicated")) +
  labs(x = "log2FC IPF vs control, GSE136831", y = "log2FC IPF vs control, GSE135893", colour = NULL) +
  base + theme(legend.position = "bottom")

genes <- c("GPD1","CES1","RBP4","RETN","AGRP","PDK4","CCL2","KCNN4","TIMP1","FOLR2","PLTP","LGMN",
           "CHI3L1","CHIT1","CTSK","CLEC10A","ADAM28","F13A1","ATP10A","MACC1","LSAMP",
           "S100A12","SELL","S100A8","LILRA1","APOBEC3A","GNG2","RRM2","MKI67","CDC20",
           "PDE4C","PRIMPOL","KLHL25","CXCL10","CXCL9","RSAD2","MT1H","MT1M","MT1G","BAG3","ZFAND2A","DNAJA4")
pD <- DotPlot(hm, features = genes, group.by = "cl", dot.scale = 3) +
  scale_colour_gradient(low = "grey90", high = "#B2182B") +
  labs(x = NULL, y = NULL) + base +
  theme(axis.text.x = element_text(size = 6, angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        axis.text.y = element_text(size = 6.5), legend.text = element_text(size = 6),
        legend.title = element_text(size = 6.5))

## ---------- [4/5] 组合 ----------
cat("[4/5] 组合 ...\n")
fig2 <- (pA | pC) / pB / pD +
  plot_layout(heights = c(1.25, 0.9, 0.85), widths = c(1.6, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))

## ---------- [5/5] 保存 ----------
cat("[5/5] 保存 ...\n")
w <- 180 / 25.4; h <- 230 / 25.4
ggsave("results/Fig2.pdf",  fig2, width = w, height = h)
ggsave("results/Fig2.png",  fig2, width = w, height = h, dpi = 300)
ggsave("results/Fig2.tiff", fig2, width = w, height = h, dpi = 300, compression = "lzw")
cat("完成：results/Fig2.pdf / .png / .tiff\n")
