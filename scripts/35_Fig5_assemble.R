## ============================================================
## 35_Fig5_assemble.R
## Fig 5：C4 的通路特征（A 全通路重复性；B 代表性通路；C PTM 筛选）
## A = GSE135893，B = GSE136831（列后缀）
## ============================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel) })
# Run from the project root (folder containing data/ and results/)
x   <- read.csv("results/C4_GSEA_GOBP_replication.csv")
ptm <- read.csv("results/C4_PTM_pathway_screen_loose.csv")
x$replicated   <- x$replicated %in% c(TRUE, "TRUE")
ptm$replicated <- ptm$replicated %in% c(TRUE, "TRUE")
base <- theme_classic(base_size = 8)

## ---------- A：全部 GO 通路的 NES 散点 ----------
x$cat <- ifelse(x$replicated, "Replicated", ifelse(x$ID %in% ptm$ID, "PTM pathway", "Other"))
x$cat <- factor(x$cat, levels = c("Other", "PTM pathway", "Replicated"))
r <- cor(x$NES_A, x$NES_B)
cat(sprintf("通路数 %d；重复 %d（上调 %d，下调 %d）；PTM 通路 %d，其中重复 %d；r = %.2f\n",
            nrow(x), sum(x$replicated), sum(x$replicated & x$NES_B > 0), sum(x$replicated & x$NES_B < 0),
            nrow(ptm), sum(ptm$replicated), r))
pA <- ggplot(x %>% arrange(cat), aes(NES_B, NES_A, colour = cat)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_point(size = 0.5, alpha = 0.7) +
  scale_colour_manual(values = c(Other = "grey85", "PTM pathway" = "#E69F00", Replicated = "#C0392B")) +
  guides(colour = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
  labs(x = "NES, GSE136831", y = "NES, GSE135893", colour = NULL,
       subtitle = sprintf("r = %.2f; %d replicated (%d up, %d down)", r, sum(x$replicated),
                          sum(x$replicated & x$NES_B > 0), sum(x$replicated & x$NES_B < 0))) + base +
  theme(plot.subtitle = element_text(size = 6.5)) +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5))

## ---------- B：代表性通路（按主题） ----------
rep <- x[x$replicated, ]; rep$meanNES <- (rep$NES_A + rep$NES_B) / 2
rep <- rep[order(-abs(rep$meanNES)), ]
rep <- rep[!duplicated(paste(round(rep$NES_A, 3), round(rep$NES_B, 3))), ]
themes <- list(
  list(dir =  1, n = 4, pat = "acidification|pH|proton"),
  list(dir =  1, n = 3, pat = "matrix adhesion|substrate adhesion|cell adhesion"),
  list(dir = -1, n = 3, pat = "T cell activation|lymphocyte activation|T cell proliferation"),
  list(dir = -1, n = 4, pat = "MHC class II|antigen processing"))
sel <- do.call(rbind, lapply(themes, function(t)
  head(rep[grepl(t$pat, rep$Description, ignore.case = TRUE) & sign(rep$meanNES) == t$dir, ], t$n)))
sel <- sel[!duplicated(sel$ID), ]
wrap <- function(s) sapply(s, function(z) paste(strwrap(z, 42), collapse = "\n"))
sel$label <- wrap(sel$Description)
lv <- sel$label[order(sel$meanNES)]
df <- rbind(data.frame(pathway = sel$label, cohort = "GSE136831", NES = sel$NES_B, FDR = sel$p.adjust_B),
            data.frame(pathway = sel$label, cohort = "GSE135893", NES = sel$NES_A, FDR = sel$p.adjust_A))
df$pathway <- factor(df$pathway, levels = lv)
df$cohort  <- factor(df$cohort, levels = c("GSE136831", "GSE135893"))
pB <- ggplot(df, aes(cohort, pathway)) +
  geom_point(aes(size = -log10(FDR), colour = NES)) +
  scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", midpoint = 0) +
  scale_size_continuous(range = c(1.5, 4.5), name = expression(-log[10]~FDR)) +
  labs(x = NULL, y = NULL) + base +
  theme(axis.text.y = element_text(size = 6.3, lineheight = 0.85), axis.text.x = element_text(size = 6.5),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))

## ---------- C：PTM 通路筛选 ----------
ptm <- ptm %>% mutate(
  class = case_when(
    grepl("palmitoyl|myristoyl|prenyl|lipidation", Description, TRUE) ~ "Lipidation",
    grepl("ubiquitin|sumoyl|neddyl|ISG15", Description, TRUE) ~ "Ubiquitin-like",
    grepl("glycosyl|GlcNAc", Description, TRUE) ~ "Glycosylation",
    grepl("acetyl", Description, TRUE) ~ "Acetylation",
    grepl("methyl", Description, TRUE) ~ "Methylation",
    grepl("phosphoryl", Description, TRUE) ~ "Phosphorylation",
    TRUE ~ "Other"),
  sB = sign(NES_B) * -log10(p.adjust_B), sA = sign(NES_A) * -log10(p.adjust_A))
cat("\nPTM 各类通路数：\n"); print(table(ptm$class))
cat("\n棕榈酰化相关：\n")
print(ptm %>% filter(grepl("palmitoyl", Description, TRUE)) %>%
        transmute(Description, NES_B = round(NES_B, 2), FDR_B = signif(p.adjust_B, 2),
                  NES_A = round(NES_A, 2), FDR_A = signif(p.adjust_A, 2)))
thr <- -log10(0.05)
pC <- ggplot(ptm, aes(sB, sA, colour = class)) +
  annotate("rect", xmin = thr, xmax = Inf, ymin = thr, ymax = Inf, fill = "#C0392B", alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = -thr, ymin = -Inf, ymax = -thr, fill = "#2166AC", alpha = 0.06) +
  geom_hline(yintercept = c(-thr, thr), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = c(-thr, thr), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.4, alpha = 0.85) +
  geom_text_repel(data = subset(ptm, grepl("palmitoyl", Description, TRUE)),
                  aes(label = wrap(Description)), size = 2, colour = "black",
                  lineheight = 0.85, min.segment.length = 0, max.overlaps = 20) +
  scale_colour_brewer(palette = "Dark2") +
  labs(x = "Signed -log10 FDR, GSE136831", y = "Signed -log10 FDR, GSE135893", colour = NULL,
       caption = "Shaded corners: significant in both cohorts (FDR < 0.05)") + base +
  coord_cartesian(xlim = c(-2, 2), ylim = c(-2, 2)) +
  theme(legend.position = "right", legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"), plot.caption = element_text(size = 6, hjust = 0)) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.8)))

## ---------- 组合与保存 ----------
fig5 <- pA + pB + pC + plot_layout(design = "AB\nCB", widths = c(1, 1.15)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
w <- 180 / 25.4; h <- 175 / 25.4
ggsave("results/Fig5.pdf",  fig5, width = w, height = h)
ggsave("results/Fig5.png",  fig5, width = w, height = h, dpi = 300)
ggsave("results/Fig5.tiff", fig5, width = w, height = h, dpi = 300, compression = "lzw")
cat("\n完成：results/Fig5.pdf / .png / .tiff\n")
