## ============================================================
## 27c_Fig5B_pathway_dotplot.R
## Fig 5B：两套数据中重复的代表性通路（上调、下调各 8 条）
## ============================================================
library(ggplot2)
# Run from the project root (folder containing data/ and results/)
x <- read.csv("results/C4_GSEA_GOBP_replication.csv")

## 先确认 A、B 各对应哪个数据集，再改这两行（见下方说明）
lab_A <- "GSE135893"
lab_B <- "GSE136831"

## 1. 只保留两套数据都显著且方向一致的通路
rep <- x[x$replicated %in% c(TRUE, "TRUE"), ]
rep$meanNES <- (rep$NES_A + rep$NES_B) / 2
cat("重复通路总数:", nrow(rep), "；上调", sum(rep$meanNES > 0),
    "；下调", sum(rep$meanNES < 0), "\n")

## 2. 去掉基因集几乎相同的重复 GO 条目
rep <- rep[order(-abs(rep$meanNES)), ]
rep <- rep[!duplicated(paste(round(rep$NES_A, 3), round(rep$NES_B, 3))), ]

## 3. 按主题挑选：每个主题取 |NES| 最大的前 n 条（只在同方向的重复通路中挑）
themes <- list(
  list(name = "Acidification",        dir =  1, n = 4, pat = "acidification|pH|proton"),
  list(name = "Cell-matrix adhesion", dir =  1, n = 3, pat = "matrix adhesion|substrate adhesion|cell adhesion"),
  list(name = "MHC-II presentation",  dir = -1, n = 4, pat = "MHC class II|antigen processing"),
  list(name = "T-cell activation",    dir = -1, n = 3, pat = "T cell activation|lymphocyte activation|T cell proliferation"))
sel <- do.call(rbind, lapply(themes, function(t) {
  hit <- rep[grepl(t$pat, rep$Description, ignore.case = TRUE) & sign(rep$meanNES) == t$dir, ]
  cat(sprintf("%-22s 符合条件 %d 条，取 %d 条\n", t$name, nrow(hit), min(t$n, nrow(hit))))
  if (nrow(hit) == 0) return(NULL)
  hit <- head(hit, t$n); hit$theme <- t$name; hit
}))
sel <- sel[!duplicated(sel$ID), ]
## 4. 整理成长表
wrap <- function(s) sapply(s, function(z) paste(strwrap(z, 45), collapse = "\n"))
sel$label <- wrap(sel$Description)
lv <- sel$label[order(sel$meanNES)]
df <- rbind(
  data.frame(pathway = sel$label, cohort = lab_A, NES = sel$NES_A, FDR = sel$p.adjust_A),
  data.frame(pathway = sel$label, cohort = lab_B, NES = sel$NES_B, FDR = sel$p.adjust_B))
df$pathway <- factor(df$pathway, levels = lv)
df$cohort  <- factor(df$cohort, levels = c(lab_B, lab_A))

## 5. 作图
p <- ggplot(df, aes(cohort, pathway)) +
  geom_point(aes(size = -log10(FDR), colour = NES)) +
  scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", midpoint = 0) +
  scale_size_continuous(range = c(2, 6), name = expression(-log[10]~FDR)) +
  labs(x = NULL, y = NULL, title = "Replicated pathways: C4 vs other macrophages") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 9))
ggsave("results/91_C4_pathway_dotplot.png", p, width = 5.2, height = 6.5, dpi = 300)
ggsave("results/91_C4_pathway_dotplot.pdf", p, width = 5.2, height = 6.5)
cat("\n已保存 results/91_C4_pathway_dotplot.png / .pdf\n")
