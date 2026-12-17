## ============================================================
## 37_Fig7_assemble.R
## Fig 7：C4 → 结构细胞的配体-受体通讯（仅 IPF）
##   A = C4 特异的配体-受体对（严格标准：两套数据均 ≥ 1.5 倍）
##   B = 各巨噬细胞亚群向成纤维细胞发出的 SPP1 / FN1 信号
## ============================================================
suppressPackageStartupMessages({ library(CellChat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
# Run from the project root (folder containing data/ and results/)
lr <- read.csv("results/cellchat_C4_LR_replication.csv")
for (v in c("in_C4_both", "C4_specific")) lr[[v]] <- lr[[v]] %in% c(TRUE, "TRUE")

## ---------- 1. 两种特异性标准 ----------
lr <- lr %>% mutate(
  fold_A = prob_C4_GSE135893 / pmax(other_max_GSE135893, 1e-6),
  fold_B = prob_C4_GSE136831 / pmax(other_max_GSE136831, 1e-6),
  fold_min = pmin(fold_A, fold_B),
  strict = in_C4_both & fold_min >= 1.5)
cat("两套数据都检测到的 C4→靶细胞配对：", sum(lr$in_C4_both), "\n")
cat("宽松标准（C4 > 其他巨噬细胞最大值）：", sum(lr$C4_specific),
    "；其中 SPP1：", sum(lr$C4_specific & lr$pathway_name == "SPP1"), "\n")
cat("严格标准（两套数据均 ≥ 1.5 倍）：", sum(lr$strict),
    "；其中 SPP1：", sum(lr$strict & lr$pathway_name == "SPP1"), "\n")
cat("\n严格标准下的配对：\n")
print(lr %>% filter(strict) %>% arrange(desc(fold_min)) %>%
        transmute(target, interaction_name_2, pathway_name,
                  fold_A = round(fold_A, 1), fold_B = round(fold_B, 1), min_prob = signif(min_prob, 2)))
cat("\n宽松但不满足严格标准的（被剔除）：\n")
print(lr %>% filter(C4_specific & !strict) %>%
        transmute(target, interaction_name_2, fold_A = round(fold_A, 2), fold_B = round(fold_B, 2)))
base <- theme_classic(base_size = 8)

## ---------- A：严格标准的 C4 特异配对 ----------
da <- lr %>% filter(strict) %>%
  mutate(pair = interaction_name_2,
         pair = factor(pair, levels = rev(unique(pair[order(pathway_name, -fold_min)]))))
pA <- ggplot(da, aes(target, pair)) +
  geom_point(aes(size = min_prob), colour = "#C0392B") +
  scale_size_continuous(range = c(1.2, 4.5), name = "Probability\n(min of 2)") +
  labs(x = "Receiver", y = NULL) + base +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5),
        axis.text.y = element_text(size = 6.3), legend.title = element_text(size = 6.3),
        legend.text = element_text(size = 6), legend.key.size = unit(0.3, "cm"))

## ---------- B：SPP1 / FN1 发送者 ----------
get_send <- function(ds) {
  cc <- readRDS(sprintf("data/cellchat_C4_%s.rds", ds))
  df <- subsetCommunication(cc, signaling = c("SPP1", "FN1"))
  cat("\n", ds, "接收者：", paste(unique(df$target), collapse = ", "), "\n")
  df %>% filter(grepl("fibro", target, ignore.case = TRUE)) %>%
    group_by(source, pathway_name) %>% summarise(prob = sum(prob), .groups = "drop") %>%
    mutate(dataset = ds)
}
sb <- bind_rows(get_send("GSE136831"), get_send("GSE135893"))
cat("\n发送者：", paste(unique(sb$source), collapse = ", "), "\n")
sb$source <- as.character(sb$source)
mac <- sort(unique(sb$source[grepl("^C[0-9]", sb$source)]))
sb <- sb %>% filter(source %in% mac) %>%
  complete(source, pathway_name, dataset, fill = list(prob = 0)) %>%
  mutate(dataset = factor(dataset, levels = c("GSE136831", "GSE135893")),
         is_c4 = grepl("^C4", source))
print(sb %>% arrange(dataset, pathway_name, desc(prob)) %>% mutate(prob = signif(prob, 2)), n = 60)
pB <- ggplot(sb, aes(reorder(source, prob), prob, fill = is_c4)) +
  geom_col(width = 0.7) +
  coord_flip() +
  facet_grid(pathway_name ~ dataset, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey65"), guide = "none") +
  labs(x = NULL, y = "Summed probability to\nfibroblasts + myofibroblasts") + base +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"),
        axis.text.y = element_text(size = 6.3))

## ---------- 组合与保存 ----------
fig7 <- (pA | pB) + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
w <- 180 / 25.4; h <- 115 / 25.4
ggsave("results/Fig7.pdf",  fig7, width = w, height = h)
ggsave("results/Fig7.png",  fig7, width = w, height = h, dpi = 300)
ggsave("results/Fig7.tiff", fig7, width = w, height = h, dpi = 300, compression = "lzw")
cat("\n完成：results/Fig7.pdf / .png / .tiff\n")
