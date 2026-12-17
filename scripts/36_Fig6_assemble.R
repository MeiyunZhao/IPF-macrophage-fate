## ============================================================
## 36_Fig6_assemble.R
## Fig 6：C4 的转录因子活性
##   A = 两套人类数据的 TF 活性散点   B = 重复 TF + MITF 的数值热图
## ============================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel) })
# Run from the project root (folder containing data/ and results/)
tf <- read.csv("results/TF_activity_C4_screen.csv")
tf$human_rep <- tf$human_rep %in% c(TRUE, "TRUE")

## 列后缀对应的数据集（与第 27 课一致：A = GSE135893，B = GSE136831）
lab_A <- "GSE135893"; lab_B <- "GSE136831"

rep_tf <- tf$tf[tf$human_rep]
cat("重复的 TF：", paste(rep_tf, collapse = ", "), "\n")
cat("其中活性升高的：", sum(tf$human_rep & tf$score_B > 0), "个\n")
r <- cor(tf$score_A, tf$score_B, use = "complete.obs")
rm_ <- cor(tf$score_B, tf$score_M, use = "complete.obs", method = "spearman")
cat(sprintf("两套人类数据活性相关 r = %.2f；人类（%s）与小鼠 Spearman rho = %.2f\n", r, lab_B, rm_))
print(tf %>% filter(tf %in% c(rep_tf, "MITF")) %>%
        transmute(tf, score_B = round(score_B, 1), FDR_B = signif(FDR_B, 2),
                  score_A = round(score_A, 1), FDR_A = signif(FDR_A, 2),
                  score_M = round(score_M, 1), FDR_M = signif(FDR_M, 2), expr_B, expr_A))
base <- theme_classic(base_size = 8)

## ---------- A：散点 ----------
tf$cat <- ifelse(tf$human_rep, "Replicated (both FDR < 0.05)",
                 ifelse(tf$tf == "MITF", "MITF (candidate)", "Other"))
tf$cat <- factor(tf$cat, levels = c("Other", "MITF (candidate)", "Replicated (both FDR < 0.05)"))
pA <- ggplot(tf %>% arrange(cat), aes(score_B, score_A, colour = cat)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_abline(linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  geom_point(size = 1.2, alpha = 0.85) +
  geom_text_repel(data = subset(tf, cat != "Other"), aes(label = tf), size = 2.5,
                  colour = "black", fontface = "italic", min.segment.length = 0, max.overlaps = 30) +
  scale_colour_manual(values = c(Other = "grey80", "MITF (candidate)" = "#E69F00",
                                 "Replicated (both FDR < 0.05)" = "#C0392B")) +
  labs(x = paste0("TF activity, ", lab_B), y = paste0("TF activity, ", lab_A), colour = NULL,
       subtitle = sprintf("%d TFs; r = %.2f; %d replicated, all lower in C4", nrow(tf), r, length(rep_tf))) +
  base + theme(legend.position = "bottom", legend.text = element_text(size = 6.5),
               plot.subtitle = element_text(size = 6.5))

## ---------- B：数值热图 ----------
rows <- c(tf %>% filter(human_rep) %>% arrange(score_B) %>% pull(tf), "MITF")
flag <- c(ESR2 = "ESR2\u2020", FOS = "FOS\u2020")
hb <- tf %>% filter(tf %in% rows) %>%
  transmute(tf,
            `Activity\n` = NA,
            a_B = score_B, a_A = score_A, a_M = score_M, e_B = expr_B, e_A = expr_A,
            s_B = FDR_B < 0.05, s_A = FDR_A < 0.05, s_M = !is.na(FDR_M) & FDR_M < 0.05) %>%
  select(-`Activity\n`)
long <- bind_rows(
  hb %>% transmute(tf, col = paste0("Activity\n", lab_B), v = a_B, sig = s_B),
  hb %>% transmute(tf, col = paste0("Activity\n", lab_A), v = a_A, sig = s_A),
  hb %>% transmute(tf, col = "Activity\nmouse branch", v = a_M, sig = s_M),
  hb %>% transmute(tf, col = paste0("Expression\n", lab_B), v = e_B, sig = FALSE),
  hb %>% transmute(tf, col = paste0("Expression\n", lab_A), v = e_A, sig = FALSE)) %>%
  mutate(col = factor(col, levels = unique(col)),
         row = factor(ifelse(tf %in% names(flag), flag[tf], tf),
                      levels = rev(ifelse(rows %in% names(flag), flag[rows], rows))),
         txt = ifelse(is.na(v), "NA", paste0(sprintf("%.1f", v), ifelse(sig, "*", ""))),
         vc = pmax(pmin(v, 10), -10))
pB <- ggplot(long, aes(col, row, fill = vc)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = txt), size = 2.3) +
  geom_vline(xintercept = 3.5, colour = "grey30", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-10, 10), na.value = "grey90", name = "Score /\nt-statistic") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       caption = "* FDR < 0.05.  \u2020 Interpret with caution: ESR2 regulon unlikely relevant in macrophages;\nFOS is sensitive to tissue dissociation.") +
  base + theme(axis.line = element_blank(), axis.ticks = element_blank(),
               axis.text.x = element_text(size = 6.3, lineheight = 0.85),
               axis.text.y = element_text(size = 7, face = "italic"),
               legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
               plot.caption = element_text(size = 5.8, hjust = 0))

## ---------- 组合与保存 ----------
fig6 <- (pA | pB) + plot_layout(widths = c(1, 1.25)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 12))
w <- 180 / 25.4; h <- 95 / 25.4
ggsave("results/Fig6.pdf",  fig6, width = w, height = h)
ggsave("results/Fig6.png",  fig6, width = w, height = h, dpi = 300)
ggsave("results/Fig6.tiff", fig6, width = w, height = h, dpi = 300, compression = "lzw")
cat("\n完成：results/Fig6.pdf / .png / .tiff\n")
