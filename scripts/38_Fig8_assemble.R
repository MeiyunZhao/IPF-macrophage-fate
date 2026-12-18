## ============================================================
## 38_Fig8_assemble.R
## Fig 8：bulk 验证、生存、命运平衡与 MR
## A 诊断  B 肺功能  C KM（C4）  D Cox 森林图
## E 随机基因集  F KM（命运平衡）  G MR 火山图  H MR 森林图
## ============================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ggrepel); library(survival); library(pROC)
})
setwd("D:/lung_fibrosis_project")
bv <- readRDS("data/bulk_validation.rds")
base <- theme_classic(base_size = 7.5)
pal2 <- c(Control = "#9E9E9E", IPF = "#C0392B")
zs <- function(m, cols, sig) {                       # 与第 30 课相同：基因 z 分数后取平均
  g <- intersect(sig, rownames(m))
  colMeans(t(scale(t(m[g, cols, drop = FALSE]))), na.rm = TRUE)
}

## ---------- A：诊断 ----------
cat("== A 诊断 ==\n")
dg <- bv$diag
lab_coh <- c(GSE47460_GPL14550 = "GSE47460\n(GPL14550), lung", GSE47460_GPL6480 = "GSE47460\n(GPL6480), lung",
             GSE32537_GPL6244 = "GSE32537\nlung", GSE70866_GPL14550 = "GSE70866\nBAL")
auc_tab <- dg %>% group_by(cohort) %>% summarise(
  nI = sum(grp == "IPF"), nC = sum(grp == "Control"),
  auc = as.numeric(auc(roc(grp, score, levels = c("Control", "IPF"), direction = "<", quiet = TRUE))),
  p = wilcox.test(score[grp == "IPF"], score[grp == "Control"])$p.value,
  y = max(score), .groups = "drop")
print(auc_tab %>% mutate(auc = round(auc, 3), p = signif(p, 2)))
dg$cohort <- factor(dg$cohort, levels = names(lab_coh)); auc_tab$cohort <- factor(auc_tab$cohort, levels = names(lab_coh))
pA <- ggplot(dg, aes(grp, score, fill = grp)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 0.3, alpha = 0.4) +
  geom_text(data = auc_tab, aes(x = 1.5, y = y * 1.12, label = sprintf("AUC %.2f\nP = %.1e", auc, p)),
            inherit.aes = FALSE, size = 2, lineheight = 0.85) +
  facet_wrap(~ cohort, nrow = 1, labeller = as_labeller(lab_coh)) +
  scale_fill_manual(values = pal2, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = NULL, y = "C4 signature score") + base +
  theme(strip.background = element_blank(), strip.text = element_text(size = 6.3, lineheight = 0.85))

## ---------- B：肺功能（仅 IPF） ----------
cat("\n== B 肺功能 ==\n")
sev <- list()
for (k in c("GSE47460_GPL14550", "GSE32537_GPL6244")) {
  x <- bv$coh[[k]]; cat(k, "变量：", paste(names(x), collapse = ", "), "\n")
  ipf <- which(x$grp == "IPF"); s <- zs(x$m, colnames(x$m)[ipf], bv$sig)
  for (v in c("dlco", "fvc")) {
    vn <- grep(paste0("^", v), names(x), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(vn)) next
    d <- data.frame(cohort = sub("_.*", "", k), var = toupper(v), score = s, value = x[[vn]][ipf])
    ct <- cor.test(d$score, d$value, method = "spearman", exact = FALSE)
    cat(sprintf("  %s %s: rho = %.3f, P = %.2g, n = %d\n", k, v, ct$estimate, ct$p.value, sum(complete.cases(d))))
    d$lab <- sprintf("rho = %.2f\nP = %.1e", ct$estimate, ct$p.value)
    sev[[paste(k, v)]] <- d
  }
}
sv_df <- bind_rows(sev)
lab_b <- sv_df %>% group_by(cohort, var) %>% summarise(lab = dplyr::first(lab), .groups = "drop")
pB <- ggplot(sv_df, aes(score, value)) +
  geom_point(size = 0.5, alpha = 0.5, colour = "#C0392B") +
  geom_smooth(method = "lm", se = TRUE, colour = "black", linewidth = 0.4, formula = y ~ x) +
  geom_text(data = lab_b, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.2,
            size = 2, lineheight = 0.85, inherit.aes = FALSE) +
  facet_grid(var ~ cohort, scales = "free_y") +
  labs(x = "C4 signature score (IPF)", y = "% predicted") + base +
  theme(strip.background = element_blank(), strip.text = element_text(size = 6.5, face = "bold"))

## ---------- 生存工具 ----------
km_df <- function(fit) {
  st <- rep(names(fit$strata), fit$strata)
  d <- data.frame(time = fit$time, surv = fit$surv, grp = sub(".*=", "", st), cens = fit$n.censor)
  bind_rows(data.frame(time = 0, surv = 1, grp = unique(d$grp), cens = 0), d)
}
km_plot <- function(dat, grpvar, cols, title_p) {
  f <- survfit(as.formula(paste("Surv(time, status) ~", grpvar)), data = dat)
  d <- km_df(f)
  ggplot(d, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.5) +
    geom_point(data = subset(d, cens > 0), shape = 3, size = 0.8) +
    scale_colour_manual(values = cols) + scale_y_continuous(limits = c(0, 1)) +
    annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = 1, size = 2.3, label = title_p) +
    labs(x = "Months", y = "Survival probability", colour = NULL) + base +
    theme(legend.position = c(0.25, 0.18), legend.text = element_text(size = 6.3),
          legend.key.size = unit(0.3, "cm"), legend.background = element_blank())
}

## ---------- C：KM（C4 高/低） ----------
cat("\n== C/D 生存 ==\n")
sv <- bv$surv
lr1 <- survdiff(Surv(time, status) ~ high, data = sv)
lr2 <- survdiff(Surv(time, status) ~ high + strata(center), data = sv)
p_lr1 <- pchisq(lr1$chisq, 1, lower.tail = FALSE); p_lr2 <- pchisq(lr2$chisq, 1, lower.tail = FALSE)
cat(sprintf("log-rank：不分层 P = %.2g；按中心分层 P = %.2g\n", p_lr1, p_lr2))
pC <- km_plot(sv, "high", c(Low = "#3B6EA5", High = "#C0392B"),
              sprintf("C4 score (centre median)\nlog-rank P = %.1e", p_lr2))

## ---------- D：Cox 森林图 ----------
cx <- function(fm, d, lab) { s <- summary(coxph(fm, data = d))
data.frame(lab = lab, HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4],
           p = s$coefficients[1, 5], n = s$n, ev = s$nevent) }
sv$center <- tools::toTitleCase(tolower(sv$center))
fd <- bind_rows(
  lapply(unique(sv$center), function(c) cx(Surv(time, status) ~ score, sv[sv$center == c, ], c)),
  cx(Surv(time, status) ~ score + strata(center), sv, "Pooled (stratified)"),
  cx(Surv(time, status) ~ score + gap + strata(center), sv, "Pooled + GAP"))
print(fd %>% mutate(across(c(HR, lo, hi), ~ round(.x, 2)), p = signif(p, 2)))
fd$lab <- factor(fd$lab, levels = rev(fd$lab))
fd$txt <- sprintf("%.2f (%.2f-%.2f)", fd$HR, fd$lo, fd$hi)
pD <- ggplot(fd, aes(HR, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.4) +
  geom_point(aes(shape = grepl("Pooled", lab)), size = 1.8, colour = "#C0392B") +
  geom_text(aes(x = max(hi) * 1.05, label = txt), hjust = 0, size = 2.1) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
  scale_x_log10(limits = c(0.7, max(fd$hi) * 2.2)) +
  labs(x = "Hazard ratio per SD (log scale)", y = NULL) + base

## ---------- E：随机基因集 ----------
rh <- read.csv("results/bulk_random_signature_HR.csv")
obs <- fd$HR[fd$lab == "Pooled (stratified)"]
emp <- mean(rh$HR >= obs)
cat(sprintf("\n== E 随机 ==  中位 HR %.2f；95 百分位 %.2f；P<0.05 比例 %.1f%%；经验 P = %.3f\n",
            median(rh$HR), quantile(rh$HR, 0.95), 100 * mean(rh$p < 0.05), emp))
pE <- ggplot(rh, aes(HR)) +
  geom_histogram(bins = 40, fill = "grey75", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = obs, colour = "#C0392B", linewidth = 0.6) +
  annotate("text", x = obs, y = Inf, hjust = 1.05, vjust = 1.3, size = 2.2, colour = "#C0392B",
           label = sprintf("C4 HR %.2f\nempirical P = %.3f", obs, emp)) +
  labs(x = "Hazard ratio of 1,000 random 30-gene sets", y = "Count") + base

## ---------- F：命运平衡 KM ----------
fb <- read.csv("results/bulk_fate_balance_survival.csv")
cat("\n== F 命运平衡 == 分组：", paste(unique(fb$grp), collapse = " / "), "\n")
lrf <- survdiff(Surv(time, status) ~ grp + strata(center), data = fb)
p_lrf <- pchisq(lrf$chisq, 1, lower.tail = FALSE)
hf <- summary(coxph(Surv(time, status) ~ fate + strata(center), data = fb))$conf.int
cat(sprintf("log-rank P = %.2g；fate HR = %.2f (%.2f-%.2f)\n", p_lrf, hf[1, 1], hf[1, 3], hf[1, 4]))
gl <- sort(unique(fb$grp))
fcols <- setNames(c("#3B6EA5", "#C0392B")[seq_along(gl)], gl)
fcols <- setNames(ifelse(grepl("^Alveolar", gl), "#3B6EA5", "#C0392B"), gl)
pF <- km_plot(fb, "grp", fcols, sprintf("Fate balance (C4 - C0)\nlog-rank P = %.1e", p_lrf)) +
  theme(legend.position = c(0.75, 0.62))   # 图例移到右侧空白处，不压住曲线

## ---------- G：MR 火山图 ----------
mr <- read.csv("results/MR/MR_proteome_cisPQTL_IPF.csv")
mr$bonf_sig <- mr$bonf_sig %in% c(TRUE, "TRUE")
bonf <- 0.05 / nrow(mr)
key <- c("CHIT1", "CHI3L1", "SPP1", "MMP9", "CSF1", "IL1RN", "GPNMB", "TREM2", "LGALS3", "MMP12", "APOE")
mr$cat <- ifelse(mr$protein %in% key, "C4-related", "Other")
lab_g <- subset(mr, bonf_sig | protein %in% c("APOE", "CHIT1", "CHI3L1", "SPP1"))
lab_g$lab <- ifelse(lab_g$protein == "BRSK2", "BRSK2 (LD with MUC5B)", lab_g$protein)
pG <- ggplot(mr, aes(b, -log10(P))) +
  geom_point(data = subset(mr, cat == "Other"), colour = "grey80", size = 0.5) +
  geom_point(data = subset(mr, cat != "Other"), colour = "#C0392B", size = 1.2) +
  geom_hline(yintercept = -log10(bonf), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_text_repel(data = lab_g, aes(label = lab), size = 2.1, min.segment.length = 0, max.overlaps = 20) +
  labs(x = "MR estimate (log OR per SD)", y = expression(-log[10]~P),
       subtitle = sprintf("%d proteins -> IPF (FinnGen R13)", nrow(mr))) +
  base + theme(plot.subtitle = element_text(size = 6.3))

## ---------- H：MR 森林图（C4 相关蛋白） ----------
hk <- mr %>% filter(protein %in% key) %>% arrange(OR)
hk$protein <- factor(hk$protein, levels = hk$protein)
cat("\n== H MR 关键蛋白 ==\n"); print(hk %>% transmute(protein, OR = round(OR, 2), L = round(OR_L, 2),
                                                   U = round(OR_U, 2), P = signif(P, 2), FDR = signif(FDR, 2)))
pH <- ggplot(hk, aes(OR, protein)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = OR_L, xmax = OR_U), height = 0.2, linewidth = 0.4) +
  geom_point(size = 1.6, colour = "#C0392B") +
  scale_x_log10() + labs(x = "OR for IPF per SD (95% CI)", y = NULL) + base +
  theme(axis.text.y = element_text(face = "italic"))

## ---------- 组合与保存 ----------
fig8 <- pA / (pB | pC) / (pD | pE) / (pF | pG | pH) +
  plot_layout(heights = c(0.9, 1.1, 0.8, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
w <- 170 / 25.4; h <- 222 / 25.4   # JTM 通栏宽 170 mm，高度不超过 225 mm
ggsave("results/Fig8.pdf",  fig8, width = w, height = h)
ggsave("results/Fig8.png",  fig8, width = w, height = h, dpi = 300)
ggsave("results/Fig8.tiff", fig8, width = w, height = h, dpi = 300, compression = "lzw")
cat("\n完成：results/Fig8.pdf / .png / .tiff\n")