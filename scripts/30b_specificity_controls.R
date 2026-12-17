# ===== 第三十课 B：C4 特征预后价值的特异性对照 =====
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(dplyr); library(survival); library(pROC); library(ggplot2) })
set.seed(42)
bv <- readRDS("data/bulk_validation.rds"); coh <- bv$coh
mk <- read.csv("results/human_cluster_markers_v4.csv")
top30 <- function(cl) mk %>% filter(cluster == cl) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 30) %>% pull(gene)
sets <- list(C4_CHIT1 = top30(4), C0_Alveolar = top30(0), C1_RETN_APOE = top30(1), C2_CCL2 = top30(2),
             C3_FOLR2 = top30(3), C7_cMono = top30(7), C9_Prolif = top30(9))
bal <- grep("^GSE70866", names(coh), value = TRUE)

# 生存数据：在每个中心的 IPF 样本内部打分并标准化
sv_for <- function(genes) bind_rows(lapply(bal, function(nm) { x <- coh[[nm]]
bind_rows(lapply(unique(x$cohort[x$grp %in% "IPF"]), function(cc) {
  idx <- which(x$grp %in% "IPF" & x$cohort == cc & !is.na(x$time) & !is.na(x$status))
  g <- intersect(genes, rownames(x$m))
  s <- colMeans(t(scale(t(x$m[g, idx, drop = FALSE]))), na.rm = TRUE)
  data.frame(center = cc, score = as.numeric(scale(s)), time = x$time[idx], status = x$status[idx], gap = x$gap[idx])
})) }))
cox_hr <- function(genes, adj = FALSE) {
  d <- sv_for(genes)
  f <- summary(if (adj) coxph(Surv(time, status) ~ score + gap + strata(center), data = d)
               else coxph(Surv(time, status) ~ score + strata(center), data = d))
  c(HR = f$conf.int[1, 1], lo = f$conf.int[1, 3], hi = f$conf.int[1, 4], p = f$coefficients[1, 5])
}
diag_auc <- function(genes, nm) { x <- coh[[nm]]; cols <- which(x$grp %in% c("IPF", "Control"))
g <- intersect(genes, rownames(x$m)); s <- colMeans(t(scale(t(x$m[g, cols, drop = FALSE]))), na.rm = TRUE)
as.numeric(auc(roc(factor(x$grp[cols], levels = c("Control", "IPF")), s, direction = "<", quiet = TRUE))) }
diag_coh <- names(coh)[sapply(coh, function(x) sum(x$grp == "Control", na.rm = TRUE) >= 5)]

# --- 1. 各亚群特征的比较 ---
res <- bind_rows(lapply(names(sets), function(s) {
  a <- cox_hr(sets[[s]]); b <- cox_hr(sets[[s]], adj = TRUE)
  data.frame(signature = s, HR = a["HR"], lo = a["lo"], hi = a["hi"], P = a["p"], HR_adjGAP = b["HR"], P_adjGAP = b["p"],
             t(sapply(diag_coh, function(nm) round(diag_auc(sets[[s]], nm), 2))), check.names = FALSE)
}))
cat("=== 各亚群特征：生存（合并、按中心分层）与诊断 AUC ===\n")
print(res %>% mutate(across(c(HR, lo, hi, HR_adjGAP), ~ round(.x, 2)), across(c(P, P_adjGAP), ~ signif(.x, 2))), row.names = FALSE)
write.csv(res, "results/bulk_signature_specificity.csv", row.names = FALSE)

# --- 2. 1000 组随机 30 基因 ---
universe <- Reduce(intersect, lapply(bal, function(nm) rownames(coh[[nm]]$m)))
cat(sprintf("\n随机基因组：从 %d 个灌洗液数据共有基因中，每组随机抽 30 个，重复 1000 次（约 1–3 分钟）...\n", length(universe)))
rnd <- t(sapply(1:1000, function(i) cox_hr(sample(universe, 30))))
hr_c4 <- res$HR[res$signature == "C4_CHIT1"]
cat(sprintf("C4 的 HR = %.2f；随机基因组 HR 的中位数 = %.2f，95%% 分位数 = %.2f\n", hr_c4, median(rnd[, "HR"]), quantile(rnd[, "HR"], 0.95)))
cat(sprintf("随机基因组中 HR ≥ C4 的比例（经验 P 值）= %.3f\n", mean(rnd[, "HR"] >= hr_c4)))
cat(sprintf("随机基因组中 P < 0.05 的比例 = %.1f%%\n", 100 * mean(rnd[, "p"] < 0.05)))
write.csv(rnd, "results/bulk_random_signature_HR.csv", row.names = FALSE)

# --- 作图（图 86、87）---
p86 <- ggplot(res, aes(x = HR, y = reorder(signature, HR))) + geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2) + geom_point(aes(colour = signature == "C4_CHIT1"), size = 3) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey40"), guide = "none") +
  labs(x = "Hazard ratio per SD (pooled, stratified by centre)", y = NULL,
       title = "Prognostic value of macrophage subtype signatures in IPF BAL") + theme_classic(base_size = 11)
ggsave("results/86_bulk_signature_forest.png", p86, width = 7.5, height = 4.5, dpi = 200)
p87 <- ggplot(data.frame(HR = rnd[, "HR"]), aes(HR)) + geom_histogram(bins = 40, fill = "grey70", colour = "white") +
  geom_vline(xintercept = hr_c4, colour = "#C0392B", linewidth = 1) +
  annotate("text", x = hr_c4, y = Inf, label = sprintf("C4 (HR = %.2f)", hr_c4), vjust = 2, hjust = 1.05, colour = "#C0392B") +
  labs(x = "Hazard ratio of random 30-gene signatures", y = "Count", title = "C4 vs 1,000 random signatures") +
  theme_classic(base_size = 11)
ggsave("results/87_bulk_random_signatures.png", p87, width = 7, height = 4.5, dpi = 200)
cat("\n===== 第三十课 B 完成 =====\n")
