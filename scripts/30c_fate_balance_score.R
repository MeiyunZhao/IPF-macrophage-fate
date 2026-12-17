# ===== 第三十课 C：命运平衡评分（C4 − C0）的预后价值，以及在 GAP 之外的增量 =====
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(dplyr); library(survival) })
bv <- readRDS("data/bulk_validation.rds"); coh <- bv$coh
mk <- read.csv("results/human_cluster_markers_v4.csv")
top30 <- function(cl) mk %>% filter(cluster == cl) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 30) %>% pull(gene)
sets <- list(C4 = top30(4), C0 = top30(0), C2 = top30(2), C3 = top30(3), C7 = top30(7))
bal <- grep("^GSE70866", names(coh), value = TRUE)

# 每个中心的 IPF 样本内：各特征评分（标准化），命运平衡 = C4 − C0（再标准化）
sv <- bind_rows(lapply(bal, function(nm) { x <- coh[[nm]]
bind_rows(lapply(unique(x$cohort[x$grp %in% "IPF"]), function(cc) {
  idx <- which(x$grp %in% "IPF" & x$cohort == cc & !is.na(x$time) & !is.na(x$status))
  sc <- sapply(sets, function(g) { g <- intersect(g, rownames(x$m))
  as.numeric(scale(colMeans(t(scale(t(x$m[g, idx, drop = FALSE]))), na.rm = TRUE))) })
  data.frame(center = cc, time = x$time[idx] / 30.44, status = x$status[idx], gap = x$gap[idx], sc,
             fate = as.numeric(scale(sc[, "C4"] - sc[, "C0"])))
})) }))
cat(sprintf("样本 %d，死亡 %d；C4 与 C0 评分的相关性 r = %.2f\n", nrow(sv), sum(sv$status), cor(sv$C4, sv$C0)))

cat("\n=== 各评分的预后价值（合并、按中心分层；括号内为校正 GAP 后）===\n")
for (v in c("fate", "C4", "C0", "C2", "C3", "C7")) {
  a <- summary(coxph(as.formula(paste("Surv(time, status) ~", v, "+ strata(center)")), data = sv))
  b <- summary(coxph(as.formula(paste("Surv(time, status) ~", v, "+ gap + strata(center)")), data = sv))
  cat(sprintf("  %-5s HR = %.2f (%.2f–%.2f), P = %.2g | 校正 GAP: HR = %.2f, P = %.2g | C-index = %.3f\n", v,
              a$conf.int[1, 1], a$conf.int[1, 3], a$conf.int[1, 4], a$coefficients[1, 5],
              b$conf.int[1, 1], b$coefficients[1, 5], a$concordance[1]))
}
cat("\n各中心分别（命运平衡评分）:\n")
for (cc in unique(sv$center)) { f <- summary(coxph(Surv(time, status) ~ fate, data = sv[sv$center == cc, ]))
cat(sprintf("  %-9s HR = %.2f (%.2f–%.2f), P = %.2g\n", cc, f$conf.int[1, 1], f$conf.int[1, 3], f$conf.int[1, 4], f$coefficients[1, 5])) }

cat("\n=== 在 GAP 分期之外的增量价值（似然比检验）===\n")
m0 <- coxph(Surv(time, status) ~ gap + strata(center), data = sv)
for (v in c("fate", "C4")) {
  m1 <- coxph(as.formula(paste("Surv(time, status) ~ gap +", v, "+ strata(center)")), data = sv)
  cat(sprintf("  GAP → GAP + %-4s: C-index %.3f → %.3f | 似然比检验 P = %.2g\n", v,
              summary(m0)$concordance[1], summary(m1)$concordance[1], anova(m0, m1)$`P(>|Chi|)`[2]))
}

# 按中心分别在中位数处切分：fate (C4 − C0) 高于本中心中位数 = Non-alveolar-skewed
sv <- sv %>% group_by(center) %>%
  mutate(grp = factor(ifelse(fate > median(fate), "Non-alveolar-skewed", "Alveolar-skewed"),
                      levels = c("Alveolar-skewed", "Non-alveolar-skewed"))) %>% ungroup()
lr <- survdiff(Surv(time, status) ~ grp + strata(center), data = sv)
png("results/88_fate_balance_KM.png", width = 1100, height = 900, res = 170)
plot(survfit(Surv(time, status) ~ grp, data = sv), col = c("#2471A3", "#C0392B"), lwd = 2.5,
     xlab = "Months", ylab = "Survival", main = sprintf("Macrophage fate balance (C4 − C0) in IPF BAL\nstratified log-rank P = %.1e",
                                                        1 - pchisq(lr$chisq, 1)))
legend("topright", c("Alveolar-skewed (low C4 − C0)", "Non-alveolar-skewed (high C4 − C0)"),
       col = c("#2471A3", "#C0392B"), lwd = 2.5, bty = "n")
dev.off()
write.csv(sv, "results/bulk_fate_balance_survival.csv", row.names = FALSE)
cat("\n===== 第三十课 C 完成 =====\n")
