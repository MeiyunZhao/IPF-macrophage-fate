# =====================================================================
# 第四十二课：分化平衡评分（C4 − C0）的稳健性分析
# A. Bootstrap 乐观度校正  B. 留一中心验证  C. 肺组织队列中的预设检验
# =====================================================================
suppressPackageStartupMessages(library(survival))
setwd("D:/lung_fibrosis_project")
set.seed(2026)

# ---------------------------------------------------------------------
# 0. 读入生存数据
# ---------------------------------------------------------------------
sv <- read.csv("results/bulk_fate_balance_survival.csv")
sv <- sv[complete.cases(sv[, c("time", "status", "gap", "fate", "C4")]), ]
sv$center <- factor(sv$center)
cat("生存分析样本：", nrow(sv), "例，死亡", sum(sv$status), "例\n")

cidx <- function(fit, data) {
  b <- coef(fit)
  data$lp <- as.numeric(as.matrix(data[, names(b), drop = FALSE]) %*% b)   # 风险分数 = 系数 × 变量
  concordance(Surv(time, status) ~ lp + strata(center), data = data, reverse = TRUE)$concordance
}
f_gap  <- Surv(time, status) ~ gap + strata(center)
f_c4   <- Surv(time, status) ~ gap + C4 + strata(center)
f_fate <- Surv(time, status) ~ gap + fate + strata(center)

# ---------------------------------------------------------------------
# A. Bootstrap 乐观度校正（500 次，按中心分层抽样）
# ---------------------------------------------------------------------
cat("\n=== A. Bootstrap 乐观度校正（500 次）===\n")
boot_c <- function(form, B = 500) {
  fit0 <- coxph(form, data = sv)
  app  <- cidx(fit0, sv)
  opt  <- replicate(B, {
    idx <- unlist(lapply(split(seq_len(nrow(sv)), sv$center),
                         function(i) sample(i, length(i), replace = TRUE)))
    d <- sv[idx, ]
    f <- coxph(form, data = d)
    cidx(f, d) - cidx(f, sv)
  })
  c(apparent = app, optimism = mean(opt), corrected = app - mean(opt))
}
resA <- rbind(GAP = boot_c(f_gap), `GAP + C4` = boot_c(f_c4), `GAP + fate` = boot_c(f_fate))
print(round(resA, 3))

# ---------------------------------------------------------------------
# B. 留一中心验证：两个中心拟合，第三个中心检验
# ---------------------------------------------------------------------
cat("\n=== B. 留一中心验证 ===\n")
resB <- do.call(rbind, lapply(levels(sv$center), function(k) {
  tr <- sv[sv$center != k, ]; te <- sv[sv$center == k, ]
  b_gap  <- coef(coxph(f_gap,  data = tr))
  b_fate <- coef(coxph(f_fate, data = tr))
  te$lp_gap  <- b_gap["gap"] * te$gap
  te$lp_fate <- b_fate["gap"] * te$gap + b_fate["fate"] * te$fate
  c_gap  <- concordance(Surv(time, status) ~ lp_gap,  data = te, reverse = TRUE)$concordance
  c_fate <- concordance(Surv(time, status) ~ lp_fate, data = te, reverse = TRUE)$concordance
  hr <- summary(coxph(Surv(time, status) ~ fate, data = te))$conf.int
  data.frame(held_out = k, n = nrow(te), deaths = sum(te$status),
             C_GAP = round(c_gap, 3), C_GAP_fate = round(c_fate, 3),
             delta_C = round(c_fate - c_gap, 3),
             HR_fate = sprintf("%.2f (%.2f-%.2f)", hr[1], hr[3], hr[4]))
}))
print(resB, row.names = FALSE)

# ---------------------------------------------------------------------
# C. 肺组织队列：分化平衡评分与 DLCO / FVC（预先设定）
# ---------------------------------------------------------------------
cat("\n=== C. 肺组织队列中的预设检验 ===\n")
bv <- readRDS("data/bulk_validation.rds")
mk <- read.csv("results/human_cluster_markers_v4.csv")
top30 <- function(cl) {
  x <- mk[mk$cluster %in% c(cl, as.character(cl)) & mk$p_val_adj < 0.05 & mk$avg_log2FC > 0, ]
  head(x$gene[order(-x$avg_log2FC)], 30)
}
sig4 <- top30(4); sig0 <- top30(0)
cat("自查：按同一规则重建的 C4 特征与原特征一致？", setequal(sig4, bv$sig), "\n")
cat("C0 特征（30 个基因）：", paste(sig0, collapse = ", "), "\n")

score_ipf <- function(m, genes, cols) {
  g <- intersect(genes, rownames(m))
  z <- t(scale(t(m[g, cols, drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}
resC <- list()
for (k in names(bv$coh)) {
  x <- bv$coh[[k]]
  if (is.null(x$dlco) && is.null(x$fvc)) next
  ipf <- which(x$grp == "IPF")
  s4 <- score_ipf(x$m, bv$sig, ipf); s0 <- score_ipf(x$m, sig0, ipf)
  fate <- as.numeric(scale(s4 - s0))
  for (v in c("dlco", "fvc")) {
    y <- x[[v]]; if (is.null(y)) next
    y <- as.numeric(y[ipf]); ok <- !is.na(y); if (sum(ok) < 20) next
    c4 <- cor.test(s4[ok], y[ok], method = "spearman", exact = FALSE)
    cf <- cor.test(fate[ok], y[ok], method = "spearman", exact = FALSE)
    resC[[length(resC) + 1]] <- data.frame(cohort = k, outcome = toupper(v), n = sum(ok),
                                           rho_C4 = round(c4$estimate, 3), P_C4 = signif(c4$p.value, 2),
                                           rho_fate = round(cf$estimate, 3), P_fate = signif(cf$p.value, 2))
  }
}
resC <- do.call(rbind, resC); print(resC, row.names = FALSE)

write.csv(as.data.frame(resA), "results/fate_robustness_bootstrap.csv")
write.csv(resB, "results/fate_robustness_LOCO.csv", row.names = FALSE)
write.csv(resC, "results/fate_robustness_lung_function.csv", row.names = FALSE)
cat("\n===== 第四十二课完成 =====\n")