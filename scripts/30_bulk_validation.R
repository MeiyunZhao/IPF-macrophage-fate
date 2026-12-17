# ===== 第三十课：C4 特征在 bulk 队列中的验证（诊断 / 严重程度 / 生存）=====
rm(list = ls()); gc()
# Run from the project root (folder containing data/ and results/)
suppressPackageStartupMessages({ library(Biobase); library(GEOquery); library(dplyr); library(ggplot2)
  library(pROC); library(survival) })
set.seed(42)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))

# --- C4 特征：前 30 个 marker（与第 24 课相同）---
mk  <- read.csv("results/human_cluster_markers_v4.csv")
sig <- mk %>% filter(cluster == 4) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 30) %>% pull(gene)
cat("C4 特征基因（30 个）:", paste(sig, collapse = ", "), "\n")

# 探针 → 基因：去掉无注释的探针；多个探针对应同一基因时，保留平均表达最高的那个
collapse <- function(mat, sym) {
  sym <- trimws(sub(" ///.*", "", as.character(sym)))
  ok <- !is.na(sym) & sym != "" & sym != "---"
  mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
  o <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[o, , drop = FALSE]; sym <- sym[o]
  m <- mat[!duplicated(sym), , drop = FALSE]; rownames(m) <- sym[!duplicated(sym)]; m
}
# 评分：每个基因在指定样本中标准化，再取平均
score_sig <- function(m, cols) {
  g <- intersect(sig, rownames(m))
  z <- t(scale(t(m[g, cols, drop = FALSE])))
  list(score = colMeans(z, na.rm = TRUE), n = length(g))
}
coh <- list()

# ---------------------------------------------------------------
cat("\n[1/5] GSE47460（肺组织，两个平台）\n")
es1 <- readRDS("data/bulk/GSE47460_eset.rds")
for (e in es1) {
  stopifnot("GENE_SYMBOL" %in% colnames(fData(e)))
  pd <- pData(e)
  grp <- ifelse(pd[["disease state:ch1"]] == "Control", "Control",
                ifelse(pd[["ild subtype:ch1"]] %in% "2-UIP/IPF", "IPF", NA))
  coh[[paste0("GSE47460_", annotation(e))]] <- list(
    m = collapse(exprs(e), fData(e)$GENE_SYMBOL), grp = grp, tissue = "Lung",
    dlco = num(pd[["%predicted dlco:ch1"]]), fvc = num(pd[["%predicted fvc (pre-bd):ch1"]]))
}

cat("[2/5] GSE32537（肺组织，HuGene 1.0 ST）\n")
e <- readRDS("data/bulk/GSE32537_eset.rds")[[1]]
ok32 <- tryCatch({
  if (!requireNamespace("hugene10sttranscriptcluster.db", quietly = TRUE))
    BiocManager::install("hugene10sttranscriptcluster.db", update = FALSE, ask = FALSE)
  sym <- AnnotationDbi::mapIds(hugene10sttranscriptcluster.db::hugene10sttranscriptcluster.db,
                               keys = rownames(e), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  cat(sprintf("  探针注释成功率: %.1f%%\n", 100 * mean(!is.na(sym))))
  pd <- pData(e)
  coh[["GSE32537_GPL6244"]] <- list(
    m = collapse(exprs(e), sym), tissue = "Lung",
    grp = ifelse(pd[["final diagnosis:ch1"]] == "IPF/UIP", "IPF", ifelse(pd[["final diagnosis:ch1"]] == "control", "Control", NA)),
    dlco = num(pd[["dlco % predicted:ch1"]]), fvc = num(pd[["fvc pre-bronchodilator % predicted:ch1"]]),
    sgrq = num(pd[["st. george's total score:ch1"]]))
  TRUE }, error = function(err) { cat("  ✗ GSE32537 注释失败，本次跳过:", conditionMessage(err), "\n"); FALSE })

cat("[3/5] GSE70866（肺泡灌洗液细胞，两个平台，用 GPL14550 注释）\n")
ann <- Table(getGEO(filename = "data/bulk/GPL14550.soft.gz"))[, c("ID", "GENE_SYMBOL")]
for (e in readRDS("data/bulk/GSE70866_eset.rds")) {
  sym <- ann$GENE_SYMBOL[match(rownames(e), ann$ID)]
  cat(sprintf("  %s: 探针 ID 能对应上 GPL14550 注释的比例 %.1f%%\n", annotation(e), 100 * mean(!is.na(sym) & sym != "")))
  pd <- pData(e)
  coh[[paste0("GSE70866_", annotation(e))]] <- list(
    m = collapse(exprs(e), sym), tissue = "BAL",
    grp = ifelse(pd[["diagnosis:ch1"]] == "IPF", "IPF", ifelse(pd[["diagnosis:ch1"]] == "healthy donor", "Control", NA)),
    status = num(pd[["survival status, 0 = censored, 1 = death:ch1"]]), time = num(pd[["time to death (days):ch1"]]),
    cohort = pd[["cohort:ch1"]], gap = num(pd[["gap:ch1"]]))
}
for (nm in names(coh)) cat(sprintf("  %-22s 基因 %5d | 特征基因找到 %d/30 | IPF %d，对照 %d\n", nm, nrow(coh[[nm]]$m),
                                   sum(sig %in% rownames(coh[[nm]]$m)), sum(coh[[nm]]$grp == "IPF", na.rm = TRUE),
                                   sum(coh[[nm]]$grp == "Control", na.rm = TRUE)))

# ---------------------------------------------------------------
cat("\n[4/5] 诊断：IPF vs 对照\n")
diag <- list(); rocs <- list()
for (nm in names(coh)) {
  x <- coh[[nm]]; cols <- which(x$grp %in% c("IPF", "Control"))
  if (sum(x$grp == "Control", na.rm = TRUE) < 5) next
  s <- score_sig(x$m, colnames(x$m)[cols])
  d <- data.frame(cohort = nm, tissue = x$tissue, grp = factor(x$grp[cols], levels = c("Control", "IPF")), score = s$score)
  r <- roc(d$grp, d$score, levels = c("Control", "IPF"), direction = "<", quiet = TRUE); ci <- ci.auc(r)
  rocs[[nm]] <- r
  diag[[nm]] <- d
  cat(sprintf("  %-22s IPF %3d vs 对照 %3d | 中位数 %.2f vs %.2f | Wilcoxon P = %.2g | AUC = %.3f (95%% CI %.3f–%.3f)\n",
              nm, sum(d$grp == "IPF"), sum(d$grp == "Control"), median(d$score[d$grp == "IPF"]),
              median(d$score[d$grp == "Control"]), wilcox.test(score ~ grp, d)$p.value, ci[2], ci[1], ci[3]))
}
dd <- bind_rows(diag)
lab <- dd %>% group_by(cohort) %>% summarise(y = max(score), .groups = "drop") %>%
  mutate(auc = sapply(cohort, function(k) sprintf("AUC = %.2f", auc(rocs[[k]]))))
p82 <- ggplot(dd, aes(grp, score, fill = grp)) + geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.5) + facet_wrap(~ cohort, nrow = 1, scales = "free_y") +
  geom_text(data = lab, aes(x = 1.5, y = y * 1.08, label = auc), inherit.aes = FALSE, size = 3.2) +
  scale_fill_manual(values = c(Control = "#2ECC71", IPF = "#E74C3C")) +
  labs(x = NULL, y = "C4 signature score", title = "C4 signature in bulk IPF cohorts") +
  theme_bw(base_size = 10) + theme(legend.position = "none")
ggsave("results/82_bulk_C4_score_diagnosis.png", p82, width = 12, height = 4.5, dpi = 200)

cat("\n  严重程度（只看 IPF，Spearman 相关）:\n")
sev <- list()
for (nm in names(coh)) {
  x <- coh[[nm]]; ipf <- which(x$grp == "IPF")
  for (v in intersect(c("dlco", "fvc", "sgrq"), names(x))) {
    s <- score_sig(x$m, colnames(x$m)[ipf])$score; y <- x[[v]][ipf]; ok <- !is.na(y)
    if (sum(ok) < 15) next
    ct <- cor.test(s[ok], y[ok], method = "spearman", exact = FALSE)
    cat(sprintf("    %-22s C4 vs %-5s n = %3d | rho = %+.3f | P = %.2g\n", nm, toupper(v), sum(ok), ct$estimate, ct$p.value))
    sev[[paste(nm, v)]] <- data.frame(cohort = nm, var = toupper(v), score = s[ok], value = y[ok])
  }
}
p84 <- ggplot(bind_rows(sev), aes(score, value)) + geom_point(size = 0.8, alpha = 0.6) +
  geom_smooth(method = "lm", colour = "#C0392B") + facet_wrap(cohort ~ var, scales = "free") +
  labs(x = "C4 signature score (IPF only)", y = "Clinical value", title = "C4 signature vs disease severity in IPF") +
  theme_bw(base_size = 9)
ggsave("results/84_bulk_C4_vs_severity.png", p84, width = 11, height = 7, dpi = 200)

# ---------------------------------------------------------------
cat("\n[5/5] 生存（GSE70866 肺泡灌洗液，IPF）\n")
sv <- bind_rows(lapply(grep("^GSE70866", names(coh), value = TRUE), function(nm) {
  x <- coh[[nm]]
  bind_rows(lapply(unique(x$cohort[x$grp %in% "IPF"]), function(cc) {
    idx <- which(x$grp %in% "IPF" & x$cohort == cc)
    s <- score_sig(x$m, colnames(x$m)[idx])$score             # 在每个中心内部标准化
    data.frame(center = cc, score = as.numeric(scale(s)), time = x$time[idx] / 30.44,
               status = x$status[idx], gap = x$gap[idx])
  }))
})) %>% filter(!is.na(time), !is.na(status))
sv <- sv %>% group_by(center) %>% mutate(high = factor(ifelse(score > median(score), "High", "Low"), levels = c("Low", "High"))) %>% ungroup()
cat("  各中心样本数和死亡数:\n"); print(sv %>% group_by(center) %>% summarise(n = n(), deaths = sum(status)))
for (cc in unique(sv$center)) {
  f <- summary(coxph(Surv(time, status) ~ score, data = sv[sv$center == cc, ]))
  cat(sprintf("  %-9s C4 评分每增加 1 SD：HR = %.2f (95%% CI %.2f–%.2f)，P = %.2g\n",
              cc, f$conf.int[1, 1], f$conf.int[1, 3], f$conf.int[1, 4], f$coefficients[1, 5]))
}
f1 <- summary(coxph(Surv(time, status) ~ score + strata(center), data = sv))
f2 <- summary(coxph(Surv(time, status) ~ score + gap + strata(center), data = sv))
lr <- survdiff(Surv(time, status) ~ high + strata(center), data = sv)
p_lr <- 1 - pchisq(lr$chisq, df = 1)
cat(sprintf("  合并（按中心分层）：HR = %.2f (%.2f–%.2f)，P = %.2g\n", f1$conf.int[1, 1], f1$conf.int[1, 3], f1$conf.int[1, 4], f1$coefficients[1, 5]))
cat(sprintf("  合并 + 校正 GAP 分期：HR = %.2f (%.2f–%.2f)，P = %.2g（n = %d）\n",
            f2$conf.int[1, 1], f2$conf.int[1, 3], f2$conf.int[1, 4], f2$coefficients[1, 5], f2$n))
cat(sprintf("  高 vs 低（各中心内按中位数分组）分层 log-rank P = %.2g\n", p_lr))

png("results/85_bulk_C4_survival_KM.png", width = 1800, height = 650, res = 170)
par(mfrow = c(1, length(unique(sv$center)) + 1), mar = c(4.5, 4.5, 3, 1))
for (cc in c(sort(unique(sv$center)), "Pooled")) {
  d <- if (cc == "Pooled") sv else sv[sv$center == cc, ]
  fit <- survfit(Surv(time, status) ~ high, data = d)
  plot(fit, col = c("#2471A3", "#C0392B"), lwd = 2, xlab = "Months", ylab = "Survival", main = cc)
  legend("bottomleft", c("C4 low", "C4 high"), col = c("#2471A3", "#C0392B"), lwd = 2, bty = "n")
}
dev.off()

saveRDS(list(coh = coh, sig = sig, diag = dd, surv = sv), "data/bulk_validation.rds")
cat("\n===== 第三十课完成 =====\n")
