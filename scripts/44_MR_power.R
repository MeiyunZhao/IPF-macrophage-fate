# =============================================================
# 44_MR_power.R
# MR 功效分析：我们的阴性结果到底能排除多大的效应？
#
# 思路：不假设 R²（那要猜参数，审稿人难核对），
#       直接用 MR 结果里已有的标准误 se 来算。
#   最小可检测效应  b_min = (z_alpha + z_power) * se
#   对给定效应的功效 power = P(|Z| > z_alpha | 真实效应 = b)
# =============================================================

setwd("D:/lung_fibrosis_project")

## ---------- 1. 读入 MR 结果 ----------
d <- read.csv("results/MR/MR_proteome_cisPQTL_IPF.csv", stringsAsFactors = FALSE)
cat("读入", nrow(d), "个蛋白的 MR 结果\n\n")

## ---------- 2. 参数 ----------
n_test  <- nrow(d)            # 检验的蛋白数，Bonferroni 的分母
alpha_n <- 0.05               # 名义显著性水平
alpha_b <- 0.05 / n_test      # Bonferroni 校正后
power_t <- 0.80               # 目标把握度

z_pow <- qnorm(power_t)           # 0.842
z_n   <- qnorm(1 - alpha_n / 2)   # 1.960
z_b   <- qnorm(1 - alpha_b / 2)   # 约 4.19

cat("名义水平      alpha =", alpha_n,          "  z =", round(z_n, 3), "\n")
cat("Bonferroni  alpha =", signif(alpha_b, 3), "  z =", round(z_b, 3), "\n")
cat("目标把握度         =", power_t,           "  z =", round(z_pow, 3), "\n\n")

## ---------- 3. 自查：se 能否重现文件里记录的置信区间 ----------
chk <- max(abs(exp(d$b - 1.96 * d$se) - d$OR_L),
           abs(exp(d$b + 1.96 * d$se) - d$OR_U))
cat("自查：用 b 和 se 重算 95%CI，与文件记录的最大偏差 =", signif(chk, 3), "\n")
if (chk > 0.01) cat("  !! 偏差偏大，请告诉我\n") else cat("  通过\n\n")

## ---------- 4. 最小可检测效应 ----------
d$MDE_OR_nom  <- exp((z_n + z_pow) * d$se)
d$MDE_OR_bonf <- exp((z_b + z_pow) * d$se)

## ---------- 5. 对给定效应量达到的功效 ----------
pow_fun <- function(b, se, alpha) {
  z <- qnorm(1 - alpha / 2)
  pnorm(abs(b) / se - z) + pnorm(-abs(b) / se - z)
}
for (orv in c(1.10, 1.20, 1.50)) {
  tag <- paste0("OR", round(orv * 100))
  d[[paste0("power_", tag, "_nom")]]  <- pow_fun(log(orv), d$se, alpha_n)
  d[[paste0("power_", tag, "_bonf")]] <- pow_fun(log(orv), d$se, alpha_b)
}

## ---------- 6. 全筛查的总体功效 ----------
cat("==== 全部", n_test, "个蛋白的总体情况 ====\n")
cat("se 中位数                        :", round(median(d$se), 4), "\n")
cat("名义水平下 80% 把握可检测的 OR   :", round(median(d$MDE_OR_nom), 3),
    " (四分位", round(quantile(d$MDE_OR_nom, .25), 3), "-",
    round(quantile(d$MDE_OR_nom, .75), 3), ")\n")
cat("Bonferroni 下 80% 把握可检测的 OR:", round(median(d$MDE_OR_bonf), 3),
    " (四分位", round(quantile(d$MDE_OR_bonf, .25), 3), "-",
    round(quantile(d$MDE_OR_bonf, .75), 3), ")\n")
cat("对 OR=1.2 有 80%+ 把握的蛋白数   :",
    sum(d$power_OR120_bonf >= 0.8), "/", n_test, "\n")
cat("对 OR=1.5 有 80%+ 把握的蛋白数   :",
    sum(d$power_OR150_bonf >= 0.8), "/", n_test, "\n\n")

## ---------- 7. C4 相关蛋白逐个看 ----------
key <- c("CHIT1", "CHI3L1", "SPP1", "APOE")
sel <- d[d$protein %in% key | d$group == "C4 marker", ]
sel <- sel[order(match(sel$protein, key), sel$P), ]

out <- data.frame(
  protein       = sel$protein,
  group         = sel$group,
  n_snp         = sel$n_snp,
  F_min         = sel$F_min,
  OR            = round(sel$OR, 3),
  CI95          = paste0(round(sel$OR_L, 3), "-", round(sel$OR_U, 3)),
  P             = signif(sel$P, 3),
  MDE_OR_nom    = round(sel$MDE_OR_nom, 3),
  MDE_OR_bonf   = round(sel$MDE_OR_bonf, 3),
  pw_OR120_bonf = round(sel$power_OR120_bonf, 3),
  pw_OR150_bonf = round(sel$power_OR150_bonf, 3),
  stringsAsFactors = FALSE
)
cat("==== C4 相关蛋白 ====\n")
print(out, row.names = FALSE)

## ---------- 8. 保存 ----------
keep <- c("protein", "group", "n_snp", "F_min", "b", "se",
          "OR", "OR_L", "OR_U", "P", "FDR",
          "MDE_OR_nom", "MDE_OR_bonf",
          "power_OR110_nom", "power_OR110_bonf",
          "power_OR120_nom", "power_OR120_bonf",
          "power_OR150_nom", "power_OR150_bonf")
write.csv(d[, keep], "results/MR/MR_power_analysis.csv", row.names = FALSE)
cat("\n已保存: results/MR/MR_power_analysis.csv\n")