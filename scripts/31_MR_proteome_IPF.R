## ============================================================
## 31_MR_proteome_IPF.R
## 全蛋白组顺式 pQTL 孟德尔随机化：血浆蛋白 → IPF
## 暴露：UKB-PPP 发现队列显著 pQTL（Sun et al. 2023 Nature, ST9），仅 cis
## 结局：FinnGen R13 IPF（2,992 病例 / 493,830 对照），两样本无重叠
## 预计耗时：5–10 分钟（主要花在读取 FinnGen 文件）
## ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel)
})
if (!requireNamespace("R.utils", quietly = TRUE)) install.packages("R.utils")  # fread 读 .gz 需要

proj    <- "."
mr_dir  <- file.path(proj, "data", "mr")
out_dir <- file.path(proj, "results", "MR")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
xl_file <- file.path(mr_dir, "41586_2023_6592_MOESM3_ESM.xlsx")
fg_file <- file.path(mr_dir, "finngen_R13_IPF.gz")

## ---------- [1/6] 读取暴露数据 ST9 ----------
cat("\n[1/6] 读取 UKB-PPP ST9 ...\n")
raw <- as.data.frame(readxl::read_excel(xl_file, sheet = "ST9",
                                        col_names = FALSE, col_types = "text"))
hdr <- which(grepl("^Variant ID", raw[[1]]))[1]           # 自动找到列名所在行
nm  <- as.character(unlist(raw[hdr, ]))
dat <- raw[(hdr + 1):nrow(raw), ]; names(dat) <- nm
dat <- dat[!is.na(dat[[1]]), ]
pick <- function(p) { i <- grep(p, nm, fixed = TRUE)
if (!length(i)) stop("ST9 中找不到列: ", p); i[1] }

al <- strsplit(dat[[1]], ":", fixed = TRUE)               # CHR:POS(hg37):A0:A1:imp:v1
ex <- data.table(
  protein  = dat[[pick("Assay Target")]],
  chr      = sub("^X$", "23", dat[[which(nm == "CHROM")]]),
  pos      = as.integer(as.numeric(dat[[pick("GENPOS (hg38)")]])),
  A0       = toupper(sapply(al, `[`, 3)),
  A1       = toupper(sapply(al, `[`, 4)),              # 效应等位基因
  rsid     = dat[[pick("rsID")]],
  eaf_exp  = as.numeric(dat[[pick("A1FREQ (discovery)")]]),
  b_exp    = as.numeric(dat[[pick("BETA (discovery")]]),
  se_exp   = as.numeric(dat[[pick("SE (discovery)")]]),
  lp_exp   = as.numeric(dat[[pick("log10(p) (discovery)")]]),
  cistrans = dat[[pick("cis/trans")]],
  mhc      = dat[[which(nm == "MHC")]])
cat("  ST9 总 pQTL 数:", nrow(ex), "；涉及蛋白:", uniqueN(ex$protein), "\n")

ex <- ex[cistrans == "cis" & (is.na(mhc) | mhc != "1") &
           !is.na(pos) & !is.na(b_exp) & !is.na(se_exp)]
ex[, F_stat := (b_exp / se_exp)^2]
cat("  cis-pQTL（已排除 MHC）:", nrow(ex), "；涉及蛋白:", uniqueN(ex$protein), "\n")
cat("  F 统计量: 最小", round(min(ex$F_stat)), "，中位数", round(median(ex$F_stat)), "\n")

## ---------- [2/6] 读取结局数据 FinnGen R13 IPF ----------
cat("\n[2/6] 读取 FinnGen R13 IPF（较慢，请等待）...\n")
fg <- fread(fg_file, select = c(1, 2, 3, 4, 7, 9, 10, 11),
            col.names = c("chr", "pos", "ref", "alt", "p_out", "b_out", "se_out", "eaf_out"),
            showProgress = TRUE)
fg[, chr := as.character(chr)]; fg[, pos := as.integer(pos)]
cat("  FinnGen 总变异数:", nrow(fg), "\n")
keys <- unique(ex[, .(chr, pos)])
fg <- fg[keys, on = .(chr, pos), nomatch = NULL]           # 只保留需要的位置
gc(verbose = FALSE)
cat("  与 cis-pQTL 位置匹配的变异:", nrow(fg), "\n")

## ---------- [3/6] 等位基因对齐 ----------
cat("\n[3/6] 等位基因对齐 ...\n")
m <- merge(ex, fg, by = c("chr", "pos"))
m[, dir := fifelse(alt == A1 & ref == A0, 1,
                   fifelse(alt == A0 & ref == A1, -1, NA_real_))]
cat("  位置匹配:", nrow(m), "；等位基因不一致而剔除:", sum(is.na(m$dir)), "\n")
m <- m[!is.na(dir)]
m[, `:=`(b_out = b_out * dir,
         eaf_out = fifelse(dir == 1, eaf_out, 1 - eaf_out))]   # 统一到 A1 方向
m[, pal := paste0(A0, A1) %in% c("AT", "TA", "CG", "GC")]
n_pal <- m[pal & pmin(eaf_exp, 1 - eaf_exp) > 0.42, .N]
m <- m[!(pal & pmin(eaf_exp, 1 - eaf_exp) > 0.42)]             # 无法判断链方向的回文 SNP
n_frq <- m[abs(eaf_exp - eaf_out) > 0.2, .N]
m <- m[abs(eaf_exp - eaf_out) <= 0.2]                          # 频率差异过大，疑似对齐错误
m <- unique(m, by = c("protein", "chr", "pos"))
cat("  剔除回文 SNP:", n_pal, "；剔除频率不一致:", n_frq, "\n")
cat("  最终工具变量:", nrow(m), "；可检验的蛋白:", uniqueN(m$protein), "\n")

## ---------- [4/6] MR：Wald ratio / IVW ----------
cat("\n[4/6] 计算 MR ...\n")
m[, `:=`(wr = b_out / b_exp, wr_se = se_out / abs(b_exp))]
res <- m[, {
  w <- 1 / wr_se^2
  .(n_snp = .N, snps = paste(rsid, collapse = ";"), F_min = round(min(F_stat)),
    b = sum(w * wr) / sum(w), se = sqrt(1 / sum(w)))
}, by = protein]
res[, `:=`(P = 2 * pnorm(-abs(b / se)), OR = exp(b),
           OR_L = exp(b - 1.96 * se), OR_U = exp(b + 1.96 * se))]
res[, FDR := p.adjust(P, "BH")]
bonf <- 0.05 / nrow(res)
res[, bonf_sig := P < bonf]
setorder(res, P)
cat("  检验蛋白数:", nrow(res), "；Bonferroni 阈值 P <", signif(bonf, 3), "\n")
cat("  Bonferroni 显著:", sum(res$bonf_sig), "；FDR<0.05:", sum(res$FDR < 0.05),
    "；P<0.05:", sum(res$P < 0.05), "\n")
cat("\n  ---- 全蛋白组排名前 20 ----\n")
print(res[1:min(20, .N), .(protein, n_snp, F_min, OR = round(OR, 3),
                           CI = sprintf("%.2f-%.2f", OR_L, OR_U),
                           P = signif(P, 3), FDR = signif(FDR, 3))])

## ---------- [5/6] C4 相关蛋白的位置 ----------
cat("\n[5/6] C4 相关蛋白 ...\n")
top30 <- c("CHI3L1","CHIT1","CTSK","GPC4","MMP9","SPP1","MATK","RARRES1","MREG","SH3RF3",
           "CSF1","ZMIZ1-AS1","HTRA4","ATP6V0D2","SPSB1","PLA2G7","FAIM","SPARC",
           "TM4SF19-TCTEX1D2","SLC29A3","FAM20C","ATP2B4","DOCK3","OTOA","A2M","CBLB",
           "IL1RN","FDX1","SLC26A11","PLEKHO1")
extra <- c("MMP12","GPNMB","TREM2","APOE","CD36","LGALS3","FOLR2","LGMN",
           "CCL18","TIMP1","CCL2","FABP4","MARCO","CHI3L2")   # 轨迹/分支/通讯中出现过的分子
c4_broad <- top30
mk_file <- list.files(proj, pattern = "^human_cluster_markers_v4\\.csv$",
                      recursive = TRUE, full.names = TRUE)[1]
if (!is.na(mk_file)) {
  mk <- fread(mk_file)
  if (all(c("cluster", "gene", "avg_log2FC", "p_val_adj") %in% names(mk)))
    c4_broad <- unique(c(top30, mk[as.character(cluster) %in% c("4", "C4") &
                                     p_val_adj < 0.05 & avg_log2FC > 0.5, gene]))
}
res[, group := fifelse(protein %in% top30, "C4 top30",
                       fifelse(protein %in% c4_broad, "C4 marker",
                               fifelse(protein %in% extra, "Other candidate", "Background")))]
cat("  C4 marker 总数:", length(c4_broad), "；其中有 cis-pQTL 可检验:",
    sum(res$protein %in% c4_broad), "\n")
print(res[group != "Background",
          .(protein, group, OR = round(OR, 3), CI = sprintf("%.2f-%.2f", OR_L, OR_U),
            P = signif(P, 3), FDR = signif(FDR, 3), rank = match(protein, res$protein))])

tab <- table(C4 = res$protein %in% c4_broad, nominal = res$P < 0.05)
if (all(dim(tab) == 2)) {
  ft <- fisher.test(tab)
  cat(sprintf("\n  C4 marker 是否富集于 P<0.05 的蛋白: OR = %.2f, P = %.3g\n",
              ft$estimate, ft$p.value))
}

## ---------- [6/6] 保存结果和作图 ----------
cat("\n[6/6] 保存 ...\n")
fwrite(res, file.path(out_dir, "MR_proteome_cisPQTL_IPF.csv"))
fwrite(m[, .(protein, rsid, chr, pos38 = pos, effect_allele = A1, other_allele = A0,
             eaf_exp, b_exp, se_exp, F_stat, eaf_out, b_out, se_out, p_out)],
       file.path(out_dir, "MR_instruments_harmonised.csv"))

lab <- res[bonf_sig | (group != "Background" & P < 0.05)]
p1 <- ggplot(res, aes(b, -log10(P))) +
  geom_point(data = res[group == "Background"], colour = "grey75", size = 1) +
  geom_point(data = res[group != "Background"], aes(colour = group), size = 2) +
  geom_hline(yintercept = -log10(bonf), linetype = "dashed", colour = "firebrick") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", colour = "grey40") +
  geom_text_repel(data = lab, aes(label = protein), size = 3, max.overlaps = 30) +
  scale_colour_manual(values = c("C4 top30" = "#D55E00", "C4 marker" = "#E69F00",
                                 "Other candidate" = "#0072B2")) +
  labs(x = "MR estimate (log OR for IPF per SD increase in plasma protein)",
       y = "-log10(P)", colour = NULL,
       title = "Proteome-wide cis-pQTL MR: plasma proteins → IPF (FinnGen R13)") +
  theme_classic(base_size = 11)
ggsave(file.path(out_dir, "89_MR_volcano.png"), p1, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "89_MR_volcano.pdf"), p1, width = 8, height = 6)

fd <- res[group != "Background"]
if (nrow(fd) > 0) {
  p2 <- ggplot(fd, aes(OR, reorder(protein, OR), colour = group)) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    geom_linerange(aes(xmin = OR_L, xmax = OR_U)) + geom_point(size = 2) +
    scale_x_log10() +
    scale_colour_manual(values = c("C4 top30" = "#D55E00", "C4 marker" = "#E69F00",
                                   "Other candidate" = "#0072B2")) +
    labs(x = "OR for IPF per SD (95% CI)", y = NULL, colour = NULL) +
    theme_classic(base_size = 11)
  ggsave(file.path(out_dir, "90_MR_C4_forest.png"), p2, width = 7,
         height = max(3, 0.25 * nrow(fd) + 1), dpi = 300)
  ggsave(file.path(out_dir, "90_MR_C4_forest.pdf"), p2, width = 7,
         height = max(3, 0.25 * nrow(fd) + 1))
}
cat("\n完成！结果保存在:", out_dir, "\n")
