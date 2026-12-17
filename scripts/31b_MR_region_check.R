## ============================================================
## 31b_MR_region_check.R
## 对 FDR<0.05 的 MR 阳性蛋白做区域领先信号检查（coloc 的简化替代）
## 预计耗时：约 5 分钟（需要重新读取 FinnGen 文件）
## ============================================================
library(data.table)
proj    <- "."
out_dir <- file.path(proj, "results", "MR")
fg_file <- file.path(proj, "data", "mr", "finngen_R13_IPF.gz")

res <- fread(file.path(out_dir, "MR_proteome_cisPQTL_IPF.csv"))
ins <- fread(file.path(out_dir, "MR_instruments_harmonised.csv"))
ins[, chr := as.character(chr)]
top <- res[FDR < 0.05, protein]
ti  <- ins[protein %in% top]
cat("待检查的蛋白:", paste(top, collapse = ", "), "\n")

cat("读取 FinnGen（约 3–5 分钟）...\n")
fg <- fread(fg_file, select = c(1, 2, 5, 6, 7),
            col.names = c("chr", "pos", "rsids", "genes", "p"))
fg[, chr := as.character(chr)]
fg <- fg[chr %in% unique(ti$chr)]                 # 只保留需要的染色体，节省内存

out <- rbindlist(lapply(seq_len(nrow(ti)), function(i) {
  r   <- ti[i]
  reg <- fg[chr == r$chr & abs(pos - r$pos38) <= 5e5]
  ld  <- reg[which.min(p)]
  data.table(protein = r$protein, pQTL_SNP = r$rsid,
             IPF_P_at_pQTL = signif(r$p_out, 3),
             region_lead_SNP = ld$rsids, lead_gene = ld$genes,
             region_min_P = signif(ld$p, 3),
             lead_dist_kb = round((ld$pos - r$pos38) / 1000),
             orders_diff = round(log10(r$p_out) - log10(ld$p), 1))
}))
options(width = 200)
print(out)
fwrite(out, file.path(out_dir, "MR_region_lead_check.csv"))
cat("\n判读：orders_diff ≥ 2（区域内另有一个强得多的 IPF 信号）→ 疑似 LD 混杂，结果降级\n")
