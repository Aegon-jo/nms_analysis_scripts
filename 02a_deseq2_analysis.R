# ============================================================
# 02a_deseq2_analysis.R
# 功能：Step 2 DESeq2 差异表达分析（2×4 因子交互设计）
# 输入：data/raw_counts.csv, data/pdata.csv（01a v2 产出）
# 输出：result/02a/deg_*_all.csv / deg_*_filtered.csv / 02a_results.RData
# 方法：DESeq2, design = ~ brain_region + treatment + brain_region:treatment
#       处理效应/交互用 LRT；各脑区 NMS vs CON 用 model.matrix contrast
# ============================================================

# ---- 参数 ----
input_counts <- "data/raw_counts.csv"
input_pdata <- "data/pdata.csv"
output_dir <- "result/02a"
pval_cut <- 0.05
lfc_cut <- 1       # |log2FC| > 1（2 倍变化）
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/02_deg")

# ---- 包 ----
library(DESeq2)
library(data.table)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取数据...\n")
counts <- read.csv(input_counts, row.names = 1, check.names = FALSE)
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id
pdata <- pdata[colnames(counts), ]
stopifnot(all(colnames(counts) == rownames(pdata)))

# 因子化 + 参考水平（CON=参考，H=参考脑区）
pdata$treatment <- factor(pdata$group, levels = c("CON", "NMS"))
pdata$brain_region <- factor(pdata$brain_region, levels = c("H", "OC", "PFC", "ST"))
pdata$group8 <- factor(paste(pdata$treatment, pdata$brain_region, sep = "_"),
                       levels = c("CON_H","NMS_H","CON_OC","NMS_OC",
                                  "CON_PFC","NMS_PFC","CON_ST","NMS_ST"))

cat(sprintf("表达矩阵: %d 基因 x %d 样本\n", nrow(counts), ncol(counts)))

# ---- 构建 DESeq2 对象（完整交互模型）----
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData = DataFrame(pdata),
  design = ~ brain_region + treatment + brain_region:treatment
)

# 低表达过滤：在至少一个组（8 组中的任一）≥3 样本中 counts>=10
# 参考 skill 建议：用 DESeq2 官方 filterByExpr 思路 —— 这里保留所有基因，
# 因为 01a v2 已做 symbol 级处理且全基因保留；DESeq2 自带独立过滤
cat(sprintf("建模前基因数: %d\n", nrow(dds)))

# ---- 完整模型拟合（Wald，用于各脑区对比）----
cat("拟合完整模型...\n")
dds <- DESeq(dds)
cat("系数:\n"); print(resultsNames(dds))

# 保存 dds 供可视化
saveRDS(dds, file.path(output_dir, "dds_full.rds"))

# ================================================================
# 1. 处理效应（LRT: 跨脑区整体；LRT 不输出单一 log2FC）
# ================================================================
cat("\n===== 处理效应 (LRT) =====\n")
dds_main <- dds
dds_main <- DESeq(dds_main, test = "LRT", reduced = ~ brain_region)
res_main <- results(dds_main)
res_main_df <- as.data.frame(res_main)
res_main_df$gene <- rownames(res_main_df)
res_main_df <- res_main_df[, c("gene","baseMean","pvalue","padj")]

fwrite(res_main_df, file.path(output_dir, "deg_main_effect_all.csv"))
sig_main <- res_main_df[!is.na(res_main_df$pvalue) & res_main_df$pvalue < pval_cut, ]
fwrite(sig_main, file.path(output_dir, "deg_main_effect_filtered.csv"))
cat(sprintf("处理效应显著基因: %d (p<%.2f)\n", nrow(sig_main), pval_cut))

# ================================================================
# 2. 交互效应（LRT: brain_region:treatment）
# ================================================================
cat("\n===== 交互效应 (LRT) =====\n")
dds_int <- dds
design(dds_int) <- ~ brain_region + treatment + brain_region:treatment
dds_int <- DESeq(dds_int, test = "LRT", reduced = ~ brain_region + treatment)
res_int <- results(dds_int)
res_int_df <- as.data.frame(res_int)
res_int_df$gene <- rownames(res_int_df)
res_int_df <- res_int_df[, c("gene","baseMean","stat","pvalue","padj")]

fwrite(res_int_df, file.path(output_dir, "deg_interaction_all.csv"))
sig_int <- res_int_df[!is.na(res_int_df$pvalue) & res_int_df$pvalue < pval_cut, ]
fwrite(sig_int, file.path(output_dir, "deg_interaction_filtered.csv"))
cat(sprintf("交互效应显著基因: %d (p<%.2f)\n", nrow(sig_int), pval_cut))

# ================================================================
# 3. 各脑区 NMS vs CON
#    完整模型系数：treatment_NMS_vs_CON（H 参考脑区的 NMS 效应）
#                  brain_regionOC.treatmentNMS 等（各脑区相对 H 的交互增量）
#    所以 NMS_br - CON_br = treatment_NMS_vs_CON + (br≠H 时的交互项)
#    用 DESeq2 list-contrast 写法（numerator / denominator 系数名向量）
# ================================================================
cat("\n===== 各脑区 NMS vs CON =====\n")

regions <- c("H", "OC", "PFC", "ST")
deg_by_region <- list()

for (br in regions) {
  cat(sprintf("  脑区 %s...\n", br))
  num_coefs <- c("treatment_NMS_vs_CON")
  if (br != "H") num_coefs <- c(num_coefs, paste0("brain_region", br, ".treatmentNMS"))
  res_br <- results(dds, contrast = list(num_coefs, character(0)))
  
  res_br_df <- as.data.frame(res_br)
  res_br_df$gene <- rownames(res_br_df)
  res_br_df <- res_br_df[, c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")]
  fwrite(res_br_df, file.path(output_dir, paste0("deg_", br, "_all.csv")))
  
  sig_br <- res_br_df[!is.na(res_br_df$pvalue) & res_br_df$pvalue < pval_cut &
                        !is.na(res_br_df$log2FoldChange) & abs(res_br_df$log2FoldChange) > lfc_cut, ]
  fwrite(sig_br, file.path(output_dir, paste0("deg_", br, "_filtered.csv")))
  cat(sprintf("    %s 显著 DEG: %d (p<%.2f & |lfc|>%.2f)\n", br, nrow(sig_br), pval_cut, lfc_cut))
  deg_by_region[[br]] <- sig_br
}

# ---- 各脑区 DEG 汇总 ----
deg_summary <- data.frame(
  region = regions,
  n_DEG = sapply(deg_by_region, nrow),
  n_up = sapply(deg_by_region, function(d) sum(d$log2FoldChange > 0, na.rm = TRUE)),
  n_down = sapply(deg_by_region, function(d) sum(d$log2FoldChange < 0, na.rm = TRUE))
)
cat("\n===== DEG 汇总 =====\n")
print(deg_summary)
fwrite(deg_summary, file.path(output_dir, "deg_count_summary.csv"))

# ---- 保存结果对象 ----
save(deg_by_region, deg_summary, res_main_df, sig_main, res_int_df, sig_int,
     file = file.path(output_dir, "02a_results.RData"))

cat("\n---- 完成 ----\n")
sessionInfo()
