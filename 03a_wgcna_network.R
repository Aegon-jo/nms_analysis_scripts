# ============================================================
# 03a_wgcna_network.R
# 功能：Step 3 WGCNA 共表达网络——数据准备、软阈值选择、模块检测
# 输入：data/fpkm_expr.csv（未过滤 FPKM, symbol 行名）, data/pdata.csv
# 输出：result/softThreshold.pdf, result/soft_threshold_table.csv,
#       result/sample_dendrogram.pdf, result/module_dendrogram.pdf,
#       result/module_assignment.csv
# 方法：signed 网络；剔除零方差基因后全基因纳入；
#       按脑区去均值（残差化脑区主效应）后构建网络；blockwiseModules 一步法
# ============================================================

# ---- 参数 ----
input_fpkm <- "data/fpkm_expr.csv"
input_pdata <- "data/pdata.csv"
output_dir <- "result"
min_module_size <- 30
merge_cut_height <- 0.25
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/03_wgcna")

# ---- 包 ----
library(WGCNA)
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取数据...\n")
fpkm <- read.csv(input_fpkm, row.names = 1, check.names = FALSE)
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id
pdata <- pdata[colnames(fpkm), ]

log2_fpkm <- log2(fpkm + 1)
cat(sprintf("表达矩阵: %d 基因 x %d 样本\n", nrow(log2_fpkm), ncol(log2_fpkm)))

# ---- 基因过滤：仅保留方差不为 0 的基因（不做 MAD/topN 筛选，全部纳入）----
var_scores <- apply(log2_fpkm, 1, var)
zero_var <- var_scores == 0
cat(sprintf("剔除零方差基因: %d\n", sum(zero_var)))
log2_fpkm <- log2_fpkm[!zero_var, ]

# ---- 按脑区中心化（去脑区主效应）：每个基因减去其所属脑区均值 ----
# 数学原理：总相关 = 脑区间相关 + 脑区内相关；去均值后只剩脑区内共变
#（处理共变 + 个体差异），使 NMS 信号不被脑区指纹淹没
cat("\n===== 按脑区去均值（残差化脑区主效应） =====\n")     
regions <- c("H", "OC", "PFC", "ST")
for (br in regions) {
  idx <- pdata$brain_region == br
  cat(sprintf("  脑区 %s: %d 样本\n", br, sum(idx)))
  log2_fpkm[, idx] <- log2_fpkm[, idx] - rowMeans(log2_fpkm[, idx])
}

# 中心化后重新剔除零方差基因（仅脑区间有差异、脑区内无波动的基因）
var_scores2 <- apply(log2_fpkm, 1, var)
zero_var2 <- var_scores2 == 0
cat(sprintf("中心化后剔除零方差基因: %d\n", sum(zero_var2)))
log2_fpkm <- log2_fpkm[!zero_var2, ]

datExpr0 <- log2_fpkm
datExpr <- t(datExpr0)  # 样本×基因
cat(sprintf("WGCNA 输入: %d 基因 x %d 样本\n", ncol(datExpr), nrow(datExpr)))

# ---- 离群样本检测（检测并报告，保留所有样本）----
cat("\n===== 离群样本检测 =====\n")
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if(!gsg$allOK) {
  cat("检测到缺失值问题: 坏基因", sum(!gsg$goodGenes), "个, 坏样本", sum(!gsg$goodSamples), "个\n")
  # 移除坏基因/样本（仅缺失值层面）
  datExpr <- datExpr[, gsg$goodGenes]
  datExpr <- datExpr[gsg$goodSamples, ]
  cat("已移除坏基因/样本，剩余:", ncol(datExpr), "基因 x", nrow(datExpr), "样本\n")
}

# 样本层次聚类（检测离群；不做剔除，图内不加切割线）
sampleTree <- hclust(dist(datExpr), method = "average")
pdf(file.path(output_dir, "sample_dendrogram.pdf"), width = 12, height = 6)
par(cex = 0.6)
plot(sampleTree, main = "Sample clustering to detect outliers", xlab = "", sub = "")
dev.off()
cat("写出 sample_dendrogram.pdf\n")

# cutreeStatic 检测离群簇（cutHeight=15, minSize=3），仅报告、不剔除
# 簇 1 = 主簇，其余簇为潜在离群样本；返回值无 names，需用 rownames(datExpr)
clust_res <- cutreeStatic(sampleTree, cutHeight = 15, minSize = 3)
cat("样本离群检测（cutHeight=15, minSize=3）簇分配:\n")
print(table(clust_res))
if (all(clust_res == 0)) {
  cat("cutHeight=15 下未形成独立簇（全部样本为背景簇），未检测到潜在离群样本。\n")
} else {
  outlier_samples <- rownames(datExpr)[clust_res != 1]
  if(length(outlier_samples) > 0) {
    cat("潜在离群样本:", paste(outlier_samples, collapse = ", "), "\n")
  } else {
    cat("未检测到潜在离群样本。\n")
  }
}
cat(sprintf("按用户要求保留全部样本（%d 个），不剔除。\n", nrow(datExpr)))

# 保存预处理数据
save(datExpr, pdata, file = file.path(output_dir, "03a_preprocessed.RData"))

# ---- 软阈值选择 ----
cat("\n===== 软阈值选择 =====\n")
powers <- c(c(1:10), seq(from = 12, to = 30, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 5)

# 输出软阈值表
sft_df <- data.frame(power = sft$fitIndices$Power,
                     SFT_Rsq = signif(sft$fitIndices$SFT.R.sq, 4),
                     slope = signif(sft$fitIndices$slope, 4),
                     mean_k = signif(sft$fitIndices$mean.k., 4))
write.csv(sft_df, file.path(output_dir, "soft_threshold_table.csv"), row.names = FALSE)

# 画图
pdf(file.path(output_dir, "softThreshold.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
cex1 <- 0.9
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit (signed R^2)",
     type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = cex1, col = "red")
abline(h = 0.8, col = "blue")   # R² > 0.8 目标线
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, cex = cex1, col = "red")
dev.off()
cat("写出 softThreshold.pdf\n")

# 选择 power：pickSoftThreshold 自动选择（默认规则：第一个 R² ≥ 0.85 且斜率为负的 power）
if(!is.na(sft$powerEstimate) && sft$powerEstimate > 0) {
  power <- sft$powerEstimate
} else {
  # 取第一个 R² ≥ 0.8 的 power
  idx <- which(sft$fitIndices$SFT.R.sq >= 0.8)
  power <- if(length(idx) > 0) sft$fitIndices$Power[idx[1]] else 12
}
cat(sprintf("选用软阈值 power = %d\n", power))

# ---- 模块检测（一步法，signed TOM）----
cat("\n===== 模块检测 =====\n")
net <- blockwiseModules(datExpr,
  power = power,
  maxBlockSize = ncol(datExpr),  # 强制单 block（内存充足：约 1.8 万基因 TOM 约 2.5GB）
  TOMType = "signed",
  networkType = "signed",
  minModuleSize = min_module_size,
  reassignThreshold = 0,
  mergeCutHeight = merge_cut_height,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3)

module_colors <- labels2colors(net$colors)
cat("\n模块分布:\n")
print(table(module_colors))

# ---- 模块树状图（逐 block 出图；单 block 时即完整树状图）----
pdf(file.path(output_dir, "module_dendrogram.pdf"), width = 12, height = 8)
for (i in seq_along(net$dendrograms)) {
  block_genes <- net$blockGenes[[i]]
  block_colors <- labels2colors(net$colors)[block_genes]
  plotDendroAndColors(net$dendrograms[[i]], block_colors,
                      paste0("Module colors (block ", i, ")"),
                      dendroLabels = FALSE, hang = 0.03,
                      addGuide = TRUE, guideHang = 0.05,
                      main = paste0("Gene dendrogram and module colors (block ", i, ")"))
}
dev.off()
cat("写出 module_dendrogram.pdf\n")

# ---- 模块分配表（全基因 × net$colors 一一对应；修复多 block 只取 block 1 的 bug）----
module_df <- data.frame(
  gene = colnames(datExpr),
  module_label = net$colors,
  module_color = module_colors,
  stringsAsFactors = FALSE
)
write.csv(module_df, file.path(output_dir, "module_assignment.csv"), row.names = FALSE)
cat(sprintf("写出 module_assignment.csv（%d 基因）\n", nrow(module_df)))

# ---- 保存 ----
save(datExpr, module_colors, net, power, module_df,
     file = file.path(output_dir, "03a_network_result.RData"))

cat("\n---- 完成 ----\n")
