# ============================================================
# 01c2_consistency.R
# 功能：K=4 下三种独立无监督方法的聚类一致性分析
# 思路：固定 K=4，提取 CCP / NMF / k-means 的聚类分配，
#       计算两两 ARI（Adjusted Rand Index），评估 4 簇结构稳健性
# 输入：result/01c_consensus_results.RData（01c 产出）, data/pdata.csv
# 输出：result/01c_consistency/
#   - three_methods_assignment.csv  三方法 K=4 分配合并表
#   - ARI_matrix.csv                两两 ARI 矩阵
#   - consistency_heatmap.pdf       一致性热图
#   - consistency_summary.md        一致性汇总
# 方法说明：
#   CCP:   ccp_results[[4]]$consensusClass
#   NMF:   predict(nmf_res$fit[["4"]], "rows")
#   kmeans:对 bootstrap 稳定性矩阵做层次聚类（1-共识矩阵距离, ward.D2）取 K=4
# ============================================================

# ---- 参数设置 ----
input_rdata <- "result/01c_consensus_results.RData"
input_pdata <- "data/pdata.csv"
output_dir <- "result/01c_consistency"
k_fixed <- 4
set.seed(20260729)

# ---- 设置工作目录 ----
setwd("/home/h2100/mygl/analysis/01_qc")

# ---- 加载包 ----
library(NMF)        # predict() 泛型方法需要显式加载
library(mclust)     # adjustedRandIndex
library(ggplot2)
library(RColorBrewer)

# ---- 创建输出目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("加载 01c 结果...\n")
load(input_rdata)
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id

# 样本 ID 从 consensusClass 的 names 提取（CCP consensusMatrix 无行列名）
sample_ids <- names(ccp_results[[k_fixed]]$consensusClass)
pdata <- pdata[sample_ids, ]

# ---- 提取三种方法 K=4 的聚类分配 ----

# 1. CCP: 直接取 K=4 的 consensusClass
cl_ccp <- ccp_results[[k_fixed]]$consensusClass
names(cl_ccp) <- sample_ids

# 2. NMF: predict(fit, "samples") 得到 rank=4 的样本分配
cl_nmf <- predict(nmf_res$fit[[as.character(k_fixed)]], what = "samples")
names(cl_nmf) <- sample_ids

# 3. k-means: 对 bootstrap 稳定性矩阵做层次聚类取 K=4
#    思路与 CCP 一致：1-共识矩阵作为距离，ward.D2 层次聚类，cutree k=4
km_consensus <- kmeans_stability_list[[k_fixed]]  # 24×24 稳定性矩阵
km_dist <- as.dist(1 - km_consensus)
km_hc <- hclust(km_dist, method = "ward.D2")
cl_kmeans <- cutree(km_hc, k = k_fixed)
names(cl_kmeans) <- sample_ids

# 确保顺序一致
stopifnot(identical(names(cl_ccp), names(cl_nmf)), identical(names(cl_ccp), names(cl_kmeans)))

# ---- 汇总表 ----
assignment_df <- data.frame(
  sample_id = sample_ids,
  CCP = as.integer(cl_ccp),
  NMF = as.integer(cl_nmf),
  kmeans = as.integer(cl_kmeans),
  stringsAsFactors = FALSE
)
assignment_df <- merge(assignment_df, pdata, by = "sample_id")
write.csv(assignment_df, file.path(output_dir, "three_methods_assignment.csv"), row.names = FALSE)
cat("写出 three_methods_assignment.csv\n")

# ---- 两两 ARI ----
cat("\n===== ARI（Adjusted Rand Index, K=4）=====\n")

ari_pair <- function(a, b) {
  adjustedRandIndex(a, b)
}

# 填充完整对称矩阵（对角线=1，下三角=上三角）
ari_matrix <- matrix(NA, 3, 3,
  dimnames = list(c("CCP", "NMF", "kmeans"), c("CCP", "NMF", "kmeans")))

for(i in 1:3) {
  for(j in 1:3) {
    if(i == j) {
      ari_matrix[i, j] <- 1
    } else if(i < j) {
      ari_matrix[i, j] <- ari_pair(
        switch(i, cl_ccp, cl_nmf, cl_kmeans),
        switch(j, cl_ccp, cl_nmf, cl_kmeans)
      )
      ari_matrix[j, i] <- ari_matrix[i, j]
    }
  }
}

print(round(ari_matrix, 4))
write.csv(round(ari_matrix, 4), file.path(output_dir, "ARI_matrix.csv"))
cat("写出 ARI_matrix.csv\n")

# ---- 各方法 vs 预设分组的一致性（补充：调整后ARI）----
ari_vs_region <- c(
  CCP = ari_pair(cl_ccp, pdata$brain_region),
  NMF = ari_pair(cl_nmf, pdata$brain_region),
  kmeans = ari_pair(cl_kmeans, pdata$brain_region)
)
cat("\n各方法聚类 vs 预设脑区 ARI:\n")
print(round(ari_vs_region, 4))

# ---- 图: 一致性热图 ----
pdf(file.path(output_dir, "consistency_heatmap.pdf"), width = 6, height = 5.5)
pheatmap_data <- ari_matrix
diag(pheatmap_data) <- 1
pheatmap::pheatmap(pheatmap_data,
  display_numbers = TRUE,
  number_format = "%.3f",
  number_color = "black",
  color = colorRampPalette(c("white", "#4DBBD5", "#E64B35"))(50),
  breaks = seq(0, 1, length.out = 51),
  main = "ARI between methods (K=4)",
  fontsize = 12,
  border_color = "grey80",
  cluster_rows = FALSE, cluster_cols = FALSE)
dev.off()
cat("写出 consistency_heatmap.pdf\n")

# ---- 图: 三方法分配并排对比 ----
assignment_long <- data.frame(
  sample = rep(sample_ids, 3),
  method = rep(c("CCP", "NMF", "kmeans"), each = length(sample_ids)),
  cluster = c(as.integer(cl_ccp), as.integer(cl_nmf), as.integer(cl_kmeans)),
  region = rep(pdata$brain_region, 3),
  group = rep(pdata$group, 3),
  stringsAsFactors = FALSE
)

p_assign <- ggplot(assignment_long, aes(x = sample, y = as.factor(cluster), fill = region)) +
  geom_tile(color = "white", linewidth = 0.5) +
  facet_grid(method ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("H" = "#4DBBD5", "OC" = "#00A087", "PFC" = "#E64B35", "ST" = "#F39B7F"), name = "Region") +
  labs(title = "Cluster assignment of three methods (K=4)",
       x = "Sample", y = "Cluster") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(size = 10),
        plot.title = element_text(hjust = 0.5))
ggsave(file.path(output_dir, "assignment_comparison.pdf"), p_assign, width = 12, height = 6)
cat("写出 assignment_comparison.pdf\n")

# ---- 汇总 MD ----
summary_md <- c(
  "# 01c2 三种方法聚类一致性（K=4）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "三种独立无监督方法固定 K=4，评估 4 簇结构的稳健性。",
  "",
  "## 方法",
  "",
  "- **CCP**: ConsensusClusterPlus K=4 的 consensusClass",
  "- **NMF**: 非负矩阵分解 rank=4 的因子分配",
  "- **k-means**: bootstrap 稳定性矩阵（100 次）层次聚类（1-共识, ward.D2）cutree K=4",
  "",
  "## 两两 ARI 矩阵",
  "",
  "| | CCP | NMF | kmeans |",
  "|------|------|------|--------|"
)
for(i in 1:3) {
  rname <- rownames(ari_matrix)[i]
  vals <- paste(sprintf("%.4f", ari_matrix[i, ]), collapse = " | ")
  summary_md <- c(summary_md, sprintf("| **%s** | %s |", rname, vals))
}
summary_md <- c(summary_md,
  "",
  "## 各方法 vs 预设脑区",
  "",
  "| 方法 | ARI vs 脑区 |",
  "|------|------------|")
for(i in 1:length(ari_vs_region)) {
  summary_md <- c(summary_md, sprintf("| %s | %.4f |", names(ari_vs_region)[i], ari_vs_region[i]))
}
summary_md <- c(summary_md,
  "",
  "## 结论",
  "")
ari_lower <- ari_matrix[lower.tri(ari_matrix)]
mean_ari <- mean(ari_lower[!is.na(ari_lower)])
summary_md <- c(summary_md, sprintf("- 三方法两两平均 ARI = **%.4f**", mean_ari))
if(mean_ari > 0.7) {
  summary_md <- c(summary_md, "- 三方法一致性高，K=4 的 4 簇结构稳健。")
} else if(mean_ari > 0.4) {
  summary_md <- c(summary_md, "- 三方法一致性中等，4 簇结构基本稳健。")
} else {
  summary_md <- c(summary_md, "- 三方法一致性偏低，需结合各方法细节判断。")
}
summary_md <- c(summary_md, "", "---", "", "*报告由 01c2_consistency.R 自动生成*")
writeLines(summary_md, file.path(output_dir, "consistency_summary.md"))
cat("写出 consistency_summary.md\n")

cat("\n---- 完成 ----\n")
