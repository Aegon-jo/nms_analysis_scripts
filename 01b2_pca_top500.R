# ============================================================
# 01b2_pca_top500.R
# 功能：top500 最变异基因 PCA 补充图（区分度更高的视图）
# 输入：data/fpkm_expr.csv（未过滤 FPKM, symbol 行名）, data/pdata.csv
# 输出：result/PCA_top500_by_group.pdf, result/PCA_top500_by_region.pdf
# 背景：全基因与 top5000 PCA 几乎一致（top5000 占方差 76%），
#       本脚本用 top500 提供区分度更高的补充视图
# ============================================================

# ---- 参数设置 ----
input_fpkm <- "data/fpkm_expr.csv"
input_pdata <- "data/pdata.csv"
output_dir <- "result"
top_n_genes <- 500  # 最变异基因数
set.seed(20260729)

# ---- 设置工作目录 ----
setwd("/home/h2100/mygl/analysis/01_qc")

# ---- 加载包 ----
library(ggplot2)

# ---- 创建输出目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取表达数据...\n")
fpkm <- read.csv(input_fpkm, row.names = 1, check.names = FALSE)
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id
pdata <- pdata[colnames(fpkm), ]

cat(sprintf("表达矩阵: %d 基因 x %d 样本\n", nrow(fpkm), ncol(fpkm)))

# ---- log2 转换 + top500 最变异基因 ----
log2_fpkm <- log2(fpkm + 1)
mad_scores <- apply(log2_fpkm, 1, mad)
top_genes <- order(mad_scores, decreasing = TRUE)[1:min(top_n_genes, nrow(log2_fpkm))]
log2_fpkm_top <- log2_fpkm[top_genes, ]

cat(sprintf("PCA 使用 top %d 最变异基因\n", length(top_genes)))

# ---- PCA ----
pca_top <- prcomp(t(log2_fpkm_top), center = TRUE, scale. = FALSE)
pca_var <- summary(pca_top)$importance
pc1_var <- round(pca_var[2, 1] * 100, 1)
pc2_var <- round(pca_var[2, 2] * 100, 1)

pca_df <- as.data.frame(pca_top$x)
pca_df$sample_id <- rownames(pca_df)
pca_df <- merge(pca_df, pdata, by = "sample_id")

# ---- 颜色方案 ----
group_colors <- c("CON" = "#4DBBD5", "NMS" = "#E64B35")
region_colors <- c("H" = "#4DBBD5", "OC" = "#00A087", "PFC" = "#E64B35", "ST" = "#F39B7F")

# ---- 图 1: top500 PCA - 按组别着色 ----
p1 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group, shape = brain_region)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(aes(group = group), level = 0.95, show.legend = FALSE, linewidth = 0.5) +
  scale_color_manual(values = group_colors, name = "Group") +
  scale_shape_manual(values = c("H" = 16, "OC" = 17, "PFC" = 15, "ST" = 18), name = "Region") +
  labs(title = "PCA: top 500 variable genes (by group)",
       x = paste0("PC1 (", pc1_var, "%)"),
       y = paste0("PC2 (", pc2_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_top500_by_group.pdf"), p1, width = 7, height = 5.5)
cat("写出 PCA_top500_by_group.pdf\n")

# ---- 图 2: top500 PCA - 按脑区着色 ----
p2 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = brain_region, shape = group)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(aes(group = brain_region), level = 0.95, show.legend = FALSE, linewidth = 0.5) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_shape_manual(values = c("CON" = 16, "NMS" = 17), name = "Group") +
  labs(title = "PCA: top 500 variable genes (by region)",
       x = paste0("PC1 (", pc1_var, "%)"),
       y = paste0("PC2 (", pc2_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_top500_by_region.pdf"), p2, width = 7, height = 5.5)
cat("写出 PCA_top500_by_region.pdf\n")

# ---- 汇总 ----
cat("\n===== top500 PCA 汇总 =====\n")
cat(sprintf("基因数: %d\n", length(top_genes)))
cat(sprintf("PC1=%.1f%%, PC2=%.1f%%\n", pc1_var, pc2_var))
cat("各脑区中心（PC1, PC2）:\n")
for(br in c("H", "OC", "PFC", "ST")) {
  d <- pca_df[pca_df$brain_region == br, ]
  cat(sprintf("  %s: (%.1f, %.1f)\n", br, mean(d$PC1), mean(d$PC2)))
}
cat("\n---- 完成 ----\n")
