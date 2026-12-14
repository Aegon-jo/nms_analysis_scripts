# ============================================================
# 01b_qc_visualization.R (v3)
# 功能：PCA（全基因为主，top5000 为补充）、样本相关性热图、层次聚类
# 输入：data/fpkm_expr.csv（未过滤 FPKM，symbol 行名）, data/pdata.csv
# 输出：result/PCA_*.pdf, result/correlation_heatmap.pdf, result/hierarchical_dendrogram.pdf
# 变更（v3）：全基因 PCA 作为主图；top5000 最变异基因 PCA 作为补充视图
# ============================================================

# ---- 参数设置 ----
input_fpkm <- "data/fpkm_expr.csv"
input_pdata <- "data/pdata.csv"
output_dir <- "result"
top_n_genes <- 5000  # 补充视图使用的最变异基因数
set.seed(20260729)

# ---- 设置工作目录 ----
setwd("/home/h2100/mygl/analysis/01_qc")

# ---- 加载包 ----
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(dendextend) # 用于 colored_bars（层次聚类树着色）

# ---- 创建输出目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取表达数据...\n")
fpkm <- read.csv(input_fpkm, row.names = 1, check.names = FALSE)
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id

# 确保样本顺序一致
pdata <- pdata[colnames(fpkm), ]

cat(sprintf("表达矩阵: %d 基因 x %d 样本\n", nrow(fpkm), ncol(fpkm)))

# ---- log2 转换 ----
log2_fpkm <- log2(fpkm + 1)

# ---- 全基因 PCA（主图）----
cat("计算全基因 PCA...\n")
pca_all <- prcomp(t(log2_fpkm), center = TRUE, scale. = FALSE)
pca_all_var <- summary(pca_all)$importance
pc1_all_var <- round(pca_all_var[2, 1] * 100, 1)
pc2_all_var <- round(pca_all_var[2, 2] * 100, 1)

pca_all_df <- as.data.frame(pca_all$x)
pca_all_df$sample_id <- rownames(pca_all_df)
pca_all_df <- merge(pca_all_df, pdata, by = "sample_id")

# ---- top5000 最变异基因 PCA（补充视图）----
mad_scores <- apply(log2_fpkm, 1, mad)
top_genes <- order(mad_scores, decreasing = TRUE)[1:min(top_n_genes, nrow(log2_fpkm))]
log2_fpkm_top <- log2_fpkm[top_genes, ]

cat(sprintf("计算 top %d 最变异基因 PCA（补充）...\n", length(top_genes)))

pca_top <- prcomp(t(log2_fpkm_top), center = TRUE, scale. = FALSE)
pca_top_var <- summary(pca_top)$importance
pc1_top_var <- round(pca_top_var[2, 1] * 100, 1)
pc2_top_var <- round(pca_top_var[2, 2] * 100, 1)

pca_top_df <- as.data.frame(pca_top$x)
pca_top_df$sample_id <- rownames(pca_top_df)
pca_top_df <- merge(pca_top_df, pdata, by = "sample_id")

# ---- 颜色方案 ----
group_colors <- c("CON" = "#4DBBD5", "NMS" = "#E64B35")
region_colors <- c("H" = "#4DBBD5", "OC" = "#00A087", "PFC" = "#E64B35", "ST" = "#F39B7F")

# ---- 图 1（主图）: 全基因 PCA - 按组别着色 ----
p1 <- ggplot(pca_all_df, aes(x = PC1, y = PC2, color = group, shape = brain_region)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(aes(group = group), level = 0.95, show.legend = FALSE, linewidth = 0.5) +
  scale_color_manual(values = group_colors, name = "Group") +
  scale_shape_manual(values = c("H" = 16, "OC" = 17, "PFC" = 15, "ST" = 18), name = "Region") +
  labs(title = "PCA: all genes (by group)",
       x = paste0("PC1 (", pc1_all_var, "%)"),
       y = paste0("PC2 (", pc2_all_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_all_genes_by_group.pdf"), p1, width = 7, height = 5.5)

# ---- 图 2（主图）: 全基因 PCA - 按脑区着色 ----
p2 <- ggplot(pca_all_df, aes(x = PC1, y = PC2, color = brain_region, shape = group)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(aes(group = brain_region), level = 0.95, show.legend = FALSE, linewidth = 0.5) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_shape_manual(values = c("CON" = 16, "NMS" = 17), name = "Group") +
  labs(title = "PCA: all genes (by region)",
       x = paste0("PC1 (", pc1_all_var, "%)"),
       y = paste0("PC2 (", pc2_all_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_all_genes_by_region.pdf"), p2, width = 7, height = 5.5)

# ---- 图 3（补充）: top5000 PCA - 按组别着色 ----
p3 <- ggplot(pca_top_df, aes(x = PC1, y = PC2, color = group, shape = brain_region)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(aes(group = group), level = 0.95, show.legend = FALSE, linewidth = 0.5) +
  scale_color_manual(values = group_colors, name = "Group") +
  scale_shape_manual(values = c("H" = 16, "OC" = 17, "PFC" = 15, "ST" = 18), name = "Region") +
  labs(title = "PCA: top 5,000 variable genes (by group)",
       x = paste0("PC1 (", pc1_top_var, "%)"),
       y = paste0("PC2 (", pc2_top_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_top5000_by_group.pdf"), p3, width = 7, height = 5.5)

# ---- 图 4（补充）: top5000 PCA - 按脑区着色 ----
p4 <- ggplot(pca_top_df, aes(x = PC1, y = PC2, color = brain_region, shape = group)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(aes(group = brain_region), level = 0.95, show.legend = FALSE, linewidth = 0.5) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_shape_manual(values = c("CON" = 16, "NMS" = 17), name = "Group") +
  labs(title = "PCA: top 5,000 variable genes (by region)",
       x = paste0("PC1 (", pc1_top_var, "%)"),
       y = paste0("PC2 (", pc2_top_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_top5000_by_region.pdf"), p4, width = 7, height = 5.5)

# ---- 图 5: 分脑区 PCA（全基因）----
for(br in c("H", "OC", "PFC", "ST")) {
  idx <- pdata$brain_region == br
  pca_br <- prcomp(t(log2_fpkm[, idx]), center = TRUE, scale. = FALSE)
  pca_br_var <- summary(pca_br)$importance
  pca_br_df <- as.data.frame(pca_br$x)
  pca_br_df$sample_id <- rownames(pca_br_df)
  pca_br_df <- merge(pca_br_df, pdata, by = "sample_id")
  
  p <- ggplot(pca_br_df, aes(x = PC1, y = PC2, color = group)) +
    geom_point(size = 4, alpha = 0.85) +
    scale_color_manual(values = group_colors, name = "Group") +
    labs(title = paste0("PCA: ", br, " (n=", sum(idx), ")"),
         x = paste0("PC1 (", round(pca_br_var[2, 1] * 100, 1), "%)"),
         y = paste0("PC2 (", round(pca_br_var[2, 2] * 100, 1), "%)")) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5))
  
  ggsave(file.path(output_dir, paste0("PCA_", br, ".pdf")), p, width = 5.5, height = 4.5)
}

# ---- 图 6: 样本相关性热图（全基因）----
cor_mat <- cor(log2_fpkm, method = "spearman")

# 注释条
annotation_col <- data.frame(
  Group = pdata$group,
  Region = pdata$brain_region,
  row.names = pdata$sample_id
)
annotation_colors <- list(
  Group = group_colors,
  Region = region_colors
)

pdf(file.path(output_dir, "correlation_heatmap.pdf"), width = 10, height = 9)
pheatmap(cor_mat,
         annotation_col = annotation_col,
         annotation_row = annotation_col,
         annotation_colors = annotation_colors,
         clustering_distance_rows = as.dist(1 - cor_mat),
         clustering_distance_cols = as.dist(1 - cor_mat),
         clustering_method = "ward.D2",
         color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
         breaks = seq(-1, 1, length.out = 101),
         main = "Sample Spearman correlation",
         fontsize = 8,
         border_color = NA)
dev.off()
cat("写出 correlation_heatmap.pdf\n")

# ---- 图 7: 层次聚类树 ----
dist_mat <- as.dist(1 - cor_mat)
hc <- hclust(dist_mat, method = "ward.D2")

# 为样本添加颜色标签
label_colors <- group_colors[pdata$group]
names(label_colors) <- rownames(pdata)

pdf(file.path(output_dir, "hierarchical_dendrogram.pdf"), width = 12, height = 6)
par(mar = c(4, 4, 4, 10))
plot(hc, main = "Hierarchical clustering (1-Spearman, ward.D2)", 
     xlab = "Samples", sub = "", cex = 0.7)
# 添加颜色条
dend <- as.dendrogram(hc)
colored_bars(colors = label_colors[labels(dend)], dend = dend, rowLabels = "Group")
# 添加图例
legend("topright", legend = names(group_colors), 
       fill = group_colors, cex = 0.8, bty = "n", title = "Group")
dev.off()
cat("写出 hierarchical_dendrogram.pdf\n")

# ---- 图 8: 分脑区箱线图 ----
# 各脑区 log2FPKM 表达分布
expr_long <- reshape2::melt(as.matrix(log2_fpkm), varnames = c("Gene", "sample_id"), 
                             value.name = "log2FPKM")
expr_long <- merge(expr_long, pdata, by = "sample_id")

p8 <- ggplot(expr_long, aes(x = brain_region, y = log2FPKM, fill = brain_region)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.7) +
  scale_fill_manual(values = region_colors, guide = "none") +
  labs(title = "Expression distribution by brain region",
       x = "Brain region", y = "log2(FPKM+1)") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "expression_distribution.pdf"), p8, width = 6, height = 4.5)

# ---- 图 9: 离群候选标注 PCA（全基因）----
# 计算各样本与同脑区中心距离
pca_scores <- pca_all$x[, 1:5]
center_by_region <- aggregate(pca_scores, by = list(region = pdata$brain_region), FUN = mean)
rownames(center_by_region) <- center_by_region$region
center_by_region$region <- NULL

dist_to_center <- sapply(1:nrow(pca_scores), function(i) {
  br <- pdata[i, "brain_region"]
  sqrt(sum((pca_scores[i, ] - center_by_region[br, ])^2))
})
names(dist_to_center) <- rownames(pca_scores)

# 标记离群候选（距离 > 同脑区均值+2SD）
outlier_flags <- sapply(1:length(dist_to_center), function(i) {
  br <- pdata[i, "brain_region"]
  br_dists <- dist_to_center[pdata$brain_region == br]
  threshold <- mean(br_dists) + 2 * sd(br_dists)
  dist_to_center[i] > threshold
})
names(outlier_flags) <- names(dist_to_center)

pca_all_df$outlier <- outlier_flags[pca_all_df$sample_id]

p9 <- ggplot(pca_all_df, aes(x = PC1, y = PC2, color = brain_region, shape = outlier)) +
  geom_point(size = 4, alpha = 0.85) +
  ggrepel::geom_text_repel(aes(label = ifelse(outlier, sample_id, "")),
                           size = 3, box.padding = 0.5, show.legend = FALSE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 8), name = "Outlier") +
  labs(title = "PCA outlier detection (all genes)",
       x = paste0("PC1 (", pc1_all_var, "%)"),
       y = paste0("PC2 (", pc2_all_var, "%)")) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(file.path(output_dir, "PCA_outlier_detection.pdf"), p9, width = 7, height = 5.5)

# ---- 汇总统计 ----
cat("\n===== QC 汇总统计 =====\n")
cat(sprintf("基因数（未过滤）: %d\n", nrow(log2_fpkm)))
cat(sprintf("样本数: %d\n", ncol(log2_fpkm)))
cat(sprintf("全基因 PCA Top 2 PCs 方差贡献: PC1=%.1f%%, PC2=%.1f%%\n", pc1_all_var, pc2_all_var))
cat(sprintf("top%d PCA Top 2 PCs 方差贡献: PC1=%.1f%%, PC2=%.1f%%\n", length(top_genes), pc1_top_var, pc2_top_var))
cat(sprintf("样本间平均 Spearman 相关性: %.4f\n", mean(cor_mat[upper.tri(cor_mat)])))
cat(sprintf("同脑区内平均相关性:\n"))
for(br in unique(pdata$brain_region)) {
  br_idx <- which(pdata$brain_region == br)
  if(length(br_idx) > 1) {
    br_cor <- cor_mat[br_idx, br_idx]
    cat(sprintf("  %s: %.4f\n", br, mean(br_cor[upper.tri(br_cor)])))
  }
}
cat(sprintf("离群候选样本: %s\n", 
    paste(names(outlier_flags)[outlier_flags], collapse = ", ")))
cat("\n---- 完成 ----\n")

# 保存中间结果
save(cor_mat, hc, pca_all, pca_top, pca_all_df, pca_top_df, file = file.path(output_dir, "01b_qc_results.RData"))
