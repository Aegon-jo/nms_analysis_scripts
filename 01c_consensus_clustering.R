# ============================================================
# 01c_consensus_clustering.R (v2)
# 功能：三种独立无监督方法（ConsensusClusterPlus / NMF / Bootstrap k-means）
#      评估 24 样本最优聚类数，验证与预设 4 脑区的一致性
# 变更（v2）：
#   - 输入改用未过滤 fpkm_expr.csv（19,780 基因）
#   - 三种方法统一使用 top3000 最变异基因（方法学公平）
#   - NMF 不降参数（nrun=10, top3000），不因内存妥协
#   - 输出按方法分目录：result/01c_ccp/, result/01c_nmf/, result/01c_kmeans/
#   - k-means 补充稳定性曲线 + 共识矩阵热图 + 与预设分组对比
#   - NMF 补充 dispersion/silhouette/rank 面板/共识矩阵热图
# ============================================================

# ---- 参数设置 ----
input_fpkm <- "data/fpkm_expr.csv"
input_pdata <- "data/pdata.csv"
output_dir <- "result"
n_top_genes <- 3000   # 三种方法统一的基因数
max_k <- 6
ccp_reps <- 500
ccp_pItem <- 0.8
ccp_pFeature <- 1
nmf_rank <- 2:6
nmf_nrun <- 10
kmeans_n_iter <- 100
set.seed(20260729)

# ---- 设置工作目录 + NMF 临时目录（避免残留到家目录）----
setwd("/home/h2100/mygl/analysis/01_qc")
tmpdir_nmf <- file.path(getwd(), "log", "nmf_tmp")
dir.create(tmpdir_nmf, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(TMPDIR = tmpdir_nmf)

# ---- 加载包 ----
library(ConsensusClusterPlus)
library(NMF)
library(ggplot2)
library(RColorBrewer)

# ---- 创建输出目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir_ccp <- file.path(output_dir, "01c_ccp")
dir_nmf <- file.path(output_dir, "01c_nmf")
dir_kmeans <- file.path(output_dir, "01c_kmeans")
for(d in c(dir_ccp, dir_nmf, dir_kmeans)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取表达数据...\n")
fpkm <- read.csv(input_fpkm, row.names = 1, check.names = FALSE)
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id
pdata <- pdata[colnames(fpkm), ]

log2_fpkm <- log2(fpkm + 1)
cat(sprintf("表达矩阵: %d 基因 x %d 样本\n", nrow(log2_fpkm), ncol(log2_fpkm)))

# ---- 统一 top3000 最变异基因 ----
mad_scores <- apply(log2_fpkm, 1, mad)
top_genes <- order(mad_scores, decreasing = TRUE)[1:min(n_top_genes, nrow(log2_fpkm))]
log2_fpkm_top <- log2_fpkm[top_genes, ]
cat(sprintf("统一使用 top %d 最变异基因\n", length(top_genes)))

# 颜色方案
group_colors <- c("CON" = "#4DBBD5", "NMS" = "#E64B35")
region_colors <- c("H" = "#4DBBD5", "OC" = "#00A087", "PFC" = "#E64B35", "ST" = "#F39B7F")

# ================================================================
# 1. ConsensusClusterPlus
# ================================================================
cat("\n===== 1. ConsensusClusterPlus =====\n")
input_mat <- as.matrix(log2_fpkm_top)
cat(sprintf("CCP 输入: %d 基因 x %d 样本\n", nrow(input_mat), ncol(input_mat)))

ccp_results <- ConsensusClusterPlus(
  d = input_mat,
  maxK = max_k,
  reps = ccp_reps,
  pItem = ccp_pItem,
  pFeature = ccp_pFeature,
  clusterAlg = "hc",
  distance = "spearman",
  seed = 20260729,
  plot = "pdf",
  writeTable = FALSE,
  title = file.path(dir_ccp, "ConsensusClusterPlus")
)
cat("CCP 完成\n")

# --- PAC 评分 ---
pac_scores <- data.frame(k = 2:max_k, PAC = NA)
for (k in 2:max_k) {
  cm <- ccp_results[[k]]$consensusMatrix
  cdf <- ecdf(cm[lower.tri(cm)])
  pac_scores[k - 1, "PAC"] <- cdf(0.9) - cdf(0.1)
}
best_k_pac <- pac_scores$k[which.min(pac_scores$PAC)]
cat(sprintf("PAC 最优 K = %d (PAC=%.4f)\n", best_k_pac, min(pac_scores$PAC)))
write.csv(pac_scores, file.path(dir_ccp, "consensus_PAC_scores.csv"), row.names = FALSE)

# --- 图: CDF 曲线 ---
pdf(file.path(dir_ccp, "consensus_CDF.pdf"), width = 8, height = 6)
cdf_vals <- lapply(2:max_k, function(k) ecdf(ccp_results[[k]]$consensusMatrix[lower.tri(ccp_results[[k]]$consensusMatrix)]))
colors_cdf <- c("#4DBBD5", "#00A087", "#E64B35", "#F39B7F", "#8491B4")
plot(cdf_vals[[1]], do.points = FALSE, verticals = TRUE,
     main = "Consensus CDF curves", xlab = "Consensus index", ylab = "CDF",
     col = colors_cdf[1], lwd = 2, cex.main = 1.2)
for(i in 2:length(cdf_vals)) lines(cdf_vals[[i]], do.points = FALSE, verticals = TRUE, col = colors_cdf[i], lwd = 2)
legend("bottomright", legend = paste0("K=", 2:max_k), col = colors_cdf, lwd = 2, cex = 0.9, bty = "n")
dev.off()
cat("写出 consensus_CDF.pdf\n")

# --- 图: Delta Area ---
delta_area <- sapply(2:max_k, function(k) {
  cdf <- ecdf(ccp_results[[k]]$consensusMatrix[lower.tri(ccp_results[[k]]$consensusMatrix)])
  mean(sapply(seq(0, 1, length.out = 100), function(x) cdf(x)))
})
delta <- diff(delta_area)
pdf(file.path(dir_ccp, "consensus_delta_area.pdf"), width = 7, height = 5)
plot(2:(max_k-1), delta, type = "b", pch = 16, lwd = 2, col = "#E64B35",
     xlab = "K", ylab = "Delta Area", main = "Delta area plot (elbow = optimal K)", xaxt = "n")
axis(1, at = 2:(max_k-1))
abline(h = 0, lty = 2, col = "gray")
dev.off()
cat("写出 consensus_delta_area.pdf\n")

# --- 图: 共识矩阵热图 K=2-6 ---
pdf(file.path(dir_ccp, "consensus_heatmap_k2_k6.pdf"), width = 12, height = 8)
par(mfrow = c(2, 3))
for (k in 2:max_k) {
  cm <- ccp_results[[k]]$consensusMatrix
  colnames(cm) <- rownames(cm) <- colnames(input_mat)
  cluster_assignment <- ccp_results[[k]]$consensusClass
  ord <- order(cluster_assignment)
  image(cm[ord, ord], main = paste0("Consensus matrix K=", k),
        xlab = "Sample", ylab = "Sample",
        col = colorRampPalette(c("white", "#4DBBD5", "#E64B35"))(50), axes = FALSE)
  tab <- table(cluster_assignment[ord])
  cum_pos <- cumsum(tab) / length(cluster_assignment)
  abline(h = cum_pos[-length(cum_pos)], v = cum_pos[-length(cum_pos)], lwd = 2, col = "darkgray", lty = 2)
}
dev.off()
cat("写出 consensus_heatmap_k2_k6.pdf\n")

# --- 最优 K 的聚类分配 + 样本共识度 ---
consensus_class <- ccp_results[[best_k_pac]]$consensusClass

# 聚类分配 CSV
class_df <- data.frame(sample_id = names(consensus_class), cluster = as.integer(consensus_class))
class_df <- merge(class_df, pdata, by = "sample_id")
write.csv(class_df, file.path(dir_ccp, "consensus_class_bestK.csv"), row.names = FALSE)

# 样本共识度
ic_best <- sapply(1:ncol(ccp_results[[best_k_pac]]$consensusMatrix), function(i) {
  cm <- ccp_results[[best_k_pac]]$consensusMatrix
  assign <- ccp_results[[best_k_pac]]$consensusClass
  same <- which(assign == assign[i])
  mean(cm[i, same], na.rm = TRUE)
})
names(ic_best) <- colnames(input_mat)

ic_df <- data.frame(sample_id = names(ic_best), item_consensus = ic_best)
ic_df <- merge(ic_df, pdata, by = "sample_id")
ic_df <- ic_df[order(ic_df$item_consensus), ]
write.csv(ic_df, file.path(dir_ccp, "item_consensus_bestK.csv"), row.names = FALSE)

# 图: 样本共识度条形图
ic_df$sample_id <- factor(ic_df$sample_id, levels = ic_df$sample_id)
p_ic <- ggplot(ic_df, aes(x = sample_id, y = item_consensus, fill = brain_region)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 0.8, linetype = 2, color = "red") +
  scale_fill_manual(values = region_colors, name = "Region") +
  labs(title = paste0("Sample item-consensus (K=", best_k_pac, ")"),
       x = "Sample", y = "Item consensus") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_ccp, "item_consensus_plot.pdf"), p_ic, width = 10, height = 5)
cat("写出 item_consensus_plot.pdf\n")

# --- 图: 共识聚类 vs 预设分组 ---
comparison_df <- data.frame(
  sample_id = names(consensus_class),
  consensus_cluster = as.factor(consensus_class)
)
comparison_df <- merge(comparison_df, pdata, by = "sample_id")
p_compare <- ggplot(comparison_df, aes(x = brain_region, fill = consensus_cluster)) +
  geom_bar(position = "fill", width = 0.7) +
  facet_wrap(~ group) +
  labs(title = paste0("Consensus clustering K=", best_k_pac, " vs known groups"),
       x = "Region", y = "Proportion", fill = "Consensus") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_ccp, "consensus_vs_known_groups.pdf"), p_compare, width = 8, height = 5)
cat("写出 consensus_vs_known_groups.pdf\n")

cat(sprintf("CCP 列联表 (K=%d):\n", best_k_pac))
print(table(consensus_class, pdata$brain_region))
print(table(consensus_class, pdata$group))

low_consensus <- ic_best[ic_best < 0.8]
if(length(low_consensus) > 0) cat(sprintf("低共识度样本 (<0.8): %s\n", paste(names(low_consensus), collapse = ", ")))

# ================================================================
# 2. NMF 共识聚类
# ================================================================
cat("\n===== 2. NMF 共识聚类 =====\n")

# NMF 需要非负矩阵，用原始 FPKM（top3000）
fpkm_top <- as.matrix(round(fpkm[top_genes, ]))
fpkm_top[fpkm_top < 0] <- 0
cat(sprintf("NMF 输入: %d 基因 x %d 样本, rank=%s, nrun=%d\n",
    nrow(fpkm_top), ncol(fpkm_top), paste(nmf_rank, collapse = ","), nmf_nrun))

nmf_res <- nmf(fpkm_top, rank = nmf_rank, nrun = nmf_nrun,
               method = "brunet", seed = 20260729, .options = "p")
gc()

# --- 三指标汇总 ---
summ <- summary(nmf_res)
nmf_metrics <- data.frame(
  rank = nmf_rank,
  cophenetic = summ$cophenetic,
  dispersion = summ$dispersion,
  silhouette = summ$silhouette.consensus
)
write.csv(nmf_metrics, file.path(dir_nmf, "nmf_metrics.csv"), row.names = FALSE)
cat("NMF 三指标:\n")
print(nmf_metrics)

# --- 图: cophenetic ---
p_coph <- ggplot(nmf_metrics, aes(x = rank, y = cophenetic)) +
  geom_line(color = "#E64B35", linewidth = 1) + geom_point(color = "#E64B35", size = 3) +
  scale_x_continuous(breaks = nmf_rank) +
  labs(title = "NMF Cophenetic coefficient (elbow = optimal rank)",
       x = "Rank", y = "Cophenetic coefficient") +
  theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_nmf, "nmf_cophenetic.pdf"), p_coph, width = 6, height = 4.5)
cat("写出 nmf_cophenetic.pdf\n")

# --- 图: dispersion ---
p_disp <- ggplot(nmf_metrics, aes(x = rank, y = dispersion)) +
  geom_line(color = "#00A087", linewidth = 1) + geom_point(color = "#00A087", size = 3) +
  scale_x_continuous(breaks = nmf_rank) +
  labs(title = "NMF Dispersion (higher = more stable)",
       x = "Rank", y = "Dispersion") +
  theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_nmf, "nmf_dispersion.pdf"), p_disp, width = 6, height = 4.5)
cat("写出 nmf_dispersion.pdf\n")

# --- 图: silhouette ---
p_sil <- ggplot(nmf_metrics, aes(x = rank, y = silhouette)) +
  geom_line(color = "#F39B7F", linewidth = 1) + geom_point(color = "#F39B7F", size = 3) +
  scale_x_continuous(breaks = nmf_rank) +
  labs(title = "NMF Silhouette width (higher = better separation)",
       x = "Rank", y = "Silhouette") +
  theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_nmf, "nmf_silhouette.pdf"), p_sil, width = 6, height = 4.5)
cat("写出 nmf_silhouette.pdf\n")

# --- 图: rank 选择三指标面板 ---
p_rank <- ggplot(nmf_metrics, aes(x = rank)) +
  geom_line(aes(y = cophenetic, color = "Cophenetic"), linewidth = 1) +
  geom_point(aes(y = cophenetic, color = "Cophenetic"), size = 2.5) +
  geom_line(aes(y = dispersion / max(dispersion), color = "Dispersion (scaled)"), linewidth = 1, linetype = 2) +
  geom_point(aes(y = dispersion / max(dispersion), color = "Dispersion (scaled)"), size = 2.5) +
  geom_line(aes(y = silhouette, color = "Silhouette"), linewidth = 1, linetype = 3) +
  geom_point(aes(y = silhouette, color = "Silhouette"), size = 2.5) +
  scale_x_continuous(breaks = nmf_rank) +
  scale_color_manual(values = c("Cophenetic" = "#E64B35", "Dispersion (scaled)" = "#00A087", "Silhouette" = "#F39B7F")) +
  labs(title = "NMF rank selection (cophenetic / dispersion / silhouette)",
       x = "Rank", y = "Value (dispersion scaled to 0-1)", color = "Metric") +
  theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_nmf, "nmf_rank_selection.pdf"), p_rank, width = 8, height = 5.5)
cat("写出 nmf_rank_selection.pdf\n")

# --- 图: 各 rank 共识矩阵热图 ---
pdf(file.path(dir_nmf, "nmf_consensus_heatmap.pdf"), width = 12, height = 8)
par(mfrow = c(2, 3))
for (r in nmf_rank) {
  cm <- nmf_res$consensus[[as.character(r)]]
  cl <- predict(nmf_res$fit[[as.character(r)]])
  ord <- order(cl)
  image(cm[ord, ord], main = paste0("NMF consensus rank=", r),
        xlab = "Sample", ylab = "Sample",
        col = colorRampPalette(c("white", "#4DBBD5", "#E64B35"))(50), axes = FALSE)
}
dev.off()
cat("写出 nmf_consensus_heatmap.pdf\n")

# NMF 最优 rank（cophenetic 拐点）
best_nmf_rank <- nmf_metrics$rank[which.max(diff(nmf_metrics$cophenetic)) + 1]
cat(sprintf("NMF 最优 Rank (Cophenetic 拐点): %d\n", best_nmf_rank))

# ================================================================
# 3. Bootstrap k-means 验证
# ================================================================
cat("\n===== 3. Bootstrap k-means =====\n")

kmeans_stability <- function(data, k, n_iter = 100) {
  n <- ncol(data)
  agreement <- matrix(0, n, n)
  colnames(agreement) <- rownames(agreement) <- colnames(data)
  set.seed(20260729)
  for (i in 1:n_iter) {
    boot_genes <- sample(1:nrow(data), replace = TRUE)
    km <- kmeans(t(data[boot_genes, ]), centers = k, nstart = 10, iter.max = 100)
    cluster <- km$cluster
    for (j in 1:n) agreement[j, cluster == cluster[j]] <- agreement[j, cluster == cluster[j]] + 1
  }
  return(agreement / n_iter)
}

kmeans_stability_list <- list()
kmeans_matrices <- list()
for (k in 2:max_k) {
  cat(sprintf("  K=%d 的 bootstrap k-means...\n", k))
  km_mat <- kmeans_stability(as.matrix(log2_fpkm_top), k, n_iter = kmeans_n_iter)
  kmeans_stability_list[[k]] <- km_mat
  kmeans_matrices[[as.character(k)]] <- km_mat
}

# 稳定性分数（同簇平均共现频率）
kmeans_pac <- data.frame(k = 2:max_k, stability = NA)
for (k in 2:max_k) {
  km_mat <- kmeans_stability_list[[k]]
  km_cdf <- ecdf(km_mat[lower.tri(km_mat)])
  kmeans_pac[k - 1, "stability"] <- 1 - (km_cdf(0.6) - km_cdf(0.4))
}
best_k_kmeans <- kmeans_pac$k[which.max(kmeans_pac$stability)]
write.csv(kmeans_pac, file.path(dir_kmeans, "kmeans_stability_scores.csv"), row.names = FALSE)
cat("写出 kmeans_stability_scores.csv\n")

# --- 图: 稳定性曲线 ---
p_kmeans <- ggplot(kmeans_pac, aes(x = k, y = stability)) +
  geom_line(color = "#4DBBD5", linewidth = 1) + geom_point(color = "#4DBBD5", size = 3) +
  scale_x_continuous(breaks = 2:max_k) +
  labs(title = "Bootstrap k-means stability (higher = more stable)",
       x = "K", y = "Stability") +
  theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_kmeans, "kmeans_stability_curve.pdf"), p_kmeans, width = 6, height = 4.5)
cat("写出 kmeans_stability_curve.pdf\n")

# --- 图: 各 K 共识矩阵热图 ---
pdf(file.path(dir_kmeans, "kmeans_consensus_heatmap.pdf"), width = 12, height = 8)
par(mfrow = c(2, 3))
for (k in 2:max_k) {
  km_mat <- kmeans_stability_list[[k]]
  # 按 k-means 最终聚类排序
  set.seed(20260729)
  km_final <- kmeans(t(log2_fpkm_top), centers = k, nstart = 10)
  ord <- order(km_final$cluster)
  image(km_mat[ord, ord], main = paste0("k-means consensus K=", k),
        xlab = "Sample", ylab = "Sample",
        col = colorRampPalette(c("white", "#4DBBD5", "#E64B35"))(50), axes = FALSE)
  cum_pos <- cumsum(table(km_final$cluster[ord])) / length(ord)
  abline(h = cum_pos[-length(cum_pos)], v = cum_pos[-length(cum_pos)], lwd = 2, col = "darkgray", lty = 2)
}
dev.off()
cat("写出 kmeans_consensus_heatmap.pdf\n")

# --- 图: k-means 最优 K vs 预设分组 ---
set.seed(20260729)
km_best <- kmeans(t(log2_fpkm_top), centers = best_k_kmeans, nstart = 20)
km_df <- data.frame(sample_id = names(km_best$cluster), cluster = as.factor(km_best$cluster))
km_df <- merge(km_df, pdata, by = "sample_id")
p_km_compare <- ggplot(km_df, aes(x = brain_region, fill = cluster)) +
  geom_bar(position = "fill", width = 0.7) +
  facet_wrap(~ group) +
  labs(title = paste0("k-means K=", best_k_kmeans, " vs known groups"),
       x = "Region", y = "Proportion", fill = "Cluster") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(dir_kmeans, "kmeans_vs_known_groups.pdf"), p_km_compare, width = 8, height = 5)
cat("写出 kmeans_vs_known_groups.pdf\n")

# ================================================================
# 汇总
# ================================================================
cat("\n===== 共识聚类汇总 =====\n")
cat(sprintf("CCP 最优 K (PAC): %d\n", best_k_pac))
cat(sprintf("NMF 最优 Rank (Cophenetic 拐点): %d\n", best_nmf_rank))
cat(sprintf("k-means 最优 K (Stability): %d\n", best_k_kmeans))

# 汇总 MD
summary_md <- c(
  "# 01c 共识聚类汇总",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "三种独立方法统一使用 top3000 最变异基因（log2(FPKM+1)）。",
  "",
  "## 最优聚类数",
  "",
  "| 方法 | 最优 K | 依据 |",
  "|------|--------|------|",
  sprintf("| ConsensusClusterPlus | **%d** | PAC 最小 (%.4f) |", best_k_pac, min(pac_scores$PAC)),
  sprintf("| NMF | **%d** | Cophenetic 拐点 |", best_nmf_rank),
  sprintf("| Bootstrap k-means | **%d** | Stability 最高 (%.4f) |", best_k_kmeans, max(kmeans_pac$stability)),
  "",
  "## 一致性与结论",
  ""
)
if(best_k_pac == 4 && best_nmf_rank == 4 && best_k_kmeans == 4) {
  summary_md <- c(summary_md, "- 三种方法一致指向 **K=4**，与预设 4 脑区完全吻合。")
} else {
  summary_md <- c(summary_md, sprintf("- CCP=%d, NMF=%d, k-means=%d，请结合具体证据判断。", best_k_pac, best_nmf_rank, best_k_kmeans))
}
summary_md <- c(summary_md, "",
  "## 样本共识度（CCP K=4）",
  "",
  "| 样本 | 脑区 | 组别 | 共识度 |",
  "|------|------|------|--------|")
for(i in 1:nrow(ic_df)) {
  summary_md <- c(summary_md, sprintf("| %s | %s | %s | %.4f |",
    ic_df$sample_id[i], ic_df$brain_region[i], ic_df$group[i], ic_df$item_consensus[i]))
}
summary_md <- c(summary_md, "", "---", "", "*报告由 01c_consensus_clustering.R 自动生成*")
writeLines(summary_md, file.path(output_dir, "01c_summary.md"))
cat("写出 01c_summary.md\n")

# 保存全部结果
save(ccp_results, pac_scores, best_k_pac, nmf_res, nmf_metrics, best_nmf_rank,
     kmeans_stability_list, kmeans_pac, best_k_kmeans,
     ic_best, ic_df, consensus_class,
     file = file.path(output_dir, "01c_consensus_results.RData"))

cat("\n---- 完成 ----\n")
sessionInfo()
