# ============================================================
# 02b_deg_visualization.R
# 功能：Step 2 差异表达分析可视化
# 输入：result/02a/deg_*_all.csv, 02a_results.RData, data/fpkm_expr.csv
# 输出：result/02b/火山图/MA图/DEG计数柱状图/热图/UpSet
# ============================================================

# ---- 参数 ----
input_dir <- "result/02a"
output_dir <- "result/02b"
pval_cut <- 0.05
lfc_cut <- 1       # |log2FC| > 1（2 倍变化）
regions <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/02_deg")

# ---- 包 ----
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(UpSetR)
library(reshape2)
library(ggrepel)
library(data.table)

# ---- 读取 ----
cat("读取数据...\n")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
pdata <- read.csv("data/pdata.csv", stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id

load(file.path(input_dir, "02a_results.RData"))  # deg_by_region, deg_summary, res_main_df, sig_main, res_int_df, sig_int

norm <- read.csv("data/fpkm_expr.csv", row.names = 1, check.names = FALSE)
norm <- as.matrix(norm)

# 颜色
group_colors <- c("CON" = "#4DBBD5", "NMS" = "#E64B35")
region_colors <- c("H" = "#4DBBD5", "OC" = "#00A087", "PFC" = "#E64B35", "ST" = "#F39B7F")

# ================================================================
# 1. 火山图（各脑区）
# ================================================================
cat("\n===== 火山图 =====\n")
for (br in regions) {
  df <- fread(file.path(input_dir, paste0("deg_", br, "_all.csv")), data.table = FALSE)
  df$sig <- "NS"
  df$sig[!is.na(df$pvalue) & df$pvalue < pval_cut & abs(df$log2FoldChange) > lfc_cut & df$log2FoldChange > 0] <- "Up"
  df$sig[!is.na(df$pvalue) & df$pvalue < pval_cut & abs(df$log2FoldChange) > lfc_cut & df$log2FoldChange < 0] <- "Down"
  df$sig <- factor(df$sig, levels = c("Up", "Down", "NS"))
  
  # 标注 top 上调/下调基因
  up_genes <- df[df$sig == "Up", ]
  down_genes <- df[df$sig == "Down", ]
  up_genes <- up_genes[order(up_genes$pvalue), ][1:min(5, nrow(up_genes)), ]
  down_genes <- down_genes[order(down_genes$pvalue), ][1:min(5, nrow(down_genes)), ]
  label_genes <- rbind(up_genes, down_genes)
  
  p <- ggplot(df, aes(x = log2FoldChange, y = -log10(pvalue), color = sig)) +
    geom_point(size = 0.8, alpha = 0.7) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = 2, color = "grey50") +
    geom_hline(yintercept = -log10(pval_cut), linetype = 2, color = "grey50") +
    scale_color_manual(values = c(Up = "#E64B35", Down = "#4DBBD5", NS = "grey70")) +
    ggrepel::geom_text_repel(data = label_genes, aes(label = gene), size = 2.2, max.overlaps = 20) +
    labs(title = paste0("Volcano: ", br, " (NMS vs CON)"),
         x = "log2 Fold Change", y = "-log10(pvalue)", color = "") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(file.path(output_dir, paste0("volcano_", br, ".pdf")), p, width = 6, height = 5)
}
cat("火山图完成\n")

# ================================================================
# 2. MA 图（各脑区）
# ================================================================
cat("\n===== MA 图 =====\n")
for (br in regions) {
  df <- fread(file.path(input_dir, paste0("deg_", br, "_all.csv")), data.table = FALSE)
  df$sig <- ifelse(!is.na(df$pvalue) & df$pvalue < pval_cut & abs(df$log2FoldChange) > lfc_cut, "DEG", "NS")
  p <- ggplot(df, aes(x = log10(baseMean + 1), y = log2FoldChange, color = sig)) +
    geom_point(size = 0.8, alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
    scale_color_manual(values = c(DEG = "#E64B35", NS = "grey70")) +
    labs(title = paste0("MA plot: ", br, " (NMS vs CON)"),
         x = "log10(baseMean)", y = "log2 Fold Change", color = "") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(file.path(output_dir, paste0("MA_", br, ".pdf")), p, width = 6, height = 5)
}
cat("MA 图完成\n")

# ================================================================
# 3. DEG 计数柱状图
# ================================================================
cat("\n===== DEG 计数柱状图 =====\n")
deg_count_long <- reshape2::melt(deg_summary, id.vars = "region", measure.vars = c("n_up", "n_down"),
                       variable.name = "direction", value.name = "n")
deg_count_long$direction <- factor(deg_count_long$direction, levels = c("n_up", "n_down"),
                                   labels = c("Up", "Down"))
p_count <- ggplot(deg_count_long, aes(x = region, y = n, fill = direction)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.6) +
  geom_text(aes(label = n), position = position_dodge(width = 0.6), vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = c(Up = "#E64B35", Down = "#4DBBD5")) +
  labs(title = "DEG counts by brain region (p<0.05, |log2FC|>1)",
       x = "Brain region", y = "Number of DEGs", fill = "") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(output_dir, "deg_count_barplot.pdf"), p_count, width = 6, height = 4.5)
cat("DEG 计数柱状图完成\n")

# ================================================================
# 4. 显著基因热图（各脑区合并 top DEG）
# ================================================================
cat("\n===== 热图 =====\n")

# 合并 4 脑区显著基因（p<0.05 且 |lfc|>1），取每脑区 top30 按 pvalue
top_genes <- unique(unlist(lapply(regions, function(br) {
  d <- deg_by_region[[br]]
  if(nrow(d) > 0) d$gene[order(d$pvalue)][1:min(30, nrow(d))] else character(0)
})))

if(length(top_genes) > 0) {
  heat_mat <- as.matrix(norm[rownames(norm) %in% top_genes, ])
  # 缺失基因跳过
  heat_mat <- heat_mat[complete.cases(heat_mat), ]
  
  ann_col <- data.frame(
    Region = pdata$brain_region,
    Group = pdata$group,
    row.names = pdata$sample_id
  )
  ann_colors <- list(Region = region_colors, Group = group_colors)
  
  pdf(file.path(output_dir, "deg_heatmap.pdf"), width = 8, height = 10)
  pheatmap(heat_mat,
           annotation_col = ann_col,
           annotation_colors = ann_colors,
           scale = "row",
           clustering_method = "ward.D2",
           color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
           show_rownames = TRUE,
           fontsize_row = 5,
           fontsize_col = 7,
           main = "Top DEGs across regions (log2FPKM, row-scaled)")
  dev.off()
  cat(sprintf("热图完成（%d 基因）\n", nrow(heat_mat)))
} else {
  cat("无显著基因，跳过热图\n")
}

# ================================================================
# 5. UpSet 图（4 脑区 DEG 交集）
# ================================================================
cat("\n===== UpSet 图 =====\n")
all_deg_genes <- unique(unlist(lapply(regions, function(br) deg_by_region[[br]]$gene)))
if(length(all_deg_genes) > 0) {
  upset_df <- as.data.frame(matrix(0, nrow = length(all_deg_genes), ncol = 4))
  rownames(upset_df) <- all_deg_genes
  colnames(upset_df) <- regions
  for (br in regions) {
    upset_df[deg_by_region[[br]]$gene, br] <- 1
  }
  pdf(file.path(output_dir, "deg_upset_4regions.pdf"), width = 8, height = 5)
  upset(upset_df, sets = regions, sets.bar.color = "#377EB8",
        order.by = "freq", nsets = 4, nintersects = NA, main.bar.color = "#E64B35")
  dev.off()
  cat("UpSet 图完成\n")
} else {
  cat("无显著基因，跳过 UpSet\n")
}

# ================================================================
# 6. 汇总报告
# ================================================================
cat("\n===== 汇总报告 =====\n")
summary_lines <- c(
  "# Step 2 DEG 汇总报告",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "DESeq2 交互模型：`~ brain_region + treatment + brain_region:treatment`",
  "阈值：p < 0.05 且 |log2FC| > 1",
  "",
  "## DEG 计数",
  "",
  "| 脑区 | DEG 总数 | 上调 | 下调 |",
  "|------|---------|------|------|"
)
for (i in 1:nrow(deg_summary)) {
  summary_lines <- c(summary_lines, sprintf("| %s | %d | %d | %d |",
    deg_summary$region[i], deg_summary$n_DEG[i], deg_summary$n_up[i], deg_summary$n_down[i]))
}
summary_lines <- c(summary_lines, "",
  sprintf("处理主效应显著基因数: %d（LRT）", nrow(sig_main)),
  sprintf("交互效应显著基因数: %d（LRT）", nrow(sig_int)),
  "",
  "## 输出文件",
  "",
  "- 全量结果: `deg_<region>_all.csv`（含 NA 的独立过滤）",
  "- 筛选结果: `deg_<region>_filtered.csv`（p<0.05 & |lfc|>1）",
  "- 主效应: `deg_main_effect_all.csv` / `_filtered.csv`",
  "- 交互效应: `deg_interaction_all.csv` / `_filtered.csv`",
  "",
  "## 注意",
  "",
  "n=3/组/脑区，DESeq2 离散度估计保守，显著基因数可能有限；结果按探索性分析解读。",
  "",
  "---",
  "",
  "*报告由 02b_deg_visualization.R 自动生成*"
)
writeLines(summary_lines, file.path(output_dir, "deg_summary.md"))
cat("写出 deg_summary.md\n")

cat("\n---- 完成 ----\n")
