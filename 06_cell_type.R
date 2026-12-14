# ============================================================
# 06_cell_type.R
# 功能：Step 6 脑细胞类型组成估计（BRETIGEA 官方方法）
# 输入：data/fpkm_expr.csv（未过滤 FPKM, symbol 行名）, data/pdata.csv
# 输出：result/celltype_spv.csv（24×6 SPV 矩阵 + 分组信息）
#       result/celltype_diff_{H,OC,PFC,ST}.pdf / .png（各脑区 CON vs NMS 箱线图）
#       result/celltype_diff_pvalues.csv（Wilcoxon p 值）
#       result/celltype_summary.md（汇总）
# 方法：BRETIGEA v1.0.3（McKenzie et al. 2018, PMID 29892006 官方 R 包）
#       brainCells(species="mouse", nMarker=50)：取 markers_df_mouse_brain 的
#       6 类小鼠脑细胞 consensus marker（ast/end/mic/neu/oli/opc），每类取前
#       50 个在表达矩阵中存在且表达>0 的 marker，减均值后 SVD 取第一奇异向量，
#       得到各样本细胞类型替代比例变量（SPV）；各脑区 CON vs NMS 用 Wilcoxon。
# 修复记录（2026-08-07）：旧版 ssGSEA 脚本 merge() 默认按 sample_id 字母序
#       重排行序，导致 H/OC/ST 三脑区样本错位；改用 BRETIGEA 官方方法并修复
#       分组逻辑（直接按 brain_region 列分组）。
# ============================================================

# ---- 参数 ----
input_fpkm  <- "data/fpkm_expr.csv"
input_pdata <- "data/pdata.csv"
output_dir  <- "result"
regions     <- c("H", "OC", "PFC", "ST")
n_marker    <- 50          # 论文验证值（McKenzie 2018 Fig 6：top 50 marker 的 SVD 与 IHC 显著相关）
species     <- "mouse"     # markers_df_mouse_brain（大鼠同源 symbol，覆盖率约 80-89%）
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/06_cell_type")

# ---- 包 ----
suppressMessages(library(BRETIGEA))
suppressMessages(library(reshape2))
suppressMessages(library(ggplot2))
suppressMessages(library(ggpubr))

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 输入 ----
fpkm <- read.csv(input_fpkm, check.names = FALSE)
rownames(fpkm) <- fpkm$Symbol
expr <- as.matrix(fpkm[, -1])                    # 基因 × 样本（19780 × 24）
pdata <- read.csv(input_pdata, stringsAsFactors = FALSE)

cat("输入矩阵维度(基因×样本):", dim(expr), "\n")
cat("BRETIGEA 版本:", as.character(packageVersion("BRETIGEA")), "\n")
cat("marker 数据: markers_df_mouse_brain（6 类小鼠脑细胞 consensus marker）\n")

# ---- BRETIGEA 细胞类型比例估计（SVD）----
cat("\n===== BRETIGEA brainCells 估计细胞类型比例 =====\n")
# capture.output 抑制 brainCells 内部 print（marker 列表 / 相关性矩阵）
invisible(capture.output(
  spv <- brainCells(expr, nMarker = n_marker, species = species)
))
cat("SPV 矩阵维度(样本×细胞):", dim(spv), "\n")
cat("细胞类型:", paste(colnames(spv), collapse = ", "), "\n")

# 合并样本分组信息
spv_df <- as.data.frame(spv)
spv_df$sample_id <- rownames(spv_df)
df <- merge(spv_df, pdata[, c("sample_id", "group", "brain_region")], by = "sample_id")
write.csv(df, file.path(output_dir, "celltype_spv.csv"), row.names = FALSE)
cat("写出 celltype_spv.csv（24×6 SPV + 分组信息）\n")

# ---- 各脑区 CON vs NMS 差异分析（修复：按 brain_region 列正确分组）----
cat("\n===== 各脑区 CON vs NMS Wilcoxon 检验 =====\n")
celltypes <- colnames(spv)
celltype_names <- c(ast = "Astrocyte", end = "Endothelial", mic = "Microglia",
                    neu = "Neuron", oli = "Oligodendrocyte", opc = "OPC")

diff_results <- list()
for(br in regions) {
  sub <- df[df$brain_region == br, ]            # 正确分组（修复旧版错位 bug）
  pvals <- sapply(celltypes, function(ct) {
    x <- sub[[ct]][sub$group == "CON"]
    y <- sub[[ct]][sub$group == "NMS"]
    tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA)
  })
  diff_results[[br]] <- data.frame(celltype = celltypes, pvalue = pvals, region = br)
  cat(sprintf("%s: %s\n", br, paste(sprintf("%s=%.2f", celltypes, pvals), collapse = " ")))

  # 长格式绘图数据
  br_long <- melt(sub[, c("sample_id", "group", celltypes)],
                  id.vars = c("sample_id", "group"),
                  variable.name = "celltype", value.name = "spv")
  br_long$celltype <- factor(celltype_names[as.character(br_long$celltype)],
                             levels = celltype_names[celltypes])

  # 箱线图 + 抖动点 + Wilcoxon p 标注
  p <- ggplot(br_long, aes(x = celltype, y = spv, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
    geom_jitter(position = position_dodge(0.6), size = 1.5, alpha = 0.5) +
    scale_fill_manual(values = c("CON" = "#4DBBD5", "NMS" = "#E64B35")) +
    stat_compare_means(aes(group = group), method = "wilcox.test",
                       label = "p.signif", size = 3) +
    labs(title = paste0("Cell type proportions: ", br, " (CON vs NMS)"),
         x = "", y = "Surrogate proportion (SVD)", fill = "") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(hjust = 0.5))
  ggsave(file.path(output_dir, paste0("celltype_diff_", br, ".pdf")), p, width = 8, height = 4.5)
  ggsave(file.path(output_dir, paste0("celltype_diff_", br, ".png")), p, width = 8, height = 4.5, dpi = 300)
  cat(sprintf("写出 celltype_diff_%s.pdf / .png\n", br))
}

# ---- 汇总 ----
diff_all <- do.call(rbind, diff_results)
write.csv(diff_all, file.path(output_dir, "celltype_diff_pvalues.csv"), row.names = FALSE)

summary_lines <- c(
  "# Step 6 脑细胞类型组成估计汇总（BRETIGEA）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "## SPV 矩阵",
  "",
  sprintf("- 样本×细胞类型: %d×%d", nrow(spv_df), length(celltypes)),
  "- 细胞类型: Astrocyte, Endothelial, Microglia, Neuron, Oligodendrocyte, OPC",
  sprintf("- 方法: BRETIGEA v%s brainCells(species=\"%s\", nMarker=%d)",
          as.character(packageVersion("BRETIGEA")), species, n_marker),
  "",
  "## 各脑区 CON vs NMS 差异（Wilcoxon p<0.05）",
  "",
  "| 脑区 | 显著细胞类型 |",
  "|------|------------|"
)
for(br in regions) {
  sig_ct <- diff_results[[br]]$celltype[diff_results[[br]]$pvalue < 0.05]
  summary_lines <- c(summary_lines, sprintf("| %s | %s |", br,
    if(length(sig_ct) > 0) paste(sig_ct, collapse = ", ") else "无"))
}
summary_lines <- c(summary_lines, "", "---", "", "*报告由 06_cell_type.R 自动生成*")
writeLines(summary_lines, file.path(output_dir, "celltype_summary.md"))
cat("\n写出 celltype_summary.md\n")
cat("\n---- 完成 ----\n")
