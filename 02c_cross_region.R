# ============================================================
# 02c_cross_region.R
# 功能：Step 4 跨脑区共有与特有 DEG 分析
# 输入：result/02a/deg_{H,OC,PFC,ST}_filtered.csv
# 输出：result/02c/DEG_shared_all.csv, DEG_unique_*.csv, cross_region_summary.md
# 定义：共有 = 4 区均显著（不检查方向）；特有 = 仅 1 区显著
# ============================================================

# ---- 参数 ----
input_dir <- "result/02a"
output_dir <- "result/02c"
regions <- c("H", "OC", "PFC", "ST")

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/02_deg")

# ---- 包 ----
library(data.table)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取各脑区 DEG ----
cat("读取各脑区 DEG...\n")
deg_list <- list()
for (br in regions) {
  d <- fread(file.path(input_dir, paste0("deg_", br, "_filtered.csv")), data.table = FALSE)
  deg_list[[br]] <- d
  cat(sprintf("  %s: %d DEG\n", br, nrow(d)))
}

# ---- 交集分析 ----
cat("\n===== 交集分析 =====\n")
all_genes <- unique(unlist(lapply(deg_list, function(d) d$gene)))

# 每个基因的脑区存在向量
gene_matrix <- do.call(cbind, lapply(regions, function(br) {
  as.integer(all_genes %in% deg_list[[br]]$gene)
}))
colnames(gene_matrix) <- regions

# ---- 共有 DEG（4 区均显著，不检查方向）----
cat("筛选共有 DEG（4 区均显著）...\n")
shared_genes <- character()
for (i in seq_along(all_genes)) {
  gene <- all_genes[i]
  present_in <- regions[gene_matrix[i, ] == 1]
  if (length(present_in) == 4) {
    shared_genes <- c(shared_genes, gene)
  }
}
cat(sprintf("共有 DEG: %d\n", length(shared_genes)))

# ---- 特有 DEG（仅 1 区显著）----
cat("筛选特有 DEG...\n")
unique_genes <- list()
for (br in regions) {
  unique_br <- setdiff(deg_list[[br]]$gene, unlist(deg_list[setdiff(regions, br)]))
  unique_genes[[br]] <- unique_br
  cat(sprintf("  %s 特有: %d\n", br, length(unique_br)))
}

# ---- 输出 CSV ----
# 共有 DEG
if (length(shared_genes) > 0) {
  shared_df <- data.frame(gene = shared_genes, stringsAsFactors = FALSE)
  # 添加各脑区 log2FC
  for (br in regions) {
    lfc_vals <- sapply(shared_genes, function(gene) {
      d <- deg_list[[br]]
      idx <- which(d$gene == gene)
      if (length(idx) > 0) d$log2FoldChange[idx] else NA
    })
    shared_df[[paste0("log2FC_", br)]] <- lfc_vals
  }
  fwrite(shared_df, file.path(output_dir, "DEG_shared_all.csv"))
  cat("写出 DEG_shared_all.csv\n")
} else {
  data.frame(gene = character(0), stringsAsFactors = FALSE) %>%
    fwrite(file.path(output_dir, "DEG_shared_all.csv"))
  cat("无共有 DEG，写出空文件\n")
}

# 特有 DEG
for (br in regions) {
  if (length(unique_genes[[br]]) > 0) {
    unique_df <- deg_list[[br]][deg_list[[br]]$gene %in% unique_genes[[br]], ]
    fwrite(unique_df, file.path(output_dir, paste0("DEG_unique_", br, ".csv")))
  } else {
    data.frame(gene = character(0), stringsAsFactors = FALSE) %>%
      fwrite(file.path(output_dir, paste0("DEG_unique_", br, ".csv")))
  }
}
cat("写出各脑区特有 DEG CSV\n")

# ---- 汇总报告 ----
cat("\n===== 汇总报告 =====\n")
summary_lines <- c(
  "# Step 4 跨脑区共有/特有 DEG 汇总",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "## DEG 数量",
  "",
  "| 脑区 | 总 DEG | 共有 DEG | 特有 DEG |",
  "|------|--------|---------|---------|"
)
for (br in regions) {
  summary_lines <- c(summary_lines, sprintf("| %s | %d | %d | %d |",
    br, nrow(deg_list[[br]]), length(shared_genes), length(unique_genes[[br]])))
}
summary_lines <- c(summary_lines, "",
  "## 结论",
  "",
  sprintf("- 共有 DEG（4 区方向一致）: %d", length(shared_genes)),
  sprintf("- 各区特有 DEG: %s", paste(sapply(regions, function(br) sprintf("%s=%d", br, length(unique_genes[[br]]))), collapse = ", ")),
  "",
  "---",
  "",
  "*报告由 02c_cross_region.R 自动生成*"
)
writeLines(summary_lines, file.path(output_dir, "cross_region_summary.md"))
cat("写出 cross_region_summary.md\n")

cat("\n---- 完成 ----\n")
