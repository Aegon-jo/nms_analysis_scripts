# ============================================================
# 03b_wgcna_traits.R
# 功能：Step 3 WGCNA 模块-脑区 NMS 响应检验 + 每脑区响应表 + 热图
# 输入：result/03a_network_result.RData, data/pdata.csv
# 注：基因-模块分配表由 03a 输出 module_assignment.csv（gene/module_label/module_color 三列，
#     全基因未筛选），03b 不再重复输出模块基因列表
# 输出：module_region_{H,OC,PFC,ST}.csv（每脑区一个：该脑区各模块的 diff/p 值，即热图原始数据）
#       module_region_heatmap.pdf（模块×脑区 热图）
# 方法：03a 已按脑区去均值（残差化脑区主效应），网络由脑区内共变主导；
#       对每个模块 ME 在 4 脑区各自做 NMS vs CON 差异检验（3v3 t 检验），
#       效应量用 ME 差值（NMS − CON），p 值与展示值同源（均基于 ME）；
#       关键模块 = 任一脑区 p<0.05 的模块（剔除 grey）
# ============================================================

# ---- 参数 ----
output_dir <- "result"
p_cut <- 0.05    # 脑区 NMS 响应显著阈值
regions <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/03_wgcna")

# ---- 包 ----
library(WGCNA)
library(pheatmap)
options(stringsAsFactors = FALSE)

# ---- 加载 ----
cat("加载 03a 结果...\n")
load(file.path(output_dir, "03a_network_result.RData"))  # datExpr, module_colors, net, power, module_df
pdata <- read.csv("data/pdata.csv", stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id
pdata <- pdata[rownames(datExpr), ]
nSamples <- nrow(datExpr)

# ---- 模块特征基因 ----
cat("\n===== 模块特征基因 =====\n")
MEs0 <- moduleEigengenes(datExpr, colors = module_colors)$eigengenes
MEs <- orderMEs(MEs0)

# ---- 模块 × 脑区 NMS 响应检验（与各脑区 DEG 检验同构；p 值与效应量均基于 ME）----
cat("\n===== 模块 × 脑区 NMS 响应检验 =====\n")
region_df_list <- list()
for (mod in names(MEs)) {
  mod_clean <- sub("^ME", "", mod)
  for (br in regions) {
    idx_nms <- pdata$brain_region == br & pdata$group == "NMS"
    idx_con <- pdata$brain_region == br & pdata$group == "CON"
    x_nms <- MEs[idx_nms, mod]
    x_con <- MEs[idx_con, mod]
    tt <- tryCatch(t.test(x_nms, x_con), error = function(e) NULL)
    if (is.null(tt)) next
    # 效应量：ME 差值（NMS − CON），与 p 值同源
    diff <- mean(x_nms) - mean(x_con)
    region_df_list[[paste0(mod, "_", br)]] <- data.frame(
      module = mod_clean,
      region = br,
      diff = round(diff, 4),
      t_stat = round(unname(tt$statistic), 3),
      pvalue = tt$p.value,
      direction = ifelse(diff > 0, "up", "down"),
      stringsAsFactors = FALSE
    )
  }
}
region_df <- do.call(rbind, region_df_list)

sig_region_df <- region_df[region_df$pvalue < p_cut, ]
sig_modules <- unique(sig_region_df$module)
cat(sprintf("任一脑区 NMS 响应显著（p<%.2f）的模块: %d 个\n", p_cut, length(sig_modules)))
if (nrow(sig_region_df) > 0) {
  print(sig_region_df[order(sig_region_df$pvalue), ])
}

# ---- 热图（模块 × 脑区 ME 差值，标注显著性）----
cat("\n===== 模块 × 脑区热图 =====\n")
mod_order <- unique(region_df$module)
diff_mat <- matrix(NA, nrow = length(mod_order), ncol = length(regions),
                   dimnames = list(mod_order, regions))
pval_mat <- matrix(NA, nrow = length(mod_order), ncol = length(regions),
                   dimnames = list(mod_order, regions))
for (i in seq_len(nrow(region_df))) {
  diff_mat[region_df$module[i], region_df$region[i]] <- region_df$diff[i]
  pval_mat[region_df$module[i], region_df$region[i]] <- region_df$pvalue[i]
}
text_mat <- matrix("", nrow(diff_mat), ncol(diff_mat))
for (i in seq_len(nrow(diff_mat))) {
  for (j in seq_len(ncol(diff_mat))) {
    if (!is.na(diff_mat[i, j])) {
      star <- ifelse(pval_mat[i, j] < 0.001, "***",
              ifelse(pval_mat[i, j] < 0.01, "**",
              ifelse(pval_mat[i, j] < 0.05, "*", "")))
      text_mat[i, j] <- paste0(sprintf("%.2f", diff_mat[i, j]), star)
    }
  }
}
max_abs <- max(abs(diff_mat), na.rm = TRUE)
if (max_abs == 0) max_abs <- 1
pdf(file.path(output_dir, "module_region_heatmap.pdf"), width = 7, height = 9)
pheatmap(diff_mat,
         display_numbers = text_mat,
         number_color = "black",
         color = colorRampPalette(c("blue", "white", "red"))(50),
         breaks = seq(-max_abs, max_abs, length.out = 51),
         cluster_cols = FALSE,
         cluster_rows = FALSE,
         main = "Module ME difference (NMS - CON) by brain region\n(* p<0.05, ** p<0.01, *** p<0.001)")
dev.off()
cat("写出 module_region_heatmap.pdf\n")

# ---- 关键模块（任一脑区显著，剔除 grey）----
cat("\n===== 关键模块 =====\n")
key_modules <- unique(sig_region_df$module)
key_modules <- setdiff(key_modules, "grey")   # grey 为未分配基因，不交付下游
cat("关键模块:", paste(sort(key_modules), collapse = ", "), "\n")

# ---- 每脑区模块响应表（热图原始数据：该脑区各模块的 diff 与 p 值）----
cat("\n===== 每脑区模块响应表 =====\n")
for (br in regions) {
  sub_df <- region_df[region_df$region == br, c("module", "diff", "t_stat", "pvalue", "direction")]
  sub_df <- sub_df[order(sub_df$pvalue), ]
  write.csv(sub_df, file.path(output_dir, paste0("module_region_", br, ".csv")), row.names = FALSE)
  cat(sprintf("写出 module_region_%s.csv（%d 模块）\n", br, nrow(sub_df)))
}

# ---- 模块大小汇总 ----
mod_size <- sort(table(module_colors), decreasing = TRUE)
cat("\n===== 模块大小 =====\n")
print(mod_size)

# ---- 保存 ----
save(MEs, region_df, sig_region_df, key_modules,
     file = file.path(output_dir, "03b_trait_result.RData"))

cat("\n---- 完成 ----\n")
