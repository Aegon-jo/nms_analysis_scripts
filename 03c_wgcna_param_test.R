# ============================================================
# 03c_wgcna_param_test.R
# 功能：Step 3 WGCNA 参数敏感性探索（不影响 03a/03b 主流程与结果）
# 输入：result/03a_preprocessed.RData（datExpr, pdata，03a 产出）
# 输出：result/test/{A,B,C}/module_region_{H,OC,PFC,ST}.csv（每脑区响应表）
#       result/test/{A,B,C}/module_assignment.csv（该组模块分配）
#       result/test/param_comparison.csv（各组汇总对比）
# 方法：对每组 blockwiseModules 参数（power/minModuleSize/deepSplit），
#       复用 03b 的模块×脑区 ME 3v3 t 检验，统计每脑区显著模块数
# ============================================================

# ---- 参数 ----
output_dir <- "result/test"
p_cut <- 0.05
regions <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/03_wgcna")

# ---- 包 ----
library(WGCNA)
options(stringsAsFactors = FALSE)

# ---- 加载预处理数据（03a 产出，去脑区效应后）----
cat("加载 03a 预处理数据...\n")
load(file.path("result", "03a_preprocessed.RData"))  # datExpr, pdata
cat(sprintf("datExpr: %d 样本 x %d 基因\n", nrow(datExpr), ncol(datExpr)))
pdata <- pdata[rownames(datExpr), ]

# ---- 参数组 ----
param_sets <- list(
  A = list(power = 26, minModuleSize = 30, deepSplit = 2, label = "A: power26 min30 ds2 (当前)"),
  B = list(power = 26, minModuleSize = 20, deepSplit = 3, label = "B: power26 min20 ds3"),
  C = list(power = 22, minModuleSize = 20, deepSplit = 3, label = "C: power22 min20 ds3")
)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 模块×脑区检验函数（与 03b 同构）----
region_test <- function(datExpr, module_colors, pdata, regions) {
  MEs0 <- moduleEigengenes(datExpr, colors = module_colors)$eigengenes
  MEs <- orderMEs(MEs0)
  rows <- list()
  for (mod in names(MEs)) {
    mod_clean <- sub("^ME", "", mod)
    for (br in regions) {
      idx_nms <- pdata$brain_region == br & pdata$group == "NMS"
      idx_con <- pdata$brain_region == br & pdata$group == "CON"
      x_nms <- MEs[idx_nms, mod]
      x_con <- MEs[idx_con, mod]
      tt <- tryCatch(t.test(x_nms, x_con), error = function(e) NULL)
      if (is.null(tt)) next
      diff <- mean(x_nms) - mean(x_con)
      rows[[paste0(mod, "_", br)]] <- data.frame(
        module = mod_clean, region = br,
        diff = round(diff, 4), t_stat = round(unname(tt$statistic), 3),
        pvalue = tt$p.value, direction = ifelse(diff > 0, "up", "down"),
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# ---- 逐组探索 ----
comparison <- list()
for (nm in names(param_sets)) {
  ps <- param_sets[[nm]]
  cat(sprintf("\n===== 参数组 %s =====\n", nm))
  dir.create(file.path(output_dir, nm), showWarnings = FALSE, recursive = TRUE)

  net <- blockwiseModules(datExpr,
    power = ps$power,
    maxBlockSize = ncol(datExpr),
    TOMType = "signed", networkType = "signed",
    minModuleSize = ps$minModuleSize,
    deepSplit = ps$deepSplit,
    reassignThreshold = 0,
    mergeCutHeight = 0.25,
    numericLabels = TRUE,
    pamRespectsDendro = FALSE,
    saveTOMs = FALSE,
    verbose = 1)
  module_colors <- labels2colors(net$colors)
  n_modules <- length(unique(module_colors))
  cat(sprintf("  模块数: %d（含 grey）\n", n_modules))

  # 模块分配表（该组）
  ma <- data.frame(gene = colnames(datExpr), module_label = net$colors,
                   module_color = module_colors, stringsAsFactors = FALSE)
  write.csv(ma, file.path(output_dir, nm, "module_assignment.csv"), row.names = FALSE)

  # 模块×脑区检验
  region_df <- region_test(datExpr, module_colors, pdata, regions)
  sig <- region_df[region_df$pvalue < p_cut, ]
  cat("  显著模块数（任一脑区）:", length(unique(sig$module)), "\n")

  # 每脑区响应表 + 显著数
  sig_by_region <- setNames(integer(length(regions)), regions)
  for (br in regions) {
    sub_df <- region_df[region_df$region == br, c("module", "diff", "t_stat", "pvalue", "direction")]
    sub_df <- sub_df[order(sub_df$pvalue), ]
    write.csv(sub_df, file.path(output_dir, nm, paste0("module_region_", br, ".csv")), row.names = FALSE)
    sig_by_region[br] <- sum(sub_df$pvalue < p_cut)
    cat(sprintf("    %s: 显著 %d 个（最小 p = %.4f, 模块 %s）\n", br, sig_by_region[br],
        min(sub_df$pvalue), sub_df$module[1]))
  }

  key_mods <- sort(setdiff(unique(sig$module), "grey"))
  comparison[[nm]] <- data.frame(
    set = nm, label = ps$label,
    power = ps$power, minModuleSize = ps$minModuleSize, deepSplit = ps$deepSplit,
    n_modules = n_modules, n_grey = sum(module_colors == "grey"),
    sig_H = sig_by_region["H"], sig_OC = sig_by_region["OC"],
    sig_PFC = sig_by_region["PFC"], sig_ST = sig_by_region["ST"],
    key_modules = paste(key_mods, collapse = ";"),
    stringsAsFactors = FALSE)
}

cmp_df <- do.call(rbind, comparison)
write.csv(cmp_df, file.path(output_dir, "param_comparison.csv"), row.names = FALSE)
cat("\n===== 参数对比汇总 =====\n")
print(cmp_df[, c("set", "power", "minModuleSize", "deepSplit", "n_modules",
                 "sig_H", "sig_OC", "sig_PFC", "sig_ST", "key_modules")])

cat("\n---- 完成 ----\n")
