# ============================================================
# 09_translational.R
# 功能：Step 9 转化分析——每脑区 ML 标志物筛选（候选=该脑区 PPI Hub 基因）
# 输入：data/fpkm_expr.csv（log2(FPKM+1) 表达，基因×样本）, data/pdata.csv
#       07_ppi/result/hub_metrics_{br}.csv（每脑区 PPI Hub 基因）
# 输出：每脑区 {br}_LASSO_selected_genes.csv, {br}_RF_importance.csv,
#       {br}_RF_selected_genes.csv, {br}_RF_importance.pdf/png,
#       {br}_ML_consensus_biomarkers.csv, lasso_cv_curve_{br}.pdf,
#       translational_summary.md
# 方法：每脑区独立 ML——样本=该脑区 6 个（3 CON + 3 NMS），
#       特征=该脑区 PPI Hub 基因（H 10 / OC 8 / PFC 10 / ST 10）
#       LASSO(glmnet) + RF(importance Top5) → 两法交集共识标志物（无回退）
# 重构记录（2026-08-07）：
#       输入从"主效应 DEG + vst"改为"各脑区 PPI Hub 基因 + FPKM"；
#       每脑区用各自 6 样本独立 ML（用户设计：脑区特异性，不合并样本）；
#       用户指示迭代：
#       ① LASSO 固定取 lambda.1se 与 lambda.min 中非零基因数多者；
#       ② RF 不用 Boruta，固定按 MeanDecreaseAccuracy 取前 5 个特征；
#       ③ 删除 SVM-RFE（两法：LASSO + RF）；
#       ④ 共识 = LASSO ∩ RF（纯交集，无任何回退代码）；
#       ⑤ RF importance 出图（每脑区一张，PDF+PNG）。
#       注意：每脑区 n=3/组（6 样本），结果仅为探索性描述。
# ============================================================

# ---- 参数 ----
data_dir   <- "data"
output_dir <- "result"
hub_dir    <- "/home/h2100/mygl/analysis/07_ppi/result"
regions    <- c("H", "OC", "PFC", "ST")
set.seed(20260801)
ntree      <- 1000

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/09_translational")

# ---- 包 ----
library(data.table)
library(glmnet)
library(randomForest)
library(ggplot2)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取数据...\n")
fpkm <- read.csv(file.path(data_dir, "fpkm_expr.csv"), check.names = FALSE)
rownames(fpkm) <- fpkm$Symbol
expr <- log2(fpkm[, -1] + 1)                    # 基因 × 样本（log2(FPKM+1)）
pdata <- read.csv(file.path(data_dir, "pdata.csv"), stringsAsFactors = FALSE)
cat(sprintf("表达矩阵: %d 基因 × %d 样本\n", nrow(expr), ncol(expr)))

# ================================================================
# 每脑区独立 ML 主流程
# ================================================================
summary_lines <- c(
  "# Step 9 转化分析汇总（每脑区独立 ML，候选=PPI Hub 基因，两法 LASSO+RF）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "**注意**：每脑区 n=3/组（共 6 样本），结果为探索性描述。",
  ""
)

for(br in regions) {
  cat(sprintf("\n\n========== %s 脑区 ==========\n", br))

  # ---- 候选特征：该脑区 PPI Hub 基因（PPI 子网络核心）----
  hub <- read.csv(file.path(hub_dir, paste0("hub_metrics_", br, ".csv")))
  candidate_genes <- hub$gene[hub$is_hub_intersect]
  candidate_genes <- candidate_genes[candidate_genes %in% rownames(expr)]
  cat(sprintf("候选特征（PPI Hub 基因）: %d\n", length(candidate_genes)))

  # ---- 该脑区 6 样本 ----
  br_samples <- pdata$sample_id[pdata$brain_region == br]
  br_samples <- br_samples[br_samples %in% colnames(expr)]
  x <- t(expr[candidate_genes, br_samples])      # 6 样本 × 特征
  y_group <- pdata$group[match(br_samples, pdata$sample_id)]
  y_binary <- ifelse(y_group == "NMS", 1, 0)
  y_factor <- factor(y_group, levels = c("CON", "NMS"))
  cat(sprintf("ML 输入: %d 样本 × %d 特征（CON %d / NMS %d）\n",
      nrow(x), ncol(x), sum(y_group == "CON"), sum(y_group == "NMS")))

  # ================= 1. LASSO（固定取基因多者）=================
  cat("\n===== LASSO =====\n")
  lasso_genes <- character(0)
  nfolds <- min(6, nrow(x))                      # n=6 时即 LOOCV
  cvfit <- tryCatch(cv.glmnet(x, y_binary, family = "binomial", alpha = 1,
                              nfolds = nfolds, type.measure = "class"),
                    error = function(e) NULL)
  if(!is.null(cvfit)) {
    # 固定规则：比较 lambda.1se 与 lambda.min 的非零基因数，取多者（无回退）
    coef_1se <- as.numeric(coef(cvfit, s = "lambda.1se")[-1, 1])
    coef_min <- as.numeric(coef(cvfit, s = "lambda.min")[-1, 1])
    names(coef_1se) <- rownames(coef(cvfit, s = "lambda.1se"))[-1]
    names(coef_min) <- rownames(coef(cvfit, s = "lambda.min"))[-1]
    n_1se <- sum(coef_1se != 0)
    n_min <- sum(coef_min != 0)
    chosen_lambda <- if(n_1se >= n_min) "lambda.1se" else "lambda.min"
    chosen <- if(chosen_lambda == "lambda.1se") coef_1se else coef_min
    lasso_df <- data.frame(Gene = names(chosen)[chosen != 0], Coef = as.numeric(chosen[chosen != 0]))
    lasso_df <- lasso_df[order(-abs(lasso_df$Coef)), ]
    write.csv(lasso_df, file.path(output_dir, paste0(br, "_LASSO_selected_genes.csv")), row.names = FALSE)
    lasso_genes <- lasso_df$Gene
    cat(sprintf("LASSO 非零基因: %d（固定取 %s，1se=%d / min=%d）\n",
        length(lasso_genes), chosen_lambda, n_1se, n_min))
    pdf(file.path(output_dir, paste0("lasso_cv_curve_", br, ".pdf")), width = 6, height = 5)
    plot(cvfit, main = paste0("LASSO CV: ", br))
    abline(v = log(cvfit$lambda.1se), col = "red", lty = 2)
    abline(v = log(cvfit$lambda.min), col = "blue", lty = 2)
    dev.off()
    png(file.path(output_dir, paste0("lasso_cv_curve_", br, ".png")), width = 1800, height = 1500, res = 300)
    plot(cvfit, main = paste0("LASSO CV: ", br))
    abline(v = log(cvfit$lambda.1se), col = "red", lty = 2)
    abline(v = log(cvfit$lambda.min), col = "blue", lty = 2)
    dev.off()
    # LASSO 系数路径图（各特征系数随 log(lambda) 变化，glmnet 经典图）
    pdf(file.path(output_dir, paste0(br, "_LASSO_coef_path.pdf")), width = 6, height = 5)
    plot(cvfit$glmnet.fit, xvar = "lambda", label = TRUE,
         main = paste0("LASSO coefficient path: ", br))
    abline(v = log(cvfit$lambda.1se), col = "red", lty = 2)
    abline(v = log(cvfit$lambda.min), col = "blue", lty = 2)
    dev.off()
    png(file.path(output_dir, paste0(br, "_LASSO_coef_path.png")), width = 1800, height = 1500, res = 300)
    plot(cvfit$glmnet.fit, xvar = "lambda", label = TRUE,
         main = paste0("LASSO coefficient path: ", br))
    abline(v = log(cvfit$lambda.1se), col = "red", lty = 2)
    abline(v = log(cvfit$lambda.min), col = "blue", lty = 2)
    dev.off()
    cat("写出 LASSO 系数路径图\n")
  } else {
    cat("LASSO 失败（样本太少），跳过\n")
  }

  # ================= 2. Random Forest（importance 固定 Top5 + 出图）=================
  cat("\n===== Random Forest (importance Top5) =====\n")
  rf_genes <- character(0)
  if(ncol(x) >= 2) {
    rf_model <- randomForest(x = x, y = y_factor, ntree = ntree, importance = TRUE)
    imp <- importance(rf_model)
    imp_df <- data.frame(Gene = rownames(imp),
                         MeanDecreaseAccuracy = imp[, "MeanDecreaseAccuracy"],
                         MeanDecreaseGini = imp[, "MeanDecreaseGini"])
    imp_df <- imp_df[order(-imp_df$MeanDecreaseAccuracy), ]
    write.csv(imp_df, file.path(output_dir, paste0(br, "_RF_importance.csv")), row.names = FALSE)
    # 固定规则：按 MeanDecreaseAccuracy 取前 5 个特征（无回退）
    rf_genes <- head(imp_df$Gene, min(5, nrow(imp_df)))
    write.csv(data.frame(Gene = rf_genes), file.path(output_dir, paste0(br, "_RF_selected_genes.csv")), row.names = FALSE)
    cat(sprintf("RF(importance Top5) 特征: %s\n", paste(rf_genes, collapse = ", ")))
    # RF importance 图（按 MeanDecreaseAccuracy 排序，全部候选特征）
    imp_plot <- imp_df
    imp_plot$Gene <- factor(imp_plot$Gene, levels = imp_plot$Gene[order(imp_plot$MeanDecreaseAccuracy)])
    p_imp <- ggplot(imp_plot, aes(x = Gene, y = MeanDecreaseAccuracy)) +
      geom_bar(stat = "identity", fill = "#4DBBD5", width = 0.7) +
      coord_flip() +
      labs(title = paste0("RF importance: ", br, " (top5: ", paste(rf_genes, collapse = ", "), ")"),
           x = "", y = "MeanDecreaseAccuracy") +
      theme_bw(base_size = 11)
    ggsave(file.path(output_dir, paste0(br, "_RF_importance.pdf")), p_imp, width = 6, height = 5)
    ggsave(file.path(output_dir, paste0(br, "_RF_importance.png")), p_imp, width = 6, height = 5, dpi = 300)
    cat("写出 RF importance 图\n")
  }

  # ================= 3. 两法交集共识标志物（LASSO ∩ RF，无回退）=================
  cat("\n===== 两法交集（LASSO ∩ RF）=====\n")
  consensus <- intersect(lasso_genes, rf_genes)
  cat(sprintf("共识标志物: %d（%s）\n", length(consensus),
      if(length(consensus) > 0) paste(consensus, collapse = ", ") else "无"))
  if(length(consensus) > 0) {
    consensus_df <- data.frame(Gene = consensus)
    if(length(lasso_genes) > 0)
      consensus_df$LassoCoef <- lasso_df$Coef[match(consensus, lasso_df$Gene)]
    if(length(rf_genes) > 0)
      consensus_df$RF_importance <- imp_df$MeanDecreaseAccuracy[match(consensus, imp_df$Gene)]
    write.csv(consensus_df, file.path(output_dir, paste0(br, "_ML_consensus_biomarkers.csv")), row.names = FALSE)
  } else {
    write.csv(data.frame(Gene = character(0)),
              file.path(output_dir, paste0(br, "_ML_consensus_biomarkers.csv")), row.names = FALSE)
  }

  # ---- 汇总该脑区 ----
  summary_lines <- c(summary_lines,
    sprintf("### %s 脑区（候选 %d 个 PPI Hub 基因，6 样本）", br, length(candidate_genes)),
    sprintf("- LASSO: %s", if(length(lasso_genes) > 0) paste(lasso_genes, collapse = ", ") else "无"),
    sprintf("- RF(Top5): %s", if(length(rf_genes) > 0) paste(rf_genes, collapse = ", ") else "无"),
    sprintf("- 共识标志物（LASSO∩RF）: %s", if(length(consensus) > 0) paste(consensus, collapse = ", ") else "无"),
    "")
}

summary_lines <- c(summary_lines, "---", "", "*报告由 09_translational.R 自动生成*")
writeLines(summary_lines, file.path(output_dir, "translational_summary.md"))
cat("\n写出 translational_summary.md\n")

cat("\n---- 完成 ----\n")
