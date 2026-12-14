# ============================================================
# 09_explore_intersect.R — 探索性测试（不污染正式结果）
# 目的：参照 09_translational.R（2026-08-07 版）的 ML 逻辑，将候选特征
#       从"PPI Hub 基因"替换为"DEG×WGCNA 交集基因"，看各脑区结果
# 输入：data/fpkm_expr.csv, data/pdata.csv
#       04deg_wgcna/result/intersect_genes_{br}.csv（DEG×WGCNA 交集基因）
# 方法：每脑区 6 样本 × 交集基因 → LASSO(1se/min 取多者) + RF(Top5) +
#       SVM-RFE(LOOCV) → 纯三法交集共识标志物（无回退）
# 输出：result/explore_intersect/（各脑区选择结果 + summary）
# ============================================================

# ---- 参数 ----
data_dir   <- "data"
output_dir <- "result/explore_intersect"
inter_dir  <- "/home/h2100/mygl/analysis/04deg_wgcna/result"
regions    <- c("H", "OC", "PFC", "ST")
set.seed(20260801)
ntree      <- 1000

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/09_translational")

# ---- 包 ----
library(data.table)
library(glmnet)
library(randomForest)
library(e1071)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取数据...\n")
fpkm <- read.csv(file.path(data_dir, "fpkm_expr.csv"), check.names = FALSE)
rownames(fpkm) <- fpkm$Symbol
expr <- log2(fpkm[, -1] + 1)
pdata <- read.csv(file.path(data_dir, "pdata.csv"), stringsAsFactors = FALSE)

summary_lines <- c(
  "# Step 9 探索：候选特征=DEG×WGCNA 交集基因（对照：PPI Hub 候选）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "**注意**：每脑区 n=3/组（6 样本），探索性结果，无回退规则。",
  ""
)

for(br in regions) {
  cat(sprintf("\n\n========== %s 脑区 ==========\n", br))

  # ---- 候选特征：DEG×WGCNA 交集基因（无表头单列，过滤含 "." 的 ID）----
  genes <- readLines(file.path(inter_dir, paste0("intersect_genes_", br, ".csv")))
  genes <- genes[!grepl("\\.", genes)]
  candidate_genes <- unique(genes[genes != ""])
  candidate_genes <- candidate_genes[candidate_genes %in% rownames(expr)]
  cat(sprintf("候选特征（DEG×WGCNA 交集基因）: %d\n", length(candidate_genes)))

  # ---- 该脑区 6 样本 ----
  br_samples <- pdata$sample_id[pdata$brain_region == br]
  br_samples <- br_samples[br_samples %in% colnames(expr)]
  x <- t(expr[candidate_genes, br_samples])
  y_group <- pdata$group[match(br_samples, pdata$sample_id)]
  y_binary <- ifelse(y_group == "NMS", 1, 0)
  y_factor <- factor(y_group, levels = c("CON", "NMS"))
  cat(sprintf("ML 输入: %d 样本 × %d 特征（CON %d / NMS %d）\n",
      nrow(x), ncol(x), sum(y_group == "CON"), sum(y_group == "NMS")))

  # ================= 1. LASSO（固定取多者）=================
  cat("\n===== LASSO =====\n")
  lasso_genes <- character(0)
  nfolds <- min(6, nrow(x))
  cvfit <- tryCatch(cv.glmnet(x, y_binary, family = "binomial", alpha = 1,
                              nfolds = nfolds, type.measure = "class"),
                    error = function(e) NULL)
  if(!is.null(cvfit)) {
    coef_1se <- as.numeric(coef(cvfit, s = "lambda.1se")[-1, 1])
    coef_min <- as.numeric(coef(cvfit, s = "lambda.min")[-1, 1])
    names(coef_1se) <- rownames(coef(cvfit, s = "lambda.1se"))[-1]
    names(coef_min) <- rownames(coef(cvfit, s = "lambda.min"))[-1]
    n_1se <- sum(coef_1se != 0); n_min <- sum(coef_min != 0)
    chosen_lambda <- if(n_1se >= n_min) "lambda.1se" else "lambda.min"
    chosen <- if(chosen_lambda == "lambda.1se") coef_1se else coef_min
    lasso_df <- data.frame(Gene = names(chosen)[chosen != 0], Coef = as.numeric(chosen[chosen != 0]))
    lasso_df <- lasso_df[order(-abs(lasso_df$Coef)), ]
    write.csv(lasso_df, file.path(output_dir, paste0(br, "_LASSO_selected_genes.csv")), row.names = FALSE)
    lasso_genes <- lasso_df$Gene
    cat(sprintf("LASSO 非零基因: %d（%s，1se=%d/min=%d）\n", length(lasso_genes), chosen_lambda, n_1se, n_min))
  }

  # ================= 2. RF（importance Top5）=================
  cat("\n===== RF (importance Top5) =====\n")
  rf_genes <- character(0)
  if(ncol(x) >= 2) {
    rf_model <- randomForest(x = x, y = y_factor, ntree = ntree, importance = TRUE)
    imp <- importance(rf_model)
    imp_df <- data.frame(Gene = rownames(imp),
                         MeanDecreaseAccuracy = imp[, "MeanDecreaseAccuracy"],
                         MeanDecreaseGini = imp[, "MeanDecreaseGini"])
    imp_df <- imp_df[order(-imp_df$MeanDecreaseAccuracy), ]
    write.csv(imp_df, file.path(output_dir, paste0(br, "_RF_importance.csv")), row.names = FALSE)
    rf_genes <- head(imp_df$Gene, min(5, nrow(imp_df)))
    write.csv(data.frame(Gene = rf_genes), file.path(output_dir, paste0(br, "_RF_selected_genes.csv")), row.names = FALSE)
    cat(sprintf("RF(importance Top5): %s\n", paste(rf_genes, collapse = ", ")))
  }

  # ================= 3. SVM-RFE（LOOCV）=================
  cat("\n===== SVM-RFE (LOOCV) =====\n")
  get_weights <- function(svm_model) { t(svm_model$coefs) %*% svm_model$SV }
  svm_rfe <- function(X, y) {
    feature_ids <- 1:ncol(X)
    ranked <- integer(0)
    while(length(feature_ids) > 0) {
      svm_fit <- tryCatch(svm(X[, feature_ids, drop = FALSE], y, cost = 10,
                              cachesize = 500, scale = FALSE,
                              type = "C-classification", kernel = "linear"),
                          error = function(e) NULL)
      if(is.null(svm_fit)) break
      w <- get_weights(svm_fit)
      c_score <- w[1, ]^2
      worst <- which.min(c_score)
      ranked <- c(feature_ids[worst], ranked)
      feature_ids <- feature_ids[-worst]
    }
    return(ranked)
  }
  n_features <- ncol(x)
  svm_genes <- character(0); best_n <- 0
  if(n_features >= 2) {
    folds <- rep(1:nrow(x), length.out = nrow(x))
    rank_matrix <- matrix(NA, n_features, nrow(x))
    for(f in 1:nrow(x)) {
      tr <- which(folds != f)
      tryCatch({ rank_matrix[, f] <- svm_rfe(x[tr, , drop = FALSE], y_factor[tr]) },
               error = function(e) cat(sprintf("  折 %d 失败: %s\n", f, conditionMessage(e))))
    }
    gene_names <- colnames(x)
    rank_df <- as.data.frame(rank_matrix)
    colnames(rank_df) <- paste0("Fold", 1:nrow(x))
    rank_df$Gene <- gene_names
    rank_df$AvgRank <- rowMeans(rank_df[, 1:nrow(x)], na.rm = TRUE)
    rank_df <- rank_df[order(rank_df$AvgRank), ]
    write.csv(rank_df, file.path(output_dir, paste0(br, "_SVM_selected_genes.csv")), row.names = FALSE)
    n_seq <- seq(2, min(n_features, 10), by = 1)
    accuracies <- sapply(n_seq, function(n) {
      top_genes <- head(rank_df$Gene, n)
      acc <- sapply(1:nrow(x), function(f) {
        tr <- which(folds != f); te <- which(folds == f)
        svm_fit <- tryCatch(svm(x[tr, top_genes, drop = FALSE], y_factor[tr], cost = 10,
                                scale = FALSE, type = "C-classification", kernel = "linear"),
                            error = function(e) NULL)
        if(is.null(svm_fit)) return(NA)
        pred <- predict(svm_fit, x[te, top_genes, drop = FALSE])
        mean(pred == y_factor[te])
      })
      mean(acc, na.rm = TRUE)
    })
    best_n <- n_seq[which.max(accuracies)]
    svm_genes <- head(rank_df$Gene, best_n)
    cat(sprintf("SVM-RFE 最优特征数: %d (accuracy=%.3f)\n", best_n, max(accuracies)))
    cat(sprintf("SVM-RFE 基因: %s\n", paste(svm_genes, collapse = ", ")))
  }

  # ================= 4. 纯三法交集（无回退）=================
  cat("\n===== 三法交集 =====\n")
  consensus <- Reduce(intersect, list(lasso_genes, rf_genes, svm_genes))
  cat(sprintf("共识标志物: %d（%s）\n", length(consensus),
      if(length(consensus) > 0) paste(consensus, collapse = ", ") else "无"))
  if(length(consensus) > 0) {
    consensus_df <- data.frame(Gene = consensus)
    if(length(lasso_genes) > 0)
      consensus_df$LassoCoef <- lasso_df$Coef[match(consensus, lasso_df$Gene)]
    write.csv(consensus_df, file.path(output_dir, paste0(br, "_ML_consensus_biomarkers.csv")), row.names = FALSE)
  } else {
    write.csv(data.frame(Gene = character(0)),
              file.path(output_dir, paste0(br, "_ML_consensus_biomarkers.csv")), row.names = FALSE)
  }

  summary_lines <- c(summary_lines,
    sprintf("### %s 脑区（候选 %d 个交集基因，6 样本）", br, length(candidate_genes)),
    sprintf("- LASSO: %d | RF(Top5): %d | SVM-RFE: %d 特征（最优 %d）",
            length(lasso_genes), length(rf_genes), n_features, if(exists("best_n")) best_n else 0),
    sprintf("- LASSO 基因: %s", if(length(lasso_genes) > 0) paste(lasso_genes, collapse = ", ") else "无"),
    sprintf("- RF Top5: %s", if(length(rf_genes) > 0) paste(rf_genes, collapse = ", ") else "无"),
    sprintf("- SVM-RFE 基因: %s", if(length(svm_genes) > 0) paste(svm_genes, collapse = ", ") else "无"),
    sprintf("- 共识标志物: %s", if(length(consensus) > 0) paste(consensus, collapse = ", ") else "无"),
    "")
}

summary_lines <- c(summary_lines, "---", "", "*探索脚本 09_explore_intersect.R 自动生成*")
writeLines(summary_lines, file.path(output_dir, "explore_summary.md"))
cat("\n写出 explore_summary.md\n")
cat("\n---- 完成 ----\n")
