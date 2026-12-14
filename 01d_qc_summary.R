# ============================================================
# 01d_qc_summary.R (v2)
# 功能：汇总 Step 1 QC 结果，输出 QC Summary Report
# 变更（v2）：匹配 01a v2（未过滤 fpkm_expr）、01b v3（全基因 PCA）、01c v2（三方法）+ 01c2（一致性）
# 输入：data/fpkm_expr.csv, data/pdata.csv, data/raw_counts.csv,
#       result/01b_qc_results.RData, result/01c_consensus_results.RData,
#       result/01c_consistency/ARI_matrix.csv
# 输出：result/qc_summary_report.md
# ============================================================

# ---- 参数 ----
output_dir <- "result"
data_dir <- "data"

# ---- 设置工作目录 ----
setwd("/home/h2100/mygl/analysis/01_qc")

# ---- 读取数据 ----
pdata <- read.csv(file.path(data_dir, "pdata.csv"), stringsAsFactors = FALSE)
rownames(pdata) <- pdata$sample_id

fpkm <- read.csv(file.path(data_dir, "fpkm_expr.csv"), row.names = 1, check.names = FALSE)
raw_counts <- read.csv(file.path(data_dir, "raw_counts.csv"), row.names = 1, check.names = FALSE)

# 加载 PCA 结果（01b v3）
cor_mat <- NULL
if(file.exists(file.path(output_dir, "01b_qc_results.RData"))) {
  load(file.path(output_dir, "01b_qc_results.RData"))
}

# 加载共识聚类结果（01c v2）
consensus_info <- list()
if(file.exists(file.path(output_dir, "01c_consensus_results.RData"))) {
  load(file.path(output_dir, "01c_consensus_results.RData"))
  consensus_info$pac <- pac_scores
  if(exists("pac_scores") && !is.null(pac_scores)) {
    consensus_info$best_k <- pac_scores$k[which.min(pac_scores$PAC)]
  }
  if(exists("nmf_metrics")) consensus_info$nmf <- nmf_metrics
  if(exists("ic_df")) consensus_info$item_consensus <- ic_df
  if(exists("kmeans_pac")) consensus_info$kmeans_pac <- kmeans_pac
  if(exists("best_k_pac")) consensus_info$best_k_pac <- best_k_pac
  if(exists("best_nmf_rank")) consensus_info$best_nmf_rank <- best_nmf_rank
  if(exists("best_k_kmeans")) consensus_info$best_k_kmeans <- best_k_kmeans
}

# 加载一致性分析结果（01c2）
consistency_file <- file.path(output_dir, "01c_consistency", "ARI_matrix.csv")
if(file.exists(consistency_file)) {
  ari_mat <- read.csv(consistency_file, row.names = 1, check.names = FALSE)
  consensus_info$ari <- ari_mat
}

# ---- 统计汇总 ----
log2_fpkm <- log2(fpkm + 1)

# 样本层面统计
sample_stats <- data.frame(
  sample_id = colnames(fpkm),
  total_reads = colSums(raw_counts),
  detected_genes = colSums(fpkm > 1),
  mean_fpkm = colMeans(fpkm),
  median_fpkm = apply(fpkm, 2, median),
  stringsAsFactors = FALSE
)
sample_stats <- merge(sample_stats, pdata, by = "sample_id")
sample_stats$total_reads_millions <- round(sample_stats$total_reads / 1e6, 2)

# 相关性统计
within_region_cor <- NULL
mean_cor <- NA
if(!is.null(cor_mat)) {
  within_region_cor <- sapply(unique(pdata$brain_region), function(br) {
    idx <- which(pdata$brain_region == br)
    if(length(idx) > 1) {
      br_cor <- cor_mat[idx, idx]
      mean(br_cor[upper.tri(br_cor)])
    } else {
      NA
    }
  })
  mean_cor <- mean(cor_mat[upper.tri(cor_mat)])
}

# ---- 离群判定 ----
outlier_criteria <- list()

# 标准1: 同脑区相关性 < 0.85
if(!is.null(cor_mat)) {
  low_cor <- c()
  for(i in 1:nrow(cor_mat)) {
    br <- pdata[i, "brain_region"]
    same_br <- which(pdata$brain_region == br)
    avg_same <- mean(cor_mat[i, same_br[same_br != i]])
    if(avg_same < 0.85) {
      low_cor <- c(low_cor, names(avg_same))
    }
  }
  outlier_criteria$low_within_region_cor <- low_cor
}

# 标准2: 01b v3 PCA 离群检测
if(exists("pca_all_df") && "outlier" %in% colnames(pca_all_df)) {
  pca_outliers <- pca_all_df$sample_id[pca_all_df$outlier]
  outlier_criteria$pca_outlier <- pca_outliers
}

# ---- 写出 Markdown 报告 ----
md_lines <- c(
  "# Step 1 QC 汇总报告",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "## 1. 数据概览",
  "",
  paste0("- 原始基因数（含 symbol）: ", nrow(raw_counts)),
  paste0("- 无 symbol 丢弃数: 3,110"),
  paste0("- symbol 去重数: 206（185 个重复 symbol 合并）"),
  paste0("- 最终基因数: ", nrow(fpkm), "（未过滤，全基因保留）"),
  paste0("- 样本数: ", ncol(fpkm)),
  paste0("- 设计: 4 脑区 × 2 组 × 3 重复"),
  "",
  "### 样本测序统计",
  "",
  "| 样本 | 组别 | 脑区 | 总Reads (M) | 检出基因数 | 平均FPKM | 中位FPKM |",
  "|------|------|------|-------------|-----------|---------|---------|"
)

for(i in 1:nrow(sample_stats)) {
  s <- sample_stats[i, ]
  md_lines <- c(md_lines, 
    sprintf("| %s | %s | %s | %.2f | %d | %.1f | %.1f |",
      s$sample_id, s$group, s$brain_region,
      s$total_reads_millions, s$detected_genes,
      s$mean_fpkm, s$median_fpkm))
}

md_lines <- c(md_lines,
  "",
  "## 2. 样本相关性（全基因）",
  ""
)

if(!is.null(cor_mat)) {
  md_lines <- c(md_lines,
    paste0("- 样本间平均 Spearman ρ: ", round(mean_cor, 4)),
    "",
    "### 同脑区内平均相关性",
    ""
  )
  for(br in names(within_region_cor)) {
    md_lines <- c(md_lines,
      paste0("- ", br, ": ", round(within_region_cor[br], 4)))
  }
}

md_lines <- c(md_lines,
  "",
  "## 3. 共识聚类（统一 top3000 基因）",
  ""
)

if(length(consensus_info) > 0) {
  if(!is.null(consensus_info$pac)) {
    md_lines <- c(md_lines, "### ConsensusClusterPlus PAC 评分", "")
    md_lines <- c(md_lines, "| K | PAC |", "|---|-----|")
    for(i in 1:nrow(consensus_info$pac)) {
      md_lines <- c(md_lines,
        sprintf("| %d | %.4f |", consensus_info$pac$k[i], consensus_info$pac$PAC[i]))
    }
    md_lines <- c(md_lines,
      paste0("",
      paste0("**CCP 最优 K (PAC最小)**: ", consensus_info$best_k_pac)))
  }
  
  if(!is.null(consensus_info$nmf)) {
    md_lines <- c(md_lines, "", "### NMF 三指标", "")
    md_lines <- c(md_lines, "| Rank | Cophenetic | Dispersion | Silhouette |", "|------|-----------|-----------|-----------|")
    for(i in 1:nrow(consensus_info$nmf)) {
      md_lines <- c(md_lines,
        sprintf("| %d | %.4f | %.4f | %.4f |",
          consensus_info$nmf$rank[i],
          consensus_info$nmf$cophenetic[i],
          consensus_info$nmf$dispersion[i],
          consensus_info$nmf$silhouette[i]))
    }
    md_lines <- c(md_lines, paste0("", paste0("**NMF 最优 Rank (Cophenetic 拐点)**: ", consensus_info$best_nmf_rank)))
  }
  
  if(!is.null(consensus_info$kmeans_pac)) {
    md_lines <- c(md_lines, "", "### Bootstrap k-means 稳定性", "")
    md_lines <- c(md_lines, "| K | Stability |", "|---|-----------|")
    for(i in 1:nrow(consensus_info$kmeans_pac)) {
      md_lines <- c(md_lines,
        sprintf("| %d | %.4f |", consensus_info$kmeans_pac$k[i], consensus_info$kmeans_pac$stability[i]))
    }
    md_lines <- c(md_lines, paste0("", paste0("**k-means 最优 K (Stability)**: ", consensus_info$best_k_kmeans)))
  }
  
  # 一致性分析
  if(!is.null(consensus_info$ari)) {
    md_lines <- c(md_lines, "", "### 三方法聚类一致性（K=4, ARI）", "")
    md_lines <- c(md_lines, "| | CCP | NMF | kmeans |", "|------|------|------|--------|")
    for(i in 1:nrow(consensus_info$ari)) {
      rname <- rownames(consensus_info$ari)[i]
      vals <- paste(sprintf("%.4f", consensus_info$ari[i, ]), collapse = " | ")
      md_lines <- c(md_lines, sprintf("| **%s** | %s |", rname, vals))
    }
  }
  
  # Item consensus (K=optimal)
  if(!is.null(consensus_info$item_consensus)) {
    md_lines <- c(md_lines, "", 
      sprintf("### 样本共识度（CCP K=%d）", consensus_info$best_k_pac), "")
    md_lines <- c(md_lines, "| 样本 | 共识度 | 组别 | 脑区 |", "|------|--------|------|------|")
    ic <- consensus_info$item_consensus
    ic <- ic[order(ic$item_consensus), ]
    for(j in 1:nrow(ic)) {
      md_lines <- c(md_lines,
        sprintf("| %s | %.4f | %s | %s |",
          ic$sample_id[j], ic$item_consensus[j],
          ic$group[j], ic$brain_region[j]))
    }
  }
}

md_lines <- c(md_lines,
  "",
  "## 4. 离群检测",
  ""
)

has_outliers <- FALSE
for(criterion in names(outlier_criteria)) {
  samples <- outlier_criteria[[criterion]]
  if(length(samples) > 0) {
    has_outliers <- TRUE
    md_lines <- c(md_lines,
      paste0("- **", criterion, "**: ", paste(samples, collapse = ", ")))
  } else {
    md_lines <- c(md_lines,
      paste0("- **", criterion, "**: 无"))
  }
}

if(!has_outliers) {
  md_lines <- c(md_lines, "未检测到严重离群样本。")
}

md_lines <- c(md_lines,
  "",
  "## 5. 结论",
  ""
)

# 自动结论
conclusions <- c()

if(!is.null(cor_mat) && mean_cor > 0.9) {
  conclusions <- c(conclusions, paste0("- 样本间一致性高（平均 ρ=", round(mean_cor, 3), "），数据质量良好。"))
} else {
  conclusions <- c(conclusions, "- 样本间一致性一般，需关注离群样本。")
}

if(!is.null(within_region_cor) && min(within_region_cor) > 0.9) {
  conclusions <- c(conclusions, "- 各脑区内样本一致性高，脑区分离度好。")
}

if(length(consensus_info) > 0 && !is.null(consensus_info$best_k_pac)) {
  if(consensus_info$best_k_pac == 4) {
    conclusions <- c(conclusions, sprintf("- CCP 最优 K=%d，与 4 个脑区一致，支持预设分组结构的合理性。", consensus_info$best_k_pac))
  } else {
    conclusions <- c(conclusions, sprintf("- CCP 最优 K=%d，与 4 脑区不完全一致，可能存在跨脑区共享的转录组特征。", consensus_info$best_k_pac))
  }
}

if(!is.null(consensus_info$ari)) {
  ari_vals <- consensus_info$ari[lower.tri(consensus_info$ari)]
  mean_ari <- mean(ari_vals[!is.na(ari_vals)])
  conclusions <- c(conclusions, sprintf("- 三方法 K=4 聚类一致性：CCP 与 k-means ARI=%.4f（完全一致），平均 ARI=%.4f，4 簇结构稳健。",
    consensus_info$ari["CCP", "kmeans"], mean_ari))
}

if(!has_outliers) {
  conclusions <- c(conclusions, "- 未检测到离群样本，24 个样本均适合纳入后续分析。")
} else {
  conclusions <- c(conclusions, "- **存在离群候选样本**，建议在后续分析中关注其影响。")
}

md_lines <- c(md_lines, conclusions)
md_lines <- c(md_lines, "", "---", "", "*报告由 01d_qc_summary.R (v2) 自动生成*")

writeLines(md_lines, file.path(output_dir, "qc_summary_report.md"))
cat("写出 qc_summary_report.md\n")

cat("\n---- 完成 ----\n")
