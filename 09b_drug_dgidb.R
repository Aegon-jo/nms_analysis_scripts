# ============================================================
# 09b_drug_dgidb.R
# 功能：Step 9 补充——PPI 子网络药物预测（针对每脑区 PPI Hub 基因）
# 输入：07_ppi/result/hub_metrics_{br}.csv（每脑区 PPI Hub 基因）
# 输出：result/drug_prediction/{br}_drug_gene_interactions.csv
#       result/drug_prediction/{br}_drug_target_network.pdf / .png
#       result/drug_prediction/drug_prediction_summary.md
# 方法：对每脑区 PPI 子网络核心基因（Hub）查询 DGIdb GraphQL API，
#       输出药物-基因互作表与药物-靶点网络图；结果单独存放于
#       result/drug_prediction/ 文件夹。
# 重构记录（2026-08-07）：原 09b 针对"ML 共识标志物"（单文件
#       ML_consensus_biomarkers.csv，已不适用）；改为针对每脑区 PPI 子网络
#       Hub 基因（用户指示），每脑区独立查询并输出，结果单独成文件夹。
# ============================================================

# ---- 参数 ----
output_dir <- "result/drug_prediction"
hub_dir    <- "/home/h2100/mygl/analysis/07_ppi/result"
regions    <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/09_translational")

# ---- 包 ----
library(httr)
library(jsonlite)
library(igraph)
library(data.table)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

summary_lines <- c(
  "# Step 9 补充：PPI 子网络药物预测（针对每脑区 PPI Hub 基因）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "| 脑区 | 查询基因 | 药物互作 | 获批药物 |",
  "|------|---------|---------|---------|"
)

for(br in regions) {
  cat(sprintf("\n========== %s 脑区 ==========\n", br))

  # ---- 该脑区 PPI Hub 基因（PPI 子网络核心）----
  hub <- read.csv(file.path(hub_dir, paste0("hub_metrics_", br, ".csv")))
  genes <- hub$gene[hub$is_hub_intersect]
  genes <- genes[!is.na(genes)]
  cat(sprintf("PPI Hub 基因: %d（%s）\n", length(genes), paste(genes, collapse = ", ")))

  # ---- DGIdb GraphQL 查询 ----
  genes_query <- paste0('["', paste(genes, collapse = '", "'), '"]')
  query <- paste0('{ interactions(geneNames: ', genes_query,
                  ') { totalCount nodes { gene { name } drug { name approved immunotherapy antiNeoplastic } interactionTypes { type } evidenceScore } } }')

  resp <- tryCatch(POST("https://dgidb.org/api/graphql",
                        body = list(query = query), encode = "json",
                        content_type("application/json"), timeout(60)),
                   error = function(e) NULL)

  n_drug <- 0; n_approved <- 0
  if(!is.null(resp) && status_code(resp) == 200) {
    result <- fromJSON(content(resp, "text", encoding = "UTF-8"), simplifyVector = TRUE)
    nodes <- result$data$interactions$nodes
    cat("DGIdb totalCount:", result$data$interactions$totalCount, "\n")

    if(is.data.frame(nodes) && nrow(nodes) > 0) {
      drug_df <- data.frame(
        Gene = if("gene" %in% names(nodes) && is.data.frame(nodes$gene) && "name" %in% names(nodes$gene))
          nodes$gene$name else NA,
        Drug = if("drug" %in% names(nodes) && is.data.frame(nodes$drug) && "name" %in% names(nodes$drug))
          nodes$drug$name else NA,
        Approved = if("drug" %in% names(nodes) && is.data.frame(nodes$drug) && "approved" %in% names(nodes$drug))
          nodes$drug$approved else NA,
        Immunotherapy = if("drug" %in% names(nodes) && is.data.frame(nodes$drug) && "immunotherapy" %in% names(nodes$drug))
          nodes$drug$immunotherapy else NA,
        Evidence_Score = if("evidenceScore" %in% names(nodes)) nodes$evidenceScore else NA,
        stringsAsFactors = FALSE
      )
      drug_df <- drug_df[!is.na(drug_df$Drug), ]
      # 统一证据分数过滤：仅保留 evidenceScore >= 2（中等以上证据），
      # 降低网络图密度（DGIdb 中大量证据分数=1 的弱证据条目）
      drug_df$Evidence_Score_num <- suppressWarnings(as.numeric(drug_df$Evidence_Score))
      drug_df <- drug_df[!is.na(drug_df$Evidence_Score_num) & drug_df$Evidence_Score_num >= 2, ]
      # 每基因保留证据分数最高的前 5 条（2026-08-07 用户决策：纯 Top5，
      # 不叠加获批过滤），控制网络图密度
      drug_df <- drug_df[order(-drug_df$Evidence_Score_num), ]
      drug_df <- do.call(rbind, lapply(split(drug_df, drug_df$Gene), function(x) head(x, 5)))
      rownames(drug_df) <- NULL
      drug_df$Evidence_Score_num <- NULL
      write.csv(drug_df, file.path(output_dir, paste0(br, "_drug_gene_interactions.csv")), row.names = FALSE)
      n_drug <- nrow(drug_df)
      n_approved <- sum(drug_df$Approved == TRUE, na.rm = TRUE)
      cat(sprintf("DGIdb 药物-基因互作: %d 条（获批 %d）\n", n_drug, n_approved))

      # ---- 药物-靶点网络图（基因红 / 药物蓝）----
      edges <- drug_df[!is.na(drug_df$Drug) & !is.na(drug_df$Gene), c("Gene", "Drug")]
      if(nrow(edges) >= 1) {
        g_drug <- graph_from_data_frame(edges, directed = FALSE)
        V(g_drug)$type <- ifelse(V(g_drug)$name %in% genes, "gene", "drug")
        V(g_drug)$color <- ifelse(V(g_drug)$type == "gene", "#E64B35", "#4DBBD5")
        V(g_drug)$size <- ifelse(V(g_drug)$type == "gene", 24, 10)   # 2026-08-07 用户：节点大小翻倍
        pdf(file.path(output_dir, paste0(br, "_drug_target_network.pdf")), width = 10, height = 8)
        plot(g_drug, layout = layout_with_fr(g_drug), vertex.label.cex = 0.5,
             vertex.label.color = "black",
             main = paste0("Drug-target network (PPI hub): ", br, " (red: hub genes, blue: drugs)"))
        dev.off()
        png(file.path(output_dir, paste0(br, "_drug_target_network.png")), width = 3000, height = 2400, res = 300)
        plot(g_drug, layout = layout_with_fr(g_drug), vertex.label.cex = 0.5,
             vertex.label.color = "black",
             main = paste0("Drug-target network (PPI hub): ", br, " (red: hub genes, blue: drugs)"))
        dev.off()
        cat("写出 drug_target_network.pdf / .png\n")
      }
    } else {
      write.csv(data.frame(note = "No interactions"),
                file.path(output_dir, paste0(br, "_drug_gene_interactions.csv")), row.names = FALSE)
      cat("DGIdb 无互作\n")
    }
  } else {
    write.csv(data.frame(note = "DGIdb API failed"),
              file.path(output_dir, paste0(br, "_drug_gene_interactions.csv")), row.names = FALSE)
    cat("DGIdb API 失败\n")
  }

  summary_lines <- c(summary_lines,
    sprintf("| %s | %d | %d | %d |", br, length(genes), n_drug, n_approved))
}

summary_lines <- c(summary_lines, "", "---", "", "*报告由 09b_drug_dgidb.R 自动生成*")
writeLines(summary_lines, file.path(output_dir, "drug_prediction_summary.md"))
cat("\n写出 drug_prediction_summary.md\n")

cat("\n---- 完成 ----\n")
