# ============================================================
# 07_ppi.R
# 功能：Step 7 PPI 网络与 Hub 基因（每脑区一个 PPI，输入为 DEG×WGCNA 交集基因）
# 输入：04deg_wgcna/result/intersect_genes_{H,OC,PFC,ST}.csv（各脑区 DEG ∩ WGCNA 代表模块基因）
# 输出：result/PPI_edges_{br}.csv / PPI_network_{br}.gml
#       result/hub_metrics_{br}.csv（igraph 计算 cytoHubba 定义指标 Degree/MCC/MNC）
#       result/PPI_network_{br}_all.pdf / .png（全网络图，Hub 红色）
#       result/PPI_network_{br}_hub.pdf / .png（Hub 子网络图，Hub+直接邻居）
#       result/PPI_summary.csv, result/ppi_summary.md
# 方法：STRING REST API（species=10116 大鼠, score>0.4）
#       igraph 替代 Cytoscape cytoHubba：Degree/MCC/MNC 指标
# 重构记录（2026-08-07）：输入从"各脑区 DEG + WGCNA_key"改为"各脑区 DEG×WGCNA
#       交集基因"（WGCNA 重构后 key_module_genes.csv 已删除，交集基因由
#       04deg_wgcna 产出）；每脑区独立构建一个 PPI 网络；
#       过滤含 "." 的非 symbol RefSeq ID（如 AABR07026805.1，STRING 无法识别）；
#       MCC 按 cytoHubba 原始定义实现（所有含该节点的极大团 (|C|-1)! 累加）；
#       输出文件由 cytoHubba_Hub_* 改名为 hub_metrics_*（避免误以为使用 Cytoscape
#       插件，实际指标均由 igraph 计算）；
#       每脑区输出全网络 + Hub 子网络两张图；
#       TopN 固定取 10（Degree/MCC/MNC 各 Top10 交集为 Hub）；
#       图 1 全网络：所有基因、线宽=互作强度、点大小一致（不区分 Hub）；
#       图 2 Hub 子网络：仅画三指标 Top10 交集的 Hub 基因及其相互边；
#       删除 MCL 模块检测（本步仅做 PPI 构建 + Hub 子网络）。
# ============================================================

# ---- 参数 ----
inter_dir   <- "/home/h2100/mygl/analysis/04deg_wgcna/result"
output_dir  <- "result"
species     <- 10116     # 大鼠 Rattus norvegicus
string_score <- 400      # STRING score>0.4（STRING API 用 0-1000 刻度，400 = 0.4）
regions     <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/07_ppi")

# ---- 包 ----
library(igraph)
library(data.table)
library(httr)
library(jsonlite)
library(ggplot2)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 基因集定义（各脑区 DEG×WGCNA 交集基因）----
gene_sets <- list()
for(br in regions) {
  genes <- readLines(file.path(inter_dir, paste0("intersect_genes_", br, ".csv")))
  # 过滤非 symbol（含 "." 的 RefSeq ID，如 AABR07026805.1）与空行
  genes <- genes[!grepl("\\.", genes)]
  genes <- unique(genes[genes != ""])
  gene_sets[[br]] <- genes
}

cat("基因集大小:\n")
for(nm in names(gene_sets)) cat(sprintf("  %-12s %d\n", nm, length(gene_sets[[nm]])))

# ================================================================
# STRING API 获取 PPI
# ================================================================
get_string_network <- function(genes, label, batch_size = 400) {
  # 分批调用 STRING API（大量基因时分批）
  all_edges <- list()
  n_batches <- ceiling(length(genes) / batch_size)
  for(i in 1:n_batches) {
    idx <- ((i-1)*batch_size + 1):min(i*batch_size, length(genes))
    batch_genes <- genes[idx]
    url <- "https://string-db.org/api/tsv/network"
    res <- tryCatch(POST(url, body = list(
      identifiers = paste(batch_genes, collapse = "\r"),
      species = species,
      required_score = string_score,
      caller_identity = "mygl_nms_project"
    ), timeout = 60), error = function(e) NULL)
    if(is.null(res)) { cat(sprintf("  [%s] 批次 %d 失败\n", label, i)); next }
    txt <- content(res, "text", encoding = "UTF-8")
    if(nchar(txt) < 10) next
    edges <- tryCatch(fread(text = txt, data.table = FALSE), error = function(e) NULL)
    if(!is.null(edges) && nrow(edges) > 0) all_edges[[length(all_edges)+1]] <- edges
    Sys.sleep(1)  # API 限速
  }
  if(length(all_edges) > 0) {
    edges_all <- do.call(rbind, all_edges)
    # 保留 symbol 和 score
    edges_clean <- edges_all[, c("preferredName_A", "preferredName_B", "score")]
    names(edges_clean) <- c("gene1", "gene2", "score")
    edges_clean <- unique(edges_clean)
    # 注意：STRING API network 输出的 score 列已是 0-1 刻度（0.4-1.0），
    # 不需要再除以 1000（required_score=400 是输入参数，输出为 0-1）
    return(edges_clean)
  }
  return(data.frame(gene1 = character(0), gene2 = character(0), score = numeric(0)))
}

# ================================================================
# Hub 指标计算（igraph 替代 cytoHubba）
# ================================================================
calc_hub_metrics <- function(g) {
  # Degree
  deg <- degree(g)
  # Betweenness（归一化）
  bet <- betweenness(g, normalized = TRUE)
  # Closeness
  clo <- closeness(g)
  # MNC: 邻居诱导子图最大连通分量大小
  mnc <- sapply(V(g)$name, function(v) {
    nb <- names(neighbors(g, v))
    if(length(nb) == 0) return(0)
    sub <- induced_subgraph(g, nb)
    comp <- components(sub)
    max(comp$csize)
  })
  # MCC: cytoHubba 原始定义——所有包含该节点的极大团的 (|C|-1)! 累加
  mcc <- sapply(V(g)$name, function(v) {
    nb <- names(neighbors(g, v))
    if(length(nb) == 0) return(1)
    # 构建节点+邻居子图，枚举全部极大团（maximal cliques）
    sub <- induced_subgraph(g, unique(c(v, nb)))
    cliques <- max_cliques(sub, min = 1)
    sum(sapply(cliques, function(cl) {
      if(v %in% V(sub)$name[cl]) factorial(length(cl) - 1) else 0
    }))
  })
  
  hub_df <- data.frame(
    gene = names(deg),
    Degree = as.numeric(deg),
    Betweenness = as.numeric(bet),
    Closeness = as.numeric(clo),
    MNC = as.numeric(mnc),
    MCC = as.numeric(mcc)
  )
  hub_df <- hub_df[order(-hub_df$MCC, -hub_df$Degree), ]
  return(hub_df)
}

# ================================================================
# 主流程：每脑区一个 PPI 网络
# ================================================================
cat("\n===== PPI 分析（每脑区一个网络）=====\n")
ppi_summary <- data.frame(gene_set = character(), n_genes = integer(),
                          n_nodes = integer(), n_edges = integer(),
                          n_hub = integer(), stringsAsFactors = FALSE)

for(nm in names(gene_sets)) {
  cat(sprintf("\n处理: %s (%d 基因)\n", nm, length(gene_sets[[nm]])))
  genes <- gene_sets[[nm]]
  if(length(genes) < 5) { cat("  基因太少，跳过\n"); next }
  
  # STRING 网络
  edges <- get_string_network(genes, nm)
  cat(sprintf("  STRING 边数: %d\n", nrow(edges)))
  if(nrow(edges) < 3) { cat("  边太少，跳过\n"); next }
  
  # 保存边表
  fwrite(edges, file.path(output_dir, paste0("PPI_edges_", nm, ".csv")))
  
  # igraph 建图
  g <- graph_from_data_frame(edges[, c("gene1", "gene2")], directed = FALSE)
  E(g)$weight <- edges$score
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
  cat(sprintf("  网络: %d 节点, %d 边\n", vcount(g), ecount(g)))
  
  # 保存 gml
  write_graph(g, file.path(output_dir, paste0("PPI_network_", nm, ".gml")), format = "gml")
  
  # ---- Hub 基因（igraph 替代 cytoHubba；Degree/MCC/MNC 各取 Top10 交集）----
  hub_df <- calc_hub_metrics(g)
  # cytoHubba 思路：MCC + MNC + Degree 取各自 Top10 交集
  topN <- 10
  top_deg <- head(hub_df[order(-hub_df$Degree), "gene"], topN)
  top_mcc <- head(hub_df[order(-hub_df$MCC), "gene"], topN)
  top_mnc <- head(hub_df[order(-hub_df$MNC), "gene"], topN)
  hub_intersect <- Reduce(intersect, list(top_deg, top_mcc, top_mnc))
  hub_df$is_hub_intersect <- hub_df$gene %in% hub_intersect
  # 若交集为空，取 MCC+Degree 排序 TopN
  if(length(hub_intersect) == 0) {
    hub_top <- head(hub_df[order(-hub_df$MCC, -hub_df$Degree), "gene"], topN)
    hub_df$is_hub_intersect <- hub_df$gene %in% hub_top
  }
  fwrite(hub_df, file.path(output_dir, paste0("hub_metrics_", nm, ".csv")))
  n_hub <- sum(hub_df$is_hub_intersect)
  cat(sprintf("  TopN=%d, Hub 基因: %d\n", topN, n_hub))
  
  # ---- 网络图（PDF + PNG 300dpi 供手稿）：全网络 + Hub 子网络两张 ----
  hubs <- hub_df$gene[hub_df$is_hub_intersect]
  if(length(hubs) >= 3) {
    # 图 1：全网络（所有基因，线宽=互作强度，点大小一致，不区分 Hub）
    p_title1 <- paste0("PPI network (all genes): ", nm)
    pdf(file.path(output_dir, paste0("PPI_network_", nm, "_all.pdf")), width = 8, height = 8)
    plot(g, layout = layout_with_fr(g),
         vertex.size = 12,
         vertex.color = "#4DBBD5",
         vertex.label.cex = 0.5,
         vertex.label.color = "black",
         edge.width = E(g)$weight * 6,   # 线宽 = STRING score（0-1）×6
         edge.color = "grey50",
         main = p_title1)
    dev.off()
    png(file.path(output_dir, paste0("PPI_network_", nm, "_all.png")), width = 2400, height = 2400, res = 300)
    plot(g, layout = layout_with_fr(g),
         vertex.size = 12,
         vertex.color = "#4DBBD5",
         vertex.label.cex = 0.5,
         vertex.label.color = "black",
         edge.width = E(g)$weight * 6,
         edge.color = "grey50",
         main = p_title1)
    dev.off()

    # 图 2：Hub 子网络（仅 Degree/MCC/MNC Top10 交集的 Hub 基因及其相互边）
    sub <- induced_subgraph(g, hubs)
    p_title2 <- paste0("PPI network (Hub subnetwork): ", nm)
    pdf(file.path(output_dir, paste0("PPI_network_", nm, "_hub.pdf")), width = 8, height = 8)
    plot(sub, layout = layout_with_fr(sub),
         vertex.size = 14,
         vertex.color = "#E64B35",
         vertex.label.cex = 0.7,
         vertex.label.color = "black",
         edge.width = E(sub)$weight * 6,
         edge.color = "grey50",
         main = p_title2)
    dev.off()
    png(file.path(output_dir, paste0("PPI_network_", nm, "_hub.png")), width = 2400, height = 2400, res = 300)
    plot(sub, layout = layout_with_fr(sub),
         vertex.size = 14,
         vertex.color = "#E64B35",
         vertex.label.cex = 0.7,
         vertex.label.color = "black",
         edge.width = E(sub)$weight * 6,
         edge.color = "grey50",
         main = p_title2)
    dev.off()
    cat(sprintf("  写出 PPI_network_%s_all / _hub .pdf / .png（Hub=%d）\n", nm, length(hubs)))
  }
  
  # 汇总
  ppi_summary <- rbind(ppi_summary, data.frame(
    gene_set = nm, n_genes = length(genes), n_nodes = vcount(g),
    n_edges = ecount(g), n_hub = n_hub))
}

# ---- 汇总表 ----
write.csv(ppi_summary, file.path(output_dir, "PPI_summary.csv"), row.names = FALSE)
cat("\n===== PPI 汇总 =====\n")
print(ppi_summary)

# ---- 汇总 MD ----
summary_lines <- c(
  "# Step 7 PPI 网络汇总（每脑区一个网络）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "## 网络统计（STRING score>0.4, 大鼠 10116）",
  "",
  "| 脑区 | 输入基因 | 网络节点 | 边 | Hub 基因 |",
  "|--------|---------|---------|-----|---------|"
)
for(i in 1:nrow(ppi_summary)) {
  summary_lines <- c(summary_lines, sprintf("| %s | %d | %d | %d | %d |",
    ppi_summary$gene_set[i], ppi_summary$n_genes[i], ppi_summary$n_nodes[i],
    ppi_summary$n_edges[i], ppi_summary$n_hub[i]))
}
summary_lines <- c(summary_lines,
  "",
  "## 方法说明",
  "",
  "- 输入：各脑区 DEG 与 WGCNA 代表模块的交集基因（04deg_wgcna）",
  "- STRING REST API 构建 PPI（score>0.4）",
  "- igraph 计算 cytoHubba 定义指标（Degree/MCC/MNC；MCC 为所有含该节点的极大团 (|C|-1)! 累加），三指标各 Top10 交集为 Hub",
  "",
  "## 产出文件",
  "",
  "- `PPI_edges_{br}.csv` / `PPI_network_{br}.gml`",
  "- `hub_metrics_{br}.csv`（Hub 指标：Degree/MCC/MNC）",
  "- `PPI_network_{br}_all.pdf/.png`（全网络图：线宽=互作强度）",
  "- `PPI_network_{br}_hub.pdf/.png`（Hub 子网络图：三指标 Top10 交集）",
  "- `PPI_summary.csv`",
  "",
  "---", "",
  "*报告由 07_ppi.R 自动生成*"
)
writeLines(summary_lines, file.path(output_dir, "ppi_summary.md"))
cat("写出 ppi_summary.md\n")

cat("\n---- 完成 ----\n")
