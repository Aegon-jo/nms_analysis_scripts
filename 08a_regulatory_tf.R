# ============================================================
# 08a_regulatory_tf.R
# 功能：Step 8a 调控网络——TF 调控网络（针对每脑区 PPI Hub 基因）
# 输入：07_ppi/result/hub_metrics_{br}.csv（每脑区 PPI Hub 基因）
#       data/trrust_rawdata.mouse.tsv（TRRUST v2 小鼠版）
# 输出：每脑区 {br}_TF_target_edges.csv / {br}_TF_core_analysis.csv
#       {br}_TF_regulatory_network.pdf / .png（TF→Hub 网络图）
#       tf_summary.md
# 方法：TRRUST v2 小鼠版（Han et al. 2018, NAR）直接 symbol 匹配各脑区
#       PPI Hub 基因，提取上游 TF→Hub 边，每脑区独立构建 TF 调控网络。
# 拆分记录（2026-08-07）：由 08_regulatory_network.R 拆分为 08a（仅 TF 网络）
#       + 08b（仅 ceRNA 网络）；本脚本只画 TF 网络，线条（edge.width=2.5）
#       与箭头（edge.arrow.size=1.2）加大以便阅读。
# ============================================================

# ---- 参数 ----
data_dir   <- "data"
output_dir <- "result"
hub_dir    <- "/home/h2100/mygl/analysis/07_ppi/result"
regions    <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/08_regulatory_network")

# ---- 包 ----
library(data.table)
library(igraph)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取 TRRUST 小鼠版（直接 symbol 匹配，无需 biomaRt）----
trrust <- fread(file.path(data_dir, "trrust_rawdata.mouse.tsv"), header = FALSE, data.table = FALSE)
colnames(trrust) <- c("TF", "Target", "Regulation", "PMID")
cat(sprintf("TRRUST 小鼠版 TF-target 关系: %d 条（%d TF / %d Target）\n",
    nrow(trrust), length(unique(trrust$TF)), length(unique(trrust$Target))))

# ================================================================
# 每脑区 TF 调控网络（TF→PPI Hub）
# ================================================================
summary_lines <- c(
  "# Step 8a TF 调控网络汇总（针对每脑区 PPI Hub 基因，TRRUST 小鼠版）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "| 脑区 | Hub 基因 | 有 TF 调控的 Hub | TF→Hub 边 | 核心 TF |",
  "|------|---------|-----------------|-----------|---------|"
)

for(br in regions) {
  cat(sprintf("\n\n========== %s 脑区 ==========\n", br))

  # ---- 靶基因：该脑区 PPI Hub 基因 ----
  hub <- read.csv(file.path(hub_dir, paste0("hub_metrics_", br, ".csv")))
  hub_genes <- hub$gene[hub$is_hub_intersect]
  cat(sprintf("PPI Hub 基因: %d（%s）\n", length(hub_genes), paste(hub_genes, collapse = ", ")))

  # ---- TF→Hub 边 ----
  tf_edges <- trrust[trrust$Target %in% hub_genes, ]
  hit_hubs <- unique(tf_edges$Target)
  cat(sprintf("有 TF 调控记录的 Hub: %d/%d（%s）\n", length(hit_hubs), length(hub_genes),
      paste(hit_hubs, collapse = ", ")))

  n_tf <- 0
  core_tf_str <- "-"
  if(nrow(tf_edges) > 0) {
    tf_edges_out <- data.frame(
      TF = tf_edges$TF, Target = tf_edges$Target,
      Regulation = tf_edges$Regulation, PMID = tf_edges$PMID, stringsAsFactors = FALSE)
    fwrite(tf_edges_out, file.path(output_dir, paste0(br, "_TF_target_edges.csv")))
    n_tf <- nrow(tf_edges_out)
    cat(sprintf("TF→Hub 边: %d 条\n", n_tf))

    # 核心 TF（靶向 Hub 数量）
    tf_freq <- sort(table(tf_edges$TF), decreasing = TRUE)
    tf_core <- data.frame(TF = names(tf_freq), n_targets = as.integer(tf_freq))
    fwrite(tf_core, file.path(output_dir, paste0(br, "_TF_core_analysis.csv")))
    core_tf_str <- paste(head(tf_core$TF, 5), collapse = ", ")
    cat("核心 TF（Top 10）:\n")
    print(head(tf_core, 10))

    # TF→Hub 网络图（每脑区一张；线条/箭头加大）
    g_tf <- graph_from_data_frame(tf_edges_out[, c("TF", "Target")], directed = TRUE)
    V(g_tf)$type <- ifelse(V(g_tf)$name %in% tf_core$TF, "TF", "Hub")
    V(g_tf)$color <- ifelse(V(g_tf)$type == "TF", "#E64B35", "#4DBBD5")
    V(g_tf)$size <- ifelse(V(g_tf)$type == "TF", 10, 14)
    p_title <- paste0("TF regulatory network (TF→PPI Hub): ", br)
    pdf(file.path(output_dir, paste0(br, "_TF_regulatory_network.pdf")), width = 12, height = 10)
    plot(g_tf, layout = layout_with_fr(g_tf), vertex.label.cex = 0.6,
         vertex.label.color = "black",
         edge.width = 2.5, edge.arrow.size = 1.2, edge.arrow.width = 1.5,
         edge.color = "grey40", main = p_title)
    dev.off()
    png(file.path(output_dir, paste0(br, "_TF_regulatory_network.png")), width = 3600, height = 3000, res = 300)
    plot(g_tf, layout = layout_with_fr(g_tf), vertex.label.cex = 0.6,
         vertex.label.color = "black",
         edge.width = 2.5, edge.arrow.size = 1.2, edge.arrow.width = 1.5,
         edge.color = "grey40", main = p_title)
    dev.off()
    cat("写出 TF_regulatory_network.pdf / .png（线条 2.5、箭头 1.2）\n")
  } else {
    cat("该脑区 Hub 无 TF 调控记录，跳过 TF 网络\n")
    fwrite(data.frame(TF = character(0), Target = character(0)),
           file.path(output_dir, paste0(br, "_TF_target_edges.csv")))
  }

  summary_lines <- c(summary_lines,
    sprintf("| %s | %d | %d | %d | %s |", br, length(hub_genes), length(hit_hubs), n_tf, core_tf_str))
}

summary_lines <- c(summary_lines,
  "",
  "## 方法说明",
  "",
  "- TF 库：TRRUST v2 小鼠版（Han et al. 2018, NAR），小鼠-大鼠同源 symbol 直接匹配",
  "- 靶基因：各脑区 PPI 子网络 Hub 基因（07_ppi）",
  "- 网络图：TF 红 / Hub 蓝，线条 2.5、箭头 1.2",
  "",
  "---", "",
  "*报告由 08a_regulatory_tf.R 自动生成*"
)
writeLines(summary_lines, file.path(output_dir, "tf_summary.md"))
cat("\n写出 tf_summary.md\n")

cat("\n---- 完成 ----\n")
