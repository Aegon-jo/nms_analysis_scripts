# ============================================================
# 08b_regulatory_cerna.R
# 功能：Step 8b 调控网络——ceRNA 网络（针对每脑区 PPI Hub 基因）
# 输入：07_ppi/result/hub_metrics_{br}.csv（每脑区 PPI Hub 基因）
#       /home/h2100/ywx/06_cerna/data/miRDB_v6.0_prediction_result.txt（miRDB）
# 输出：每脑区 {br}_miRNA_predictions.csv
#       {br}_ceRNA_network.pdf / .png（miRNA→Hub 同心圆网络图）
#       cerna_summary.md
# 方法：miRDB（score>=80，RefSeq→大鼠 symbol）提取靶向各脑区 PPI Hub 的
#       miRNA-mRNA 关系，参考 ywx/06_cerna 的 ceRNA 同心圆布局（Hub 内环、
#       miRNA 外环）每脑区独立画图。
# 拆分记录（2026-08-07）：由 08_regulatory_network.R 拆分为 08a（仅 TF 网络）
#       + 08b（仅 ceRNA 网络）；画法参考 ywx/06_cerna/script/01_cerna.R
#       （同心圆布局、节点按类型着色）。
# lncRNA 层不纳入的原因（2026-08-07 调研确认）：
#       - ENCORI/starBase API 可用（需 User-Agent），但仅支持人（hg19/hg38）与
#         小鼠（mm9/mm10），不支持大鼠（rn6）；
#       - RNAInter v4.0 虽支持大鼠（Rattus norvegicus），但大鼠 lncRNA-miRNA
#         互作仅 28 条（数据全量下载自 RNAInter Download_data_RR 并筛选，
#         见 data/rat_lncRNA_miRNA.tsv），与本项目 122 个脑区相关 miRNA 重叠
#         仅 2 个（rno-miR-29b-3p、rno-miR-494-3p），不足以构建有意义的
#         lncRNA 层；
#       - 因此 ceRNA 网络仅保留 miRNA→Hub 两层（miRDB）。
# ============================================================

# ---- 参数 ----
output_dir <- "result"
hub_dir    <- "/home/h2100/mygl/analysis/07_ppi/result"
regions    <- c("H", "OC", "PFC", "ST")
mirdb_file <- "/home/h2100/ywx/06_cerna/data/miRDB_v6.0_prediction_result.txt"
miRNA_score_cut <- 80
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/08_regulatory_network")

# ---- 包 ----
library(data.table)
library(igraph)
library(org.Rn.eg.db)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取 miRDB 库（RefSeq → 大鼠 symbol）----
cat("加载 miRDB 库...\n")
mirdb <- fread(mirdb_file, header = FALSE, data.table = FALSE, sep = "\t")
names(mirdb) <- c("miRNA", "RefSeq", "score")
cat(sprintf("miRDB 库: %d 行\n", nrow(mirdb)))
refseq2sym <- AnnotationDbi::mapIds(org.Rn.eg.db, keys = unique(mirdb$RefSeq),
                                    column = "SYMBOL", keytype = "REFSEQ", multiVals = "first")
mirdb$gene <- unname(refseq2sym[mirdb$RefSeq])
mirdb <- mirdb[!is.na(mirdb$gene) & mirdb$gene != "", ]
cat(sprintf("RefSeq→symbol 映射成功: %d 行\n", nrow(mirdb)))

# ================================================================
# 每脑区 ceRNA 网络（miRNA→PPI Hub）
# ================================================================
summary_lines <- c(
  "# Step 8b ceRNA 网络汇总（针对每脑区 PPI Hub 基因，miRDB）",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "| 脑区 | Hub 基因 | 有 miRNA 的 Hub | miRNA→Hub 边 | 唯一 miRNA |",
  "|------|---------|----------------|--------------|-----------|"
)

for(br in regions) {
  cat(sprintf("\n\n========== %s 脑区 ==========\n", br))

  # ---- 靶基因：该脑区 PPI Hub 基因 ----
  hub <- read.csv(file.path(hub_dir, paste0("hub_metrics_", br, ".csv")))
  hub_genes <- hub$gene[hub$is_hub_intersect]
  cat(sprintf("PPI Hub 基因: %d（%s）\n", length(hub_genes), paste(hub_genes, collapse = ", ")))

  # ---- miRNA→Hub（miRDB score>=80）----
  hub_mirdb <- mirdb[mirdb$gene %in% hub_genes & mirdb$score >= miRNA_score_cut, ]
  # 去重：miRNA-基因 对保留最高 score
  hub_mirdb <- hub_mirdb[order(-hub_mirdb$score), ]
  hub_mirdb <- hub_mirdb[!duplicated(hub_mirdb[, c("miRNA", "gene")]), ]
  cat(sprintf("miRNA→Hub 预测（score>=%d, 去重）: %d 条\n", miRNA_score_cut, nrow(hub_mirdb)))

  n_edge <- 0; n_mirna <- 0; hit_hubs <- character(0)
  if(nrow(hub_mirdb) > 0) {
    fwrite(hub_mirdb[, c("miRNA", "gene", "score")],
           file.path(output_dir, paste0(br, "_miRNA_predictions.csv")))
    n_edge <- nrow(hub_mirdb)
    n_mirna <- length(unique(hub_mirdb$miRNA))
    hit_hubs <- unique(hub_mirdb$gene)

    # ---- ceRNA 网络图（参考 ywx 同心圆布局：Hub 内环、miRNA 外环）----
    edges <- data.frame(source = hub_mirdb$miRNA, target = hub_mirdb$gene)
    g <- graph_from_data_frame(edges, directed = FALSE)
    V(g)$node_type <- ifelse(V(g)$name %in% hub_genes, "Hub", "miRNA")
    V(g)$color <- ifelse(V(g)$node_type == "Hub", "#E64B35", "#4DBBD5")
    V(g)$size <- ifelse(V(g)$node_type == "Hub", 12, 4)

    # 同心圆布局：Hub 内环(r=0.35)、miRNA 外环(r=0.85)
    hub_idx <- which(V(g)$node_type == "Hub")
    mir_idx <- which(V(g)$node_type == "miRNA")
    layout_manual <- matrix(0, nrow = vcount(g), ncol = 2)
    theta <- function(n) if(n > 0) seq(0, 2*pi, length.out = n+1)[-(n+1)] else numeric(0)
    if(length(hub_idx) > 0) {
      ang <- theta(length(hub_idx))
      layout_manual[hub_idx, 1] <- 0.35 * cos(ang)
      layout_manual[hub_idx, 2] <- 0.35 * sin(ang)
    }
    if(length(mir_idx) > 0) {
      ang <- theta(length(mir_idx))
      layout_manual[mir_idx, 1] <- 0.85 * cos(ang)
      layout_manual[mir_idx, 2] <- 0.85 * sin(ang)
    }
    layout_manual <- norm_coords(layout_manual, xmin = -1, xmax = 1, ymin = -1, ymax = 1)
    V(g)$x <- layout_manual[, 1]; V(g)$y <- layout_manual[, 2]
    V(g)$label.cex <- ifelse(V(g)$node_type == "Hub", 1.0, 0.45)

    p_title <- paste0("ceRNA network (miRNA→PPI Hub): ", br)
    pdf(file.path(output_dir, paste0(br, "_ceRNA_network.pdf")), width = 14, height = 12)
    par(mar = c(1, 1, 4, 1))
    plot(g, layout = layout_manual, rescale = FALSE,
         vertex.frame.color = "white",
         vertex.label = V(g)$name, vertex.label.cex = V(g)$label.cex,
         vertex.label.color = "black", vertex.size = V(g)$size,
         edge.width = 0.8, edge.color = adjustcolor("gray50", alpha = 0.5),
         main = p_title)
    legend("topleft", legend = c("Hub (PPI core)", "miRNA"),
           pch = 21, pt.bg = c("#E64B35", "#4DBBD5"), pt.cex = 2, bty = "n", cex = 1.2)
    dev.off()
    png(file.path(output_dir, paste0(br, "_ceRNA_network.png")), width = 4200, height = 3600, res = 300)
    par(mar = c(1, 1, 4, 1))
    plot(g, layout = layout_manual, rescale = FALSE,
         vertex.frame.color = "white",
         vertex.label = V(g)$name, vertex.label.cex = V(g)$label.cex,
         vertex.label.color = "black", vertex.size = V(g)$size,
         edge.width = 0.8, edge.color = adjustcolor("gray50", alpha = 0.5),
         main = p_title)
    legend("topleft", legend = c("Hub (PPI core)", "miRNA"),
           pch = 21, pt.bg = c("#E64B35", "#4DBBD5"), pt.cex = 2, bty = "n", cex = 1.2)
    dev.off()
    cat("写出 ceRNA_network.pdf / .png（同心圆布局）\n")
  } else {
    fwrite(data.frame(note = "No miRNA-Hub predictions"),
           file.path(output_dir, paste0(br, "_miRNA_predictions.csv")))
    cat("该脑区 Hub 无 miRNA 预测，跳过 ceRNA 网络\n")
  }

  summary_lines <- c(summary_lines,
    sprintf("| %s | %d | %d | %d | %d |", br, length(hub_genes), length(hit_hubs), n_edge, n_mirna))
}

summary_lines <- c(summary_lines,
  "",
  "## 方法说明",
  "",
  "- miRNA 库：miRDB v6.0（score≥80），RefSeq→大鼠 symbol 映射",
  "- 靶基因：各脑区 PPI 子网络 Hub 基因（07_ppi）",
  "- 网络图：参考 ywx/06_cerna 同心圆布局（Hub 内环红 / miRNA 外环蓝）",
  "- lncRNA 部分：ENCORI API 不可用（403），暂不纳入",
  "",
  "---", "",
  "*报告由 08b_regulatory_cerna.R 自动生成*"
)
writeLines(summary_lines, file.path(output_dir, "cerna_summary.md"))
cat("\n写出 cerna_summary.md\n")

cat("\n---- 完成 ----\n")
