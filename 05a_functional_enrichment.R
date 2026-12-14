#!/usr/bin/env Rscript
# ============================================================
# 05a_functional_enrichment.R
# 功能：Step 5 功能注释——ORA（GO BP + KEGG，超几何富集）
# 输入：
#   02_deg/result/02a/deg_{H,OC,PFC,ST}_filtered.csv      （各脑区显著 DEG）
#   02_deg/result/02a/deg_{main_effect,interaction}_filtered.csv（主效应/交互 DEG）
#   04deg_wgcna/result/intersect_genes_{H,OC,PFC,ST}.csv  （DEG∩代表模块交集基因）
# 输出：result/ORA/
#   enrich_{DEG|Inter}_{region}_{GO_BP,KEGG}.csv               （全量，p<0.1 宽进）
#   enrich_{DEG|Inter}_{region}_{GO_BP,KEGG}_filtered.csv      （p<0.05 筛选版）
#   fig_{label}_{GO_BP,KEGG}_{dot,bar,lollipop,emap,cnet}.pdf/png（top10，按 p 排序）
# 方法：clusterProfiler enrichGO(BP)/enrichKEGG；背景=clusterProfiler 默认
# 说明：GSEA 由 05b 完成；汇总在 05b 末尾生成
# ============================================================

suppressMessages({
  library(data.table)
  library(clusterProfiler)
  library(org.Rn.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(ggrepel)
})

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/05_functional_annotation")

# ---- 参数 ----
deg_dir    <- "/home/h2100/mygl/analysis/02_deg/result/02a"
inter_dir  <- "/home/h2100/mygl/analysis/04deg_wgcna/result"
output_dir <- "result/ORA"
pv_cut     <- 0.1   # 富集宽松阈值（宽进）
sig_cut    <- 0.05  # 最终显著阈值（p < 0.05）
top_n      <- 10    # 展示 top10
set.seed(20260801)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 基因集定义（10 个）----
regions <- c("H", "OC", "PFC", "ST")
sets_df <- rbind(
  data.frame(label = paste0("DEG_", regions),
             path  = file.path(deg_dir, paste0("deg_", regions, "_filtered.csv")),
             type  = "deg"),
  data.frame(label = paste0("Inter_", regions),
             path  = file.path(inter_dir, paste0("intersect_genes_", regions, ".csv")),
             type  = "inter"),
  data.frame(label = c("main_effect", "interaction"),
             path  = file.path(deg_dir, c("deg_main_effect_filtered.csv",
                                          "deg_interaction_filtered.csv")),
             type  = "deg")
)
cat(sprintf("共 %d 个基因集\n", nrow(sets_df)))

# ---- 读取基因列表 ----
read_gene_set <- function(path, type) {
  if (type == "inter") {
    g <- readLines(path, warn = FALSE)
    g <- g[nzchar(g)]
  } else {
    d <- fread(path, data.table = FALSE)
    g <- d$gene
  }
  g[!is.na(g) & g != ""]
}

# ---- ID 转换：Symbol → ENTREZID ----
convert_to_entrez <- function(genes) {
  map <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Rn.eg.db)
  unique(map$ENTREZID)
}

# ---- 自建 ggplot 图（top_n 按 pvalue 升序）----
plot_top_terms <- function(tbl, label, ont, n = top_n) {
  tbl <- tbl[order(tbl$pvalue), ]
  tbl <- head(tbl, n)
  if (nrow(tbl) == 0) return(invisible(NULL))
  # Description 截断，避免过长标签
  tbl$DescShort <- ifelse(nchar(tbl$Description) > 50,
                          paste0(substr(tbl$Description, 1, 50), "..."),
                          tbl$Description)
  tbl$DescShort <- factor(tbl$DescShort, levels = rev(tbl$DescShort))
  base_theme <- theme_minimal(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.y = element_text(size = 9),
          legend.position = "right")
  fname <- function(suffix) file.path(output_dir,
    sprintf("fig_%s_%s_%s", label, ont, suffix))

  # 1) dotplot：GeneRatio × Description，size=Count，color=pvalue
  p_dot <- ggplot(tbl, aes(x = Count / sum(Count), y = DescShort)) +
    geom_point(aes(size = Count, color = pvalue)) +
    scale_color_gradient(low = "#C8102E", high = "#F5A623",
                         trans = "log10", name = "p") +
    scale_size_continuous(range = c(2, 7), name = "Count") +
    labs(title = paste0(label, " ", ont, " (top", n, " by p)"),
         x = "GeneRatio", y = NULL) + base_theme
  ggsave(paste0(fname("dot"), ".pdf"), p_dot, width = 8, height = max(5, nrow(tbl) * 0.45))
  ggsave(paste0(fname("dot"), ".png"), p_dot, width = 8, height = max(5, nrow(tbl) * 0.45), dpi = 300)

  # 2) barplot：-log10(p)
  p_bar <- ggplot(tbl, aes(x = DescShort, y = -log10(pvalue), fill = -log10(pvalue))) +
    geom_col() + coord_flip() +
    scale_fill_gradient(low = "#F5A623", high = "#C8102E", name = "-log10(p)") +
    labs(title = paste0(label, " ", ont, " (top", n, " by p)"),
         x = NULL, y = "-log10(p)") + base_theme
  ggsave(paste0(fname("bar"), ".pdf"), p_bar, width = 8, height = max(5, nrow(tbl) * 0.45))
  ggsave(paste0(fname("bar"), ".png"), p_bar, width = 8, height = max(5, nrow(tbl) * 0.45), dpi = 300)

  # 3) lollipop：-log10(p) 点线图
  p_lolli <- ggplot(tbl, aes(x = DescShort, y = -log10(pvalue))) +
    geom_segment(aes(xend = DescShort, yend = 0), color = "grey70") +
    geom_point(aes(color = -log10(pvalue)), size = 3.5) +
    coord_flip() +
    scale_color_gradient(low = "#F5A623", high = "#C8102E", name = "-log10(p)") +
    labs(title = paste0(label, " ", ont, " (top", n, " by p)"),
         x = NULL, y = "-log10(p)") + base_theme
  ggsave(paste0(fname("lollipop"), ".pdf"), p_lolli, width = 8, height = max(5, nrow(tbl) * 0.45))
  ggsave(paste0(fname("lollipop"), ".png"), p_lolli, width = 8, height = max(5, nrow(tbl) * 0.45), dpi = 300)
}

# ---- 单基因集 ORA：GO BP + KEGG ----
run_ora <- function(genes_sym, label) {
  genes_entrez <- convert_to_entrez(genes_sym)
  if (length(genes_entrez) < 10) {
    cat(sprintf("  [%s] 基因太少（%d），跳过 ORA\n", label, length(genes_entrez)))
    return(invisible(NULL))
  }
  cat(sprintf("  [%s] %d genes → %d ENTREZID\n", label, length(genes_sym), length(genes_entrez)))

  ## ---- GO BP ----
  go <- tryCatch(enrichGO(gene = genes_entrez, OrgDb = org.Rn.eg.db, ont = "BP",
                          pvalueCutoff = pv_cut, qvalueCutoff = 1, readable = TRUE),
                 error = function(e) { cat(sprintf("  [%s GO_BP] 失败: %s\n", label, conditionMessage(e))); NULL })
  if (!is.null(go) && nrow(as.data.frame(go)) > 0) {
    tbl <- as.data.frame(go)
    fwrite(tbl, file.path(output_dir, sprintf("enrich_%s_GO_BP.csv", label)))
    filt <- tbl[tbl$pvalue < sig_cut, , drop = FALSE]
    fwrite(filt, file.path(output_dir, sprintf("enrich_%s_GO_BP_filtered.csv", label)))
    cat(sprintf("  [%s GO_BP] all=%d  filtered(p<%s)=%d\n",
                label, nrow(tbl), sig_cut, nrow(filt)))
    if (nrow(filt) > 0) plot_top_terms(filt, label, "GO_BP")
    # 4) emapplot（需 pairwise_termsim）
    if (nrow(filt) > 0) {
      go2 <- go
      go2@result <- filt
      em <- tryCatch({
        em_res <- pairwise_termsim(go2)
        p <- emapplot(em_res, showCategory = top_n, layout = "kk") +
          ggtitle(paste0(label, " GO_BP Enrichment Map")) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
        ggsave(file.path(output_dir, sprintf("fig_%s_GO_BP_emap.pdf", label)), p,
               width = 9, height = 7)
        ggsave(file.path(output_dir, sprintf("fig_%s_GO_BP_emap.png", label)), p,
               width = 9, height = 7, dpi = 300)
      }, error = function(e) cat(sprintf("  [%s GO_BP emap] 跳过: %s\n", label, conditionMessage(e))))
    }
    # 5) cnetplot
    if (nrow(filt) > 0) {
      tryCatch({
        p <- cnetplot(go2, showCategory = min(top_n, nrow(filt)), node_label = "all") +
          ggtitle(paste0(label, " GO_BP Gene-Concept Network")) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
        ggsave(file.path(output_dir, sprintf("fig_%s_GO_BP_cnet.pdf", label)), p,
               width = 10, height = 8)
        ggsave(file.path(output_dir, sprintf("fig_%s_GO_BP_cnet.png", label)), p,
               width = 10, height = 8, dpi = 300)
      }, error = function(e) cat(sprintf("  [%s GO_BP cnet] 跳过: %s\n", label, conditionMessage(e))))
    }
  } else {
    cat(sprintf("  [%s GO_BP] 无富集（p<%s）\n", label, pv_cut))
  }

  ## ---- KEGG ----
  kegg <- tryCatch(enrichKEGG(gene = genes_entrez, organism = "rno",
                              pvalueCutoff = pv_cut, qvalueCutoff = 1),
                   error = function(e) { cat(sprintf("  [%s KEGG] 失败: %s\n", label, conditionMessage(e))); NULL })
  if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
    kegg_read <- tryCatch(setReadable(kegg, OrgDb = org.Rn.eg.db, keyType = "ENTREZID"),
                          error = function(e) kegg)
    tbl <- as.data.frame(kegg_read)
    fwrite(tbl, file.path(output_dir, sprintf("enrich_%s_KEGG.csv", label)))
    filt <- tbl[tbl$pvalue < sig_cut, , drop = FALSE]
    fwrite(filt, file.path(output_dir, sprintf("enrich_%s_KEGG_filtered.csv", label)))
    cat(sprintf("  [%s KEGG] all=%d  filtered(p<%s)=%d\n",
                label, nrow(tbl), sig_cut, nrow(filt)))
    if (nrow(filt) > 0) {
      plot_top_terms(filt, label, "KEGG")
      kegg2 <- kegg_read
      kegg2@result <- filt
      # emap（KEGG 也基于基因重叠相似度）
      tryCatch({
        em_res <- pairwise_termsim(kegg2)
        p <- emapplot(em_res, showCategory = top_n, layout = "kk") +
          ggtitle(paste0(label, " KEGG Enrichment Map")) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
        ggsave(file.path(output_dir, sprintf("fig_%s_KEGG_emap.pdf", label)), p,
               width = 9, height = 7)
        ggsave(file.path(output_dir, sprintf("fig_%s_KEGG_emap.png", label)), p,
               width = 9, height = 7, dpi = 300)
      }, error = function(e) cat(sprintf("  [%s KEGG emap] 跳过: %s\n", label, conditionMessage(e))))
      tryCatch({
        p <- cnetplot(kegg2, showCategory = min(top_n, nrow(filt)), node_label = "all") +
          ggtitle(paste0(label, " KEGG Gene-Concept Network")) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
        ggsave(file.path(output_dir, sprintf("fig_%s_KEGG_cnet.pdf", label)), p,
               width = 10, height = 8)
        ggsave(file.path(output_dir, sprintf("fig_%s_KEGG_cnet.png", label)), p,
               width = 10, height = 8, dpi = 300)
      }, error = function(e) cat(sprintf("  [%s KEGG cnet] 跳过: %s\n", label, conditionMessage(e))))
    }
  } else {
    cat(sprintf("  [%s KEGG] 无富集（p<%s）\n", label, pv_cut))
  }
  invisible(NULL)
}

# ---- 循环所有基因集 ----
cat("===== ORA 富集分析 =====\n")
for (i in 1:nrow(sets_df)) {
  cat("处理基因集:", sets_df$label[i], "\n")
  genes <- read_gene_set(sets_df$path[i], sets_df$type[i])
  run_ora(genes, sets_df$label[i])
}

cat("\n---- 05a ORA 完成 ----\n")
