#!/usr/bin/env Rscript
# ============================================================
# 05b_gsea.R
# 功能：Step 5 GSEA（clusterProfiler::GSEA）——C5 GO BP + C2 CP:KEGG
# 输入：02_deg/result/02a/deg_{region}_all.csv（全基因 log2FC，不筛选）
# 输出：result/GSEA/
#   gsea_{region}_{GO_BP,KEGG}.csv + gsea_plot_{region}_{GO_BP,KEGG}.pdf/png（top5 美化）
#   enrichment_summary.md（汇总：ORA + GSEA 计数）
# 方法：msigdbr 大鼠基因集 + GSEA()（fgsea 后端）；gseaplot2 经典三面板图
# 说明：GSEA 输入为全基因 log2FC 降序排序列表，不做阈值筛选
# ============================================================

suppressMessages({
  library(data.table)
  library(clusterProfiler)
  library(org.Rn.eg.db)
  library(msigdbr)
  library(enrichplot)
  library(ggplot2)
  library(gridExtra)  # tableGrob
  library(grid)       # unit
})

# ============================================================
# 自定义 gseaplot2：pvalue_table 只显示 Description + pvalue（不显示 p.adjust）
# 参照 /home/h2100/ywx/07_gsea/script/03_gsea.R 的 gseaplot2_pvalue_only
# 差异：color 支持多色（5 色线条），供 top5 合并图使用
# ============================================================
gseaplot2_pvalue_only <- function (x, geneSetID, title = "", color = "red", base_size = 11,
    rel_heights = c(1.5, 0.5, 1), subplots = 1:3, pvalue_table = FALSE,
    ES_geom = "line")
{
    ES_geom <- match.arg(ES_geom, c("line", "dot"))
    geneList <- position <- NULL
    gsdata <- enrichplot:::get_gsdata(x, geneSetID)
    p <- ggplot(gsdata, aes(x = x)) + xlab(NULL) + theme_classic(base_size) +
        theme(panel.grid.major = element_line(colour = "grey92"),
            panel.grid.minor = element_line(colour = "grey92"),
            panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank()) +
        scale_x_continuous(expand = c(0, 0))
    if (ES_geom == "line") {
        es_layer <- geom_line(aes(y = runningScore, color = Description),
            linewidth = 1)
    }
    else {
        es_layer <- geom_point(aes(y = runningScore, color = Description),
            size = 1, data = subset(gsdata, position == 1))
    }
    p.res <- p + es_layer + theme(legend.position = c(0.8, 0.8),
        legend.title = element_blank(), legend.background = element_rect(fill = "transparent"))
    p.res <- p.res + ylab("Running Enrichment Score") + theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        plot.margin = margin(t = 0.2, r = 0.2, b = 0, l = 0.2,
            unit = "cm"))
    i <- 0
    for (term in unique(gsdata$Description)) {
        idx <- which(gsdata$ymin != 0 & gsdata$Description == term)
        gsdata[idx, "ymin"] <- i
        gsdata[idx, "ymax"] <- i + 1
        i <- i + 1
    }
    p2 <- ggplot(gsdata, aes(x = x)) + geom_linerange(aes(ymin = ymin,
        ymax = ymax, color = Description)) + xlab(NULL) + ylab(NULL) +
        theme_classic(base_size) + theme(legend.position = "none",
        plot.margin = margin(t = -0.1, b = 0, unit = "cm"), axis.ticks = element_blank(),
        axis.text = element_blank(), axis.line.x = element_blank()) +
        scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0))
    if (length(geneSetID) == 1) {
        v <- seq(1, sum(gsdata$position), length.out = 9)
        inv <- findInterval(rev(cumsum(gsdata$position)), v)
        if (min(inv) == 0)
            inv <- inv + 1
        col <- c(rev(RColorBrewer::brewer.pal(5, "Blues")), RColorBrewer::brewer.pal(5, "Reds"))
        ymin <- min(p2$data$ymin)
        yy <- max(p2$data$ymax - p2$data$ymin) * 0.3
        xmin <- which(!duplicated(inv))
        xmax <- xmin + as.numeric(table(inv)[as.character(unique(inv))])
        d <- data.frame(ymin = ymin, ymax = yy, xmin = xmin,
            xmax = xmax, col = col[unique(inv)])
        p2 <- p2 + geom_rect(aes(xmin = xmin, xmax = xmax,
            ymin = ymin, ymax = ymax, fill = I(col)), data = d,
            alpha = 0.9, inherit.aes = FALSE)
    }
    df2 <- p$data
    df2$y <- p$data$geneList[df2$x]
    p.pos <- p + geom_segment(data = df2, aes(x = x, xend = x,
        y = y, yend = 0), color = "grey")
    p.pos <- p.pos + ylab("Ranked List Metric") + xlab("Rank in Ordered Dataset") +
        theme(plot.margin = margin(t = -0.1, r = 0.2, b = 0.2,
            l = 0.2, unit = "cm"))
    if (!is.null(title) && !is.na(title) && title != "")
        p.res <- p.res + ggtitle(title)
    if (length(color) == length(geneSetID)) {
        p.res <- p.res + scale_color_manual(values = color)
        if (length(color) == 1) {
            p.res <- p.res + theme(legend.position = "none")
            p2 <- p2 + scale_color_manual(values = "black")
        }
        else {
            p2 <- p2 + scale_color_manual(values = color)
        }
    }
    if (pvalue_table) {
        pd <- x[geneSetID, c("Description", "pvalue"), drop = FALSE]
        rownames(pd) <- pd$Description
        pd <- pd[, -1, drop = FALSE]
        colnames(pd) <- "pvalue"
        pd$pvalue <- format(pd$pvalue, scientific = TRUE, digits = 4)
        tp <- gridExtra::tableGrob(pd, rows = NULL,
            theme = gridExtra::ttheme_minimal(
                core = list(fg_params = list(fontsize = 8)),
                colhead = list(fg_params = list(fontsize = 9, fontface = "bold"))))
        p.res <- p.res + theme(legend.position = "none") + annotation_custom(tp,
            xmin = quantile(p.res$data$x, 0.5), xmax = quantile(p.res$data$x, 0.95),
            ymin = quantile(p.res$data$runningScore, 0.75), ymax = quantile(p.res$data$runningScore, 0.9))
    }
    plotlist <- list(p.res, p2, p.pos)[subplots]
    n <- length(plotlist)
    plotlist[[n]] <- plotlist[[n]] + theme(axis.line.x = element_line(),
        axis.ticks.x = element_line(), axis.text.x = element_text())
    if (length(subplots) == 1)
        return(plotlist[[1]] + theme(plot.margin = margin(t = 0.2,
            r = 0.2, b = 0.2, l = 0.2, unit = "cm")))
    if (length(rel_heights) > length(subplots))
        rel_heights <- rel_heights[subplots]
    aplot::gglist(gglist = plotlist, ncol = 1, heights = rel_heights)
}


# ---- 参数 ----
deg_dir    <- "/home/h2100/mygl/analysis/02_deg/result/02a"
output_dir <- "result/GSEA"
ora_dir    <- "result/ORA"
regions    <- c("H", "OC", "PFC", "ST")
pv_cut     <- 0.05  # 显著阈值（p < 0.05）
top_n      <- 5     # GSEA 展示 top5
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/05_functional_annotation")

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 加载 MSigDB 大鼠基因集 ----
cat("加载 MSigDB 大鼠基因集...\n")
msig_rn <- msigdbr(species = "Rattus norvegicus")
msig_go_bp <- msig_rn[msig_rn$gs_cat == "C5" & msig_rn$gs_subcat == "GO:BP",
                      c("gs_name", "gene_symbol")]
msig_kegg <- msig_rn[msig_rn$gs_cat == "C2" & msig_rn$gs_subcat == "CP:KEGG",
                     c("gs_name", "gene_symbol")]
names(msig_go_bp) <- c("gs_name", "gene_symbol")
names(msig_kegg)  <- c("gs_name", "gene_symbol")
cat(sprintf("C5 GO BP: %d 通路; C2 KEGG: %d 通路\n",
            length(unique(msig_go_bp$gs_name)), length(unique(msig_kegg$gs_name))))

# ---- 每个脑区 GSEA（全基因 log2FC 排序）----
run_gsea <- function(region) {
  de_all <- fread(file.path(deg_dir, paste0("deg_", region, "_all.csv")), data.table = FALSE)
  ranks <- de_all$log2FoldChange
  names(ranks) <- de_all$gene
  ranks <- ranks[!is.na(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)
  cat(sprintf("[%s] 排序基因: %d（全基因，未筛选）\n", region, length(ranks)))

  for (gs_name in c("GO_BP", "KEGG")) {
    term2gene <- if (gs_name == "GO_BP") msig_go_bp else msig_kegg
    set.seed(20260801)
    gsea <- tryCatch(GSEA(geneList = ranks, TERM2GENE = term2gene,
                          pvalueCutoff = 0.1, verbose = FALSE),
                     error = function(e) { cat(sprintf("  [%s %s] 失败: %s\n", region, gs_name, conditionMessage(e))); NULL })
    if (is.null(gsea) || nrow(as.data.frame(gsea)) == 0) {
      cat(sprintf("  [%s %s] 无富集\n", region, gs_name))
      next
    }
    tbl <- as.data.frame(gsea)
    fwrite(tbl, file.path(output_dir, paste0("gsea_", region, "_", gs_name, ".csv")))
    sig <- tbl[tbl$pvalue < pv_cut, , drop = FALSE]
    fwrite(sig, file.path(output_dir, paste0("gsea_", region, "_", gs_name, "_filtered.csv")))
    cat(sprintf("  [%s %s] all=%d  filtered(p<%s)=%d\n",
                region, gs_name, nrow(tbl), pv_cut, nrow(sig)))

    # 自定义 gseaplot2 三面板图（top5 合并一图，5 色，pvalue 表格只显示 pvalue）
    if (nrow(sig) > 0) {
      show_ids <- head(sig$ID, top_n)
      gsea_colors <- c("#C8102E", "#2E75B6", "#3DA35D", "#7F3F98", "#F5A623")
      p <- tryCatch({
        gseaplot2_pvalue_only(gsea, geneSetID = show_ids,
                              color = head(gsea_colors, length(show_ids)),
                              base_size = 11, subplots = 1:3, pvalue_table = TRUE,
                              title = paste0(region, " ", gs_name, " (top", top_n, " by p)"))
      }, error = function(e) { cat(sprintf("  [%s %s] 绘图失败: %s\n", region, gs_name, conditionMessage(e))); NULL })
      if (!is.null(p)) {
        ggsave(file.path(output_dir, paste0("gsea_plot_", region, "_", gs_name, ".pdf")),
               p, width = 9, height = 7)
        ggsave(file.path(output_dir, paste0("gsea_plot_", region, "_", gs_name, ".png")),
               p, width = 9, height = 7, dpi = 300)
        cat(sprintf("  写出 GSEA 图（top%d 通路）\n", length(show_ids)))
      }
    }
  }
}

cat("\n===== GSEA =====\n")
for (br in regions) {
  cat("脑区:", br, "\n")
  run_gsea(br)
}

# ============================================================
# 汇总报告（ORA 来自 05a，GSEA 来自本脚本）
# ============================================================
cat("\n===== 汇总报告 =====\n")
sets <- c(paste0("DEG_", c("H","OC","PFC","ST")),
          paste0("Inter_", c("H","OC","PFC","ST")),
          "main_effect", "interaction")
ora_counts <- sapply(sets, function(s) {
  sapply(c("GO_BP","KEGG"), function(x) {
    f <- file.path(ora_dir, paste0("enrich_", s, "_", x, "_filtered.csv"))
    if (file.exists(f)) nrow(fread(f)) else 0
  })
})
ora_counts <- t(ora_counts)
colnames(ora_counts) <- c("GO_BP","KEGG")

gsea_counts <- sapply(regions, function(br) {
  c(GO_BP = if (file.exists(file.path(output_dir, paste0("gsea_", br, "_GO_BP_filtered.csv"))))
      nrow(fread(file.path(output_dir, paste0("gsea_", br, "_GO_BP_filtered.csv")))) else 0,
    KEGG = if (file.exists(file.path(output_dir, paste0("gsea_", br, "_KEGG_filtered.csv"))))
      nrow(fread(file.path(output_dir, paste0("gsea_", br, "_KEGG_filtered.csv")))) else 0)
})
gsea_counts <- t(gsea_counts)

summary_lines <- c(
  "# Step 5 功能注释汇总",
  "",
  paste0("**生成时间**: ", Sys.time()),
  "",
  "## ORA 富集（p<0.05，GO BP + KEGG）",
  "",
  "| 基因集 | GO BP | KEGG |",
  "|--------|-------|------|"
)
for (i in 1:nrow(ora_counts)) {
  summary_lines <- c(summary_lines, sprintf("| %s | %d | %d |",
    rownames(ora_counts)[i], ora_counts[i,1], ora_counts[i,2]))
}
summary_lines <- c(summary_lines,
  "",
  "## GSEA（p<0.05，输入为全基因 log2FC 排序）",
  "",
  "| 脑区 | C5 GO BP | C2 KEGG |",
  "|------|---------|---------|")
for (i in 1:nrow(gsea_counts)) {
  summary_lines <- c(summary_lines, sprintf("| %s | %d | %d |",
    rownames(gsea_counts)[i], gsea_counts[i,1], gsea_counts[i,2]))
}
summary_lines <- c(summary_lines, "", "---", "", "*报告由 05b_gsea.R 自动生成*")
writeLines(summary_lines, file.path("result", "enrichment_summary.md"))
cat("写出 enrichment_summary.md\n")

cat("\n---- 05b GSEA 完成 ----\n")
