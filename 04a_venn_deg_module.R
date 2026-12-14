# ============================================================
# 04a_venn_deg_module.R
# 功能：每脑区 DEG 与该脑区"富集重叠基因数目最多"的 WGCNA 模块的韦恩图
# 输入：02_deg/result/02a/deg_{H,OC,PFC,ST}_filtered.csv（各脑区 DEG）
#       03_wgcna/result/deg_enrichment/enrichment_sig.csv（DEG×模块显著富集）
#       03_wgcna/result/module_assignment.csv（模块基因分配）
# 输出：result/venn_{H,OC,PFC,ST}.pdf + .png（每脑区 2 集合韦恩图）
#       result/intersect_genes_{H,OC,PFC,ST}.csv（每脑区 DEG ∩ 模块基因）
# 方法：每脑区从 enrichment_sig 选 NumGenes 最大的模块；
#       VennDiagram 2 集合（DEG vs 模块基因）
# ============================================================

# ---- 参数 ----
deg_dir <- "/home/h2100/mygl/analysis/02_deg/result/02a"
wgcna_dir <- "/home/h2100/mygl/analysis/03_wgcna/result"
output_dir <- "result"
regions <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/04deg_wgcna")

# ---- 包 ----
library(ggvenn)
library(ggplot2)
options(stringsAsFactors = FALSE)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取 ----
sig <- read.csv(file.path(wgcna_dir, "deg_enrichment/enrichment_sig.csv"), stringsAsFactors = FALSE)
ma <- read.csv(file.path(wgcna_dir, "module_assignment.csv"), stringsAsFactors = FALSE)
sig$region <- sub("DEG__", "", sig$UserDefinedCategories)

# 每脑区选"重叠基因数目最多"的模块（enrichment_sig 中 NumGenes 最大）
best_sig <- sig[order(-sig$NumGenes), ]
best_sig <- best_sig[!duplicated(best_sig$region), ]
cat("===== 每脑区选择的模块（重叠基因数目最多）=====\n")
for (br in regions) {
  b <- best_sig[best_sig$region == br, ]
  cat(sprintf("  %s: %s（重叠 %d 个，校正 p=%.2e）\n", br, b$InputCategories, b$NumGenes, b$CorrectedPvalues))
}

# ---- 逐脑区韦恩图 ----
for (br in regions) {
  cat(sprintf("\n===== %s 脑区 =====\n", br))
  # 该脑区 DEG
  deg <- read.csv(file.path(deg_dir, paste0("deg_", br, "_filtered.csv")), stringsAsFactors = FALSE)
  deg_genes <- unique(deg$gene)
  # 该脑区富集重叠最多的模块基因
  mod <- best_sig$InputCategories[best_sig$region == br]
  mod_genes <- ma$gene[ma$module_color == mod]
  inter <- intersect(deg_genes, mod_genes)
  cat(sprintf("  DEG %d，模块 %s 基因 %d，交集 %d\n", length(deg_genes), mod, length(mod_genes), length(inter)))

  # 保存交集基因（每行一个基因，无 header 无引号，便于 JS/脚本直接按行读取）
  write.table(inter, file.path(output_dir, paste0("intersect_genes_", br, ".csv")),
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  # 韦恩图（ggvenn：PDF 矢量 + PNG 300dpi）
  sets2 <- list(deg_genes, mod_genes)
  names(sets2) <- c(paste0("DEG_", br), paste0("Module_", mod))

  p <- ggvenn(
    sets2,
    fill_color = c("#E64B35", "#00A087"),
    fill_alpha = 0.5,
    stroke_size = 0.8,
    text_size = 5,
    set_name_size = 5,
    show_percentage = FALSE
  ) + ggtitle(paste0(br, ": DEG vs Module ", mod)) +
    theme(plot.title = element_text(hjust = 0.5, size = 16))
  ggsave(file.path(output_dir, paste0("venn_", br, ".pdf")), p, width = 7, height = 6)
  ggsave(file.path(output_dir, paste0("venn_", br, ".png")), p, width = 7, height = 6, dpi = 300)
  cat(sprintf("  写出 venn_%s.pdf / .png\n", br))
}

cat("\n---- 完成 ----\n")
