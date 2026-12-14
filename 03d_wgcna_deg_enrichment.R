# ============================================================
# 03d_wgcna_deg_enrichment.R
# 功能：Step 3 各脑区 DEG × WGCNA 模块 Fisher 富集（ORA）
# 输入：result/module_assignment.csv（WGCNA 模块分配，03a 产出）
#       02_deg/result/02a/deg_{H,OC,PFC,ST}_filtered.csv（各脑区 DEG）
# 输出：result/deg_enrichment/enrichment_all.csv（全部比较 p 值表）
#       result/deg_enrichment/enrichment_sig.csv（显著富集 + 重叠基因）
#       result/deg_enrichment/deg_input_{H,OC,PFC,ST}.txt（DEG 输入文件）
# 方法：WGCNA::userListEnrichment（超几何/Fisher 精确检验，alternative="greater"，
#       Bonferroni 校正，omitCategories="grey"）；背景 = 全基因（geneR）
# ============================================================

# ---- 参数 ----
module_file <- "result/module_assignment.csv"
deg_dir <- "/home/h2100/mygl/analysis/02_deg/result/02a"
output_dir <- "result/deg_enrichment"
regions <- c("H", "OC", "PFC", "ST")
set.seed(20260801)

# ---- 工作目录 ----
setwd("/home/h2100/mygl/analysis/03_wgcna")

# ---- 包 ----
library(WGCNA)
options(stringsAsFactors = FALSE)

# ---- 目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 输入准备：geneR/labelR = 全基因/模块颜色（背景 = 全基因）----
cat("读取模块分配...\n")
ma <- read.csv(module_file, stringsAsFactors = FALSE)
geneR <- ma$gene
labelR <- ma$module_color
cat(sprintf("背景基因数: %d，模块类别数: %d\n", length(unique(geneR)), length(unique(labelR))))

# ---- 写各脑区 DEG 输入文件（userListEnrichment txt 格式：第一行类别名 + 基因）----
cat("写 DEG 输入文件...\n")
fnIn <- character(length(regions))
for (i in seq_along(regions)) {
  br <- regions[i]
  deg <- read.csv(file.path(deg_dir, paste0("deg_", br, "_filtered.csv")), stringsAsFactors = FALSE)
  f <- file.path(output_dir, paste0("deg_input_", br, ".txt"))
  writeLines(c("DEG", unique(deg$gene)), f)   # 第一行类别名 "DEG"，后面每行一个基因
  fnIn[i] <- f
  cat(sprintf("  %s: %d DEG -> %s\n", br, length(unique(deg$gene)), f))
}

# ---- 运行官方富集（超几何/Fisher，alternative="greater"，Bonferroni 校正）----
cat("\n运行 userListEnrichment...\n")
res <- userListEnrichment(
  geneR = geneR,
  labelR = labelR,
  fnIn = fnIn,
  catNmIn = regions,
  nameOut = NULL,
  omitCategories = "grey",
  outputCorrectedPvalues = TRUE,
  outputGenes = TRUE
)

# ---- 保存全部比较表 ----
all_df <- res$pValues
all_df <- all_df[order(all_df$Pvalues), ]
write.csv(all_df, file.path(output_dir, "enrichment_all.csv"), row.names = FALSE)
cat(sprintf("写出 enrichment_all.csv（%d 个比较）\n", nrow(all_df)))

# ---- 保存显著富集（含重叠基因）----
sig_df <- res$sigOverlaps
if (!is.null(sig_df) && nrow(sig_df) > 0) {
  write.csv(sig_df, file.path(output_dir, "enrichment_sig.csv"), row.names = FALSE)
  cat(sprintf("写出 enrichment_sig.csv（%d 个显著富集，Bonferroni 校正后 p<0.05）\n", nrow(sig_df)))
  cat("\n===== 显著富集（Bonferroni 校正后 p<0.05）=====\n")
  print(sig_df)
} else {
  cat("无显著富集（Bonferroni 校正后 p<0.05）\n")
}

# ---- 每脑区显著富集模块汇总 ----
cat("\n===== 每脑区显著富集模块 =====\n")
if (!is.null(sig_df) && nrow(sig_df) > 0) {
  for (br in regions) {
    sub <- sig_df[grepl(paste0("__", br, "$"), sig_df$UserDefinedCategories), ]
    if (nrow(sub) > 0) {
      cat(sprintf("  %s: %d 个模块（%s）\n", br, nrow(sub),
          paste(sub$InputCategories, collapse = ", ")))
    } else {
      cat(sprintf("  %s: 无\n", br))
    }
  }
}

# ---- 保存结果对象 ----
save(res, all_df, sig_df, file = file.path(output_dir, "03d_enrichment_result.RData"))

cat("\n---- 完成 ----\n")
