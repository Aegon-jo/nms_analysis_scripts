# ============================================================
# 01a_extract_data.R (v2)
# 功能：从 expression.xls 提取 read counts 和 FPKM，构建样本元数据表
#      行名使用 gene symbol；无 symbol 基因丢弃；重复 symbol 保留平均counts最高者；
#      不做 FPKM 低表达过滤（全基因保留）
# 输入：/home/h2100/mygl/4_expression/4.1_expression/expression.xls
# 输出：data/raw_counts.csv, data/fpkm_expr.csv, data/pdata.csv,
#      data/gene_annotation.csv, data/gene_dedup_records.csv
# ============================================================

# ---- 参数设置 ----
input_file <- "/home/h2100/mygl/4_expression/4.1_expression/expression.xls"
output_dir <- "data"
set.seed(20260729)

# ---- 设置工作目录 ----
setwd("/home/h2100/mygl/analysis/01_qc")

# ---- 加载包 ----
library(data.table)

# ---- 创建输出目录 ----
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读取数据 ----
cat("读取 expression.xls ...\n")
expr <- fread(input_file, header = TRUE, sep = "\t", check.names = FALSE, data.table = FALSE)

cat(sprintf("原始数据维度: %d 基因 x %d 列\n", nrow(expr), ncol(expr)))

# ---- 识别 read count 和 FPKM 列 ----
all_cols <- colnames(expr)
count_cols <- grep(":read count$", all_cols, value = TRUE)
fpkm_cols <- grep(":fpkm$", all_cols, value = TRUE)

cat(sprintf("检测到 %d 个样本的 read counts, %d 个样本的 FPKM\n", length(count_cols), length(fpkm_cols)))

# 提取样本 ID（去掉后缀）
sample_ids <- gsub(":read count$", "", count_cols)
stopifnot(all(sample_ids == gsub(":fpkm$", "", fpkm_cols)))

# ---- 提取表达矩阵（含注释列）----
counts_mat <- as.matrix(expr[, count_cols])
colnames(counts_mat) <- sample_ids
rownames(counts_mat) <- expr$Gene_ID

fpkm_mat <- as.matrix(expr[, fpkm_cols])
colnames(fpkm_mat) <- sample_ids
rownames(fpkm_mat) <- expr$Gene_ID

# 基因注释表（Gene_ID, Symbol=Name, Entrez, Description）
gene_annot <- data.frame(
  Gene_ID    = expr$Gene_ID,
  Symbol     = expr$Name,
  Entrez_id  = expr$Entrez_geneID,
  Description = expr$Description,
  stringsAsFactors = FALSE
)

cat(sprintf("原始基因数: %d\n", nrow(gene_annot)))

# ---- 步骤1：丢弃无 symbol 的基因 ----
no_sym <- gene_annot$Symbol == "-"
cat(sprintf("丢弃无symbol基因: %d\n", sum(no_sym)))

gene_annot <- gene_annot[!no_sym, ]
counts_mat <- counts_mat[!no_sym, ]
fpkm_mat   <- fpkm_mat[!no_sym, ]
cat(sprintf("丢弃后基因数: %d\n", nrow(gene_annot)))

# ---- 步骤2：重复 symbol 去重（保留平均 counts 最高者）----
mean_counts <- rowMeans(counts_mat)

# 找出重复 symbol
dup_syms <- names(table(gene_annot$Symbol))[table(gene_annot$Symbol) > 1]
cat(sprintf("重复symbol个数: %d（涉及 %d 个基因）\n",
    length(dup_syms), sum(gene_annot$Symbol %in% dup_syms)))

# 对每个重复 symbol，保留平均 counts 最高的 Ensembl 基因
keep_idx <- !(gene_annot$Symbol %in% dup_syms)  # 先默认保留唯一 symbol
dedup_records <- list()

for (sym in dup_syms) {
  idx <- which(gene_annot$Symbol == sym)
  # 平均 counts 最高的那个保留
  best <- idx[which.max(mean_counts[idx])]
  merged <- setdiff(idx, best)
  
  keep_idx[best] <- TRUE
  keep_idx[merged] <- FALSE
  
  dedup_records[[sym]] <- data.frame(
    Symbol          = sym,
    keep_Gene_ID    = gene_annot$Gene_ID[best],
    keep_Entrez     = gene_annot$Entrez_id[best],
    merged_Gene_ID  = paste(gene_annot$Gene_ID[merged], collapse = ";"),
    merged_Entrez   = paste(gene_annot$Entrez_id[merged], collapse = ";"),
    stringsAsFactors = FALSE
  )
}

dedup_df <- if(length(dedup_records) > 0) do.call(rbind, dedup_records) else data.frame()
cat(sprintf("去重后保留: %d / %d\n", sum(keep_idx), length(keep_idx)))

# 应用去重
gene_annot <- gene_annot[keep_idx, ]
counts_mat <- counts_mat[keep_idx, ]
fpkm_mat   <- fpkm_mat[keep_idx, ]

# ---- 步骤3：行名改为 symbol 并排序 ----
rownames(counts_mat) <- gene_annot$Symbol
rownames(fpkm_mat)   <- gene_annot$Symbol

ord <- order(gene_annot$Symbol)
gene_annot <- gene_annot[ord, ]
counts_mat <- counts_mat[ord, ]
fpkm_mat   <- fpkm_mat[ord, ]

# 校验行名唯一
stopifnot(!anyDuplicated(rownames(counts_mat)))
cat(sprintf("最终基因数: %d（行名唯一性校验通过）\n", nrow(counts_mat)))

# ---- 输出表达矩阵 ----
raw_counts_out <- data.frame(Symbol = rownames(counts_mat), counts_mat, check.names = FALSE, stringsAsFactors = FALSE)
fwrite(raw_counts_out, file.path(output_dir, "raw_counts.csv"))
cat(sprintf("写出 raw_counts.csv: %d x %d\n", nrow(raw_counts_out), ncol(raw_counts_out)))

fpkm_out <- data.frame(Symbol = rownames(fpkm_mat), fpkm_mat, check.names = FALSE, stringsAsFactors = FALSE)
fwrite(fpkm_out, file.path(output_dir, "fpkm_expr.csv"))
cat(sprintf("写出 fpkm_expr.csv: %d x %d\n", nrow(fpkm_out), ncol(fpkm_out)))

# ---- 输出基因注释表 ----
fwrite(gene_annot, file.path(output_dir, "gene_annotation.csv"))
cat(sprintf("写出 gene_annotation.csv: %d x %d\n", nrow(gene_annot), ncol(gene_annot)))

# ---- 输出去重记录 ----
if(nrow(dedup_df) > 0) {
  fwrite(dedup_df, file.path(output_dir, "gene_dedup_records.csv"))
  cat(sprintf("写出 gene_dedup_records.csv: %d 条去重记录\n", nrow(dedup_df)))
}

# ---- 构建样本元数据 ----
# 样本命名规则: {C|M}_{动物编号}R{脑区}
# C=CON, M=NMS
# RH=海马(H), ROC=枕叶皮层(OC), RFC=前额叶皮层(PFC), RST=纹状体(ST)

parse_sample_id <- function(sid) {
  group_code <- substr(sid, 1, 1)
  group <- ifelse(group_code == "C", "CON", "NMS")
  
  # 提取动物编号: C_1_RFC -> 1
  parts <- strsplit(sid, "_")[[1]]
  animal <- parts[2]
  
  # 脑区
  br_code <- sub("^[A-Z]_[0-9]+", "", sid)  # _RFC, _RST, _RH, _ROC
  br_code <- sub("^_", "", br_code)  # RFC, RST, RH, ROC
  
  region_map <- c("RH" = "H", "ROC" = "OC", "RFC" = "PFC", "RST" = "ST")
  brain_region <- region_map[br_code]
  
  data.frame(
    sample_id = sid,
    group = group,
    animal_id = paste0(group_code, "_", animal),
    animal_number = animal,
    brain_region = brain_region,
    region_code = br_code,
    stringsAsFactors = FALSE
  )
}

pdata <- do.call(rbind, lapply(sample_ids, parse_sample_id))
rownames(pdata) <- NULL

cat("\n样本元数据表:\n")
print(table(pdata$group, pdata$brain_region))

fwrite(pdata, file.path(output_dir, "pdata.csv"))
cat(sprintf("写出 pdata.csv: %d x %d\n", nrow(pdata), ncol(pdata)))

# ---- 完成 ----
cat("\n---- 完成 ----\n")
cat(sprintf("输出文件:\n"))
cat(sprintf("  %s/raw_counts.csv: %d x %d\n", output_dir, nrow(raw_counts_out), ncol(raw_counts_out)))
cat(sprintf("  %s/fpkm_expr.csv: %d x %d\n", output_dir, nrow(fpkm_out), ncol(fpkm_out)))
cat(sprintf("  %s/gene_annotation.csv: %d x %d\n", output_dir, nrow(gene_annot), ncol(gene_annot)))
if(nrow(dedup_df) > 0) cat(sprintf("  %s/gene_dedup_records.csv: %d 条\n", output_dir, nrow(dedup_df)))
cat(sprintf("  %s/pdata.csv: %d x %d\n", output_dir, nrow(pdata), ncol(pdata)))

sessionInfo()
