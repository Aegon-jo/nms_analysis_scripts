# 修复：仅运行 k-means bootstrap 部分
load("result/01c_consensus_results.RData")

input_fpkm <- "data/fpkm_filtered.csv"
log2_fpkm <- log2(read.csv(input_fpkm, row.names=1, check.names=FALSE) + 1)
mad_scores <- apply(log2_fpkm, 1, mad)
top_genes <- order(mad_scores, decreasing = TRUE)[1:3000]

kmeans_stability <- function(data, k, n_iter = 100) {
  n <- ncol(data)
  agreement <- matrix(0, n, n)
  colnames(agreement) <- colnames(data)
  rownames(agreement) <- colnames(data)
  set.seed(20260729)
  for (i in 1:n_iter) {
    boot_genes <- sample(1:nrow(data), replace = TRUE)
    boot_data <- data[boot_genes, ]
    km <- kmeans(t(boot_data), centers = k, nstart = 10, iter.max = 100)
    cluster <- km$cluster
    for (j in 1:n) {
      agreement[j, cluster == cluster[j]] <- agreement[j, cluster == cluster[j]] + 1
    }
  }
  return(agreement / n_iter)
}

kmeans_input <- as.matrix(log2_fpkm[top_genes, ])
kmeans_stability_list <- list()

for (k in 2:6) {
  cat(sprintf("K=%d...\n", k))
  kmeans_stability_list[[k]] <- kmeans_stability(kmeans_input, k, n_iter = 100)
}

kmeans_pac <- data.frame(k = 2:6, stability = NA)
for (k in 2:6) {
  km_mat <- kmeans_stability_list[[k]]
  km_cdf <- ecdf(km_mat[lower.tri(km_mat)])
  kmeans_pac[k - 1, "stability"] <- 1 - (km_cdf(0.6) - km_cdf(0.4))
}

write.csv(kmeans_pac, "result/kmeans_stability_scores.csv", row.names = FALSE)

# Re-save with k-means results
save(ccp_results, pac_scores, nmf_res, cophenetic_scores, 
     kmeans_stability_list, kmeans_pac,
     item_consensus_list, consensus_class,
     file = "result/01c_consensus_results.RData")

cat("k-means bootstrap 完成\n")
print(kmeans_pac)
