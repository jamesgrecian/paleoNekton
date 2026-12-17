##########################################################
### Find optimal threshold for paleo analogue matching ###
##########################################################

# 2026-05-25

# When comparing contemporary micronekton clusters with paleo analogues we need
# a threshold value to split Bray Curtis dissimilarity as either matched to a 
# contemporary cluster, or assigned as a novel assemblage.
#
# Following Christine's code, use the ROC method from Gavin et al. (2003)
# implemented in analogue::roc(), with k = min(table(group)) — i.e. the size
# of the smallest bioregion — as the roc_k parameter. This identifies the
# Bray-Curtis value that optimally separates within-bioregion pair
# dissimilarities from between-bioregion pair dissimilarities.

# At 25 km resolution analogue::roc fails as it needs the full pairwise
# dissimilarity matrix. Instead recomputes Bray-Curtis on a small stratified
# sample (i.e. 500 cells from each of k = 14 clusters). Then use ROC to compare the
# within group differences from the without group differences. This can be 
# bootstrapped too

# At 25 km resolution (116,341 cells) the full pairwise pipeline blocks at two
# separate points:
# (1) analogue::distance and base hclust both fail at R's .C long-vector limit
# (~65k cells); the upstream bc/hc objects were produced via parallelDist::parDist 
# + fastcluster::hclust to circumvent this.
# (2) analogue::roc requires the full pairwise dissimilarity matrix in memory
# plus substantial working memory, which exceeds reasonable RAM budgets even on
# cloud instances. Christine's k = min(table(group)) on the full data would use
# roc_k > 2,500 and is infeasible/
#
# Instead use stratified subsampling of x cells per bioregion and verify threshold
# stability across a range of x values.
#
# Tested across x = 50 through to x = 1000 all results identical.
#
# Operational threshold is the same: 0.6470588
#

# load libraries
library(parallelDist)
library(analogue)
library(cluster)
library(tictoc)

# load 25 km resolution species dataset
x_df <- readRDS("data/x_df_25km.rds")

# load cloud computed hierarchical cluster tree
hc   <- readRDS("data/hc_fastcluster_25km.rds")

# cut tree to 14 clusters following bootstrap k-selection analysis
clusters_full <- cutree(hc, k = 14)

# identify which cells are indexed by which cluster
cluster_indices <- split(seq_along(clusters_full), clusters_full)

# some different sample sizes for comparison
x <- c(50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 800, 1000)

for (i in seq_along(x)) {
  
  x_i <- x[i]
  print(x_i)
  
  # stratified sample of x_i cells per bioregion
  sample_idx <- unlist(lapply(cluster_indices, function(idx) {
    sample(idx, min(x_i, length(idx)))
  }))
  sub_data <- x_df[sample_idx, 3:30]
  sub_clusters <- clusters_full[sample_idx]
  
  # sum all presences in the subsample — should differ each iteration,
  # confirming the random sampling is genuinely stochastic
  print(sum(rowSums(sub_data)))
  
  bc_sub <- analogue::distance(sub_data,
                               method = "bray",
                               fast = TRUE,
                               dist = TRUE)
  roc_sub <- analogue::roc(as.matrix(bc_sub),
                           groups = sub_clusters,
                           k = min(table(sub_clusters)))
  print(roc_sub$roc$Combined$optimal)
}

# save the operational threshold for downstream paleo matching pipeline
saveRDS(0.6470588, "data/operational_threshold_25km.rds")

# ends
