#######################################
### Match assemblages to bioregions ###
#######################################

# 2026-12-17

# Given a binary raster stack of species (one GCM, or the ensemble)
# assign every ocean cell to its most similar contemporary bioregion

# Same method as match_paleo_xy and paleoDissimilarity
#  - Bray-Curtis dissimilarity between the cell and all contemporary cells
#  - take the closest contemporary cells, if below the ROC threshold
#  - where several are equally close use the most common bioregion among them
#  - if nothing is below the threshold then it is a novel community

# Two differences
#  - many cells share exactly the same species, so each unique assemblage is only
#    matched once and the answer is then passed back to every cell that has it.
#    This takes seconds rather than hours
#  - every ocean cell is kept, not only those that are occupied today

# Bioregion in the output
#   1-14  contemporary bioregion
#   0     novel community
#   15    no species present
#   NA    no prediction for this cell

matchBioregions <- function(binary_stack, ocean_df, x_df, threshold){
  
  species <- names(x_df)[3:30]
  names(binary_stack) <- species
  
  # pull out the species in every ocean cell
  out <- raster::extract(binary_stack, as.matrix(ocean_df[, c("x", "y")]))
  no_prediction <- rowSums(!is.na(out)) == 0
  out[is.na(out)] <- 0 # treat as absent if only some species are missing
  
  # give each unique assemblage an id and keep only one copy
  id_past <- apply(out, 1, paste, collapse = "")
  past <- out[!duplicated(id_past), ]
  id_now <- apply(x_df[, species], 1, paste, collapse = "")
  now <- as.matrix(x_df[!duplicated(id_now), species])
  
  # number of contemporary cells in each bioregion for each unique assemblage
  # so that ties are settled by cells not by assemblages
  n_cells <- unclass(table(factor(id_now, levels = unique(id_now)), factor(x_df$cluster, levels = 1:14)))
  
  # Bray-Curtis for presence-absence = species not shared / total species in both
  shared <- past %*% t(now)
  total <- outer(rowSums(past), rowSums(now), "+")
  dissimilarity <- (total - 2 * shared) / total
  
  min_dissimilarity <- apply(dissimilarity, 1, min)
  bioregion <- sapply(1:nrow(past), function(i){
    closest <- dissimilarity[i, ] == min_dissimilarity[i]
    which.max(colSums(n_cells[closest, , drop = FALSE]))
  })
  bioregion[min_dissimilarity >= threshold] <- 0
  
  # no species present is not a novel community
  empty <- rowSums(past) == 0
  bioregion[empty] <- 15
  min_dissimilarity[empty] <- NA
  
  # pass back to every cell
  i <- match(id_past, unique(id_past))
  out <- cbind(ocean_df[, c("x", "y")], out) |> as_tibble()
  out <- out |> mutate(bioregion = unname(bioregion[i]), min_dissimilarity = min_dissimilarity[i])
  out[no_prediction, -(1:2)] <- NA
  
  return(out)
}

# ends