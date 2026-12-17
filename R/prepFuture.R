###################
### prepFuture ###
###################

# 2026-07-31

# Sibling to prepPaleo. Loads future species distribution rasters (species-centric),
# adds ensemble mean, downsamples, returns GCM-centric list identical in structure
# to prepPaleo output: each element = one GCM/ensemble stack, all species as layers

prepFuture <- function(scenario = c("ssp245", "ssp585"),
                       dir = "~/nektonAES/data/ensemble model outputs"){
  
  require(raster)
  
  scenario <- match.arg(scenario)
  cat("Loading", scenario, "data...\n")
  
  future_files <- list.files(dir, pattern = scenario, full.names = T)
  cat("Found", length(future_files), "species files\n")
  future_stack <- lapply(future_files, readRDS)
  
  # scrape model names
  gcm_names <- names(future_stack[[1]])
  stopifnot(all(sapply(future_stack, function(x) identical(names(x), gcm_names))))
  
  cat("Adding ensemble mean...\n")
  future_stack_prepped <- lapply(seq_along(future_stack), function(i) {
    sp_stack <- future_stack[[i]]
    ensemble_mean <- calc(sp_stack, fun = mean, na.rm = TRUE)
    sp_stack_with_ensemble <- stack(sp_stack, ensemble_mean)
  })
  
  cat("Reorganizing by GCM...\n")
  n_layers <- nlayers(future_stack_prepped[[1]])
  n_species <- length(future_stack_prepped)
  species_names <- paste0("species", sprintf("%02d", 1:n_species))
  
  gcm_stacks <- lapply(1:n_layers, function(layer_num) {
    layers <- lapply(future_stack_prepped, function(sp_stack) sp_stack[[layer_num]])
    result_stack <- stack(layers)
    names(result_stack) <- species_names
    result_stack
  })
  
  names(gcm_stacks) <- c(gcm_names, "ensemble")
  cat("Complete!", length(gcm_stacks), "stacks (", length(gcm_names), "GCMs + ensemble), each with", n_species, "species\n")
  return(gcm_stacks)
}
# ends