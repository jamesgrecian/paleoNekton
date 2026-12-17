#################
### prepPaleo ###
#################

# 2026-02-02

# Load paleo species distribution rasters (species-centric)
# Calculate ensemble mean
# downsample to coarser resolution

# Returns GCM-centric list:
# each element = one GCM/ensemble stack containing all species as layers

prepPaleo <- function(period = c("lgm", "midHolo"),
                      dir = "data/",
                      aggregate_factor = 4){
  
  require(raster)
  
  # load either lgm data or mid Holocene data
  period <- match.arg(period)
  
  cat("Loading", period, "data...\n")
  
  # load in modelled distributions species in past climates
  paleo_files <- list.files(dir,
                            pattern = paste0("paleo_raster_.*", period),
                            full.names = T)
  
  cat("Found", length(paleo_files), "species files\n")
  paleo_stack <- lapply(paleo_files, readRDS) 
  
  # scrape model names
  gcm_names <- names(paleo_stack[[1]])
  
  # 2. Add ensemble mean and downsample each species
  cat("Adding ensemble mean and downsampling...\n")
  paleo_stack_prepped <- lapply(seq_along(paleo_stack), function(i) {
    
    sp_stack <- paleo_stack[[i]]
    
    # Calculate ensemble mean
    ensemble_mean <- calc(sp_stack, fun = mean, na.rm = TRUE)
    
    # Add ensemble to stack
    sp_stack_with_ensemble <- stack(sp_stack, ensemble_mean)
    
    # Downsample to 100km
    aggregate(sp_stack_with_ensemble, 
              fact = aggregate_factor, 
              fun = mean, 
              na.rm = TRUE)
  })
  
  # 3. Reorganize from species-centric to GCM-centric
  cat("Reorganizing by GCM...\n")
  n_layers <- nlayers(paleo_stack_prepped[[1]])
  n_species <- length(paleo_stack_prepped)
  
  # Hard-coded species names for 28 species
  species_names <- paste0("species", sprintf("%02d", 1:n_species))
  
  gcm_stacks <- lapply(1:n_layers, function(layer_num) {
    layers <- lapply(paleo_stack_prepped, function(sp_stack) {
      sp_stack[[layer_num]]
    })
    result_stack <- stack(layers)
    names(result_stack) <- species_names  # Match contemporary naming
    return(result_stack)
  })
  
  # Use actual GCM names plus ensemble
  names(gcm_stacks) <- c(gcm_names, "ensemble")
  
  cat("Complete!", length(gcm_stacks), "stacks (", length(gcm_names), 
      "GCMs + ensemble), each with", n_species, "species\n")
  
  return(gcm_stacks)
}

