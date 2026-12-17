#################################################
### Predict species distributions in the past ###
#################################################

# 2024-11-27 LGM
# 2026-01-27 mid Holocene
# 2026-12-17 combined into one script

# There are 28 species
# There are 5 GCMs for the LGM and 10 GCMs for the mid Holocene
# Each ensemble model is 4 models x 10 folds
# (4 x 10) x 15 = 600 surfaces per species...
# the individual folds and individual SDM models are not stored

# Files that already exist are skipped, so the script can be stopped and restarted
# If the climate layers change, move the old paleo_raster files out of data/ first

# Inputs
#   data/covariate_stack_lgm_[GCM].rds          from 01_processClimate.R
#   data/covariate_stack_midHolo_[GCM].rds      from 01_processClimate.R
#   ~/nektonAES/data/folds_weights_v2.rds       cross-validation folds
#   ~/nektonAES/data/ensemble model outputs     fitted models (model_df_[species]_v2.rds)
#
# Outputs
#   data/paleo_raster_[species]_lgm.rds         one layer per GCM
#   data/paleo_raster_[species]_midHolo.rds     one layer per GCM

# load libraries
library(tidyverse)
library(raster)
library(tidymodels)
library(sf)
sf::sf_use_s2(FALSE)
library(spatialsample)
library(DALEXtra)
library(xgboost)
packageVersion("xgboost") # needs to be 1.7.7.1

# Mikes hack function
quantile.hardhat_importance_weights <- \(x, ...) rep(NA, length(x))

# helper function
source("R/predictPast.R")

lgm_models <- c("AWI-ESM-1-1-LR", "CESM2-FV2", "CESM2-WACCM-FV2", "MIROC-ES2L", "MPI-ESM1-2-LR")
midHolo_models <- c("ACCESS-ESM1-5", "CESM2", "EC-Earth3-LR", "FGOALS-f3-L", "FGOALS-g3",
                    "GISS-E2-1-G", "MIROC-ES2L", "MPI-ESM1-2-LR", "MRI-ESM2-0", "NESM3")

# load folds data
folds_all <- readRDS("~/nektonAES/data/folds_weights_v2.rds")

# generate a prediction stack for each species in each period
for(i in 1:28){
  
  species <- sprintf("%02d", i)
  lgm_out <- paste0("data/paleo_raster_", species, "_lgm.rds")
  midHolo_out <- paste0("data/paleo_raster_", species, "_midHolo.rds")
  
  if(file.exists(lgm_out) & file.exists(midHolo_out)) next
  cat(paste0("\n\nspecies ", species))
  model_df <- readRDS(paste0("~/nektonAES/data/ensemble model outputs/model_df_", species, "_v2.rds"))
  
  if(!file.exists(lgm_out)) predictPast(model_df, folds_all[[i]], "lgm", lgm_models, lgm_out)
  if(!file.exists(midHolo_out)) predictPast(model_df, folds_all[[i]], "midHolo", midHolo_models, midHolo_out)
}

# ends