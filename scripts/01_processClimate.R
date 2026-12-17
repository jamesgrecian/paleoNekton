############################################
### Process past climate data from Rahul ###
############################################

# 2024-11-27 LGM
# 2026-01-27 mid Holocene
# 2026-12-17 combined into one script

# Rahul supplied the PMIP4 outputs with the change factor already applied
# Here each GCM is averaged over October to March, put on the contemporary grid
# and saved as a stack of the same eight covariates used to fit the models

# Inputs
#   data/LGM covariates                         5 GCMs
#   data/midHolocene covariates                 10 GCMs
#   ~/nektonAES/data/covariate_stack.rds        contemporary covariates
#
# Outputs
#   data/covariate_stack_lgm_[GCM].rds
#   data/covariate_stack_midHolo_[GCM].rds

# load libraries
library(tidyverse)
library(raster)
library(ncdf4)

# custom helper function
source("R/processPaleo.R")

# NorESM2-LM is also in the mid Holocene folder but has no mld or sos so is not used
lgm_models <- c("AWI-ESM-1-1-LR", "CESM2-FV2", "CESM2-WACCM-FV2", "MIROC-ES2L", "MPI-ESM1-2-LR")
midHolo_models <- c("ACCESS-ESM1-5", "CESM2", "EC-Earth3-LR", "FGOALS-f3-L", "FGOALS-g3",
                    "GISS-E2-1-G", "MIROC-ES2L", "MPI-ESM1-2-LR", "MRI-ESM2-0", "NESM3")

# process files for each GCM in turn
for(i in lgm_models){
  covs <- processPaleo(model = i, period = "lgm")
  saveRDS(covs, paste0("data/covariate_stack_lgm_", i, ".rds"))
}

for(i in midHolo_models){
  covs <- processPaleo(model = i, period = "midHolo")
  saveRDS(covs, paste0("data/covariate_stack_midHolo_", i, ".rds"))
}

# ends