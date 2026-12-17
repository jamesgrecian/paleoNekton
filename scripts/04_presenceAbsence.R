##############################################
### Contemporary presence-absence at 25 km ###
##############################################

# 2026-03-30 first part of threshold communities.R
# 2026-12-17 split into its own script

# Turn the contemporary ensemble predictions into presence or absence for each species
# These are the assemblages that the bioregions are built from

# x_df only holds cells with at least one species present today
# ocean_df lists every ocean cell, so that cells empty today can still be matched
# to a bioregion in the past or future

# The clustering in hc_fastcluster_25km.rds relies on the row order of x_df
# if the thresholds or x_df change then the clustering needs running again

# Inputs
#   ~/nektonAES/data/ensemble model outputs     contemporary ensemble rasters (v2)
#   ~/nektonAES/data/presence_absence_data_10k_with_covariates_2024-06-17.rds   used by raster_threshold
#
# Outputs
#   data/thresholds.rds                         Youden threshold for each species
#   data/x_df_25km.rds                          x, y and presence-absence of 28 species, occupied cells
#   data/ocean_df_25km.rds                      x, y of every ocean cell

# load libraries
library(tidyverse)
library(raster)

# helper function
source("R/raster_threshold.R")

# load contemporary ensemble predictions
files_now <- list.files("~/nektonAES/data/ensemble model outputs", pattern = "ensemble", full.names = TRUE)
files_now <- files_now[grep("v2", files_now)]
stack_now <- lapply(files_now, readRDS) |> stack()
names(stack_now) <- paste0("species", sprintf("%02d", 1:28))

# calculate threshold for each species
thresholds <- map2(files_now, 1:28, raster_threshold) |> unlist()

# create binary raster stack based on species specific thresholding
x <- stack_now > thresholds

# convert to dataframe and remove cells where any species has no prediction
all_df <- x |> rasterToPoints() |> as_tibble()
all_df <- all_df |> drop_na()

# every ocean cell
ocean_df <- all_df |> dplyr::select(x, y)

# only the cells with at least one species present
x_df <- all_df |> filter(rowSums(across(c(3:30))) != 0)

nrow(ocean_df) # 141,637
nrow(x_df)     # 116,341

# check against the saved versions before writing over them, both should be TRUE
all.equal(thresholds, readRDS("data/thresholds.rds"))
all.equal(x_df, readRDS("data/x_df_25km.rds"))

saveRDS(thresholds, "data/thresholds.rds")
saveRDS(x_df, "data/x_df_25km.rds")
saveRDS(ocean_df, "data/ocean_df_25km.rds")

# ends