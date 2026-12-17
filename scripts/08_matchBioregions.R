#######################################################
### Match past and future assemblages to bioregions ###
#######################################################

# 2026-01-30
# 2026-05-26 edit to run on 25 km resolution data
# 2026-07-31 add SSP2-4.5 and SSP5-8.5
# 2026-12-17 match all ocean cells, matching and plotting split into separate scripts

# For the LGM, mid Holocene and both future scenarios, turn the predictions from
# each GCM into presence or absence and match each cell to the most similar of the
# 14 contemporary bioregions

# Cells that are empty today are now included, so bioregions can move into them
# 0 = novel community, 15 = no species present, NA = no prediction

# Inputs
#   data/thresholds.rds                         from 04_presenceAbsence.R
#   data/x_df_25km.rds                          from 04_presenceAbsence.R
#   data/ocean_df_25km.rds                      from 04_presenceAbsence.R
#   data/hc_fastcluster_25km.rds                from 05_clusterBioregions.R
#   data/operational_threshold_25km.rds         from 07_matchingThreshold.R
#   data/paleo_raster_[species]_[period].rds    from 03_predictPast.R
#   ~/nektonAES/data/ensemble model outputs     future predictions
#
# Outputs, each is a list with one dataframe per GCM plus the ensemble
#   data/lgm_bioregions.rds
#   data/midHolo_bioregions.rds
#   data/ssp245_bioregions.rds
#   data/ssp585_bioregions.rds
#   data/contemporary_bioregions.rds            a single dataframe

# load libraries
library(tidyverse)
library(raster)

# helper functions
source("R/prepPaleo.R")
source("R/prepFuture.R")
source("R/matchBioregions.R")

# load contemporary data
thresholds <- readRDS("data/thresholds.rds")
x_df <- readRDS("data/x_df_25km.rds")
ocean_df <- readRDS("data/ocean_df_25km.rds")
hc <- readRDS("data/hc_fastcluster_25km.rds")
optimal <- readRDS("data/operational_threshold_25km.rds")

# append the 14 bioregions to the contemporary data
x_df <- x_df |> mutate(cluster = cutree(hc, k = 14))

# contemporary bioregion of every ocean cell
contemporary <- ocean_df |>
  left_join(x_df, by = c("x", "y")) |>
  rename(bioregion = cluster) |>
  mutate(bioregion = replace_na(bioregion, 15),
         across(starts_with("species"), ~replace_na(., 0)))
saveRDS(contemporary, "data/contemporary_bioregions.rds")

# threshold and match each GCM in turn
match_all <- function(stacks){
  lapply(stacks, function(x) matchBioregions(x >= thresholds, ocean_df, x_df, optimal))
}

prepPaleo("lgm", dir = "data/", aggregate_factor = 1) |> match_all() |> saveRDS("data/lgm_bioregions.rds")
prepPaleo("midHolo", dir = "data/", aggregate_factor = 1) |> match_all() |> saveRDS("data/midHolo_bioregions.rds")
prepFuture("ssp245") |> match_all() |> saveRDS("data/ssp245_bioregions.rds")
prepFuture("ssp585") |> match_all() |> saveRDS("data/ssp585_bioregions.rds")


# compare tidy script with previous outputs - is it an exact match
compare <- function(period){
  old <- readRDS(paste0("data/", period, "_analogue_results.rds"))
  new <- readRDS(paste0("data/", period, "_bioregions.rds"))
  map_dfr(names(old), function(i){
    both <- inner_join(old[[i]] |> dplyr::select(x, y, predicted_cluster),
                       new[[i]] |> dplyr::select(x, y, bioregion), by = c("x", "y"))
    tibble(period = period, gcm = i, old_cells = nrow(old[[i]]), matched = nrow(both),
           same = sum(both$predicted_cluster == both$bioregion))
  })
}

map_dfr(c("lgm", "midHolo", "ssp245", "ssp585"), compare) |> print(n = 35)

# ends