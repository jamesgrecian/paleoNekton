#########################################
### Check the past climate covariates ###
#########################################

# 2026-12-17

# Before predicting into the past, check that the covariates are comparable with
# those used to fit the models

# 1. How far is each covariate from today? The mid Holocene was close to today's
#    climate so a large shift common to every GCM suggests a difference in how the
#    layer was calculated. A shift that is the same in every cell (low sd) suggests
#    a difference in reference level.
# 2. MESS maps. Where are the past covariates outside the range of the training data
#    and which covariate is responsible?
# 3. Maps of the change in mixed layer depth

# Percentages are of grid cells not area, so they lean towards the north of the grid

# Inputs
#   data/covariate_stack_lgm_[GCM].rds          from 01_processClimate.R
#   data/covariate_stack_midHolo_[GCM].rds      from 01_processClimate.R
#   ~/nektonAES/data/covariate_stack.rds        contemporary covariates
#   ~/nektonAES/data/presence_absence_data_10k_with_covariates_2024-06-17.rds   training data
#
# Outputs
#   data/mess_results.rds                       MESS value and limiting covariate for each GCM
#   outputs/covariate_shift.csv                 past minus today for each covariate and GCM
#   outputs/mess_summary.csv                    percent of cells outside the training data
#   figures/mess_maps.jpeg
#   figures/mld_change_maps.jpeg

# load libraries
library(tidyverse)
library(raster)
library(sf)
sf::sf_use_s2(FALSE)
library(dismo)

# helper function
source("R/polar_mask.R")

dir.create("outputs", showWarnings = FALSE)

covs <- c("sst", "sst_grad", "sal", "ssh", "ssh_grad", "mld", "sic", "bat")
lgm_models <- c("AWI-ESM-1-1-LR", "CESM2-FV2", "CESM2-WACCM-FV2", "MIROC-ES2L", "MPI-ESM1-2-LR")
midHolo_models <- c("ACCESS-ESM1-5", "CESM2", "EC-Earth3-LR", "FGOALS-f3-L", "FGOALS-g3",
                    "GISS-E2-1-G", "MIROC-ES2L", "MPI-ESM1-2-LR", "MRI-ESM2-0", "NESM3")

# load the past covariates as a named list
past <- c(paste0("data/covariate_stack_lgm_", lgm_models, ".rds"),
          paste0("data/covariate_stack_midHolo_", midHolo_models, ".rds"))
past <- lapply(past, readRDS)
names(past) <- c(paste("LGM", lgm_models), paste("mid Holocene", midHolo_models))

# contemporary covariates and the data used to fit the models
now <- readRDS("~/nektonAES/data/covariate_stack.rds")
reference <- readRDS("~/nektonAES/data/presence_absence_data_10k_with_covariates_2024-06-17.rds")
reference <- reference |> dplyr::select(all_of(covs)) |> distinct() |> as.data.frame()


### 1. How far is each covariate from today? ###

covariate_shift <- imap_dfr(past, function(x, gcm){
  map_dfr(covs, function(i){
    today <- values(now[[i]])
    change <- values(x[[i]]) - today
    tibble(gcm = gcm, covariate = i,
           today = median(today, na.rm = T),
           median_change = median(change, na.rm = T),
           sd_change = sd(change, na.rm = T))
  })
})
write_csv(covariate_shift, "outputs/covariate_shift.csv")

covariate_shift |> filter(covariate == "mld") |> print(n = 15)
covariate_shift |> filter(covariate == "ssh") |> print(n = 15)


### 2. MESS ###

# full = TRUE gives the similarity for each covariate, then the lowest of these in the last layer
# negative values are outside the range of the training data for at least one covariate
# limiting is the covariate with the lowest similarity, numbered in the order of covs
mess_results <- lapply(past, function(x){
  x <- subset(x, covs)
  m <- suppressWarnings(dismo::mess(x, reference, full = TRUE)) # warns for every land cell
  m <- mask(m, sum(x)) # mess returns Inf on land so mask it out
  out <- stack(m[[nlayers(m)]], which.min(m[[1:length(covs)]]))
  names(out) <- c("mess", "limiting")
  return(out)
})
saveRDS(mess_results, "data/mess_results.rds")

mess_df <- imap_dfr(mess_results, ~ .x |> rasterToPoints() |> as_tibble() |> mutate(gcm = .y))
mess_df <- mess_df |>
  mutate(gcm = factor(gcm, levels = names(past)),
         limiting = factor(covs[limiting], levels = covs))

# percent of cells outside the training data, by the covariate responsible
mess_summary <- mess_df |>
  group_by(gcm) |>
  mutate(total = n()) |>
  filter(mess < 0) |>
  group_by(gcm, limiting) |>
  summarise(percent = 100 * n() / first(total), .groups = "drop") |>
  pivot_wider(names_from = limiting, values_from = percent, values_fill = 0) |>
  mutate(outside = rowSums(across(where(is.numeric))))
write_csv(mess_summary, "outputs/mess_summary.csv")
mess_summary |> mutate(across(where(is.numeric), ~ round(.x, 1))) |> print(n = 15, width = Inf)


### Map furniture ###

prj <- "+proj=stere +lat_0=-90 +lat_ts=-70 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
polar_buffer <- polar_mask(radius_size = 5750000)
world_shp <- rnaturalearth::ne_countries(scale = 50, returnclass = "sf")
CP <- sf::st_bbox(c(xmin = -180, xmax = 180, ymin = -90, ymax = 0), crs = 4326) |> sf::st_as_sfc()
world_shp <- world_shp |> sf::st_crop(CP) |> sf::st_transform(prj) |> st_union()
world_shp <- world_shp |> st_intersection(polar_buffer$buffer) # remove line artifact

polar_map <- list(
  theme_void(base_size = 9),
  geom_sf(aes(), data = world_shp, colour = "grey60", fill = "grey60"),
  geom_sf(aes(), data = polar_buffer$mask, fill = "white", colour = "grey40", linewidth = 0.2),
  coord_sf(xlim = c(-5800000, 5800000), ylim = c(-5800000, 5800000), expand = FALSE, crs = prj, ndiscr = 1000),
  facet_wrap(~gcm, ncol = 5, labeller = as_labeller(\(x) sub("^(LGM|mid Holocene) ", "\\1\n", x))),
  theme(legend.position = "bottom", strip.text = element_text(size = 8, margin = margin(b = 2))))

# cells within the range of the training data are left pale
mess_cols <- c(sst = "#CC79A7", sst_grad = "#E69F00", sal = "#009E73", ssh = "#0072B2",
               ssh_grad = "#56B4E9", mld = "#D55E00", sic = "#000000", bat = "#F0E442")
mess_labels <- c(sst = "SST", sst_grad = "SST gradient", sal = "salinity", ssh = "SSH",
                 ssh_grad = "SSH gradient", mld = "mixed layer depth", sic = "sea ice", bat = "bathymetry")

p1 <- ggplot() +
  geom_raster(aes(x = x, y = y), fill = "grey92", data = mess_df) +
  geom_raster(aes(x = x, y = y, fill = limiting), data = mess_df |> filter(mess < 0)) +
  scale_fill_manual("Outside the training data for", values = mess_cols, labels = mess_labels) +
  guides(fill = guide_legend(title.position = "top", title.hjust = 0.5, nrow = 2)) +
  polar_map

ggsave(filename = "mess_maps.jpeg", plot = p1, path = "figures/",
       width = 183, height = 155, units = "mm", dpi = 400)


### 3. Change in mixed layer depth ###

mld_df <- imap_dfr(past, function(x, gcm){
  change <- 100 * (x[["mld"]] / now[["mld"]] - 1)
  names(change) <- "change"
  change |> rasterToPoints() |> as_tibble() |> mutate(gcm = gcm)
})
mld_df <- mld_df |> mutate(gcm = factor(gcm, levels = names(past)))

p2 <- ggplot() +
  geom_raster(aes(x = x, y = y, fill = change), data = mld_df) +
  scale_fill_gradient2("Change in mixed layer depth from today (%)",
                       low = "#B35806", mid = "grey95", high = "#542788", midpoint = 0,
                       limits = c(-100, 100), oob = scales::squish,
                       breaks = c(-100, -50, 0, 50, 100), labels = c("-100", "-50", "0", "50", "100 or more"),
                       guide = guide_colourbar(title.position = "top", title.hjust = 0.5,
                                               barwidth = 15, barheight = 0.5)) +
  polar_map

ggsave(filename = "mld_change_maps.jpeg", plot = p2, path = "figures/",
       width = 183, height = 155, units = "mm", dpi = 400)

# ends