#####################################
### Function to process PMIP4 data ###
#####################################

# 2024-11-27
# 2025-04-01 edit to ensure output raster has same extent as contemporary covariates
# 2026-01-27 edit to adapt for mid Holocene
# 2026-12-17 combine processLGM and processmidHolo into one function

# Given a GCM model name and a period ("lgm" or "midHolo")
# Load the covariates matching the model
# calculate the seasonal mean
# output a raster stack

# The two periods are processed in the same way except for bathymetry
# sea levels were 125 metres lower at the LGM

processPaleo <- function(model, period = c("lgm", "midHolo")){
  
  period <- match.arg(period)
  folder <- c(lgm = "data/LGM covariates", midHolo = "data/midHolocene covariates")[[period]]
  
  # define pathnames for model covariates
  fn <- paste0(folder, "/", c("mld", "siconc", "sos", "tos", "zos"), "_", model, "_clim.nc")
  stopifnot(all(file.exists(fn)))
  
  # load contemporary covariate stack
  covs <- readRDS("~/nektonAES/data/covariate_stack.rds")
  
  # define projection
  prj <- "+proj=stere +lat_0=-90 +lat_ts=-70 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
  
  # create a stack of the monthly covariate and calculate the mean...
  mld <- stack(fn[1])
  mld <- calc(mld, mean)
  
  sos <- stack(fn[3])
  sos <- calc(sos, mean)
  
  tos <- stack(fn[4])
  tos <- calc(tos, mean)
  
  zos <- stack(fn[5])
  zos <- rotate(zos) # for some reason zos is 0-360 not -180 to 180
  zos <- calc(zos, mean)
  
  r <- stack(mld, sos, tos, zos)
  names(r) <- c("mld", "sos", "tos", "zos")
  
  r <- raster::crop(r, raster::extent(-180, 180, -90, -30)) # crop to southern hemisphere
  r <- raster::projectRaster(r, covs, method = "bilinear", crs = prj) # align to contemporary covariates
  r <- mask(r, subset(covs, 1)) # crop to same extent as contemporary covariates
  
  r$tos[r$tos < -1.8] <- -1.8 # force minimum temperature
  
  # sea ice concentration is a bit more complicated
  sic <- ncdf4::nc_open(fn[2])          # open ncdf
  tmp_array <- ncdf4::ncvar_get(sic)    # create array of sea ice concentration values
  e <- ncdf4::ncvar_get(sic, "easting") # extract eastings
  n <- ncdf4::ncvar_get(sic, "northing") # extract northings
  ncdf4::nc_close(sic)                  # close ncdf
  coords <- expand.grid(e, n)           # combine grid cell values together to get coordinates
  months <- apply(tmp_array, 3, as.vector) # one column for each sea ice month
  
  # from these objects recreate a raster stack
  sic_stack <- rasterFromXYZ(cbind(coords, months))
  projection(sic_stack) <- CRS(prj)
  sic_stack <- extend(sic_stack, r, value = 0)                      # extend to same area as other covariates
  sic_stack <- resample(sic_stack, r, method = "bilinear")          # resample to the same grid resolution
  sic_stack <- mask(sic_stack, mask = subset(r, 1), maskvalue = NA) # mask the continent
  sic_stack <- calc(sic_stack, mean)                                # calculate the mean
  sic_stack[sic_stack < 0] <- 0                                     # force negative values to be 0
  names(sic_stack) <- "sic"
  
  # calculate the gradient covariates
  sst_grad <- terrain(r$tos, opt = "slope", unit = "radians")
  names(sst_grad) <- "sst_grad"
  ssh_grad <- terrain(r$zos, opt = "slope", unit = "radians")
  names(ssh_grad) <- "ssh_grad"
  
  # use the same bathymetry as the contemporary covariates
  bat <- subset(covs, "bat")
  bat <- mask(bat, mask = subset(r, 1), maskvalue = NA)
  if(period == "lgm") bat <- bat + 125 # sea levels were 125 metres lower at the LGM
  names(bat) <- "bat"
  
  # combine ice with the rest of the covariates in a stack and save output
  stack_out <- stack(r$tos, sst_grad, r$sos, r$zos, ssh_grad, r$mld, sic_stack, bat)
  names(stack_out) <- c("sst", "sst_grad", "sal", "ssh", "ssh_grad", "mld", "sic", "bat")
  
  return(stack_out)
}

# ends