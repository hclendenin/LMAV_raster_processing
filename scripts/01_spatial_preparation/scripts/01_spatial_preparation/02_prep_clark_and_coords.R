#preps layers from Clark et al previous movement/SSF study

library(terra)
library(sf)
library(readxl)

args <- commandArgs(trailingOnly = TRUE)
clark_dir   <- ifelse(length(args) >= 1, args[1], "00_inputs/Clark_data")
template_fn <- ifelse(length(args) >= 2, args[2], "00_inputs/lndcvr_463.asc")
coords_xlsx <- ifelse(length(args) >= 3, args[3], "00_inputs/UAmerCoords.xlsx")
out_dir     <- ifelse(length(args) >= 4, args[4], "01_spatial_preparation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("[", Sys.time(), "] Loading master 463m template grid: ", template_fn)
template <- rast(template_fn)
if (crs(template, describe = TRUE)$code != "26915") {
  template <- project(template, "EPSG:26915", method = "near")
}

# Helper to load continuous distance rasters, align to template, mask NAs, and clamp > 0
prep_distance <- function(path, tmpl, min_val = 1e-10) {
  if (!file.exists(path)) stop("Missing Clark input raster: ", path)
  r <- rast(path)
  if (crs(r, describe = TRUE)$code != "26915") {
    r <- project(r, tmpl, method = "bilinear")
  } else {
    r <- resample(r, tmpl, method = "bilinear")
  }
  r <- mask(r, tmpl)
  r[r <= 0] <- min_val
  return(r)
}

message("[", Sys.time(), "] Aligning Clark distance covariates to 463m template...")
dist_nat_4   <- prep_distance(file.path(clark_dir, "dist_nat_4/dist_nat_4.tif"), template)
dist_ag_2    <- prep_distance(file.path(clark_dir, "dist_ag_2/dist_ag_2.tif"), template)
dist_rds_3   <- prep_distance(file.path(clark_dir, "dist_rds_3/dist_rds_3.tif"), template)
disnatdisrds <- prep_distance(file.path(clark_dir, "disnatdisrds/disnatdisrds.tif"), template)
disnatdisag2 <- prep_distance(file.path(clark_dir, "disnatdisag2/disnatdisag2.tif"), template)

# Compute Clark Female & Male RSF Cost Surfaces directly on aligned 463m grid
message("[", Sys.time(), "] Computing Clark sex-specific RSF cost surfaces...")
lp_f <- (dist_nat_4 * -0.004737) +
        (dist_ag_2 * -0.0002189) +
        (dist_rds_3 * 0.00001969) +
        (disnatdisrds * -0.000001867) +
        (disnatdisag2 * 0.000001948)
costsurf_f <- clamp(1 - plogis(lp_f), lower = 1e-10, upper = 1)

lp_m <- (dist_nat_4 * -0.006611) +
        (dist_ag_2 * -0.0001669) +
        (dist_rds_3 * 0.0002495) +
        ((dist_nat_4^2) * 0.000003054) +
        ((dist_rds_3^2) * -0.00000003577) +
        (disnatdisag2 * -0.000001088)
costsurf_m <- clamp(1 - plogis(lp_m), lower = 1e-10, upper = 1)

# Save aligned GeoTIFFs
gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
writeRaster(dist_nat_4, file.path(out_dir, "dist_nat_463_nozero.tif"),   overwrite = TRUE, gdal = gdal_opts)
writeRaster(dist_ag_2,  file.path(out_dir, "dist_ag_463_nozero.tif"),    overwrite = TRUE, gdal = gdal_opts)
writeRaster(dist_rds_3, file.path(out_dir, "dist_rds_463_nozero.tif"),   overwrite = TRUE, gdal = gdal_opts)
writeRaster(costsurf_f, file.path(out_dir, "costsurf_f_463_nozero.tif"), overwrite = TRUE, gdal = gdal_opts)
writeRaster(costsurf_m, file.path(out_dir, "costsurf_m_463_nozero.tif"), overwrite = TRUE, gdal = gdal_opts)

# Project sampling coordinates (WGS84 -> EPSG:26915) & check for NA intersections
if (file.exists(coords_xlsx)) {
  message("[", Sys.time(), "] Projecting bear sampling coordinates to EPSG:26915...")
  coords_df <- read_excel(coords_xlsx)
  pts_utm   <- st_as_sf(coords_df, coords = c("Longitude", "Latitude"), crs = 4326) |>
    st_transform(26915)
  
  extracted <- terra::extract(template, vect(pts_utm))
  na_pts    <- sum(is.na(extracted[, 2]))
  if (na_pts > 0) {
    warning(na_pts, " sampling points fall on NA pixels in the 463m template raster!")
  }
  
  saveRDS(pts_utm, file.path(out_dir, "LMAV_points_utm15n.rds"))
  st_write(pts_utm, file.path(out_dir, "LMAV_points_utm15n.gpkg"), delete_dsn = TRUE, quiet = TRUE)
}

message("[", Sys.time(), "] Stage 01b (Clark layers & coordinates) complete.")
