library(terra)
library(sf)

args <- commandArgs(trailingOnly = TRUE)
coords_txt  <- ifelse(length(args) >= 1, args[1], "00_inputs/LMAV_coords.txt")
fst_fn      <- ifelse(length(args) >= 2, args[2], "/project/hrclndnn/landgen/landcover/LMAV_fst.rds")
template_fn <- ifelse(length(args) >= 3, args[3], "/project/hrclndnn/landgen/landcover/lndcvr_463.asc")
out_dir     <- ifelse(length(args) >= 4, args[4], "01_spatial_preparation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

template <- rast(template_fn)
fst_mat  <- as.matrix(readRDS(fst_fn))

# 1. Load LMAV_coords.txt (WGS84) & project to template CRS
coords_df <- read.delim(coords_txt, stringsAsFactors = FALSE)
pts_clean <- st_as_sf(coords_df, coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(crs(template))

# Ensure row order matches FST matrix if rownames are present
if (!is.null(rownames(fst_mat)) && !identical(pts_clean$SampleID, rownames(fst_mat))) {
  warning("Reordering coordinates to match LMAV_fst.rds rownames.")
  pts_clean <- pts_clean[match(rownames(fst_mat), pts_clean$SampleID), ]
}

# Flag any coordinates falling on NA cells
na_pts <- sum(is.na(terra::extract(template, vect(pts_clean))[, 2]))
if (na_pts > 0) warning(na_pts, " sampling coordinates fall on NA pixels in the template raster!")

saveRDS(pts_clean, file.path(out_dir, "LMAV_points_aligned.rds"))
st_write(pts_clean, file.path(out_dir, "LMAV_points_aligned.gpkg"), delete_dsn = TRUE, quiet = TRUE)

# 2. Align & mask existing 463m distance/cost rasters to exact template grid
covariate_paths <- c(
  dist_ag_463    = "/project/pdchnsky/LMAV/ascii/LMAV_layers/dist_ag_463_nozero.asc",
  dist_nat_463   = "/project/hrclndnn/landgen/dist_nat_463_nozero.asc",
  dist_rds_463   = "/project/hrclndnn/landgen/dist_rds_463_nozero.asc",
  costsurf_f_463 = "/project/hrclndnn/landgen/clark_layers/costsurf_f_463.asc",
  costsurf_m_463 = "/project/hrclndnn/landgen/clark_layers/costsurf_m_463.asc",
  ibd_463        = "/project/hrclndnn/landgen/ibd.asc"
)

gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
for (nm in names(covariate_paths)) {
  p <- covariate_paths[[nm]]
  if (!file.exists(p)) {
    warning("Skipping missing file: ", p)
    next
  }
  r <- rast(p)
  if (!same.crs(r, template)) {
    r <- project(r, template, method = "bilinear")
  } else if (!compareGeom(r, template, stopOnError = FALSE)) {
    r <- resample(r, template, method = "bilinear")
  }
  r <- mask(r, template)
  r[r <= 0] <- 1e-10
  writeRaster(r, file.path(out_dir, paste0(nm, "_aligned.tif")), overwrite = TRUE, gdal = gdal_opts)
}

message("[", Sys.time(), "] Stage 01b coordinate & covariate preparation complete.")
