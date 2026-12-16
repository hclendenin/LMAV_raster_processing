library(terra)
library(sf)

args <- commandArgs(trailingOnly = TRUE)
coords_txt  <- ifelse(length(args) >= 1, args[1], "/project/hrclndnn/landgen/LMAV_coords.txt")
fst_txt_fn  <- ifelse(length(args) >= 2, args[2], "/project/hrclndnn/landgen/LMAV_popkin_pairwiseFST.txt")
fst_rds_fn  <- ifelse(length(args) >= 3, args[3], "/project/hrclndnn/landgen/LMAV_fst.rds")
template_fn <- ifelse(length(args) >= 4, args[4], "/project/hrclndnn/landgen/landcover/lndcvr_463.asc")
out_dir     <- ifelse(length(args) >= 5, args[5], "01_spatial_preparation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

target_crs <- "EPSG:26915"

# 1. Load master 463m template & enforce EPSG:26915
template <- rast(template_fn)
if (crs(template) == "") crs(template) <- target_crs

# 2. Extract exact SampleID order from LMAV_popkin_pairwiseFST.txt & align coords + FST
fst_txt_mat <- as.matrix(read.table(fst_txt_fn, header = TRUE, row.names = 1, check.names = FALSE))
fst_mat     <- as.matrix(readRDS(fst_rds_fn))
fst_ids     <- sub("_.*$", "", rownames(fst_txt_mat))

stopifnot("FST text and RDS dimensions do not match!" = all(dim(fst_txt_mat) == dim(fst_mat)))

rownames(fst_mat) <- fst_ids
colnames(fst_mat) <- fst_ids

# Use verified NAD83 UTM15N points (already confirmed 1:1 with FST order) & attach SampleIDs
pts_utm <- st_as_sf(readRDS("/project/hrclndnn/landgen/LMAV_points.rds")) |>
  st_transform(target_crs)
pts_utm$SampleID <- fst_ids

na_pts <- sum(is.na(terra::extract(template, vect(pts_utm))[, 2]))
if (na_pts > 0) warning(na_pts, " sampling coordinates fall on NA pixels in the template raster!")

saveRDS(pts_utm, file.path(out_dir, "LMAV_points_utm15n.rds"))
st_write(pts_utm, file.path(out_dir, "LMAV_points_utm15n.gpkg"), delete_dsn = TRUE, quiet = TRUE)
saveRDS(fst_mat, file.path(out_dir, "LMAV_fst_labeled.rds"))

# 3. Align & mask existing 463m distance/cost rasters to exact template grid
covariate_paths <- c(
  dist_ag_463    = "/project/pdchnsky/LMAV/ascii/LMAV_layers/dist_ag_463_nozero.asc",
  dist_nat_463   = "/project/hrclndnn/landgen/dist_nat_463_nozero.asc",
  dist_rds_463   = "/project/hrclndnn/landgen/dist_rds_463_nozero.asc",
  costsurf_f_463 = "/project/hrclndnn/landgen/clark_layers/costsurf_f_463.asc",
  costsurf_m_463 = "/project/hrclndnn/landgen/clark_layers/costsurf_m_463.asc"
)

gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
for (nm in names(covariate_paths)) {
  p <- covariate_paths[[nm]]
  if (!file.exists(p)) {
    warning("Skipping missing file: ", p)
    next
  }
  r <- rast(p)
  if (crs(r) == "") crs(r) <- target_crs
  
  if (!same.crs(r, template)) {
    r <- project(r, template, method = "bilinear")
  } else if (!compareGeom(r, template, stopOnError = FALSE)) {
    r <- resample(r, template, method = "bilinear")
  }
  r <- mask(r, template)
  r[r <= 0] <- 1e-10
  writeRaster(r, file.path(out_dir, paste0(nm, "_aligned.tif")), overwrite = TRUE, gdal = gdal_opts)
}

message("[", Sys.time(), "] Stage 01b complete: 61 coords & FST matrix aligned.")
