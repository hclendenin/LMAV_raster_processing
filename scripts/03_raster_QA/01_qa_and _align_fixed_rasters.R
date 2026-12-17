library(terra)
library(sf)
library(dplyr)
library(writexl)

args <- commandArgs(trailingOnly = TRUE)
in_dir      <- ifelse(length(args) >= 1, args[1], "02_landscape_metrics/fixed_tile")
template_fn <- ifelse(length(args) >= 2, args[2], "/project/hrclndnn/landgen/landcover/lndcvr_463.asc")
pts_fn      <- ifelse(length(args) >= 3, args[3], "01_spatial_preparation/LMAV_points_utm15n.rds")
out_dir     <- ifelse(length(args) >= 4, args[4], "03_raster_QA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

target_crs <- "EPSG:26915"
eps        <- 1e-10  # Infinitesimal non-zero floor (matches Clark distance layers)

template <- rast(template_fn)
if (crs(template) == "") crs(template) <- target_crs
valid_mask <- !is.na(template)
pts_utm    <- readRDS(pts_fn)

tile_files <- list.files(in_dir, pattern = "^nat_cov_.*\\.tif$", full.names = TRUE)
if (length(tile_files) == 0) stop("No fixed-tile GeoTIFFs found in: ", in_dir)

summary_rows <- list()
gdal_opts    <- c("COMPRESS=LZW", "TILED=YES")

for (f in sort(tile_files)) {
  fname <- basename(f)
  r <- rast(f)
  
  # 1. Clamp any out-of-bounds CLUMPY artifacts (< -1 or > 1)
  if (grepl("lsm_c_clumpy", fname)) {
    r <- ifel(r < -1 | r > 1, NA, r)
  }
  
  # 2. Strip 25km buffer & snap onto exact 463m template grid
  r_aligned <- resample(r, template, method = "near")
  
  # Fill any interior missing tile cells inside valid study area
  default_val <- if (grepl("lsm_l_contag", fname)) 100 else if (grepl("lsm_l_split", fname)) 1 else eps
  r_aligned   <- ifel(is.na(r_aligned) & valid_mask, default_val, r_aligned)
  
  # Replace exact 0s with infinitesimal 1e-10 (preserves valid negative CLUMPY values)
  r_aligned <- ifel(r_aligned == 0, eps, r_aligned)
  
  # Enforce identical outer study-area NA footprint across all covariates
  r_aligned <- mask(r_aligned, template)
  
  out_f <- file.path(out_dir, sub("\\.tif$", "_463m_QA.tif", fname))
  writeRaster(r_aligned, out_f, overwrite = TRUE, gdal = gdal_opts)
  
  # 3. Audit raster values & check all 61 bear coordinates for NAs or <= 0
  vals     <- values(r_aligned, mat = FALSE)
  fin      <- vals[is.finite(vals)]
  pt_vals  <- terra::extract(r_aligned, vect(pts_utm))[, 2]
  
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    file          = basename(out_f),
    scale         = sub("^nat_cov_([0-9]+km)_.*$", "\\1", fname),
    metric        = sub("^nat_cov_[0-9]+km_(lsm_[lc]_[a-z_]+?)(_class_3)?\\.tif$", "\\1", fname),
    min           = min(fin),
    max           = max(fin),
    mean          = mean(fin),
    sd            = sd(fin),
    pts_na        = sum(is.na(pt_vals)),
    pts_zero      = sum(pt_vals == 0, na.rm = TRUE),
    na_pct        = round(mean(is.na(vals)) * 100, 2),
    stringsAsFactors = FALSE
  )
}

summary_table <- bind_rows(summary_rows) %>% arrange(metric, scale)
print(summary_table)

write_xlsx(summary_table, file.path(out_dir, "LMAV_fixed_tile_QA_summary.xlsx"))
write.csv(summary_table, file.path(out_dir, "LMAV_fixed_tile_QA_summary.csv"), row.names = FALSE)
message("[", Sys.time(), "] Stage 03 QA & alignment complete for ", nrow(summary_table), " layers.")
library(terra)
library(sf)
library(dplyr)
library(writexl)

args <- commandArgs(trailingOnly = TRUE)
in_dir      <- ifelse(length(args) >= 1, args[1], "02_landscape_metrics/fixed_tile")
template_fn <- ifelse(length(args) >= 2, args[2], "/project/hrclndnn/landgen/landcover/lndcvr_463.asc")
pts_fn      <- ifelse(length(args) >= 3, args[3], "01_spatial_preparation/LMAV_points_utm15n.rds")
out_dir     <- ifelse(length(args) >= 4, args[4], "03_raster_QA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

target_crs <- "EPSG:26915"
eps        <- 1e-10  # Infinitesimal non-zero floor (matches Clark distance layers)

template <- rast(template_fn)
if (crs(template) == "") crs(template) <- target_crs
valid_mask <- !is.na(template)
pts_utm    <- readRDS(pts_fn)

tile_files <- list.files(in_dir, pattern = "^nat_cov_.*\\.tif$", full.names = TRUE)
if (length(tile_files) == 0) stop("No fixed-tile GeoTIFFs found in: ", in_dir)

summary_rows <- list()
gdal_opts    <- c("COMPRESS=LZW", "TILED=YES")

for (f in sort(tile_files)) {
  fname <- basename(f)
  r <- rast(f)
  
  # 1. Clamp any out-of-bounds CLUMPY artifacts (< -1 or > 1)
  if (grepl("lsm_c_clumpy", fname)) {
    r <- ifel(r < -1 | r > 1, NA, r)
  }
  
  # 2. Strip 25km buffer & snap onto exact 463m template grid
  r_aligned <- resample(r, template, method = "near")
  
  # Fill any interior missing tile cells inside valid study area
  default_val <- if (grepl("lsm_l_contag", fname)) 100 else if (grepl("lsm_l_split", fname)) 1 else eps
  r_aligned   <- ifel(is.na(r_aligned) & valid_mask, default_val, r_aligned)
  
  # Replace exact 0s with infinitesimal 1e-10 (preserves valid negative CLUMPY values)
  r_aligned <- ifel(r_aligned == 0, eps, r_aligned)
  
  # Enforce identical outer study-area NA footprint across all covariates
  r_aligned <- mask(r_aligned, template)
  
  out_f <- file.path(out_dir, sub("\\.tif$", "_463m_QA.tif", fname))
  writeRaster(r_aligned, out_f, overwrite = TRUE, gdal = gdal_opts)
  
  # 3. Audit raster values & check all 61 bear coordinates for NAs or <= 0
  vals     <- values(r_aligned, mat = FALSE)
  fin      <- vals[is.finite(vals)]
  pt_vals  <- terra::extract(r_aligned, vect(pts_utm))[, 2]
  
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    file          = basename(out_f),
    scale         = sub("^nat_cov_([0-9]+km)_.*$", "\\1", fname),
    metric        = sub("^nat_cov_[0-9]+km_(lsm_[lc]_[a-z_]+?)(_class_3)?\\.tif$", "\\1", fname),
    min           = min(fin),
    max           = max(fin),
    mean          = mean(fin),
    sd            = sd(fin),
    pts_na        = sum(is.na(pt_vals)),
    pts_zero      = sum(pt_vals == 0, na.rm = TRUE),
    na_pct        = round(mean(is.na(vals)) * 100, 2),
    stringsAsFactors = FALSE
  )
}

summary_table <- bind_rows(summary_rows) %>% arrange(metric, scale)
print(summary_table)

write_xlsx(summary_table, file.path(out_dir, "LMAV_fixed_tile_QA_summary.xlsx"))
write.csv(summary_table, file.path(out_dir, "LMAV_fixed_tile_QA_summary.csv"), row.names = FALSE)
message("[", Sys.time(), "] Stage 03 QA & alignment complete for ", nrow(summary_table), " layers.")
