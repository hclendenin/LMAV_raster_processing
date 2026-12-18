library(terra)
library(sf)
library(sp)

args <- commandArgs(trailingOnly = TRUE)
qa_dir   <- ifelse(length(args) >= 1, args[1], "03_raster_QA")
prep_dir <- ifelse(length(args) >= 2, args[2], "01_spatial_preparation")
out_dir  <- ifelse(length(args) >= 3, args[3], "04_sampling_extraction")

rel_layer_dir <- "individual_layers_unscaled"
unscaled_dir  <- file.path(out_dir, rel_layer_dir)
dir.create(unscaled_dir, showWarnings = FALSE, recursive = TRUE)
abs_out_dir <- normalizePath(out_dir, mustWork = TRUE)

# 1. Load verified NAD83 UTM15N points & labeled 61x61 FST matrix
pts_sf  <- readRDS(file.path(prep_dir, "LMAV_points_utm15n.rds"))
fst_mat <- readRDS(file.path(prep_dir, "LMAV_fst_labeled.rds"))
stopifnot(
  "Point count must equal 61" = nrow(pts_sf) == 61,
  "SampleID order mismatch between points and FST!" = identical(pts_sf$SampleID, rownames(fst_mat))
)

# Convert sf -> sp SpatialPointsDataFrame (required by @coords slot in fit_radish.R)
pts_sp <- as(pts_sf, "Spatial")
rownames(pts_sp@coords) <- seq_len(nrow(pts_sp@coords))
colnames(pts_sp@coords) <- c("Easting", "Northing")

# 2. Gather all 78 QA'd fixed-tile rasters + 3 aligned Clark distance layers
lsm_files  <- sort(list.files(qa_dir, pattern = "_463m_QA\\.tif$", full.names = TRUE))
dist_files <- sort(list.files(prep_dir, pattern = "^dist_.*_463_aligned\\.tif$", full.names = TRUE))
all_files  <- c(lsm_files, dist_files)

if (length(lsm_files) == 0) stop("No *_463m_QA.tif files found in ", qa_dir)

cov_stack        <- rast(all_files)
layer_names      <- sub("(_463m_QA|_463_aligned)\\.tif$", "", basename(all_files))
names(cov_stack) <- layer_names

# 3. Enforce an identical valid-cell NA mask across ALL layers
shared_mask <- !any(is.na(cov_stack))
cov_masked  <- mask(cov_stack, shared_mask, maskvalue = FALSE)

# 4. Verify all 61 bear coordinates land on valid, non-NA cells & check raster variance
pt_vals <- terra::extract(cov_masked, vect(pts_sf))[, -1, drop = FALSE]
na_pts  <- sum(!complete.cases(pt_vals))
if (na_pts > 0) stop(na_pts, " bear sampling points fall on NA cells after shared masking!")

sds       <- global(cov_masked, "sd", na.rm = TRUE)[, 1]
zero_vars <- layer_names[is.na(sds) | sds == 0]
if (length(zero_vars) > 0) {
  message("Excluding zero-variance layers (sd == 0) from TSV manifest: ", paste(zero_vars, collapse = ", "))
}

pt_audit_df <- cbind(SampleID = pts_sf$SampleID, st_coordinates(pts_sf), pt_vals)
write.csv(pt_audit_df, file.path(out_dir, "LMAV_61pts_extracted_covariates.csv"), row.names = FALSE)

# 5. Write unscaled individual GeoTIFFs (fit_radish.R calls raster::scale())
gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
for (i in seq_len(nlyr(cov_masked))) {
  nm <- layer_names[i]
  writeRaster(cov_masked[[i]],
              file.path(unscaled_dir, paste0(nm, ".tif")),
              overwrite = TRUE, gdal = gdal_opts)
}

# 6. Build TSV manifest with RELATIVE paths (so Snakefile f"{BASE}/{p}" resolves cleanly)
scales          <- c("5km", "25km", "50km")
classes_all     <- c("water", "dev", "forest", "herb", "crop", "wetland")
classes_no_crop <- c("water", "dev", "forest", "herb", "wetland")

rows <- list()
add_row <- function(mname, fnames) {
  base_nms <- sub("\\.tif$", "", fnames)
  if (any(base_nms %in% zero_vars)) {
    message("Skipping model '", mname, "' due to zero-variance layer.")
    return(invisible(NULL))
  }
  disk_paths <- file.path(unscaled_dir, fnames)
  rel_paths  <- file.path(rel_layer_dir, fnames)
  stopifnot("Missing raster for TSV manifest" = all(file.exists(disk_paths)))
  rows[[length(rows) + 1]] <<- data.frame(
    model_name = mname,
    rasters    = paste(rel_paths, collapse = ","),
    stringsAsFactors = FALSE
  )
}

# A. Multi-class models (6 classes for shape/clumpy/ed; 5 classes for PLAND to avoid sum-to-100% collinearity)
for (sc in scales) {
  add_row(paste0("shape_", sc),  sprintf("%s_lsm_c_shape_mn_%s.tif", sc, classes_all))
  add_row(paste0("clumpy_", sc), sprintf("%s_lsm_c_clumpy_%s.tif",   sc, classes_all))
  add_row(paste0("ed_", sc),     sprintf("%s_lsm_c_ed_%s.tif",       sc, classes_all))
  add_row(paste0("pland_", sc),  sprintf("%s_lsm_c_pland_%s.tif",    sc, classes_no_crop))
}

# B. Landscape-level single-raster models (CONTAG & SPLIT — constant CONTAG skipped automatically)
for (sc in scales) {
  add_row(paste0("contag_", sc), sprintf("%s_lsm_l_contag.tif", sc))
  add_row(paste0("split_", sc),  sprintf("%s_lsm_l_split.tif",  sc))
}

# C. Single-class single-raster models (e.g. clumpy_water_5km, pland_forest_25km)
metric_short <- c("shape_mn" = "shape", "clumpy" = "clumpy", "pland" = "pland", "ed" = "ed")
for (m_full in names(metric_short)) {
  m_lbl <- metric_short[[m_full]]
  for (cls in classes_all) {
    for (sc in scales) {
      add_row(sprintf("%s_%s_%s", m_lbl, cls, sc),
              sprintf("%s_lsm_c_%s_%s.tif", sc, m_full, cls))
    }
  }
}

# D. Clark distance layers + IBD null placeholder
for (d_nm in grep("^dist_", layer_names, value = TRUE)) {
  add_row(d_nm, paste0(d_nm, ".tif"))
}
add_row("IBD_null", "5km_lsm_c_shape_mn_water.tif")

manifest_df <- do.call(rbind, rows)
write.table(manifest_df, file.path(out_dir, "radish_models_unscaled.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Save sp points & FST matrix ready for LMAV_landgen/config/config.yaml
saveRDS(pts_sp,  file.path(out_dir, "LMAV_points_utm15n_sp.rds"))
saveRDS(fst_mat, file.path(out_dir, "LMAV_fst_labeled.rds"))

message("[", Sys.time(), "] Stage 04 complete: ", nrow(manifest_df),
        " models written to ", file.path(abs_out_dir, "radish_models_unscaled.tsv"))
