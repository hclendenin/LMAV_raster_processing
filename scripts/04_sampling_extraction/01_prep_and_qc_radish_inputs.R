library(terra)
library(sf)

args <- commandArgs(trailingOnly = TRUE)
qa_dir   <- ifelse(length(args) >= 1, args[1], "03_raster_QA")
prep_dir <- ifelse(length(args) >= 2, args[2], "01_spatial_preparation")
out_dir  <- ifelse(length(args) >= 3, args[3], "04_sampling_extraction")
dir.create(file.path(out_dir, "individual_layers_scaled"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "individual_layers_unscaled"), showWarnings = FALSE, recursive = TRUE)

# 1. Load verified NAD83 UTM15N points and labeled 61x61 FST matrix
pts_utm <- readRDS(file.path(prep_dir, "LMAV_points_utm15n.rds"))
fst_mat <- readRDS(file.path(prep_dir, "LMAV_fst_labeled.rds"))
stopifnot(
  "Point count must equal 61" = nrow(pts_utm) == 61,
  "SampleID order mismatch between points and FST!" = identical(pts_utm$SampleID, rownames(fst_mat))
)

# 2. Gather all 78 QA'd fixed-tile rasters + 3 aligned Clark distance layers
lsm_files  <- sort(list.files(qa_dir, pattern = "_463m_QA\\.tif$", full.names = TRUE))
dist_files <- sort(list.files(prep_dir, pattern = "^dist_.*_463_aligned\\.tif$", full.names = TRUE))
all_files  <- c(lsm_files, dist_files)

if (length(lsm_files) == 0) stop("No *_463m_QA.tif files found in ", qa_dir)

cov_stack <- rast(all_files)
layer_names <- sub("(_463m_QA|_463_aligned)\\.tif$", "", basename(all_files))
names(cov_stack) <- layer_names

# 3. Enforce an identical valid-cell NA mask across ALL layers (crucial for valid AIC comparisons)
shared_mask <- !any(is.na(cov_stack))
cov_masked  <- mask(cov_stack, shared_mask, maskvalue = FALSE)

# 4. Verify all 61 bear coordinates land on valid, non-NA cells across every layer
pt_vals <- terra::extract(cov_masked, vect(pts_utm))[, -1, drop = FALSE]
na_pts  <- sum(!complete.cases(pt_vals))
if (na_pts > 0) stop(na_pts, " bear sampling points fall on NA cells after shared masking!")

# Save extracted values at the 61 points for quick inspection
pt_audit_df <- cbind(SampleID = pts_utm$SampleID, st_coordinates(pts_utm), pt_vals)
write.csv(pt_audit_df, file.path(out_dir, "LMAV_61pts_extracted_covariates.csv"), row.names = FALSE)

# 5. Standardize (z-score) all covariate surfaces for numerical stability in radish
cov_scaled <- scale(cov_masked)
names(cov_scaled) <- layer_names

# 6. Write final handoff stacks & individual layers for your existing radish pipeline
gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
writeRaster(cov_masked, file.path(out_dir, "LMAV_covariates_unscaled_463m.tif"), overwrite = TRUE, gdal = gdal_opts)
writeRaster(cov_scaled, file.path(out_dir, "LMAV_covariates_scaled_463m.tif"),   overwrite = TRUE, gdal = gdal_opts)

for (i in seq_len(nlyr(cov_masked))) {
  nm <- layer_names[i]
  writeRaster(cov_masked[[i]], file.path(out_dir, "individual_layers_unscaled", paste0(nm, ".tif")),
              overwrite = TRUE, gdal = gdal_opts)
  writeRaster(cov_scaled[[i]], file.path(out_dir, "individual_layers_scaled", paste0(nm, ".tif")),
              overwrite = TRUE, gdal = gdal_opts)
}

# Copy verified points & FST matrix into 04_sampling_extraction so everything lives in one handoff folder
saveRDS(pts_utm, file.path(out_dir, "LMAV_points_utm15n.rds"))
saveRDS(fst_mat, file.path(out_dir, "LMAV_fst_labeled.rds"))

message("[", Sys.time(), "] Stage 04 input prep & QC complete: ", nlyr(cov_masked),
        " layers verified across ", global(shared_mask, "sum")[[1]], " active cells.")
