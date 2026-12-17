library(terra)
library(sf)

args <- commandArgs(trailingOnly = TRUE)
qa_dir   <- ifelse(length(args) >= 1, args[1], "03_raster_QA")
prep_dir <- ifelse(length(args) >= 2, args[2], "01_spatial_preparation")
out_dir  <- ifelse(length(args) >= 3, args[3], "04_sampling_extraction")

scaled_dir   <- file.path(out_dir, "individual_layers_scaled")
unscaled_dir <- file.path(out_dir, "individual_layers_unscaled")
dir.create(scaled_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(unscaled_dir, showWarnings = FALSE, recursive = TRUE)

abs_out_dir <- normalizePath(out_dir, mustWork = TRUE)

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

cov_stack        <- rast(all_files)
layer_names      <- sub("(_463m_QA|_463_aligned)\\.tif$", "", basename(all_files))
names(cov_stack) <- layer_names

# 3. Enforce an identical valid-cell NA mask across ALL layers (ensures valid AIC comparisons)
shared_mask <- !any(is.na(cov_stack))
cov_masked  <- mask(cov_stack, shared_mask, maskvalue = FALSE)

# 4. Verify all 61 bear coordinates land on valid, non-NA cells across every layer
pt_vals <- terra::extract(cov_masked, vect(pts_utm))[, -1, drop = FALSE]
na_pts  <- sum(!complete.cases(pt_vals))
if (na_pts > 0) stop(na_pts, " bear sampling points fall on NA cells after shared masking!")

pt_audit_df <- cbind(SampleID = pts_utm$SampleID, st_coordinates(pts_utm), pt_vals)
write.csv(pt_audit_df, file.path(out_dir, "LMAV_61pts_extracted_covariates.csv"), row.names = FALSE)

# 5. Standardize (z-score) all covariate surfaces for numerical stability in radish
cov_scaled        <- scale(cov_masked)
names(cov_scaled) <- layer_names

# 6. Export individual GeoTIFFs (both scaled and unscaled)
gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
for (i in seq_len(nlyr(cov_masked))) {
  nm <- layer_names[i]
  writeRaster(cov_masked[[i]], file.path(abs_out_dir, "individual_layers_unscaled", paste0(nm, ".tif")),
              overwrite = TRUE, gdal = gdal_opts)
  writeRaster(cov_scaled[[i]], file.path(abs_out_dir, "individual_layers_scaled",   paste0(nm, ".tif")),
              overwrite = TRUE, gdal = gdal_opts)
}

# 7. Build TSV manifests matching exact schema: model_name <TAB> rasters (comma-separated)
build_tsv_manifest <- function(layer_dir) {
  scales       <- c("5km", "25km", "50km")
  classes_all  <- c("water", "dev", "forest", "herb", "crop", "wetland")
  classes_no_crop <- c("water", "dev", "forest", "herb", "wetland") # avoids sum-to-100% collinearity in PLAND
  
  rows <- list()
  add_row <- function(mname, fnames) {
    paths <- file.path(layer_dir, fnames)
    stopifnot("Missing raster for TSV manifest" = all(file.exists(paths)))
    rows[[length(rows) + 1]] <<- data.frame(
      model_name = mname,
      rasters    = paste(paths, collapse = ","),
      stringsAsFactors = FALSE
    )
  }
  
  # A. Multi-class models per metric & scale (matching your existing TSV structure)
  for (sc in scales) {
    add_row(paste0("shape_", sc),  sprintf("%s_lsm_c_shape_mn_%s.tif", sc, classes_all))
    add_row(paste0("clumpy_", sc), sprintf("%s_lsm_c_clumpy_%s.tif",   sc, classes_all))
    add_row(paste0("ed_", sc),     sprintf("%s_lsm_c_ed_%s.tif",       sc, classes_all))
    add_row(paste0("pland_", sc),  sprintf("%s_lsm_c_pland_%s.tif",    sc, classes_no_crop))
  }
  
  # B. Landscape-level single-raster models (CONTAG & SPLIT)
  for (sc in scales) {
    add_row(paste0("contag_", sc), sprintf("%s_lsm_l_contag.tif", sc))
    add_row(paste0("split_", sc),  sprintf("%s_lsm_l_split.tif",  sc))
  }
  
  # C. Individual class-specific single-raster models (e.g. clumpy_water_5km, pland_forest_25km)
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
  
  do.call(rbind, rows)
}

tsv_scaled   <- build_tsv_manifest(file.path(abs_out_dir, "individual_layers_scaled"))
tsv_unscaled <- build_tsv_manifest(file.path(abs_out_dir, "individual_layers_unscaled"))

write.table(tsv_scaled,   file.path(out_dir, "radish_models_scaled.tsv"),   sep = "\t", row.names = FALSE, quote = FALSE)
write.table(tsv_unscaled, file.path(out_dir, "radish_models_unscaled.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

saveRDS(pts_utm, file.path(out_dir, "LMAV_points_utm15n.rds"))
saveRDS(fst_mat, file.path(out_dir, "LMAV_fst_labeled.rds"))

message("[", Sys.time(), "] Stage 04 complete: ", nrow(tsv_scaled),
        " models written to radish_models_scaled.tsv & radish_models_unscaled.tsv")
