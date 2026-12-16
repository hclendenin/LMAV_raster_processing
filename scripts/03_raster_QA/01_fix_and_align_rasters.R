#Performs raster QA
#uses valid_mask for NA filling, CLUMPY < -1 filtering, and snaps rasters to 463m radish template grid lndcvr_463.asc so all layers have identical extents, origins, and NA masks 

library(terra)
library(dplyr)
library(writexl)

args <- commandArgs(trailingOnly = TRUE)
in_dir      <- ifelse(length(args) >= 1, args[1], "02_landscape_metrics/sliding_window")
template_fn <- ifelse(length(args) >= 2, args[2], "00_inputs/lndcvr_463.asc")
out_dir     <- ifelse(length(args) >= 3, args[3], "03_raster_QA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Load master 463m template & build study-area valid mask
template <- rast(template_fn)
if (crs(template, describe = TRUE)$code != "26915") {
  template <- project(template, "EPSG:26915", method = "near")
}
valid_mask <- !is.na(template)

metrics <- c("clumpy", "pland", "shape_mn")
classes <- c("crop", "dev", "forest", "herb", "water", "wetland")
scales  <- c("5km", "25km", "50km")

summary_rows <- list()
gdal_opts <- c("COMPRESS=LZW", "TILED=YES")

for (metric in metrics) {
  for (scale in scales) {
    for (cls in classes) {
      raw_f <- file.path(in_dir, sprintf("%s_%s_%s.tif", metric, scale, cls))
      if (!file.exists(raw_f)) {
        warning("Missing input raster: ", raw_f)
        next
      }
      
      r <- rast(raw_f)
      
      # 1. Fix CLUMPY out-of-bounds (< -1) & undefined homogeneous/absent window NAs
      if (metric == "clumpy") {
        r <- ifel(r < -1 | r > 1, NA, r)
      }
      
      # Resample onto exact 463m radish template grid
      r_aligned <- resample(r, template, method = "bilinear")
      
      # Fill interior window NAs inside valid study area (0 for absent class, 100 for contag)
      if (metric %in% c("clumpy", "pland", "shape_mn")) {
        r_aligned <- ifel(is.na(r_aligned) & valid_mask, 0, r_aligned)
      }
      
      # Enforce identical outer NA footprint across all covariates
      r_aligned <- mask(r_aligned, template)
      
      # Save QA-verified 463m raster
      out_f <- file.path(out_dir, sprintf("%s_%s_%s_463m_QA.tif", metric, scale, cls))
      writeRaster(r_aligned, out_f, overwrite = TRUE, gdal = gdal_opts)
      
      # 2. Compute QA summary statistics
      vals <- values(r_aligned, mat = FALSE)
      fin  <- vals[is.finite(vals)]
      
      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        metric     = metric,
        scale      = scale,
        class      = cls,
        min        = min(fin),
        max        = max(fin),
        mean       = mean(fin),
        sd         = sd(fin),
        active_px  = length(fin),
        na_pct     = mean(is.na(vals)) * 100,
        stringsAsFactors = FALSE
      )
    }
  }
}

summary_table <- bind_rows(summary_rows) %>% arrange(metric, class, scale)
write_xlsx(summary_table, file.path(out_dir, "LMAV_landscape_metrics_QA_summary.xlsx"))
write.csv(summary_table, file.path(out_dir, "LMAV_landscape_metrics_QA_summary.csv"), row.names = FALSE)
message("QA & alignment complete. Summary saved to ", out_dir)
