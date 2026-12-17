#calculate metrics per tile at 5x5km, 25x25km, and 50x50km tiles

library(terra)
library(landscapemetrics)
library(stringr)

args <- commandArgs(trailingOnly = TRUE)
#in_nlcd <- ifelse(length(args) >= 1, args[1], "01_spatial_preparation/NLCD_500m_4classes.tif")
in_nlcd <- ifelse(length(args) >= 1, args[1], "01_spatial_preparation/NLCD_500m_6classes.tif")
out_dir <- ifelse(length(args) >= 2, args[2], "02_landscape_metrics/fixed_tile")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#nat_cov_4class <- as.factor(rast(in_nlcd))

r_6class <- as.factor(rast(in_nlcd))
print(check_landscape(r_6class))

class_map <- c(
  "1" = "water", 
  "2" = "dev", 
  "3" = "forest", 
  "4" = "herb", 
  "5" = "crop",
  "6" = "wetland"
)

# 1. Create non-overlapping tile grids (5km, 25km, 50km)
scales_m  <- c("5km" = 5000, "25km" = 25000, "50km" = 50000)
class_metrics <- c("lsm_c_shape_mn", "lsm_c_clumpy", "lsm_c_pland", "lsm_c_ed")
land_metrics  <- c("lsm_l_split", "lsm_l_contag")
all_metrics   <- c(land_metrics, class_metrics)
gdal_opts     <- c("COMPRESS=LZW", "TILED=YES")
templates <- lapply(scales_m, function(s) rast(ext(r_6class), resolution = s, crs = crs(r_6class)))
grids     <- lapply(templates, as.polygons)

# 2. Safe tile calculation function
calc_metric_per_tile <- function(raster_in, grid_in, metric, class_id = NULL) {
  values_vec <- rep(NA_real_, length(grid_in))
  
  for (i in seq_len(length(grid_in))) {
    tile <- try(crop(raster_in, grid_in[i], mask = TRUE), silent = TRUE)
    if (inherits(tile, "try-error") || all(is.na(values(tile)))) next
    
    present <- unique(values(tile))
    present <- present[!is.na(present)]
    
    if (!is.null(class_id) && !(class_id %in% present)) {
      values_vec[i] <- 0
      next
    }
    
    is_homog <- length(present) == 1
    lsm <- calculate_lsm(tile, what = list(metric))
    
    if (nrow(lsm) == 0 || all(!is.finite(lsm$value))) {
      if (is.null(class_id)) {
        values_vec[i] <- switch(metric, "lsm_l_split" = 1, "lsm_l_contag" = 100, NA_real_)
      } else {
        # Homogeneous 100% target class -> CLUMPY = 1, PLAND = 100, others = 0
        values_vec[i] <- switch(metric, "lsm_c_clumpy" = 1, "lsm_c_pland" = 100, 0)
      }
      next
    }
    
    if (!is.null(class_id)) {
      val <- lsm$value[lsm$level == "class" & lsm$class == class_id]
      values_vec[i] <- if (length(val) == 0 || !is.finite(val[1])) 0 else val[1]
    } else {
      values_vec[i] <- if (is_homog) {
        switch(metric, "lsm_l_split" = 1, "lsm_l_contag" = 100, lsm$value[1])
      } else {
        lsm$value[1]
      }
    }
  }
  
  grid_out <- grid_in
  grid_out$metric_val <- values_vec
  return(grid_out)
}

# 3. Run across scales and rasterize directly
class_metrics <- c("lsm_c_shape_mn", "lsm_c_clumpy", "lsm_c_pland", "lsm_c_ed")
land_metrics  <- c("lsm_l_split", "lsm_l_contag")
gdal_opts     <- c("COMPRESS=LZW", "TILED=YES")

for (scale_name in names(grids)) {
  grid <- grids[[scale_name]]
  tmpl <- templates[[scale_name]]
  
  for (m in land_metrics) {
    out_name <- paste0(scale_name, "_", m, ".tif")
    message(Sys.time(), " -> ", out_name)
    res_poly <- calc_metric_per_tile(r_6class, grid, m)
    r_out    <- rasterize(res_poly, tmpl, field = "metric_val")
    writeRaster(r_out, file.path(out_dir, out_name), overwrite = TRUE, gdal = gdal_opts)
  }
  
  # 4. Loop over all 6 classes (cls_id = "1"..."6") inest of hardcoded class_id
  for (m in class_metrics) {
    for (cls_id in names(class_map)) {
      cls_name <- class_map[[cls_id]]
      out_name <- paste0(scale_name, "_", m, "_", cls_name, ".tif")
      message(Sys.time(), " -> ", out_name)
      res_poly <- calc_metric_per_tile(r_6class, grid, m, class_id = as.numeric(cls_id))
      r_out <- rasterize(res_poly, tmpl, field = "metric_val")
      writeRaster(r_out, file.path(out_dir, out_name), overwrite = TRUE, gdal = gdal_opts)
    }
  }
}

