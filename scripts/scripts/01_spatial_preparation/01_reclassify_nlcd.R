#Enforces exact 30 m square pixels in NAD83 / UTM Zone 15N (EPSG:26915) before aggregating (fixing the 32.92 × 33.44 m pixel distortion).
#Keeps others = NA so background pixels outside the LMAV study boundary are never overwritten with 0.
#Assigns Barren (31) explicitly (check the inline comment if you want 31 set to NA instead).
#Uses consistent expand = FALSE across all modal aggregations so 500 m and 1 km outputs share identical dimensions.

library(terra)

args <- commandArgs(trailingOnly = TRUE)
in_nlcd <- ifelse(length(args) >= 1, args[1], "00_inputs/FullClasses_LMAV_NLCD_25k.tif")
out_dir <- ifelse(length(args) >= 2, args[2], "01_spatial_preparation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("[", Sys.time(), "] Loading raw NLCD: ", in_nlcd)
r <- rast(in_nlcd)

# 1. Verify CRS & enforce exact 30m square pixels in UTM Zone 15N (EPSG:26915)
if (crs(r, describe = TRUE)$code != "26915" || !all(round(res(r), 4) == 30)) {
  message("[", Sys.time(), "] Reprojecting/snapping NLCD to exact 30m EPSG:26915 grid...")
  r <- project(r, "EPSG:26915", res = 30, method = "near")
}

# Clean NaNs to true NA
r[is.nan(r)] <- NA

# 2. 6-Class NLCD Reclassification (preserves study-area NA mask)
# Note: Barren (31) is grouped into Class 4 (Open/Herb); set to NA if intentionally excluded
m_6class <- matrix(c(
  11, 1,                      # Open Water
  21, 2, 22, 2, 23, 2, 24, 2, # Developed
  31, 4,                      # Barren
  41, 3, 42, 3, 43, 3,        # Forest
  52, 4, 71, 4, 81, 4,        # Shrub/Grassland/Pasture
  82, 5,                      # Crops
  90, 6, 95, 6                # Wetlands
), ncol = 2, byrow = TRUE)

r_6class <- classify(r, m_6class, others = NA)
r_6class <- as.factor(r_6class)
levels(r_6class)[[1]] <- data.frame(
  ID = 1:6,
  Class_Name = c(
    "Open Water",
    "Developed",
    "Forest",
    "Shrub/Grassland/Pasture",
    "Crops",
    "Wetlands"
  )
)

# 3. 4-Class NLCD Reclassification (for fixed-tile Natural Cover metrics)
m_4class <- matrix(c(
  11, 1,                                           # Open Water
  21, 2, 22, 2, 23, 2, 24, 2,                      # Developed
  31, 2,                                           # Barren
  41, 3, 42, 3, 43, 3, 52, 3, 71, 3, 90, 3, 95, 3, # Natural Cover
  81, 4, 82, 4                                     # Agriculture
), ncol = 2, byrow = TRUE)

r_4class <- classify(r, m_4class, others = NA)
r_4class <- as.factor(r_4class)
levels(r_4class)[[1]] <- data.frame(
  ID = 1:4,
  Class_Name = c("Open Water", "Developed", "Natural Cover", "Agriculture")
)

# 4. Consistent Modal Aggregation (expand = FALSE enforces identical row/col grids)
agg_modal <- function(x, fact_n) {
  out <- aggregate(x, fact = fact_n, fun = "modal", na.rm = TRUE, expand = FALSE)
  if (is.factor(x)) levels(out)[[1]] <- levels(x)[[1]]
  return(out)
}

message("[", Sys.time(), "] Aggregating 6-class and 4-class rasters...")
r_500m_6class <- agg_modal(r_6class, 17)  # 17 * 30m = 510m (~0.5 km)
r_1km_6class  <- agg_modal(r_6class, 33)  # 33 * 30m = 990m (~1.0 km)
r_500m_4class <- agg_modal(r_4class, 17)

# 5. Save compressed GeoTIFFs
gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
writeRaster(r_6class,      file.path(out_dir, "NLCD_30m_6classes.tif"),  overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_500m_6class, file.path(out_dir, "NLCD_500m_6classes.tif"), overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_1km_6class,  file.path(out_dir, "NLCD_1km_6classes.tif"),  overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_4class,      file.path(out_dir, "NLCD_30m_4classes.tif"),  overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_500m_4class, file.path(out_dir, "NLCD_500m_4classes.tif"), overwrite = TRUE, gdal = gdal_opts)

message("[", Sys.time(), "] Stage 01a (NLCD reclassification) complete.")
