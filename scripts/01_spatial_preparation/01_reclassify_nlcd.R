library(terra)

# Keep terra memory usage safe and stream temporary chunks to fast local /tmp
terraOptions(memfrac = 0.5, tempdir = "/tmp")

args <- commandArgs(trailingOnly = TRUE)
in_nlcd     <- ifelse(length(args) >= 1, args[1], "00_inputs/FullClasses_LMAV_NLCD_25k.tif")
template_fn <- ifelse(length(args) >= 2, args[2], "/project/hrclndnn/landgen/landcover/lndcvr_463.asc")
out_dir     <- ifelse(length(args) >= 3, args[3], "01_spatial_preparation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

target_crs <- "EPSG:26915"
aea_wgs84  <- "+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

r    <- rast(in_nlcd)
tmpl <- rast(template_fn)

if (crs(tmpl) == "") crs(tmpl) <- target_crs

if (grepl("AEA_WGS84", crs(r), ignore.case = TRUE) || crs(r) == "") {
  message("[", Sys.time(), "] Assigning explicit Conus Albers WGS84 definition to input NLCD...")
  crs(r) <- aea_wgs84
}

# 1. Reclassify FIRST (shrinks raster to 1-byte integers before reprojection)
message("[", Sys.time(), "] Reclassifying raw NLCD into 6-class and 4-class integer grids...")
m_6class <- matrix(c(
  11, 1,                      # Open Water
  21, 2, 22, 2, 23, 2, 24, 2, # Developed
  31, 4,                      # Barren -> Open/Herbaceous
  41, 3, 42, 3, 43, 3,        # Forest
  52, 4, 71, 4, 81, 4,        # Shrub/Grassland/Pasture
  82, 5,                      # Crops
  90, 6, 95, 6                # Wetlands
), ncol = 2, byrow = TRUE)

r_6class_raw <- classify(r, m_6class, others = NA, datatype = "INT1U")

m_4class <- matrix(c(
  11, 1,                                                  # Open Water
  21, 2, 22, 2, 23, 2, 24, 2,                             # Developed
  31, 3, 41, 3, 42, 3, 43, 3, 52, 3, 71, 3, 90, 3, 95, 3, # Natural Cover + Barren
  81, 4, 82, 4                                            # Agriculture
), ncol = 2, byrow = TRUE)

r_4class_raw <- classify(r, m_4class, others = NA, datatype = "INT1U")
rm(r); gc()

# 2. Project & snap 1-byte integer rasters to exact 30m EPSG:26915 grid
message("[", Sys.time(), "] Projecting 6-class & 4-class rasters to exact 30m EPSG:26915...")
r_6class <- project(r_6class_raw, target_crs, res = 30, method = "near", datatype = "INT1U")
rm(r_6class_raw); gc()

r_4class <- project(r_4class_raw, target_crs, res = 30, method = "near", datatype = "INT1U")
rm(r_4class_raw); gc()

# Attach factor RAT tables
r_6class <- as.factor(r_6class)
levels(r_6class)[[1]] <- data.frame(
  ID = 1:6,
  Class_Name = c("Open Water", "Developed", "Forest",
                 "Shrub/Grassland/Pasture", "Crops", "Wetlands")
)

r_4class <- as.factor(r_4class)
levels(r_4class)[[1]] <- data.frame(
  ID = 1:4,
  Class_Name = c("Open Water", "Developed", "Natural Cover", "Agriculture")
)

# 3. Consistent Modal Aggregation
agg_modal <- function(x, fact_n) {
  out <- aggregate(x, fact = fact_n, fun = "modal", na.rm = TRUE, expand = FALSE)
  if (is.factor(x)) levels(out)[[1]] <- levels(x)[[1]]
  return(out)
}

message("[", Sys.time(), "] Aggregating to 500m and 1km grids...")
r_500m_6class <- agg_modal(r_6class, 17)
r_1km_6class  <- agg_modal(r_6class, 33)
r_500m_4class <- agg_modal(r_4class, 17)

gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
writeRaster(r_6class,      file.path(out_dir, "NLCD_30m_6classes.tif"),  overwrite = TRUE, gdal = gdal_opts, datatype = "INT1U")
writeRaster(r_500m_6class, file.path(out_dir, "NLCD_500m_6classes.tif"), overwrite = TRUE, gdal = gdal_opts, datatype = "INT1U")
writeRaster(r_1km_6class,  file.path(out_dir, "NLCD_1km_6classes.tif"),  overwrite = TRUE, gdal = gdal_opts, datatype = "INT1U")
writeRaster(r_4class,      file.path(out_dir, "NLCD_30m_4classes.tif"),  overwrite = TRUE, gdal = gdal_opts, datatype = "INT1U")
writeRaster(r_500m_4class, file.path(out_dir, "NLCD_500m_4classes.tif"), overwrite = TRUE, gdal = gdal_opts, datatype = "INT1U")

message("[", Sys.time(), "] Stage 01a (NLCD reclassification) complete.")
