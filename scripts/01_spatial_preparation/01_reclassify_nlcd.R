#Enforces exact 30 m square pixels in NAD83 / UTM Zone 15N (EPSG:26915) before aggregating (fixing the 32.92 × 33.44 m pixel distortion).
#Keeps others = NA so background pixels outside the LMAV study boundary are never overwritten with 0.
#Uses consistent expand = FALSE across all modal aggregations so 500 m and 1 km outputs share identical dimensions.

library(terra)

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

# 1. Enforce exact 30m square pixels in the template's CRS
if (!same.crs(r, tmpl) || !all(round(res(r), 4) == 30)) {
  message("[", Sys.time(), "] Projecting/snapping NLCD to exact 30m template CRS...")
  r <- project(r, target_crs, res = 30, method = "near")
}

r[is.nan(r)] <- NA

# 2. 6-Class NLCD Reclassification (Barren 31 grouped with Open/Herb Class 4)
m_6class <- matrix(c(
  11, 1,                      # Open Water
  21, 2, 22, 2, 23, 2, 24, 2, # Developed
  31, 4,                      # Barren -> Open/Herbaceous
  41, 3, 42, 3, 43, 3,        # Forest
  52, 4, 71, 4, 81, 4,        # Shrub/Grassland/Pasture
  82, 5,                      # Crops
  90, 6, 95, 6                # Wetlands
), ncol = 2, byrow = TRUE)

r_6class <- as.factor(classify(r, m_6class, others = NA))
levels(r_6class)[[1]] <- data.frame(
  ID = 1:6,
  Class_Name = c("Open Water", "Developed", "Forest",
                 "Shrub/Grassland/Pasture", "Crops", "Wetlands")
)

# 3. 4-Class NLCD Reclassification (Barren 31 grouped with Natural Cover Class 3)
m_4class <- matrix(c(
  11, 1,                                                  # Open Water
  21, 2, 22, 2, 23, 2, 24, 2,                             # Developed
  31, 3, 41, 3, 42, 3, 43, 3, 52, 3, 71, 3, 90, 3, 95, 3, # Natural Cover + Barren
  81, 4, 82, 4                                            # Agriculture
), ncol = 2, byrow = TRUE)

r_4class <- as.factor(classify(r, m_4class, others = NA))
levels(r_4class)[[1]] <- data.frame(
  ID = 1:4,
  Class_Name = c("Open Water", "Developed", "Natural Cover", "Agriculture")
)

# 4. Consistent Modal Aggregation
agg_modal <- function(x, fact_n) {
  out <- aggregate(x, fact = fact_n, fun = "modal", na.rm = TRUE, expand = FALSE)
  if (is.factor(x)) levels(out)[[1]] <- levels(x)[[1]]
  return(out)
}

r_500m_6class <- agg_modal(r_6class, 17)
r_1km_6class  <- agg_modal(r_6class, 33)
r_500m_4class <- agg_modal(r_4class, 17)

gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
writeRaster(r_6class,      file.path(out_dir, "NLCD_30m_6classes.tif"),  overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_500m_6class, file.path(out_dir, "NLCD_500m_6classes.tif"), overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_1km_6class,  file.path(out_dir, "NLCD_1km_6classes.tif"),  overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_4class,      file.path(out_dir, "NLCD_30m_4classes.tif"),  overwrite = TRUE, gdal = gdal_opts)
writeRaster(r_500m_4class, file.path(out_dir, "NLCD_500m_4classes.tif"), overwrite = TRUE, gdal = gdal_opts)
