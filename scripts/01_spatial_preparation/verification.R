library(terra)
library(sf)

# 1. Confirm all expected Stage 01 files exist
print(list.files("01_spatial_preparation"))

# 2. Verify >= 25 km buffer clearance around all 61 bear coordinates
nlcd_500 <- rast("01_spatial_preparation/NLCD_500m_6classes.tif")
pts      <- readRDS("01_spatial_preparation/LMAV_points_utm15n.rds")
e_nlcd   <- ext(nlcd_500)
bb_pts   <- st_bbox(pts)

cat("Buffer clearance (km) -> West:", (bb_pts["xmin"] - e_nlcd$xmin)/1000,
    "| East:", (e_nlcd$xmax - bb_pts["xmax"])/1000,
    "| South:", (bb_pts["ymin"] - e_nlcd$ymin)/1000,
    "| North:", (e_nlcd$ymax - bb_pts["ymax"])/1000, "\n")

# 3. Verify aligned 463 m covariates stack cleanly
cov_files <- list.files("01_spatial_preparation", pattern = "_463_aligned\\.tif$", full.names = TRUE)
cov_stack <- rast(cov_files)
cat("Aligned 463m stack layers:", nlyr(cov_stack), "| Dims:", dim(cov_stack)[1:2], "\n")


