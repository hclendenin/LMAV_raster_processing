# LMAV_raster_processing
Process rasters to generate new layers based on landscape metrics, etc., for subsequent landgen modeling

Proposed structure:
landscape-genetics-pipeline/
├── .gitignore                 # Ignore large rasters, caches, and workflow logs
├── README.md                  # Project overview and setup instructions
├── Snakefile                  # (Or main.nf) Pipeline entry point
├── config/
│   └── config.yaml            # CRS, target resolution, NLCD classes, buffer radii
├── envs/                      # Reproducible software environments
│   ├── geospatial.yaml        # R + terra, sf, landscapemetrics, gdal
│   └── radish.yaml            # R + radish / terradish
├── data/                      # Git-ignored (except small reference files)
│   ├── raw/                   # Raw NLCD downloads, DEMs, sampling coordinates
│   ├── interim/               # Reprojected, cropped, aligned rasters
│   └── processed/             # Standardized surfaces ready for radish
├── scripts/                   # Modular, single-purpose scripts
│   ├── 01_audit_rasters.R     # Your existing QA/QC audit script
│   ├── 02_align_crop.R        # Reproject, snap to template grid, mask NAs
│   ├── 03_calc_metrics.R      # Moving-window landscapemetrics calculations
│   └── 04_prep_radish.R       # Z-score scaling, factor RATs, final QA check
└── results/                   # Model outputs, summary tables, diagnostic plots
