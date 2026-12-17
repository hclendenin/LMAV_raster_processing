# LMAV Bears Landscape Genetics Pipeline (`LMAV_bears`)

End-to-end reproducible workflow to reprocess NLCD land cover, compute multi-scale landscape metrics (via r package landscapemetrics), validate raster alignment, and format to connect to related RADISH snakemake pipeline to fit and compare landscape genetic models for Louisiana black bears in the Lower Mississippi Alluvial Valley (LMAV).

Analysis notes:
NAD8e3/UTM Zone 15N (EPSG: 26915) is preferred projection for LMAV; inputs and intermediate files are standardized to this projection

Coordinates and FST matrix for samples generated separately, documentation TBD. 

## Pipeline Architecture
All scripts live in scripts/ directories mirrored by stage number and write outputs to corresponding git-ignored stage directories:

| Stage | Directory | Purpose |
|   00.  | 00_inputs/ | Symlinked raw NLCD (`lndcvrNLCD.asc`), distance/cost layers, shapefiles, and bear sampling coordinates |

|   01.  | 01_spatial_preparation/ | 6-category NLCD reclassification, spatial aggregation (`463 m` grid), and distance/cost standardization |

|   02.  | 02_landscape_metrics/ | Fixed-tile and sliding-window (5 km, 25 km, 50 km) calculations for landscape metrics (RADISH models focus on clumpy, pland, and shape_mn |

|   03.  | 03_raster_QA/ | Automated `CLUMPY` edge/NA corrections, CRS/origin/NA-mask verification, and cell-count audits |

|   04.  | 04_sampling_extraction/ | Covariate extraction at sampling coordinates, final raster QC, and prep to output to Radish snakemake pipeline |


## External Cluster Data Sources
Source rasters are stored outside Git on shared cluster storage and referenced via `config/config.yaml`:
- `/project/hrclndnn/landgen/` (NLCD base layers, distance surfaces, riparian rasters, Clark sex-specific cost surfaces, and legacy Fragstats outputs for QA comparison)
- `/project/pdchnsky/LMAV/ascii/LMAV_layers/` (`dist_ag_463_nozero.asc`)
