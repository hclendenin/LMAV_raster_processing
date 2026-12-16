scripts/
├── 01_spatial_preparation/
│   ├── 01_reclassify_nlcd.R          # From Script #1 (reproject to 30m EPSG:26915, 6-class & 4-class NLCD)
│   └── 02_prep_clark_and_coords.R    # From Script #2 (align Clark distances, RSF cost surfaces, UTM15N coords)
├── 02_landscape_metrics/
│   ├── 01_sliding_window_lsm.R       # From Script #7 + #10 (5km, 25km, 50km window_lsm on 6-class NLCD)
│   └── 02_fixed_tile_lsm.R           # From Script #4 (5km, 25km, 50km tile metrics on 4-class NLCD)
├── 03_raster_QA/
│   ├── 01_fix_clumpy_and_na.R        # From Script #16 + #10 (mask CLUMPY < -1, fill valid_mask NAs, snap to 463m)
│   └── 02_audit_and_summarize.R      # From Script #17 + audit script (CRS/origin/NA-mask check + Excel summary)
├── 04_sampling_extraction/
│   └── 01_extract_site_values.R      # From Script #20 (extract covariates at bear coords + 3x3 NA check)
├── 05_model_fitting/
│   ├── 01_fit_radish_mlpe.R          # (To be added/reconstructed from your radish model calls)
│   └── 02_run_circuitscape_jl.R      # From Script #24 (Julia pairwise resistance surfaces)
├── 06_model_summaries/
│   └── 01_extract_radish_models.R    # From Script #23 + #22 (ztable, 85% CIs, AIC weights, rho > 0.99 flags)
└── 07_figures/
    ├── 01_plot_metric_panels.R       # From Script #26 + #5 (3x6 multi-metric panels & multi-scale comparisons)
    ├── 02_plot_model_effects.R       # From Script #6 + #13 + #21 (coefficients, AIC facets, marginal/interaction SVGs)
    └── 03_plot_conductance_maps.R    # From Script #27 (fitted log-conductance TIFF/ASC/plots)
