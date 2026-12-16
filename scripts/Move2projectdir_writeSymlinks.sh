# 1. Create the shared storage root on /project/hrclndnn/
PROJECT_DATA="/project/hrclndnn/LMAV_raster_processing_data"
mkdir -p "$PROJECT_DATA"/{00_inputs,01_spatial_preparation,02_landscape_metrics,03_raster_QA,04_sampling_extraction,05_model_fitting,06_model_summaries,07_figures,08_outputs}

# 2. Move any files already created in 00_inputs and 01_spatial_preparation over to /project
mv 00_inputs/* "$PROJECT_DATA/00_inputs/" 2>/dev/null || true
mv 01_spatial_preparation/* "$PROJECT_DATA/01_spatial_preparation/" 2>/dev/null || true

# 3. Remove the empty local folders and replace them with symlinks to /project
for dir in 00_inputs 01_spatial_preparation 02_landscape_metrics 03_raster_QA \
           04_sampling_extraction 05_model_fitting 06_model_summaries 07_figures 08_outputs; do
    rm -rf "$dir"
    ln -s "$PROJECT_DATA/$dir" "$dir"
done

# 4. Verify the symlinks point to /project/hrclndnn/
ls -ld 0*
