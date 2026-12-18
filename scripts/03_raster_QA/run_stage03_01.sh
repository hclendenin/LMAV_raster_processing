#!/bin/bash
#SBATCH --job-name=lmav_stage03_qa
#SBATCH --partition=acomputeq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/stage03_qa_%j.out
#SBATCH --error=logs/stage03_qa_%j.err

mkdir -p logs 03_raster_QA/

module purge
module load spack/0.21.0
module load R/4.3.2/gcc.13.2.0 geos/3.12.0-ar4rn7v gdal/3.7.3-fneofzr

echo "Starting Stage 03 (Raster QA) at $(date)"
Rscript sscripts/03_raster_QA/01_qa_and_align_fixed_rasters.R \
  02_landscape_metrics/fixed_tile \
  /project/hrclndnn/landgen/landcover/lndcvr_463.asc \
  01_spatial_preparation/LMAV_points_utm15n.rds \
  03_raster_QA

echo "Stage 03 (Raster QA) finished at $(date)"
