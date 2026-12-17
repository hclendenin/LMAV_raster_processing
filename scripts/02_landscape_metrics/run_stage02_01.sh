#!/bin/bash
#SBATCH --job-name=lmav_stage02_tile
#SBATCH --partition=acomputeq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/stage02_tile_%j.out
#SBATCH --error=logs/stage02_tile_%j.err

mkdir -p logs 02_landscape_metrics/fixed_tile

module purge
module load spack/0.21.0
module load R/4.3.2/gcc.13.2.0 geos/3.12.0-ar4rn7v gdal/3.7.3-fneofzr

echo "Starting Stage 02 (Fixed tile metrics) at $(date)"
Rscript scripts/02_landscape_metrics/02_fixed_tile_lsm.R \
  01_spatial_preparation/NLCD_500m_4classes.tif \
  02_landscape_metrics/fixed_tile

echo "Stage 02 (Fixed tile) finished at $(date)"
