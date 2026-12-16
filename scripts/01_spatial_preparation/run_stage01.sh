#!/bin/bash
#SBATCH --job-name=lmav_stage01
#SBATCH --partition=acomputeq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/stage01_%j.out
#SBATCH --error=logs/stage01_%j.err

mkdir -p logs 01_spatial_preparation

module purge
module load spack/0.21.0
module load R/4.3.2/gcc.13.2.0 geos/3.12.0-ar4rn7v gdal/3.7.3-fneofzr

echo "Starting Stage 01a (NLCD reclassification) at $(date)"
Rscript scripts/01_spatial_preparation/01_reclassify_nlcd.R \
  00_inputs/FullClasses_LMAV_NLCD_25k.tif \
  /project/hrclndnn/landgen/landcover/lndcvr_463.asc \
  01_spatial_preparation

echo "Starting Stage 01b (Coords & 463m covariates) at $(date)"
Rscript scripts/01_spatial_preparation/02_prep_coords_and_covariates.R \
  /project/hrclndnn/landgen/LMAV_coords.txt \
  /project/hrclndnn/landgen/LMAV_popkin_pairwiseFST.txt \
  /project/hrclndnn/landgen/LMAV_fst.rds \
  /project/hrclndnn/landgen/landcover/lndcvr_463.asc \
  01_spatial_preparation

echo "Stage 01 finished at $(date)"
