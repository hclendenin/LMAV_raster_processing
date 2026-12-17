#!/bin/bash
#SBATCH --job-name=lmav_stage02
#SBATCH --partition=acomputeq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/stage02_%j.out
#SBATCH --error=logs/stage02_%j.err

module purge
module load spack/0.21.0
module load R/4.3.2/gcc.13.2.0 geos/3.12.0-ar4rn7v gdal/3.7.3-fneofzr

Rscript scripts/01_spatial_preparation/02_prep_coords_and_covariates.R \
  /project/hrclndnn/landgen/LMAV_coords.txt \
  /project/hrclndnn/landgen/LMAV_popkin_pairwiseFST.txt \
  /project/hrclndnn/landgen/LMAV_fst.rds \
  /project/hrclndnn/landgen/landcover/lndcvr_463.asc \
  01_spatial_preparation

Rscript scripts/01_spatial_preparation/verification.R
