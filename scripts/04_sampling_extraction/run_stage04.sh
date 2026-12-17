#!/bin/bash
#SBATCH --job-name=lmav_stage04
#SBATCH --partition=acomputeq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=324
#SBATCH --time=01:00:00
#SBATCH --output=logs/stage04_%j.out
#SBATCH --error=logs/stage04_%j.err

mkdir -p logs 04_sampling_extraction

module purge
module load spack/0.21.0
module load R/4.3.2/gcc.13.2.0 geos/3.12.0-ar4rn7v gdal/3.7.3-fneofzr

echo "Starting Stage 04 (final raster QC & pre-radish prep) at $(date)"
Rscript scripts/04_sampling_extraction/01_prep_and_qc_radish_inputs.R 

echo "Stage 04 (Raster QC and Radish prep) finished at $(date)"
