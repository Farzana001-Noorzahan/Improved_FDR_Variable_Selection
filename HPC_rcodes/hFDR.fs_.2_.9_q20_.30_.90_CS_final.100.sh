#!/bin/bash
#SBATCH --array=1-60
#SBATCH --job-name=hFDR_fs
#SBATCH --cpus-per-task=2            # OPTIMIZED: Matches n_cores = 2 in your R script
#SBATCH --mem=16G                     # OPTIMIZED: 16G is plenty for 5 sequential seeds
#SBATCH --time=24:00:00               # OPTIMIZED: 24 hours is plenty for 5 seeds
#SBATCH --output=fs_job_%A_%a.out

# Load R module
module load R/4.4.2

# Run the script
crun.R Rscript hFDR.fs_.2_.9_q20_.30_.90_CS_final.100.R