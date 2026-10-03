#!/bin/bash
#SBATCH --array=1-4
#SBATCH --job-name=hFDR_sparse
#SBATCH --cpus-per-task=2            # CHANGED: Lowered from 20 to 2
#SBATCH --mem=16G                     # CHANGED: Lowered from 128G to 16G (or 32G max)
#SBATCH --time=12:00:00               # CHANGED: Optimized walltime limit
#SBATCH --output=hFDR_sparse_%A_%a.out

# Load R module
module load R/4.4.2

# Execute the array task
crun.R Rscript hFDR.sparse_.2_.9_q20_final.R