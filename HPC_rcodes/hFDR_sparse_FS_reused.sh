#!/bin/bash
#SBATCH --array=1-1
#SBATCH --job-name=hFDR_fs_reused_seed26
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=fs_reused_seed26_%A_%a.out
module load R/4.4.2
cd "$SLURM_SUBMIT_DIR"
crun.R Rscript hFDR.sparse_individual_FS_reused.R
