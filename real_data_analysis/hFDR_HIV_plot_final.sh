#!/bin/bash
#SBATCH --array=1-16
#SBATCH --job-name=hFDR
#SBATCH --cpus-per-task=20
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err

cd "$SLURM_SUBMIT_DIR"
mkdir -p "$SLURM_SUBMIT_DIR/logs"

# Load R module
module load R/4.4.2
crun.R Rscript hFDR_HIV_plot_final.R