#!/bin/bash
#SBATCH --array=1-300
#SBATCH --job-name=hFDR
#SBATCH --cpus-per-task=20
#SBATCH --mem=128G
#SBATCH --time=48:00:00



# Load R module
module load R/4.4.2
crun.R Rscript hFDR_.2_.9_q20_.30_.90_final_EC.100.R