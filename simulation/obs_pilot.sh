#!/bin/bash
#SBATCH -J obs_pilot
#SBATCH --cpus-per-task=10
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=4G
#SBATCH -t 12:00:00
#SBATCH -o logs/obs_pilot-%j.out
#SBATCH --mail-type=END,FAIL
# Compact pilot table (G2 V1, 50 reps, S=100) from saved replicate-level output.
mkdir -p logs
srun apptainer run /projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif Rscript pilot_table.R
