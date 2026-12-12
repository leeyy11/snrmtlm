#!/bin/bash
#SBATCH -J icewire
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=8G
#SBATCH -t 12:00:00
#SBATCH -o logs/icewire-%j.out
#SBATCH --mail-type=END,FAIL
# The ICE wiring check (censoring on and off vs the oracle).
# Submit: sbatch --partition=<partition> wiring_check.sh
mkdir -p logs
srun apptainer run /projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif Rscript ice_wiring_check.R G3 20000 400
