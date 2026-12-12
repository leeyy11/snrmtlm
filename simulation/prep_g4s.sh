#!/bin/bash
# Submit from this folder: sbatch --partition=<partition> prep_g4s.sh
#SBATCH --time=12:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --output=logs/prepg4s-%j.out
## the whole G4-S pre-array chain in order; stops at the first failure.
IMG=/projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif
set -e
cd "${SLURM_SUBMIT_DIR:-.}"
srun apptainer exec $IMG Rscript g4s_cat.R calibrate
srun apptainer exec $IMG Rscript g4s_cat.R reduce
srun apptainer exec $IMG Rscript g4s_cat.R wiring
srun apptainer exec $IMG Rscript g4s_cat.R truths
echo "G4-S prep chain complete -- submit the cells with: bash submit_g4s.sh"
