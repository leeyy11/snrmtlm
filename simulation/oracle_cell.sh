#!/bin/bash
#SBATCH -J orcV4_${LAYER}_c${CELL}
#SBATCH --array=1-25
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=6G
#SBATCH -t 24:00:00
#SBATCH -o logs/oracle_%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
# V5* survivor-conditioned oracle duplicate: 25 tasks x 20 reps = 500, same seeds as the arrays.
# Submit: LAYER=G3 CELL=5 sbatch --partition=<partition> --export=ALL oracle_cell.sh
#   (optional consistency check: LAYER=G2 CELL=5 ...)
mkdir -p logs
export REPS_PER_TASK=20 ORACLE_NSIM=200
srun apptainer run /projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif Rscript run_oracle.R $LAYER $CELL $SLURM_ARRAY_TASK_ID
