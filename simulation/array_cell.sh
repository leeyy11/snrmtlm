#!/bin/bash
#SBATCH -J arrV4_${LAYER}_c${CELL}
#SBATCH --array=1-20
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=6G
#SBATCH -t 24:00:00
#SBATCH -o logs/array_%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
mkdir -p logs
export REPS_PER_TASK=25
srun apptainer run /projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif Rscript run_array.R $LAYER $CELL $SLURM_ARRAY_TASK_ID
