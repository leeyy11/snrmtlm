#!/bin/bash
#SBATCH -J arrCAT_${CONFIG}_c${CELL}
#SBATCH --array=1-20
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=6G
#SBATCH -t 24:00:00
#SBATCH -o logs/arraycat_%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
# One (config, cell) of the G4 array: 20 tasks x 25 reps = 500.
#   CONFIG=G4P CELL=1 sbatch --partition=<partition> --export=ALL array_cell_cat.sh
mkdir -p logs
export REPS_PER_TASK=25
srun apptainer run /projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif Rscript run_array_cat.R $CONFIG $CELL $SLURM_ARRAY_TASK_ID
