#!/bin/bash
# Submit from this folder: sbatch --partition=<partition> run_hsm_benchmark_rerun.sh
#SBATCH --job-name=hsm_bench
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=logs/hsm_bench-%j.out
cd "${SLURM_SUBMIT_DIR:-.}"
IMG=/projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif
echo "using image: $IMG"
srun apptainer exec "$IMG" Rscript hsm_benchmark_rerun.R 500 6000
