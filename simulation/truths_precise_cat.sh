#!/bin/bash
#SBATCH -J truthsCAT
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=24G
#SBATCH -t 24:00:00
#SBATCH -o logs/truthscat-%j.out
#SBATCH --mail-type=END,FAIL
# PRECISE G4 targets (analogue of array_truths_precise): psi_proj at PSI_N x PSI_SEEDS.
# Overwrites array_truths_cat_<config>.rds from the prep chain (4e5 x 2 quick targets).
#   sbatch --partition=<partition> truths_precise_cat.sh
mkdir -p logs; set -e
export PSI_N=${PSI_N:-2e6} PSI_SEEDS=${PSI_SEEDS:-6}
IMG=/projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif
for CFG in G4null G4P G4N G4R; do
  srun apptainer run $IMG Rscript array_truths_cat.R $CFG
done
echo "precise truths done: array_truths_cat_*.rds (PSI_N=$PSI_N x PSI_SEEDS=$PSI_SEEDS)"
