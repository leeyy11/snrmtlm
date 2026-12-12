#!/bin/bash
#SBATCH -J prepCAT
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=16G
#SBATCH -t 12:00:00
#SBATCH -o logs/prepcat-%j.out
#SBATCH --mail-type=END,FAIL
# Pre-array chain, in order, stopping at the first failure:
#   smoke -> calibrate -> gates (reduce, wiring, detect, overlap) -> truths x 4
#   sbatch --partition=<partition> prep_cat.sh
mkdir -p logs; set -e
IMG=/projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif
R="srun apptainer run $IMG Rscript"
$R smoke_cat.R
$R calibrate_cat.R
$R gates_cat.R reduce
$R gates_cat.R wiring
$R gates_cat.R detect
$R gates_cat.R overlap
for CFG in G4null G4P G4N G4R; do $R array_truths_cat.R $CFG; done
echo "prep_cat chain complete: par_cat.rds + array_truths_cat_*.rds written; the array can now be submitted"
