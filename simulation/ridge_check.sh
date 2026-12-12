#!/bin/bash
#SBATCH -J ridgechk
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=8G
#SBATCH -t 2:00:00
#SBATCH -o logs/ridgechk-%j.out
#SBATCH --mail-type=END,FAIL
# Ridge-shrinkage diagnostic for the common G3 psi offset (one job does
# G3 cell 1, G3 cell 2 and G2 cell 1, 20 production replicates each).
#   sbatch --partition=<partition> ridge_check.sh
# Variables: NREP (default 20), CELLS_G3 (default "1 2").
mkdir -p logs
: "${NREP:=20}" "${CELLS_G3:=1 2}"
IMG=/projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif
for c in $CELLS_G3; do
  srun apptainer run $IMG Rscript ridge_check.R G3 $c $NREP
done
srun apptainer run $IMG Rscript ridge_check.R G2 1 $NREP
echo "ridge check done: ridge_check_G3_cell*.rds, ridge_check_G2_cell1.rds"
