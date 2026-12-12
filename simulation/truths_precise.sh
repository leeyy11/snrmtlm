#!/bin/bash
#SBATCH -J truthsP_${LAYER}
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=12G
#SBATCH -t 24:00:00
#SBATCH -o logs/truthsP_%x-%j.out
#SBATCH --mail-type=END,FAIL
# Precise targets: LAYER=G3 sbatch --partition=<partition> --export=ALL truths_precise.sh
#                  LAYER=G2 ...   (fast; writes the file for scorer uniformity)
mkdir -p logs
: "${RPSI:=150}" "${RTAU:=10}"
srun apptainer run /projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif Rscript array_truths_precise.R $LAYER $RPSI $RTAU
