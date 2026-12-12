#!/bin/bash
## submits the 40 G4-S tasks (2 cells x 20 tasks x 25 reps); run AFTER
##   Rscript g4s_cat.R calibrate ; reduce ; wiring ; truths   all pass.
# Partition: set PARTITION to use a specific one, e.g.  PARTITION=<partition> bash submit_g4s.sh
IMG=/projects/community/singularity.images/rstudio/R4.5.1_Rstudio_updated.sif
mkdir -p logs
for cell in 1 2; do for task in $(seq 1 20); do
  sbatch ${PARTITION:+--partition=$PARTITION} --time=24:00:00 --mem-per-cpu=8G \
    -o logs/g4s-c${cell}-t${task}-%j.out \
    --wrap="apptainer exec $IMG Rscript g4s_cat.R run $cell $task"
done; done
echo "submitted 40 G4-S tasks; afterwards: Rscript g4s_cat.R tables"
