#!/bin/bash
# Submit the full G4 array (19 config-cells x 20 tasks).
# Prerequisites (all must have passed): calibrate_cat.R, gates_cat.R all, array_truths_cat.R x 4.
# Partition: set PARTITION to use a specific one, e.g.  PARTITION=<partition> bash submit_all_cat.sh
for C in 1 2 3 4 5 6 7; do CONFIG=G4null CELL=$C sbatch ${PARTITION:+--partition=$PARTITION} --export=ALL array_cell_cat.sh; done
for C in 1 2 3 4 5 6 7; do CONFIG=G4P    CELL=$C sbatch ${PARTITION:+--partition=$PARTITION} --export=ALL array_cell_cat.sh; done
for C in 1 7;           do CONFIG=G4N    CELL=$C sbatch ${PARTITION:+--partition=$PARTITION} --export=ALL array_cell_cat.sh; done
for C in 8 9 10;        do CONFIG=G4R    CELL=$C sbatch ${PARTITION:+--partition=$PARTITION} --export=ALL array_cell_cat.sh; done
