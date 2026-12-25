#!/bin/bash
# Submit the full binary array (16 cell-layers).
# Run truths_precise.sh for G2 and G3 first: the scoring script refuses targets from another code version.
# Partition: set PARTITION to use a specific one, e.g.  PARTITION=<partition> bash submit_all.sh
for L in G2 G3; do for C in 1 2 3 4 5 6 7 8; do
  LAYER=$L CELL=$C sbatch ${PARTITION:+--partition=$PARTITION} --export=ALL array_cell.sh
done; done
