#!/usr/bin/env bash
cd "$(dirname "$0")"
for t in qpct_dekois ace2_dekois; do
  echo "=== $t started $(date)"
  python scripts/dock_batch.py \
    --receptor benchmark/$t/receptor_clean.pdb \
    --ligands  benchmark/$t/subset_stage1.sdf \
    --config   benchmark/$t/box.txt \
    --outdir   results/dock_$t \
    --cnn-scoring rescore --exhaustiveness 8 --num-modes 9 --seed 0
  echo "=== $t finished $(date)"
done
