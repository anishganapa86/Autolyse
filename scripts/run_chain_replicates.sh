set -e

cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"

for s in $SEEDS; do
  python scripts/dock_batch.py \
    --receptor structures/rec_primary_nowat_h.pdb \
    --ligands library/gallate_series_3d.sdf \
    --config configs/amiE_primary_box.txt \
    --seed "$s" \
    --outdir "results/chainseries_s$s/amiE"

  for t in ace_dekois ace2_dekois adam17_dekois hdac8 hdac8_dekois qpct_dekois; do
    python scripts/dock_batch.py \
      --receptor "benchmark/$t/receptor_clean.pdb" \
      --ligands library/gallate_series_3d.sdf \
      --config "benchmark/$t/box.txt" \
      --seed "$s" \
      --outdir "results/chainseries_s$s/$t"
  done

  python scripts/counterscreen_distances.py \
    --root "results/chainseries_s$s" \
    --out "results/chainseries_s$s/distances.csv"
done

python scripts/chain_replicate_report.py --seeds $SEEDS
