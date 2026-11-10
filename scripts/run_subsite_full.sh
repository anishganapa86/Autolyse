set -e
cd "$(dirname "$0")/.."
SEEDS="${SEEDS:-0 1 2 3 4}"
for s in $SEEDS; do
  python scripts/dock_batch.py \
    --receptor structures/rec_9dgx_nowat_h.pdb \
    --ligands results/library_safe.sdf \
    --config results/zn_term/box_mid18.txt \
    --custom-scoring configs/score_zn_w050.txt \
    --cnn-scoring none \
    --seed "$s" \
    --outdir "results/subsite_s$s/amiE"
done
