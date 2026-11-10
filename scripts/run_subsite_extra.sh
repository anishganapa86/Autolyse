set -e
cd "$(dirname "$0")/.."
SEEDS="${SEEDS:-0 1 2 3 4}"
REC=structures/rec_9dgx_nowat_h.pdb
BOX=results/zn_term/box_mid18.txt
SCORE=configs/score_zn_w050.txt
for s in $SEEDS; do
  python scripts/dock_batch.py --receptor "$REC" \
    --ligands library/gallate_neutral_3d.sdf --config "$BOX" \
    --custom-scoring "$SCORE" --cnn-scoring none --seed "$s" \
    --outdir "results/subsite_gal_s$s/amiE"
  python scripts/dock_batch.py --receptor "$REC" \
    --ligands results/designs_r6.sdf --config "$BOX" \
    --custom-scoring "$SCORE" --cnn-scoring none --seed "$s" \
    --outdir "results/subsite_r6_s$s/amiE"
done
