set -e
cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"
LIG="library/panel_corrected_3d.sdf"
SCORE="configs/score_zn_w050.txt"
AMIE_REC="structures/rec_9dgx_nowat_h.pdb"
AMIE_BOX="results/zn_term/box_mid18.txt"
TARGETS="ace_dekois ace2_dekois adam17_dekois hdac8 hdac8_dekois qpct_dekois"

for f in "$LIG" "$SCORE" "$AMIE_REC" "$AMIE_BOX"; do
  test -f "$f" || { echo "missing $f"; exit 1; }
done

for s in $SEEDS; do
  python scripts/dock_batch.py \
    --receptor "$AMIE_REC" \
    --ligands "$LIG" \
    --config "$AMIE_BOX" \
    --custom-scoring "$SCORE" \
    --cnn-scoring none \
    --seed "$s" \
    --outdir "results/panel_corr_s$s/amiE"

  for t in $TARGETS; do
    python scripts/dock_batch.py \
      --receptor "benchmark/$t/receptor_clean.pdb" \
      --ligands "$LIG" \
      --config "benchmark/$t/box.txt" \
      --custom-scoring "$SCORE" \
      --cnn-scoring none \
      --seed "$s" \
      --outdir "results/panel_corr_s$s/$t"
  done

  AMIE_RECEPTOR="$AMIE_REC" python scripts/counterscreen_distances.py \
    --root "results/panel_corr_s$s" \
    --out "results/panel_corr_s$s/distances.csv"
done
