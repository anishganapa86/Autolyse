set -e
cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"
REC=structures/rec_9dgx_nowat_h.pdb
BOX=results/zn_term/box_mid18.txt
SCORE=configs/score_zn_w000.txt
GAL=library/gallate_neutral_3d.sdf
ARING=library/aring_series_3d.sdf

for f in "$REC" "$BOX" "$SCORE" "$GAL" "$ARING"; do
  if [ ! -f "$f" ]; then echo "missing: $f" >&2; exit 1; fi
done

if grep -q atom_type_gaussian "$SCORE"; then
  echo "ABORT: $SCORE still contains a metal term; this is not a w000 control" >&2
  exit 1
fi

for s in $SEEDS; do
  for d in "results/subsite_w000_gal_s$s/amiE" "results/aring_w000_s$s/amiE"; do
    if [ -s "$d/results.csv" ] && [ -z "${FORCE:-}" ]; then
      echo "ABORT: $d/results.csv already exists." >&2
      echo "dock_batch.py skips ligands already present and reports 'N already done'," >&2
      echo "so re-running here would do no work and look successful." >&2
      echo "Remove the directory or set FORCE=1 to continue." >&2
      exit 1
    fi
  done
done

for s in $SEEDS; do
  python scripts/dock_batch.py --receptor "$REC" \
    --ligands "$GAL" --config "$BOX" \
    --custom-scoring "$SCORE" --cnn-scoring none --seed "$s" \
    --outdir "results/subsite_w000_gal_s$s/amiE"
  python scripts/dock_batch.py --receptor "$REC" \
    --ligands "$ARING" --config "$BOX" \
    --custom-scoring "$SCORE" --cnn-scoring none --seed "$s" \
    --outdir "results/aring_w000_s$s/amiE"
done

echo
echo "w000 docking done. Scoring file used: $SCORE"
echo "run_info does not record custom_scoring, so note it here:"
for s in $SEEDS; do
  for d in "results/subsite_w000_gal_s$s/amiE" "results/aring_w000_s$s/amiE"; do
    echo "$SCORE" > "$d/custom_scoring.txt"
    echo "  wrote $d/custom_scoring.txt"
  done
done
echo
echo "next: python scripts/w000_control.py"
