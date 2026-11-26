set -e
cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"
TAG="${TAG:-canon}"
REC=structures/rec_9dgx_nowat_h.pdb
BOX=results/zn_term/box_mid18.txt
SCORE=configs/score_zn_w050.txt
LIGANDS=library/ligands_neutral_3d.sdf
MANIFEST=library/screen_state_manifest.csv

for f in "$REC" "$BOX" "$SCORE" "$LIGANDS" "$MANIFEST"; do
  if [ ! -f "$f" ]; then
    echo "missing: $f" >&2
    echo "run: python scripts/prep_screen_neutral.py" >&2
    exit 1
  fi
done

N=$(grep -c '^\$\$\$\$' "$LIGANDS")
EXPECT=$(python -c "import csv;print(sum(1 for r in csv.DictReader(open('$MANIFEST')) if r['source'] in ('reused','neutralised')))")
if [ "$N" != "$EXPECT" ]; then
  echo "ABORT: $LIGANDS holds $N records, the manifest expects $EXPECT." >&2
  echo "rerun: python scripts/prep_screen_neutral.py" >&2
  exit 1
fi

LIMIT_ARG=""
if [ -n "${LIMIT:-}" ]; then
  LIMIT_ARG="--limit $LIMIT"
fi

echo "ligands:  $LIGANDS ($N neutral states, one per compound)"
echo "protocol: canonical  $REC  $BOX  $SCORE  --cnn-scoring none"
echo "seeds:    $SEEDS    output tag: $TAG    limit: ${LIMIT:-none}"
echo

for s in $SEEDS; do
  d="results/screen_${TAG}_s$s/amiE"
  if [ -s "$d/results.csv" ] && [ -z "${FORCE:-}" ]; then
    echo "ABORT: $d/results.csv exists." >&2
    echo "dock_batch.py would skip every ligand and print 'N already done', which looks like success." >&2
    echo "To resume an interrupted seed, rerun with FORCE=1; the 'already done' count is then expected." >&2
    exit 1
  fi
done

T0=$(date +%s)
for s in $SEEDS; do
  d="results/screen_${TAG}_s$s/amiE"
  t=$(date +%s)
  python scripts/dock_batch.py --receptor "$REC" \
    --ligands "$LIGANDS" --config "$BOX" \
    --custom-scoring "$SCORE" --cnn-scoring none --seed "$s" \
    $LIMIT_ARG --outdir "$d"
  echo "$SCORE" > "$d/custom_scoring.txt"
  echo "seed $s docked in $(( $(date +%s) - t )) s"
  AMIE_RECEPTOR="$REC" python scripts/counterscreen_distances.py \
    --root "results/screen_${TAG}_s$s" --out "results/screen_${TAG}_s$s/distances.csv"
done

echo
echo "all seeds: $(( $(date +%s) - T0 )) s"
echo "next: python scripts/screen_compare.py"
