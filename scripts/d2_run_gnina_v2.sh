set -e
cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"
CX="${CX:-2y2b 3hs4 hdac8}"
INP=results/foodarm_d2_v2/inputs
OUT=results/foodarm_d2_v2_gnina
SCORE=configs/score_zn_w050.txt
SCORE_SHA=39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a

for f in "$SCORE" "$INP/SHA256SUMS" scripts/dock_batch.py; do
  if [ ! -f "$f" ]; then
    echo "missing: $f" >&2
    exit 1
  fi
done

if [ "$(sha256sum "$SCORE" | cut -d' ' -f1)" != "$SCORE_SHA" ]; then
  echo "ABORT: $SCORE differs from the registered scoring file." >&2
  exit 1
fi

(cd "$INP" && sha256sum -c SHA256SUMS)

gnina --version | grep -q "1.3.3" || { echo "ABORT: gnina is not v1.3.3." >&2; gnina --version >&2; exit 1; }

for c in $CX; do
  for s in $SEEDS; do
    if [ -e "$OUT/$c/s$s" ]; then
      echo "ABORT: $OUT/$c/s$s already exists. Each method and seed gets its own new directory." >&2
      exit 1
    fi
  done
done

T0=$(date +%s)
for c in $CX; do
  for s in $SEEDS; do
    d="$OUT/$c/s$s"
    t=$(date +%s)
    python scripts/dock_batch.py --receptor "$INP/$c/receptor.pdb" \
      --ligands "$INP/$c/start_ligand.sdf" --config "$INP/$c/box.txt" \
      --custom-scoring "$SCORE" --cnn-scoring none --exhaustiveness 8 --num-modes 9 \
      --seed "$s" --outdir "$d"
    echo "$SCORE" > "$d/custom_scoring.txt"
    echo "$SCORE_SHA" > "$d/custom_scoring.sha256"
    echo "$c seed $s docked in $(( $(date +%s) - t )) s"
    cat "$d/results.csv"
  done
done
echo "total $(( $(date +%s) - T0 )) s"
