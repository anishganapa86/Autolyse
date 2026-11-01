set -e
cd "$(dirname "$0")/.."

DESIGNS="${DESIGNS:-library/designs.csv}"
SDF="${SDF:-library/designs_3d.sdf}"
TAG="${TAG:-designs}"
SEEDS="${SEEDS:-0}"

if [ -z "$SKIP_CONFORMERS" ]; then
  python scripts/generate_conformers.py \
    --input "$DESIGNS" --out "$SDF" --smiles-col smiles --name-col name
fi

for s in $SEEDS; do
  python scripts/dock_batch.py \
    --receptor structures/rec_primary_nowat_h.pdb \
    --ligands "$SDF" \
    --config configs/amiE_primary_box.txt \
    --seed "$s" \
    --outdir "results/${TAG}_s$s/amiE"

  for t in ace_dekois ace2_dekois adam17_dekois hdac8 hdac8_dekois qpct_dekois; do
    python scripts/dock_batch.py \
      --receptor "benchmark/$t/receptor_clean.pdb" \
      --ligands "$SDF" \
      --config "benchmark/$t/box.txt" \
      --seed "$s" \
      --outdir "results/${TAG}_s$s/$t"
  done

  python scripts/counterscreen_distances.py \
    --root "results/${TAG}_s$s" \
    --out "results/${TAG}_s$s/distances.csv"
done

python scripts/design_report.py --tag "$TAG" --seeds $SEEDS
