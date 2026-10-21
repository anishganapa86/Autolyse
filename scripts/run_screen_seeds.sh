set -e

cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"
LIGANDS="${LIGANDS:-library/screen_subset_3d.sdf}"
TAG="${TAG:-subset}"

for s in $SEEDS; do
  echo "=== $TAG seed $s ==="
  python scripts/dock_batch.py \
    --receptor structures/rec_primary_nowat_h.pdb \
    --ligands "$LIGANDS" \
    --config configs/amiE_primary_box.txt \
    --seed "$s" \
    --outdir "results/screen_${TAG}_s$s/amiE"

  python scripts/counterscreen_distances.py \
    --root "results/screen_${TAG}_s$s" \
    --out "results/screen_${TAG}_s$s/distances.csv"
done

python scripts/screen_seed_auc.py --tag "$TAG" --seeds $SEEDS
