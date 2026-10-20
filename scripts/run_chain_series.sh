set -e

cd "$(dirname "$0")/.."

mkdir -p library results/chainseries

cat > library/gallate_series.csv <<'CSV'
name,smiles
C01_methyl_gallate,COC(=O)c1cc([O-])c(O)c(O)c1
C02_ethyl_gallate,CCOC(=O)c1cc([O-])c(O)c(O)c1
C03_propyl_gallate,CCCOC(=O)c1cc([O-])c(O)c(O)c1
C04_butyl_gallate,CCCCOC(=O)c1cc([O-])c(O)c(O)c1
C06_hexyl_gallate,CCCCCCOC(=O)c1cc([O-])c(O)c(O)c1
C08_octyl_gallate,CCCCCCCCOC(=O)c1cc([O-])c(O)c(O)c1
C12_dodecyl_gallate,CCCCCCCCCCCCOC(=O)c1cc([O-])c(O)c(O)c1
CSV

python scripts/generate_conformers.py \
  --input library/gallate_series.csv \
  --out library/gallate_series_3d.sdf

python scripts/dock_batch.py \
  --receptor structures/rec_primary_nowat_h.pdb \
  --ligands library/gallate_series_3d.sdf \
  --config configs/amiE_primary_box.txt \
  --outdir results/chainseries/amiE

for t in ace_dekois ace2_dekois adam17_dekois hdac8 hdac8_dekois qpct_dekois; do
  python scripts/dock_batch.py \
    --receptor benchmark/$t/receptor_clean.pdb \
    --ligands library/gallate_series_3d.sdf \
    --config benchmark/$t/box.txt \
    --outdir results/chainseries/$t
done

python scripts/counterscreen_distances.py \
  --root results/chainseries \
  --out results/chainseries_distances.csv

python scripts/chain_series_report.py \
  --distances results/chainseries_distances.csv
