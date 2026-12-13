set -e
cd "$(dirname "$0")/.."

PYTHONSH="${PYTHONSH:-pythonsh}"
INP=results/foodarm_d2/inputs

if [ -z "$AD4ZN_SCRIPTS" ] || [ -z "$AD4ZN_DAT" ]; then
  echo "set AD4ZN_SCRIPTS and AD4ZN_DAT first (see docs/d2_ad4zn_setup.md)" >&2
  exit 1
fi

miss=0
for f in "$AD4ZN_SCRIPTS/zinc_pseudo.py" "$AD4ZN_SCRIPTS/prepare_gpf4zn.py" "$AD4ZN_DAT" "$INP/SHA256SUMS"; do
  if [ -f "$f" ]; then
    sha256sum "$f"
  else
    echo "missing: $f"
    miss=1
  fi
done
for t in mk_prepare_receptor.py mk_prepare_ligand.py mk_export.py autogrid4 vina "$PYTHONSH"; do
  p=$(command -v "$t" || true)
  if [ -n "$p" ]; then
    echo "found $t at $p"
  else
    echo "missing tool on PATH: $t"
    miss=1
  fi
done
if [ "$miss" -ne 0 ]; then
  exit 1
fi

vina --version
python3 -c "import importlib.metadata as m; print('meeko', m.version('meeko'), 'gemmi', m.version('gemmi'))"
(cd "$INP" && sha256sum -c SHA256SUMS)

T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
c=3hs4
cp "$INP/$c/receptor.pdb" "$INP/$c/start_ligand.sdf" "$AD4ZN_DAT" "$T/"
X=$(awk -F'=' '$1 ~ /center_x/ {gsub(/ /,"",$2); print $2}' "$INP/$c/box.txt")
Y=$(awk -F'=' '$1 ~ /center_y/ {gsub(/ /,"",$2); print $2}' "$INP/$c/box.txt")
Z=$(awk -F'=' '$1 ~ /center_z/ {gsub(/ /,"",$2); print $2}' "$INP/$c/box.txt")
(
  cd "$T"
  mk_prepare_receptor.py --read_pdb receptor.pdb -o protein -p
  "$PYTHONSH" "$AD4ZN_SCRIPTS/zinc_pseudo.py" -r protein.pdbqt -o protein_tz.pdbqt
  mk_prepare_ligand.py -i start_ligand.sdf -o lig.pdbqt
  "$PYTHONSH" "$AD4ZN_SCRIPTS/prepare_gpf4zn.py" -l lig.pdbqt -r protein_tz.pdbqt -o protein_tz.gpf \
    -p npts=70,70,70 -p gridcenter="$X,$Y,$Z" -p parameter_file=AD4Zn.dat
  autogrid4 -p protein_tz.gpf -l protein_tz.glg
  vina --ligand lig.pdbqt --maps protein_tz --scoring ad4 --exhaustiveness 1 --num_modes 3 --seed 0 --out out.pdbqt > vina.log 2>&1
  mk_export.py out.pdbqt -s out.sdf
)
echo "TZ or ZN lines in protein_tz.pdbqt: $(grep -c '^ATOM.* TZ\|^ATOM.*ZN' "$T/protein_tz.pdbqt" || true)"
echo "poses written: $(grep -c '^MODEL' "$T/out.pdbqt")"
test -s "$T/out.sdf"
echo "toolchain smoke test passed; its output was discarded and is not a result"
