set -e
cd "$(dirname "$0")/.."

SEEDS="${SEEDS:-0 1 2 3 4}"
EXH="${EXH:-32}"
PYTHONSH="${PYTHONSH:-pythonsh}"
CX="${CX:-2y2b 3hs4 hdac8}"
INP=results/foodarm_d2_v2/inputs
OUT=results/foodarm_d2_v2_ad4zn_exh32

if [ -z "$AD4ZN_SCRIPTS" ] || [ -z "$AD4ZN_DAT" ]; then
  echo "set AD4ZN_SCRIPTS to the folder holding zinc_pseudo.py and prepare_gpf4zn.py, and AD4ZN_DAT to AD4Zn.dat" >&2
  exit 1
fi

for f in "$AD4ZN_SCRIPTS/zinc_pseudo.py" "$AD4ZN_SCRIPTS/prepare_gpf4zn.py" "$AD4ZN_DAT" "$INP/SHA256SUMS"; do
  if [ ! -f "$f" ]; then
    echo "missing: $f" >&2
    exit 1
  fi
done

for t in mk_prepare_receptor.py mk_prepare_ligand.py mk_export.py autogrid4 vina "$PYTHONSH"; do
  command -v "$t" >/dev/null || { echo "missing tool on PATH: $t" >&2; exit 1; }
done

(cd "$INP" && sha256sum -c SHA256SUMS)

for c in $CX; do
  if [ -e "$OUT/$c/maps" ]; then
    echo "ABORT: $OUT/$c/maps already exists." >&2
    exit 1
  fi
  for s in $SEEDS; do
    if [ -e "$OUT/$c/s$s" ]; then
      echo "ABORT: $OUT/$c/s$s already exists. Each method and seed gets its own new directory." >&2
      exit 1
    fi
  done
done

vina --version
autogrid4 --version 2>&1 | head -2

T0=$(date +%s)
for c in $CX; do
  m="$OUT/$c/maps"
  mkdir -p "$m"
  cp "$INP/$c/receptor.pdb" "$INP/$c/start_ligand.sdf" "$AD4ZN_DAT" "$m/"
  X=$(awk -F'=' '$1 ~ /center_x/ {gsub(/ /,"",$2); print $2}' "$INP/$c/box.txt")
  Y=$(awk -F'=' '$1 ~ /center_y/ {gsub(/ /,"",$2); print $2}' "$INP/$c/box.txt")
  Z=$(awk -F'=' '$1 ~ /center_z/ {gsub(/ /,"",$2); print $2}' "$INP/$c/box.txt")
  (
    cd "$m"
    mk_prepare_receptor.py --read_pdb receptor.pdb -o protein -p
    "$PYTHONSH" "$AD4ZN_SCRIPTS/zinc_pseudo.py" -r protein.pdbqt -o protein_tz.pdbqt
    mk_prepare_ligand.py -i start_ligand.sdf -o lig.pdbqt
    "$PYTHONSH" "$AD4ZN_SCRIPTS/prepare_gpf4zn.py" -l lig.pdbqt -r protein_tz.pdbqt -o protein_tz.gpf \
      -p npts=70,70,70 -p gridcenter="$X,$Y,$Z" -p parameter_file=AD4Zn.dat
    autogrid4 -p protein_tz.gpf -l protein_tz.glg
  )
  n_tz=$(grep -c "^ATOM.* TZ\|^ATOM.*ZN" "$m/protein_tz.pdbqt" || true)
  echo "$c TZ or ZN lines in protein_tz.pdbqt: $n_tz"
  if [ "$n_tz" != "2" ]; then
    echo "ABORT: expected 2 (zinc and one TZ pseudo atom) for $c, found $n_tz. Delete $OUT before running again." >&2
    exit 1
  fi
  tail -3 "$m/protein_tz.glg"
  for s in $SEEDS; do
    d="$OUT/$c/s$s"
    mkdir -p "$d"
    t=$(date +%s)
    vina --ligand "$m/lig.pdbqt" --maps "$m/protein_tz" --scoring ad4 \
      --exhaustiveness "$EXH" --num_modes 9 --seed "$s" --out "$d/out.pdbqt" > "$d/vina.log" 2>&1
    mk_export.py "$d/out.pdbqt" -s "$d/out.sdf"
    echo "$c seed $s docked in $(( $(date +%s) - t )) s, exhaustiveness $EXH"
    grep -m3 "^ *[1-3] " "$d/vina.log" || true
  done
done
echo "total $(( $(date +%s) - T0 )) s"
