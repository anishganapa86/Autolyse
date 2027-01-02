set -u

if [ "$#" -ne 8 ]; then
  printf 'usage: %s <out_dir> <cpptraj_prmtop> <nc> <start_frame> <end_frame> <dry_complex_prmtop> <dry_receptor_prmtop> <dry_ligand_prmtop>\n' "$0"
  exit 64
fi

OUT="$1"
TOP="$2"
NC="$3"
START="$4"
END="$5"
CPLX="$6"
RECP="$7"
LIGP="$8"
HERE=$(cd "$(dirname "$0")" && pwd)
PY="$HERE/n_mmpbsa_frames.py"
LIMIT=3600
N=$(( END - START + 1 ))

for f in "$TOP" "$NC" "$CPLX" "$RECP" "$LIGP" "$PY"; do
  if [ ! -f "$f" ]; then printf 'error missing_input %s\n' "$f"; exit 2; fi
done
if [ "$N" -lt 2 ]; then printf 'error need_at_least_two_frames\n'; exit 64; fi
if [ -e "$OUT" ]; then printf 'error out_dir_exists %s\n' "$OUT"; exit 6; fi
abs() {
  printf '%s/%s' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"
}
TOP=$(abs "$TOP")
NC=$(abs "$NC")
CPLX=$(abs "$CPLX")
RECP=$(abs "$RECP")
LIGP=$(abs "$LIGP")
mkdir "$OUT"
OUT=$(cd "$OUT" && pwd)
cd "$OUT" || exit 9

printf 'n_pb_eo_run %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'frames %s to %s count %s\n' "$START" "$END" "$N"
printf 'cpptraj_prmtop %s\nnc %s\n' "$TOP" "$NC"
printf 'dry_complex %s\ndry_receptor %s\ndry_ligand %s\n' "$CPLX" "$RECP" "$LIGP"
printf 'MMPBSA.py %s\n' "$(command -v MMPBSA.py || echo not_found)"
printf 'sha256 %s %s\n' "$(sha256sum "$PY" | awk '{print $1}')" "$PY"

has_c4() {
  grep -c '^%FLAG LENNARD_JONES_CCOEF' "$1" || true
}
printf '\n[topologies]\n'
printf 'complex c4_sections=%s\nreceptor c4_sections=%s\nligand c4_sections=%s\ncpptraj_prmtop c4_sections=%s\n' "$(has_c4 "$CPLX")" "$(has_c4 "$RECP")" "$(has_c4 "$LIGP")" "$(has_c4 "$TOP")"
if [ "$(has_c4 "$TOP")" != 0 ]; then printf 'error cpptraj_prmtop_still_has_c4_section\n'; exit 3; fi

printf '&general\n startframe=%s, endframe=%s, interval=1, verbose=2, keep_files=2,\n/\n&gb\n igb=5, saltcon=0.150,\n/\n&pb\n istrng=0.150, radiopt=0, inp=2, fillratio=4.0,\n/\n' "$START" "$END" > pb_eo.in
printf '\n[mmpbsa_input_as_used]\n'
cat pb_eo.in

printf '\n[mmpbsa_run]\n'
t0=$(date +%s.%N)
timeout "$LIMIT" MMPBSA.py -O -i pb_eo.in -o results.dat -eo per_frame.csv -sp "$TOP" -cp "$CPLX" -rp "$RECP" -lp "$LIGP" -y "$NC" > run.log 2>&1
rc=$?
t1=$(date +%s.%N)
printf 'mmpbsa_exit_code %s\n' "$rc"
awk -v a="$t0" -v b="$t1" -v n="$N" 'BEGIN{printf "wall_seconds %.3f per_frame_seconds %.3f\n", b-a, (b-a)/n}'
tail -n 4 run.log
printf '\n[outputs]\n'
ls -l results.dat per_frame.csv 2>&1
if [ -f per_frame.csv ]; then
  printf 'per_frame_csv_lines %s\n' "$(wc -l < per_frame.csv | tr -d ' ')"
  printf -- '--- title and header lines of per_frame.csv\n'
  grep -n -v '^[0-9-]' per_frame.csv | sed -n 1,40p
  printf -- '--- first data row after each header\n'
  grep -n -A1 '^Frame' per_frame.csv | grep -v '^--$' | grep -v 'Frame' | sed -n 1,12p
fi
exit 0
