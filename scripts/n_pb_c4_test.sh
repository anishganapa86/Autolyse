#!/usr/bin/env bash
set -u

if [ "$#" -ne 7 ]; then
  printf 'usage: %s <out_dir> <cpptraj_prmtop> <nc> <dry_complex_prmtop> <dry_receptor_prmtop> <dry_ligand_prmtop> <frame>\n' "$0"
  exit 64
fi

OUT="$1"
TOP="$2"
NC="$3"
CPLX="$4"
RECP="$5"
LIGP="$6"
FRAME="$7"
HERE=$(cd "$(dirname "$0")" && pwd)
C4PY="$HERE/n_prmtop_c4.py"
PY="$HERE/n_c4_addback.py"
LIMIT=1800

for f in "$TOP" "$NC" "$CPLX" "$RECP" "$LIGP" "$C4PY" "$PY"; do
  if [ ! -f "$f" ]; then printf 'error missing_input %s\n' "$f"; exit 2; fi
done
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

printf 'n_pb_c4_test %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'frame %s\ncpptraj_prmtop %s\nnc %s\n' "$FRAME" "$TOP" "$NC"
printf 'dry_complex %s\ndry_receptor %s\ndry_ligand %s\n' "$CPLX" "$RECP" "$LIGP"
printf 'MMPBSA.py %s\n' "$(command -v MMPBSA.py || echo not_found)"
printf 'sha256 %s %s\n' "$(sha256sum "$C4PY" | awk '{print $1}')" "$C4PY"
printf 'sha256 %s %s\n' "$(sha256sum "$PY" | awk '{print $1}')" "$PY"

has_c4() {
  grep -c '^%FLAG LENNARD_JONES_CCOEF' "$1" || true
}
printf '\n[topologies]\n'
printf 'complex c4_sections=%s\nreceptor c4_sections=%s\nligand c4_sections=%s\ncpptraj_prmtop c4_sections=%s\n' "$(has_c4 "$CPLX")" "$(has_c4 "$RECP")" "$(has_c4 "$LIGP")" "$(has_c4 "$TOP")"

printf '\n[section_free_copies]\n'
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  if [ "$(has_c4 "$P")" = 0 ]; then
    cp "$P" "${k}_noc4.prmtop"
    printf '%s has_no_c4_section copy_used_as_section_free\n' "$k"
  else
    python3 -I "$C4PY" drop "$P" "${k}_noc4.prmtop" > "drop_$k.log" 2>&1
    printf '%s drop_exit_code %s\n' "$k" "$?"
    grep -E '^(ok|c4_sections_out|removed_lines) ' "drop_$k.log"
  fi
done
for k in complex receptor ligand; do
  if [ ! -f "${k}_noc4.prmtop" ]; then printf 'error section_free_copy_missing %s\n' "$k"; exit 3; fi
done
if [ "$(has_c4 "$TOP")" != 0 ]; then printf 'error cpptraj_prmtop_still_has_c4_section\n'; exit 3; fi

printf '&general\n startframe=%s, endframe=%s, interval=1, verbose=2, keep_files=0,\n/\n&gb\n igb=5, saltcon=0.150,\n/\n&pb\n istrng=0.150, radiopt=0, inp=2, fillratio=4.0,\n/\n' "$FRAME" "$FRAME" > pb1.in
printf '\n[mmpbsa_input_as_used]\n'
cat pb1.in

run_case() {
  tag=$1
  cp_=$2
  rp_=$3
  lp_=$4
  mkdir "$tag"
  (
    cd "$tag" || exit 9
    t0=$(date +%s.%N)
    timeout "$LIMIT" MMPBSA.py -O -i ../pb1.in -o results.dat -sp "$TOP" -cp "$cp_" -rp "$rp_" -lp "$lp_" -y "$NC" > run.log 2>&1
    rc=$?
    t1=$(date +%s.%N)
    printf 'mmpbsa_exit_code %s\n' "$rc"
    awk -v a="$t0" -v b="$t1" 'BEGIN{printf "wall_seconds %.3f\n", b-a}'
    tail -n 4 run.log
    if [ -f results.dat ]; then
      printf 'poisson_boltzmann_solver_line %s\n' "$(grep -m1 'Poisson Boltzmann calculations performed' results.dat)"
      printf -- '--- poisson boltzmann block\n'
      sed -n '/^POISSON BOLTZMANN/,$p' results.dat | head -n 60
    else
      printf 'results_missing\n'
      ls -l | head -n 20
    fi
  )
}

printf '\n[pb_with_c4_section_in_topologies]\n'
run_case with_section "$CPLX" "$RECP" "$LIGP"
printf '\n[pb_with_c4_section_deleted_from_topologies]\n'
run_case without_section "$OUT/complex_noc4.prmtop" "$OUT/receptor_noc4.prmtop" "$OUT/ligand_noc4.prmtop"

printf '\n[comparison]\n'
if [ -f with_section/results.dat ] && [ -f without_section/results.dat ]; then
  python3 -I "$PY" resultsdiff with_section/results.dat without_section/results.dat
  printf 'resultsdiff_exit_code %s\n' "$?"
else
  printf 'comparison_not_possible results_file_missing\n'
fi
exit 0
