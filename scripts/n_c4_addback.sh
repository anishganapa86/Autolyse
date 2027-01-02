#!/usr/bin/env bash
set -u

if [ "$#" -ne 11 ]; then
  printf 'usage: %s <out_dir> <cpptraj_prmtop> <nc> <start_frame> <end_frame> <dry_complex_prmtop> <dry_receptor_prmtop> <dry_ligand_prmtop> <ligand_resnum> <results_dat_or_none> <frame1_reference_or_none>\n' "$0"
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
LIGRES="$9"
RESULTS="${10}"
REFERENCE="${11}"
HERE=$(cd "$(dirname "$0")" && pwd)
C4PY="$HERE/n_prmtop_c4.py"
PY="$HERE/n_c4_addback.py"
LIMIT=900
IONS=':WAT,Cl*,CIO,Cs+,IB,K*,Li+,MG*,Na+,Rb+,CS,RB,NA,F,CL'
N=$(( END - START + 1 ))

for f in "$TOP" "$NC" "$CPLX" "$RECP" "$LIGP" "$C4PY" "$PY"; do
  if [ ! -f "$f" ]; then printf 'error missing_input %s\n' "$f"; exit 2; fi
done
if [ "$RESULTS" != none ] && [ ! -f "$RESULTS" ]; then printf 'error missing_input %s\n' "$RESULTS"; exit 2; fi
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
if [ "$RESULTS" != none ]; then RESULTS=$(abs "$RESULTS"); fi
mkdir "$OUT"
OUT=$(cd "$OUT" && pwd)
cd "$OUT" || exit 9

printf 'n_c4_addback %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'frames %s to %s count %s\nligand_resnum %s\n' "$START" "$END" "$N" "$LIGRES"
printf 'cpptraj_prmtop %s\nnc %s\n' "$TOP" "$NC"
printf 'dry_complex %s\ndry_receptor %s\ndry_ligand %s\nresults_dat %s\nframe1_reference %s\n' "$CPLX" "$RECP" "$LIGP" "$RESULTS" "$REFERENCE"
for t in cpptraj sander mmpbsa_py_energy MMPBSA.py; do
  printf '%s %s\n' "$t" "$(command -v "$t" || echo not_found)"
done
for f in "$C4PY" "$PY"; do
  printf 'sha256 %s %s\n' "$(sha256sum "$f" | awk '{print $1}')" "$f"
done

prmtop_atoms() {
  grep -A 2 '^%FLAG POINTERS' "$1" | sed -n '3p' | awk '{print $1}'
}
has_c4() {
  grep -c '^%FLAG LENNARD_JONES_CCOEF' "$1" || true
}
timed() {
  tag=$1
  shift
  t0=$(date +%s.%N)
  timeout "$LIMIT" "$@"
  rc=$?
  t1=$(date +%s.%N)
  awk -v a="$t0" -v b="$t1" -v t="$tag" 'BEGIN{printf "%s %.3f\n", t, b-a}' >> timing.tsv
  return "$rc"
}

printf '\n[topologies]\n'
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  printf '%s atoms=%s c4_sections=%s\n' "$k" "$(prmtop_atoms "$P")" "$(has_c4 "$P")"
done
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  if [ "$(has_c4 "$P")" = 0 ]; then
    printf '%s has_no_c4_section copy_used_as_section_free\n' "$k"
    cp "$P" "${k}_noc4.prmtop"
  else
    python3 -I "$C4PY" drop "$P" "${k}_noc4.prmtop" > "drop_$k.log" 2>&1
    printf '%s drop_exit_code %s\n' "$k" "$?"
    grep -E '^(ok|c4_sections_out|removed_lines) ' "drop_$k.log"
  fi
done
for k in complex receptor ligand; do
  if [ ! -f "${k}_noc4.prmtop" ]; then printf 'error section_free_copy_missing %s\n' "$k"; exit 3; fi
done

printf '\n[cpptraj_same_actions_as_mmpbsa_py]\n'
cat > frames.in <<EOF
parm $TOP
trajin $NC $START $END 1
noprogress
autoimage
strip $IONS
rmsd !($IONS) mass first
outtraj complex.rst7 onlyframes 1 nobox restart
outtraj complex.mdcrd nobox
strip :$LIGRES
outtraj receptor.rst7 onlyframes 1 nobox restart
outtraj receptor.mdcrd nobox
unstrip
strip $IONS
rmsd !($IONS) mass first
strip :1-$((LIGRES - 1))
outtraj ligand.rst7 onlyframes 1 nobox restart
outtraj ligand.mdcrd nobox
run
quit
EOF
cat frames.in
cpptraj -i frames.in > frames.out 2>&1
printf 'cpptraj_exit_code %s\n' "$?"
tail -n 6 frames.out
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  n=$(prmtop_atoms "$P")
  per=$(( (3 * n + 9) / 10 ))
  want=$(( 1 + N * per ))
  have=$(wc -l < "$k.mdcrd" 2>/dev/null | tr -d ' ')
  printf '%s.mdcrd atoms=%s lines=%s expected_lines=%s\n' "$k" "$n" "${have:-missing}" "$want"
  if [ "${have:-0}" != "$want" ] || [ ! -f "$k.rst7" ]; then printf 'error coordinates_wrong %s\n' "$k"; tail -n 20 frames.out; exit 3; fi
done

printf '\n[first_frame_readback]\n'
printf 'parm complex_noc4.prmtop\ntrajin complex.mdcrd 1 1\ntrajout complex_f1.rst7 restart nobox\nrun\nquit\n' > rt1.in
cpptraj -i rt1.in > rt1.out 2>&1
printf 'readback_exit_code %s\n' "$?"
if [ ! -f complex_f1.rst7 ]; then printf 'error readback_missing\n'; tail -n 10 rt1.out; exit 3; fi

printf '\n[mmpbsa_py_energy_on_replicated_coordinates]\n'
printf 'GB\nigb = 5\nextdiel = 78.3\nsaltcon = 0.15\nsurften = 0.0072\nrgbmax = 25.0\n' > gb.mdin
cat gb.mdin
: > timing.tsv
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  timed "mpe_$k" mmpbsa_py_energy -O -i gb.mdin -p "$P" -c "$k.rst7" -y "$k.mdcrd" -o "mpe_$k.out" -r "mpe_${k}_restrt.rst7" > "mpe_$k.log" 2>&1
  printf '%s exit_code %s processing_frame_lines %s\n' "$k" "$?" "$(grep -c 'Processing frame' "mpe_$k.out" 2>/dev/null || true)"
done

printf '\n[sander_rescoring_inputs]\n'
printf 'rescore\n &cntrl\n  imin=5, maxcyc=1, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1, lj1264=1,\n /\n' > sander5_with.in
printf 'rescore\n &cntrl\n  imin=5, maxcyc=1, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1,\n /\n' > sander5_without.in
printf 'single point\n &cntrl\n  imin=1, maxcyc=0, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1, lj1264=1,\n /\n' > sander1_with.in
printf 'single point\n &cntrl\n  imin=1, maxcyc=0, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1,\n /\n' > sander1_without.in
for f in sander5_with.in sander5_without.in sander1_with.in sander1_without.in; do
  printf -- '--- %s\n' "$f"
  cat "$f"
done

printf '\n[sander_rescoring_passes]\n'
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  timed "sander5_${k}_with" sander -O -i sander5_with.in -o "sander5_${k}_with.out" -p "$P" -c "$k.rst7" -y "$k.mdcrd" -r "sander5_${k}_with_restrt.rst7" > "sander5_${k}_with.log" 2>&1
  printf '%s with_section exit_code %s\n' "$k" "$?"
  timed "sander5_${k}_without" sander -O -i sander5_without.in -o "sander5_${k}_without.out" -p "${k}_noc4.prmtop" -c "$k.rst7" -y "$k.mdcrd" -r "sander5_${k}_without_restrt.rst7" > "sander5_${k}_without.log" 2>&1
  printf '%s without_section exit_code %s\n' "$k" "$?"
done
printf -- '--- first 60 lines of sander5_complex_with.out\n'
head -n 60 sander5_complex_with.out 2>/dev/null
printf -- '--- vdwaals lines in sander5_complex_with.out: %s\n' "$(grep -c 'VDWAALS' sander5_complex_with.out 2>/dev/null || true)"
grep -n -m 4 'VDWAALS' sander5_complex_with.out 2>/dev/null

printf '\n[sander_single_point_first_frame]\n'
sander -O -i sander1_with.in -o sander1_complex_with.out -p "$CPLX" -c complex_f1.rst7 -r sander1_complex_with_restrt.rst7 > sander1_complex_with.log 2>&1
printf 'with_section exit_code %s\n' "$?"
sander -O -i sander1_without.in -o sander1_complex_without.out -p complex_noc4.prmtop -c complex_f1.rst7 -r sander1_complex_without_restrt.rst7 > sander1_complex_without.log 2>&1
printf 'without_section exit_code %s\n' "$?"

printf '\n[mmpbsa_py_gb_per_frame_file]\n'
mkdir mmpbsa_gb
(
  cd mmpbsa_gb || exit 9
  printf '&general\n startframe=%s, endframe=%s, interval=1, verbose=2, keep_files=2,\n/\n&gb\n igb=5, saltcon=0.150,\n/\n' "$START" "$END" > gb20.in
  cat gb20.in
  MMPBSA.py --help 2>&1 | grep -n -B1 -A2 -e '-eo'
  timed mmpbsa_gb_run MMPBSA.py -O -i gb20.in -o results.dat -eo per_frame.csv -sp "$TOP" -cp "$CPLX" -rp "$RECP" -lp "$LIGP" -y "$NC" > run.log 2>&1
  printf 'mmpbsa_exit_code %s\n' "$?"
  tail -n 6 run.log
  ls -l _MMPBSA_* per_frame.csv results.dat 2>&1 | head -n 40
  printf -- '--- first 30 lines of per_frame.csv\n'
  head -n 30 per_frame.csv 2>/dev/null
  for k in complex receptor ligand; do
    if [ -f "_MMPBSA_$k.mdcrd.0" ]; then
      if cmp -s <(tail -n +2 "_MMPBSA_$k.mdcrd.0") <(tail -n +2 "../$k.mdcrd"); then
        printf 'replicated_coordinates_identical_to_mmpbsa_py %s yes\n' "$k"
      else
        printf 'replicated_coordinates_identical_to_mmpbsa_py %s no\n' "$k"
      fi
    else
      printf 'replicated_coordinates_identical_to_mmpbsa_py %s not_retained\n' "$k"
    fi
  done
)
cat mmpbsa_gb/timing.tsv 2>/dev/null >> timing.tsv

printf '\n[summary]\n'
python3 -I "$PY" report "$OUT" "$CPLX" "$LIGRES" "$N" "$RESULTS" "$REFERENCE"
printf 'report_exit_code %s\n' "$?"
exit 0
