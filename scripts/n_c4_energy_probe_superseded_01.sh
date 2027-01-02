#!/usr/bin/env bash
set -u

if [ "$#" -ne 9 ]; then
  printf 'usage: %s <out_dir> <cpptraj_prmtop> <nc> <frame> <dry_complex_prmtop> <dry_receptor_prmtop> <dry_ligand_prmtop> <ligand_resnum> <mode>\n' "$0"
  exit 64
fi

OUT="$1"
TOP="$2"
NC="$3"
FRAME="$4"
CPLX="$5"
RECP="$6"
LIGP="$7"
LIGRES="$8"
MODE="$9"
HERE=$(cd "$(dirname "$0")" && pwd)
C4PY="$HERE/n_prmtop_c4.py"
LIMIT=600

case "$MODE" in
  complex|parts) ;;
  *) printf 'error mode_must_be_complex_or_parts %s\n' "$MODE"; exit 64 ;;
esac
for f in "$TOP" "$NC" "$CPLX" "$RECP" "$LIGP" "$C4PY"; do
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

printf 'n_c4_energy_probe %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'mode %s\nframe %s\nligand_resnum %s\n' "$MODE" "$FRAME" "$LIGRES"
printf 'cpptraj_prmtop %s\nnc %s\n' "$TOP" "$NC"
printf 'dry_complex %s\ndry_receptor %s\ndry_ligand %s\n' "$CPLX" "$RECP" "$LIGP"
for t in cpptraj sander mmpbsa_py_energy MMPBSA.py; do
  printf '%s %s\n' "$t" "$(command -v "$t" || echo not_found)"
done

printf '\n[tool_usage_text]\n'
printf -- '--- mmpbsa_py_energy with no arguments\n'
timeout 30 mmpbsa_py_energy < /dev/null 2>&1 | head -n 25
printf -- '--- sander -h\n'
timeout 30 sander -h < /dev/null 2>&1 | head -n 25

printf '\n[c4_in_dry_topologies]\n'
for f in "$CPLX" "$RECP" "$LIGP"; do
  python3 -I "$C4PY" report "$f"
  printf '\n'
done

prmtop_atoms() {
  grep -A 2 '^%FLAG POINTERS' "$1" | sed -n '3p' | awk '{print $1}'
}

printf '[coordinates]\n'
cat > frames.in <<EOF
parm $TOP
trajin $NC $FRAME $FRAME 1
autoimage
strip :WAT,Cl*,CIO,Cs+,IB,K*,Li+,MG*,Na+,Rb+,CS,RB,NA,F,CL
outtraj complex.rst7 onlyframes 1 nobox restart
strip :$LIGRES
outtraj receptor.rst7 onlyframes 1 nobox restart
unstrip
strip :WAT,Cl*,CIO,Cs+,IB,K*,Li+,MG*,Na+,Rb+,CS,RB,NA,F,CL
strip :1-$((LIGRES - 1))
outtraj ligand.rst7 onlyframes 1 nobox restart
run
quit
EOF
cpptraj -i frames.in > frames.out 2>&1
printf 'cpptraj_exit_code %s\n' "$?"
tail -n 8 frames.out
for k in complex receptor ligand; do
  if [ -f "$k.rst7" ]; then
    printf '%s.rst7 atoms=%s\n' "$k" "$(sed -n '2p' "$k.rst7" | awk '{print $1}')"
  else
    printf '%s.rst7 missing\n' "$k"
  fi
done
printf 'dry_complex atoms=%s dry_receptor atoms=%s dry_ligand atoms=%s\n' "$(prmtop_atoms "$CPLX")" "$(prmtop_atoms "$RECP")" "$(prmtop_atoms "$LIGP")"
if [ ! -f complex.rst7 ]; then printf 'error complex_restart_missing\n'; exit 3; fi
if [ "$(sed -n '2p' complex.rst7 | awk '{print $1}')" != "$(prmtop_atoms "$CPLX")" ]; then
  printf 'error complex_atom_count_differs\n'
  exit 3
fi

printf '\n[prmtop_copies_without_c4_section]\n'
python3 -I "$C4PY" drop "$CPLX" complex_noc4.prmtop || exit 3
if [ "$MODE" = parts ]; then
  python3 -I "$C4PY" drop "$RECP" receptor_noc4.prmtop || exit 3
  python3 -I "$C4PY" drop "$LIGP" ligand_noc4.prmtop || exit 3
fi

printf 'GB\nigb = 5\nextdiel = 78.3\nsaltcon = 0.15\nsurften = 0.0072\nrgbmax = 25.0\n' > gb.mdin
printf 'single point\n &cntrl\n  imin=1, maxcyc=0, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1,\n /\n' > sander_lj_unset.in
printf 'single point\n &cntrl\n  imin=1, maxcyc=0, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1, lj1264=1,\n /\n' > sander_lj_1.in

run_energy() {
  tag=$1
  prm=$2
  rst=$3
  printf '\n[mmpbsa_py_energy %s]\n' "$tag"
  timeout "$LIMIT" mmpbsa_py_energy -O -i gb.mdin -p "$prm" -c "$rst" -o "mpe_$tag.out" > "mpe_$tag.log" 2>&1
  printf 'exit_code %s\n' "$?"
  head -n 12 "mpe_$tag.log"
  if [ -f "mpe_$tag.out" ]; then head -n 30 "mpe_$tag.out"; else printf 'output_missing\n'; fi
}
run_sander() {
  tag=$1
  prm=$2
  rst=$3
  mdin=$4
  printf '\n[sander %s]\n' "$tag"
  timeout "$LIMIT" sander -O -i "$mdin" -o "sander_$tag.out" -p "$prm" -c "$rst" -r "sander_$tag.rst7" > "sander_$tag.log" 2>&1
  printf 'exit_code %s\n' "$?"
  head -n 12 "sander_$tag.log"
  if [ -f "sander_$tag.out" ]; then grep -E 'VDWAALS|EELEC|Error|ERROR|rror' "sander_$tag.out" | head -n 12; else printf 'output_missing\n'; fi
}

run_energy complex_with_section "$CPLX" complex.rst7
run_energy complex_without_section complex_noc4.prmtop complex.rst7
run_sander complex_with_section_lj_unset "$CPLX" complex.rst7 sander_lj_unset.in
run_sander complex_with_section_lj_1 "$CPLX" complex.rst7 sander_lj_1.in
run_sander complex_without_section_lj_unset complex_noc4.prmtop complex.rst7 sander_lj_unset.in

if [ "$MODE" = parts ]; then
  run_energy receptor_with_section "$RECP" receptor.rst7
  run_energy receptor_without_section receptor_noc4.prmtop receptor.rst7
  run_energy ligand_with_section "$LIGP" ligand.rst7
  run_energy ligand_without_section ligand_noc4.prmtop ligand.rst7
  run_sander receptor_with_section_lj_1 "$RECP" receptor.rst7 sander_lj_1.in
  run_sander ligand_with_section_lj_1 "$LIGP" ligand.rst7 sander_lj_1.in
  run_sander receptor_without_section_lj_unset receptor_noc4.prmtop receptor.rst7 sander_lj_unset.in
  run_sander ligand_without_section_lj_unset ligand_noc4.prmtop ligand.rst7 sander_lj_unset.in
fi

printf '\n[summary]\n'
python3 -I - "$MODE" <<'PY'
import os
import re
import sys

mode = sys.argv[1]
pattern = re.compile(r"VDWAALS\s*=\s*([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)")


def vdw(path):
    if not os.path.exists(path):
        return None
    with open(path, errors="replace") as handle:
        match = pattern.search(handle.read())
    return float(match.group(1)) if match else None


def show(name, value):
    print("%-58s %s" % (name, "not_found" if value is None else "%.6f" % value))


def differs(a, b):
    if a is None or b is None:
        return "not_determined"
    return "yes" if abs(a - b) > 1e-4 else "no"


parts = ["complex"] + (["receptor", "ligand"] if mode == "parts" else [])
table = {}
for p in parts:
    table[p] = {
        "mpe_with": vdw("mpe_%s_with_section.out" % p),
        "mpe_without": vdw("mpe_%s_without_section.out" % p),
        "sander_with_unset": vdw("sander_%s_with_section_lj_unset.out" % p) if p == "complex" else None,
        "sander_with_1": vdw("sander_%s_with_section_lj_1.out" % p),
        "sander_without": vdw("sander_%s_without_section_lj_unset.out" % p),
    }
    for key, value in table[p].items():
        if key == "sander_with_unset" and p != "complex":
            continue
        show("vdwaals_%s_%s" % (p, key), value)
c = table["complex"]
print()
print("mmpbsa_py_energy_output_changes_with_section", differs(c["mpe_with"], c["mpe_without"]))
print("sander_lj1264_unset_changes_with_section", differs(c["sander_with_unset"], c["sander_without"]))
print("sander_lj1264_1_changes_with_section", differs(c["sander_with_1"], c["sander_without"]))
print("mmpbsa_py_energy_matches_sander_lj1264_1", "not_determined" if c["mpe_with"] is None or c["sander_with_1"] is None else ("yes" if abs(c["mpe_with"] - c["sander_with_1"]) <= 1e-4 else "no"))
print("mmpbsa_py_energy_matches_sander_without_section", "not_determined" if c["mpe_with"] is None or c["sander_without"] is None else ("yes" if abs(c["mpe_with"] - c["sander_without"]) <= 1e-4 else "no"))
if c["sander_with_1"] is not None and c["sander_without"] is not None:
    print("complex_c4_term_by_sander_kcal_per_mol %.6f" % (c["sander_with_1"] - c["sander_without"]))
if mode == "parts":
    r, l = table["receptor"], table["ligand"]
    for label, a, b in (("mmpbsa_py_energy", "mpe_with", "mpe_without"), ("sander_lj1264_1_vs_without", "sander_with_1", "sander_without")):
        vals = [c[a], c[b], r[a], r[b], l[a], l[b]]
        if any(v is None for v in vals):
            print("delta_vdwaals_%s not_determined" % label)
            continue
        with_c4 = c[a] - r[a] - l[a]
        without = c[b] - r[b] - l[b]
        print("delta_vdwaals_%s with_section=%.6f without_section=%.6f difference=%.6f" % (label, with_c4, without, with_c4 - without))
PY
exit 0
