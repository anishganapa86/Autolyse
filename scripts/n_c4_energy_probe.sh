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

printf '\n[installed_call_sites]\n'
MODS=$(python3 -I -c 'import os, MMPBSA_mods; print(os.path.dirname(MMPBSA_mods.__file__))' 2>/dev/null || true)
printf 'mmpbsa_mods_dir %s\n' "${MODS:-not_found}"
if [ -n "$MODS" ] && [ -d "$MODS" ]; then
  printf -- '--- files\n'
  ls "$MODS" | tr '\n' ' '
  printf '\n--- lines with command_args\n'
  grep -n 'command_args' "$MODS"/*.py | head -n 60
  printf -- '--- first GB call site of EnergyCalculation\n'
  grep -n -A6 "EnergyCalculation(progs\['gb'\]" "$MODS"/*.py | head -n 16
  printf -- '--- count of lines with mmpbsa_py_energy\n'
  grep -c 'mmpbsa_py_energy' "$MODS"/*.py | grep -v ':0$'
fi

printf '\n[c4_in_dry_topologies]\n'
for f in "$CPLX" "$RECP" "$LIGP"; do
  python3 -I "$C4PY" report "$f"
  printf '\n'
done

printf '[net_charge_from_dry_prmtops]\n'
python3 -I - "$CPLX" "$RECP" "$LIGP" <<'PY'
import re
import sys

for path in sys.argv[1:]:
    with open(path, errors="replace") as handle:
        lines = handle.read().splitlines()
    hits = [i for i, line in enumerate(lines) if line.startswith("%FLAG CHARGE")]
    if not hits:
        print("file %s charge_flag_missing" % path)
        continue
    values = []
    for line in lines[hits[0] + 2:]:
        if line.startswith("%"):
            break
        values += [float(x) for x in re.findall(r"-?\d\.\d{8}E[+-]\d\d", line)]
    print("file %s charges=%d net_charge_e=%.4f" % (path, len(values), sum(values) / 18.2223))
PY

prmtop_atoms() {
  grep -A 2 '^%FLAG POINTERS' "$1" | sed -n '3p' | awk '{print $1}'
}

printf '\n[coordinates]\n'
cat > frames.in <<EOF
parm $TOP
trajin $NC $FRAME $FRAME 1
autoimage
strip :WAT,Cl*,CIO,Cs+,IB,K*,Li+,MG*,Na+,Rb+,CS,RB,NA,F,CL
outtraj complex.rst7 onlyframes 1 nobox restart
outtraj complex.mdcrd onlyframes 1 nobox crd
strip :$LIGRES
outtraj receptor.rst7 onlyframes 1 nobox restart
outtraj receptor.mdcrd onlyframes 1 nobox crd
unstrip
strip :WAT,Cl*,CIO,Cs+,IB,K*,Li+,MG*,Na+,Rb+,CS,RB,NA,F,CL
strip :1-$((LIGRES - 1))
outtraj ligand.rst7 onlyframes 1 nobox restart
outtraj ligand.mdcrd onlyframes 1 nobox crd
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
  if [ -f "$k.mdcrd" ]; then
    printf '%s.mdcrd lines=%s\n' "$k" "$(wc -l < "$k.mdcrd" | tr -d ' ')"
  else
    printf '%s.mdcrd missing\n' "$k"
  fi
done
printf 'dry_complex atoms=%s dry_receptor atoms=%s dry_ligand atoms=%s\n' "$(prmtop_atoms "$CPLX")" "$(prmtop_atoms "$RECP")" "$(prmtop_atoms "$LIGP")"
for k in complex receptor ligand; do
  case "$k" in
    complex) P="$CPLX" ;;
    receptor) P="$RECP" ;;
    ligand) P="$LIGP" ;;
  esac
  n=$(prmtop_atoms "$P")
  printf '%s.mdcrd expected_lines=%s\n' "$k" "$(( (3 * n + 9) / 10 + 1 ))"
done
if [ ! -f complex.rst7 ] || [ ! -f complex.mdcrd ]; then printf 'error complex_coordinates_missing\n'; exit 3; fi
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

printf '\n[mdcrd_readback_for_sander]\n'
readback() {
  part=$1
  prm=$2
  printf 'parm %s\ntrajin %s.mdcrd\ntrajout %s_rt.rst7 restart nobox\nrun\nquit\n' "$prm" "$part" "$part" > "rt_$part.in"
  cpptraj -i "rt_$part.in" > "rt_$part.out" 2>&1
  printf '%s readback_exit_code %s\n' "$part" "$?"
  if [ -f "${part}_rt.rst7" ]; then
    printf '%s_rt.rst7 atoms=%s\n' "$part" "$(sed -n '2p' "${part}_rt.rst7" | awk '{print $1}')"
  else
    printf '%s_rt.rst7 missing\n' "$part"
    tail -n 6 "rt_$part.out"
  fi
}
readback complex complex_noc4.prmtop
if [ "$MODE" = parts ]; then
  readback receptor receptor_noc4.prmtop
  readback ligand ligand_noc4.prmtop
fi

printf 'GB\nigb = 5\nextdiel = 78.3\nsaltcon = 0.15\nsurften = 0.0072\nrgbmax = 25.0\n' > gb.mdin
printf 'single point\n &cntrl\n  imin=1, maxcyc=0, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1,\n /\n' > sander_lj_unset.in
printf 'single point\n &cntrl\n  imin=1, maxcyc=0, ncyc=0, ntb=0, igb=0, cut=999.0, ntpr=1, ntx=1, lj1264=1,\n /\n' > sander_lj_1.in

run_energy() {
  tag=$1
  prm=$2
  rst=$3
  crd=$4
  printf '\n[mmpbsa_py_energy %s]\n' "$tag"
  printf 'command mmpbsa_py_energy -O -i gb.mdin -p %s -c %s -y %s -o mpe_%s.out -r mpe_%s.rst7\n' "$prm" "$rst" "$crd" "$tag" "$tag"
  timeout "$LIMIT" mmpbsa_py_energy -O -i gb.mdin -p "$prm" -c "$rst" -y "$crd" -o "mpe_$tag.out" -r "mpe_$tag.rst7" > "mpe_$tag.log" 2>&1
  printf 'exit_code %s\n' "$?"
  head -n 12 "mpe_$tag.log"
  if [ -f "mpe_$tag.out" ]; then
    printf 'vdwaals_lines_in_output %s\n' "$(grep -c 'VDWAALS' "mpe_$tag.out")"
    head -n 30 "mpe_$tag.out"
  else
    printf 'output_missing\n'
  fi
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

run_energy complex_with_section "$CPLX" complex.rst7 complex.mdcrd
run_energy complex_without_section complex_noc4.prmtop complex.rst7 complex.mdcrd
run_sander complex_with_section_lj_unset "$CPLX" complex.rst7 sander_lj_unset.in
run_sander complex_with_section_lj_1 "$CPLX" complex.rst7 sander_lj_1.in
run_sander complex_without_section_lj_unset complex_noc4.prmtop complex.rst7 sander_lj_unset.in
run_sander complex_rt_with_section_lj_1 "$CPLX" complex_rt.rst7 sander_lj_1.in
run_sander complex_rt_without_section_lj_unset complex_noc4.prmtop complex_rt.rst7 sander_lj_unset.in

if [ "$MODE" = parts ]; then
  run_energy receptor_with_section "$RECP" receptor.rst7 receptor.mdcrd
  run_energy receptor_without_section receptor_noc4.prmtop receptor.rst7 receptor.mdcrd
  run_energy ligand_with_section "$LIGP" ligand.rst7 ligand.mdcrd
  run_energy ligand_without_section ligand_noc4.prmtop ligand.rst7 ligand.mdcrd
  run_sander receptor_with_section_lj_1 "$RECP" receptor.rst7 sander_lj_1.in
  run_sander ligand_with_section_lj_1 "$LIGP" ligand.rst7 sander_lj_1.in
  run_sander receptor_without_section_lj_unset receptor_noc4.prmtop receptor.rst7 sander_lj_unset.in
  run_sander ligand_without_section_lj_unset ligand_noc4.prmtop ligand.rst7 sander_lj_unset.in
  run_sander receptor_rt_with_section_lj_1 "$RECP" receptor_rt.rst7 sander_lj_1.in
  run_sander ligand_rt_with_section_lj_1 "$LIGP" ligand_rt.rst7 sander_lj_1.in
  run_sander receptor_rt_without_section_lj_unset receptor_noc4.prmtop receptor_rt.rst7 sander_lj_unset.in
  run_sander ligand_rt_without_section_lj_unset ligand_noc4.prmtop ligand_rt.rst7 sander_lj_unset.in
fi

printf '\n[summary]\n'
python3 -I - "$MODE" <<'PY'
import os
import re
import sys

mode = sys.argv[1]
pattern = re.compile(r"VDWAALS\s*=\s*([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)")
number = re.compile(r"-?\d+\.\d{7}")
TOL = 1e-3


def vdw(path):
    if not os.path.exists(path):
        return None
    with open(path, errors="replace") as handle:
        match = pattern.search(handle.read())
    return float(match.group(1)) if match else None


def coords(path):
    if not os.path.exists(path):
        return None
    with open(path, errors="replace") as handle:
        lines = handle.read().splitlines()[2:]
    return [float(x) for x in number.findall("\n".join(lines))]


def show(name, value):
    print("%-62s %s" % (name, "not_found" if value is None else "%.4f" % value))


def sub(a, b):
    return None if a is None or b is None else a - b


def flag(value):
    if value is None:
        return "not_determined"
    return "yes" if abs(value) > TOL else "no"


parts = ["complex"] + (["receptor", "ligand"] if mode == "parts" else [])
paths = {
    "mpe_with": "mpe_{p}_with_section.out",
    "mpe_without": "mpe_{p}_without_section.out",
    "sander_rt_with": "sander_{p}_rt_with_section_lj_1.out",
    "sander_rt_without": "sander_{p}_rt_without_section_lj_unset.out",
    "sander_rst7_with": "sander_{p}_with_section_lj_1.out",
    "sander_rst7_without": "sander_{p}_without_section_lj_unset.out",
}
table = {}
for p in parts:
    table[p] = {key: vdw(pat.format(p=p)) for key, pat in paths.items()}
    for key in paths:
        show("vdwaals_%s_%s" % (p, key), table[p][key])

print()
for p in parts:
    a, b = coords("%s.rst7" % p), coords("%s_rt.rst7" % p)
    if a is None or b is None or len(a) != len(b) or not a:
        print("coord_roundtrip_max_abs_diff_angstrom %s not_determined" % p)
    else:
        print("coord_roundtrip_max_abs_diff_angstrom %s %.6f n=%d" % (p, max(abs(x - y) for x, y in zip(a, b)), len(a)))

print()
methods = {
    "mpe": ("mpe_with", "mpe_without"),
    "sander_rt": ("sander_rt_with", "sander_rt_without"),
    "sander_rst7": ("sander_rst7_with", "sander_rst7_without"),
}
terms = {}
for p in parts:
    terms[p] = {}
    for m, (w, wo) in methods.items():
        terms[p][m] = sub(table[p][w], table[p][wo])
        show("c4_term_%s_%s_kcal_per_mol" % (p, m), terms[p][m])

c = table["complex"]
print()
print("mmpbsa_py_energy_output_changes_with_section", flag(terms["complex"]["mpe"]))
print("sander_output_changes_with_section", flag(terms["complex"]["sander_rt"]))
show("complex_mpe_with_minus_sander_rt_with", sub(c["mpe_with"], c["sander_rt_with"]))
show("complex_mpe_without_minus_sander_rt_without", sub(c["mpe_without"], c["sander_rt_without"]))
print("mmpbsa_py_energy_matches_sander_with_section", "not_determined" if sub(c["mpe_with"], c["sander_rt_with"]) is None else ("yes" if abs(sub(c["mpe_with"], c["sander_rt_with"])) <= TOL else "no"))
print("mmpbsa_py_energy_matches_sander_without_section", "not_determined" if sub(c["mpe_without"], c["sander_rt_without"]) is None else ("yes" if abs(sub(c["mpe_without"], c["sander_rt_without"])) <= TOL else "no"))
print("tolerance_kcal_per_mol %.4f" % TOL)

if mode == "parts":
    print()
    r, l = table["receptor"], table["ligand"]
    for m, (w, wo) in methods.items():
        vals = [c[w], c[wo], r[w], r[wo], l[w], l[wo]]
        if any(v is None for v in vals):
            print("delta_vdwaals_%s not_determined" % m)
            continue
        with_c4 = c[w] - r[w] - l[w]
        without = c[wo] - r[wo] - l[wo]
        print("delta_vdwaals_%s with_section=%.4f without_section=%.4f difference=%.4f" % (m, with_c4, without, with_c4 - without))
PY
exit 0
