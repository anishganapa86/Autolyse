#!/usr/bin/env bash
set -u

if [ "$#" -ne 6 ] && [ "$#" -ne 7 ]; then
  printf 'usage: %s <solvated_prmtop> <dcd> <ligand_resname> <strip_mask> <mmpbsa_in> <out_prefix> [<cpptraj_prmtop>]\n' "$0"
  exit 64
fi

SOLV_PRMTOP="$1"
DCD="$2"
LIG_RESNAME="$3"
STRIP_MASK="$4"
MMPBSA_IN="$5"
OUT_PREFIX="$6"
SP_PRMTOP="${7:-$1}"

OUT_DIR=$(dirname "$OUT_PREFIX")
mkdir -p "$OUT_DIR"

printf 'n_mmpbsa_smoke %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'solvated_prmtop %s\n' "$SOLV_PRMTOP"
printf 'cpptraj_prmtop %s\n' "$SP_PRMTOP"
printf 'dcd %s\n' "$DCD"
printf 'ligand_resname %s\n' "$LIG_RESNAME"
printf 'strip_mask %s\n' "$STRIP_MASK"
printf 'mmpbsa_in %s\n' "$MMPBSA_IN"
printf 'out_prefix %s\n' "$OUT_PREFIX"

for f in "$SOLV_PRMTOP" "$SP_PRMTOP" "$DCD" "$MMPBSA_IN"; do
  if [ ! -f "$f" ]; then printf 'error missing_input %s\n' "$f"; exit 2; fi
done

prmtop_atoms() {
  grep -A 2 '^%FLAG POINTERS' "$1" | sed -n '3p' | awk '{print $1}'
}
prmtop_c4() {
  grep -c '^%FLAG LENNARD_JONES_CCOEF' "$1" || true
}
printf '\n[topology_pair]\n'
printf 'solvated_prmtop atoms=%s c4_section=%s\n' "$(prmtop_atoms "$SOLV_PRMTOP")" "$(prmtop_c4 "$SOLV_PRMTOP")"
printf 'cpptraj_prmtop atoms=%s c4_section=%s\n' "$(prmtop_atoms "$SP_PRMTOP")" "$(prmtop_c4 "$SP_PRMTOP")"
if [ "$(prmtop_atoms "$SOLV_PRMTOP")" != "$(prmtop_atoms "$SP_PRMTOP")" ]; then
  printf 'error atom_count_differs\n'
  exit 2
fi

EXISTING=$(compgen -G "${OUT_PREFIX}_*" || true)
if [ -n "$EXISTING" ]; then
  printf 'error outputs_exist_for_prefix\n%s\n' "$EXISTING"
  exit 6
fi
LEFTOVER=$(compgen -G "_MMPBSA_*" || true)
if [ -n "$LEFTOVER" ]; then
  printf 'error mmpbsa_temp_files_in_cwd\n%s\n' "$LEFTOVER"
  exit 6
fi

ls -l "$SOLV_PRMTOP" "$SP_PRMTOP" "$DCD" "$MMPBSA_IN"

printf '\n[mmpbsa_input_as_used]\n'
cat "$MMPBSA_IN"

printf '\n[cpptraj_convert]\n'
NC="${OUT_PREFIX}_traj.nc"
printf 'parm %s\ntrajin %s\ntrajout %s netcdf\nrun\nquit\n' "$SP_PRMTOP" "$DCD" "$NC" \
  | cpptraj
if [ ! -f "$NC" ]; then printf 'error netcdf_not_written %s\n' "$NC"; exit 3; fi
ls -l "$NC"

printf '\n[cpptraj_frame_count]\n'
printf 'parm %s\ntrajin %s\nrun\nquit\n' "$SP_PRMTOP" "$NC" | cpptraj | grep -iE 'frames|coordinate'

printf '\n[ante_mmpbsa]\n'
CP="${OUT_PREFIX}_complex.prmtop"
RP="${OUT_PREFIX}_receptor.prmtop"
LP="${OUT_PREFIX}_ligand.prmtop"
ante-MMPBSA.py -p "$SOLV_PRMTOP" -c "$CP" -r "$RP" -l "$LP" \
  -s "$STRIP_MASK" -n ":${LIG_RESNAME}" --radii=mbondi2
ANTE_RC=$?
printf 'ante_exit_code %s\n' "$ANTE_RC"
if [ "$ANTE_RC" -ne 0 ]; then exit 4; fi
for f in "$CP" "$RP" "$LP"; do
  if [ ! -f "$f" ]; then printf 'error missing_prmtop %s\n' "$f"; exit 4; fi
done
ls -l "$CP" "$RP" "$LP"

printf '\n[prmtop_contents]\n'
for f in "$CP" "$RP" "$LP"; do
  natom=$(grep -A 2 '^%FLAG POINTERS' "$f" | sed -n '3p' | awk '{print $1}')
  c4=$(grep -c '^%FLAG LENNARD_JONES_CCOEF' "$f" || true)
  printf '%s atoms=%s c4_section=%s\n' "$f" "$natom" "$c4"
done

printf '\n[zinc_placement]\n'
printf 'parm %s\natominfo :ZN\nquit\n' "$RP" | cpptraj 2>&1 | grep -iE 'ZN|atom' | head -n 20
printf 'parm %s\natominfo :ZN\nquit\n' "$LP" | cpptraj 2>&1 | grep -iE 'ZN|atom' | head -n 20

printf '\n[mmpbsa_run]\n'
DAT="${OUT_PREFIX}_results.dat"
START=$(date +%s.%N)
MMPBSA.py -O -i "$MMPBSA_IN" -o "$DAT" \
  -sp "$SP_PRMTOP" -cp "$CP" -rp "$RP" -lp "$LP" -y "$NC" 2>&1
MM_RC=$?
END=$(date +%s.%N)
ELAPSED=$(awk -v a="$START" -v b="$END" 'BEGIN{printf "%.3f", b-a}')
printf 'mmpbsa_exit_code %s\n' "$MM_RC"
printf 'mmpbsa_wall_seconds %s\n' "$ELAPSED"
if [ "$MM_RC" -ne 0 ]; then
  printf '\n[mmpbsa_retained_files]\n'
  ls -l _MMPBSA_* 2>&1
  for f in _MMPBSA_*.out _MMPBSA_*mdout*; do
    if [ -f "$f" ]; then
      printf '\n[%s]\n' "$f"
      head -n 150 "$f"
    fi
  done
  exit 5
fi
if [ ! -f "$DAT" ]; then printf 'error results_missing %s\n' "$DAT"; exit 5; fi

printf '\n[results_file]\n'
cat "$DAT"

printf '\n[finiteness_check]\n'
python3 - "$DAT" "$ELAPSED" "${OUT_PREFIX}_mmpbsa.json" <<'PY'
import json
import math
import re
import sys

path, elapsed, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
text = open(path).read()
lines = text.splitlines()
blocks = {}
current = None
for line in lines:
    stripped = line.strip()
    upper = stripped.upper()
    if upper.startswith("GENERALIZED BORN"):
        current = "GB"
    elif upper.startswith("POISSON BOLTZMANN"):
        current = "PB"
    if current and stripped.upper().startswith("DELTA TOTAL"):
        nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", stripped)
        if nums:
            blocks.setdefault(current, []).append([float(v) for v in nums])

print("blocks_found", sorted(blocks))
record = {"results_file": path, "mmpbsa_wall_seconds": elapsed, "values": {}}
ok = bool(blocks)
for key in sorted(blocks):
    row = blocks[key][0]
    value = row[0]
    finite = math.isfinite(value)
    print("%s delta_total %s finite=%s row=%s" % (key, value, finite, row))
    record["values"][key] = {"delta_total": value, "row": row, "finite": finite}
    ok = ok and finite
record["all_finite"] = ok
with open(out, "w") as handle:
    json.dump(record, handle, indent=2, sort_keys=True)
    handle.write("\n")
print("wrote", out)
print("all_finite", ok)
sys.exit(0 if ok else 1)
PY
FIN_RC=$?
printf 'finiteness_exit_code %s\n' "$FIN_RC"
exit "$FIN_RC"
