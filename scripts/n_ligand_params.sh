#!/usr/bin/env bash
set -u

if [ "$#" -ne 5 ]; then
  printf 'usage: %s <ligand_in> <informat> <net_charge> <resname> <out_prefix>\n' "$0"
  exit 64
fi

LIG_IN="$1"
INFMT="$2"
NETQ="$3"
RESNAME="$4"
OUT_PREFIX="$5"

OUT_DIR=$(dirname "$OUT_PREFIX")
mkdir -p "$OUT_DIR"

printf 'n_ligand_params %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'ligand_in %s\n' "$LIG_IN"
printf 'informat %s\n' "$INFMT"
printf 'net_charge %s\n' "$NETQ"
printf 'resname %s\n' "$RESNAME"
printf 'out_prefix %s\n' "$OUT_PREFIX"

if [ ! -f "$LIG_IN" ]; then printf 'error missing_input %s\n' "$LIG_IN"; exit 2; fi
ls -l "$LIG_IN"

printf '\n[element_census_before_anything]\n'
python3 - "$LIG_IN" "$INFMT" <<'PY'
import collections
import sys

path, fmt = sys.argv[1], sys.argv[2]
counts = collections.Counter()
total = 0
if fmt == "pdb":
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        total += 1
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            name = line[12:16].strip().lstrip("0123456789")
            element = name[:1].upper() if name else "?"
        counts[element] += 1
elif fmt == "mol2":
    inblock = False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            inblock = True
            continue
        if line.startswith("@<TRIPOS>") and inblock:
            break
        if inblock and line.strip():
            total += 1
            parts = line.split()
            if len(parts) >= 6:
                counts[parts[5].split(".")[0].upper()] += 1
elif fmt in ("sdf", "mdl"):
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    mol = next(Chem.SDMolSupplier(path, removeHs=False, sanitize=True))
    if mol is None:
        print("error unparsable_sdf")
        sys.exit(2)
    for atom in mol.GetAtoms():
        total += 1
        counts[atom.GetSymbol().upper()] += 1
    print("formal_charge", Chem.GetFormalCharge(mol))
    print("formula", rdMolDescriptors.CalcMolFormula(mol))
    print("conformers", mol.GetNumConformers())
else:
    print("unsupported_format", fmt)
    sys.exit(2)
print("atoms_total", total)
for element in sorted(counts):
    print("element", element, counts[element])
print("heavy_atoms", sum(v for k, v in counts.items() if k != "H"))
PY

printf '\n[antechamber]\n'
antechamber -i "$LIG_IN" -fi "$INFMT" -o "${OUT_PREFIX}.mol2" -fo mol2 \
  -c bcc -nc "$NETQ" -at gaff2 -rn "$RESNAME" -s 2 -pf y
AC_RC=$?
printf 'antechamber_exit_code %s\n' "$AC_RC"
if [ "$AC_RC" -ne 0 ] || [ ! -f "${OUT_PREFIX}.mol2" ]; then
  printf 'error antechamber_failed\n'
  exit 3
fi
ls -l "${OUT_PREFIX}.mol2"

printf '\n[parmchk2]\n'
parmchk2 -i "${OUT_PREFIX}.mol2" -f mol2 -o "${OUT_PREFIX}.frcmod" -s gaff2
PC_RC=$?
printf 'parmchk2_exit_code %s\n' "$PC_RC"
if [ "$PC_RC" -ne 0 ] || [ ! -f "${OUT_PREFIX}.frcmod" ]; then
  printf 'error parmchk2_failed\n'
  exit 4
fi
ls -l "${OUT_PREFIX}.frcmod"

printf '\n[frcmod_contents]\n'
cat "${OUT_PREFIX}.frcmod"

printf '\n[charge_sum]\n'
python3 - "${OUT_PREFIX}.mol2" "$NETQ" <<'PY'
import sys

path, declared = sys.argv[1], float(sys.argv[2])
inblock = False
total = 0.0
count = 0
for line in open(path):
    if line.startswith("@<TRIPOS>ATOM"):
        inblock = True
        continue
    if line.startswith("@<TRIPOS>") and inblock:
        break
    if inblock and line.strip():
        parts = line.split()
        if len(parts) >= 9:
            total += float(parts[8])
            count += 1
print("atoms_with_charges", count)
print("charge_sum", round(total, 6))
print("declared_net_charge", declared)
print("charge_sum_matches_declared", abs(total - declared) < 0.01)
sys.exit(0 if abs(total - declared) < 0.01 else 1)
PY
exit $?
