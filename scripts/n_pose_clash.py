#!/usr/bin/env python3
import argparse
import collections
import json
import math
import os
import sys

from rdkit import Chem


def receptor_atoms(path):
    atoms = []
    zinc = []
    hydrogens = 0
    with open(path) as handle:
        for line in handle:
            if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
                continue
            name = line[12:16].strip()
            resname = line[17:20].strip().upper()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not element:
                stripped = name.lstrip("0123456789")
                element = stripped[:1].upper() if stripped else ""
            label = "%s %s%s %s" % (line[:6].strip(), resname, line[22:26].strip(), name)
            record = {"label": label, "element": element, "resname": resname, "xyz": xyz}
            if element in ("H", "D"):
                hydrogens += 1
                continue
            if element == "ZN" or resname == "ZN":
                zinc.append(record)
                continue
            atoms.append(record)
    return atoms, zinc, hydrogens


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--pose", required=True)
    ap.add_argument("--cutoff", type=float, default=2.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    for path in (args.receptor, args.pose):
        if not os.path.exists(path):
            print("error missing_input", path)
            return 2
    print("receptor", args.receptor)
    print("pose", args.pose)
    print("clash_when_distance_at_most_angstrom", args.cutoff, "(inclusive, 1e-9 tolerance)")

    atoms, zinc, hydrogens = receptor_atoms(args.receptor)
    print("receptor_heavy_atoms_counted", len(atoms))
    print("receptor_zinc_atoms_not_counted", len(zinc))
    print("receptor_hydrogens_not_counted", hydrogens)
    census = collections.Counter(a["resname"] for a in atoms)
    non_standard = {k: v for k, v in census.items() if k not in (
        "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU", "GLH", "GLY",
        "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE", "PRO", "SER",
        "THR", "TRP", "TYR", "VAL", "HYP", "ACE", "NME", "NHE")}
    print("receptor_non_standard_residues_counted", json.dumps(non_standard, sort_keys=True))
    if not atoms:
        print("error receptor_has_no_heavy_atoms")
        return 2

    mol = next(iter(Chem.SDMolSupplier(args.pose, removeHs=False, sanitize=True)), None)
    if mol is None or mol.GetNumConformers() < 1:
        print("error pose_unparsable_or_no_conformer")
        return 2
    conf = mol.GetConformer()
    ligand = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        pos = conf.GetAtomPosition(atom.GetIdx())
        ligand.append((atom.GetIdx(), atom.GetSymbol(), (pos.x, pos.y, pos.z)))
    print("ligand_heavy_atoms", len(ligand))

    pairs = []
    for index, symbol, lxyz in ligand:
        best = None
        for atom in atoms:
            d = math.dist(lxyz, atom["xyz"])
            if best is None or d < best[0]:
                best = (d, atom)
        pairs.append((best[0], index, symbol, best[1]))
    pairs.sort(key=lambda item: item[0])
    for d, index, symbol, atom in pairs[:5]:
        print("closest ligand_atom=%d(%s) receptor_atom=[%s] distance=%.3f" % (
            index, symbol, atom["label"], d))
    min_distance = pairs[0][0]
    clashing = [p for p in pairs if p[0] <= args.cutoff + 1e-9]
    print("ligand_heavy_atoms_at_or_below_cutoff", len(clashing))
    print("min_ligand_to_receptor_heavy_atom_angstrom", round(min_distance, 3))
    passed = len(clashing) == 0
    print("clash_test_passed", passed)

    if args.out:
        record = {
            "receptor": args.receptor,
            "pose": args.pose,
            "cutoff_angstrom": args.cutoff,
            "receptor_heavy_atoms_counted": len(atoms),
            "receptor_zinc_atoms_not_counted": len(zinc),
            "ligand_heavy_atoms": len(ligand),
            "min_ligand_to_receptor_heavy_atom_angstrom": min_distance,
            "closest": {
                "ligand_atom": pairs[0][1],
                "receptor_atom": pairs[0][3]["label"],
            },
            "ligand_heavy_atoms_at_or_below_cutoff": len(clashing),
            "clash_test_passed": passed,
        }
        with open(args.out, "w") as handle:
            json.dump(record, handle, indent=2, sort_keys=True)
            handle.write("\n")
        print("wrote", args.out)
    return 0 if passed else 11


if __name__ == "__main__":
    sys.exit(main())
