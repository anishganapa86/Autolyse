#!/usr/bin/env python3
import argparse
import json
import math
import os
import sys

from rdkit import Chem


def read_sdf(path):
    mol = Chem.MolFromMolFile(path, removeHs=False, sanitize=True)
    if mol is None:
        return None
    conf = mol.GetConformer()
    out = []
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        out.append((atom.GetSymbol().upper(), (pos.x, pos.y, pos.z)))
    return out


def read_mol2(path):
    out = []
    inblock = False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            inblock = True
            continue
        if line.startswith("@<TRIPOS>") and inblock:
            break
        if inblock and line.strip():
            parts = line.split()
            if len(parts) < 6:
                continue
            name_el = "".join(c for c in parts[1] if c.isalpha())[:1].upper()
            type_el = "".join(c for c in parts[5].split(".")[0] if c.isalpha())[:1].upper()
            out.append((name_el, type_el,
                        (float(parts[2]), float(parts[3]), float(parts[4]))))
    return out


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--mol2", required=True)
    ap.add_argument("--max-deviation", type=float, default=0.001)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    for path in (args.sdf, args.mol2):
        if not os.path.exists(path):
            print("error missing_input", path)
            return 2
    print("sdf", args.sdf)
    print("mol2", args.mol2)
    print("max_deviation_allowed_angstrom", args.max_deviation)

    sdf_atoms = read_sdf(args.sdf)
    if sdf_atoms is None:
        print("error sdf_unparsable", args.sdf)
        return 2
    mol2_atoms = read_mol2(args.mol2)
    print("sdf_atoms", len(sdf_atoms))
    print("mol2_atoms", len(mol2_atoms))
    if len(sdf_atoms) != len(mol2_atoms):
        print("error atom_count_differs")
        return 3

    name_mismatch = [i for i, (a, b) in enumerate(zip(sdf_atoms, mol2_atoms)) if a[0] != b[0]]
    type_mismatch = [i for i, (a, b) in enumerate(zip(sdf_atoms, mol2_atoms)) if a[0] != b[1]]
    print("element_mismatches_by_mol2_name", len(name_mismatch))
    print("element_mismatches_by_mol2_type", len(type_mismatch))
    for i in name_mismatch[:10]:
        print("mismatch_at_index %d sdf=%s mol2_name=%s mol2_type=%s" % (
            i, sdf_atoms[i][0], mol2_atoms[i][0], mol2_atoms[i][1]))
    if name_mismatch:
        print("error atom_order_differs_between_files")
        return 4

    heavy_devs = []
    all_devs = []
    for index, (a, b) in enumerate(zip(sdf_atoms, mol2_atoms)):
        d = distance(a[1], b[2])
        all_devs.append(d)
        if a[0] != "H":
            heavy_devs.append((index, d))

    print("heavy_atoms_compared", len(heavy_devs))
    worst = sorted(heavy_devs, key=lambda item: item[1], reverse=True)
    for index, d in worst[:5]:
        print("heavy_atom_deviation index=%d element=%s %.6f" % (index, sdf_atoms[index][0], d))
    max_heavy = max(d for _, d in heavy_devs)
    rmsd = math.sqrt(sum(d * d for _, d in heavy_devs) / len(heavy_devs))
    print("max_heavy_atom_deviation_angstrom", round(max_heavy, 6))
    print("rmsd_heavy_atoms_angstrom", round(rmsd, 6))
    print("heavy_atoms_beyond_tolerance", sum(1 for _, d in heavy_devs if d > args.max_deviation))
    print("max_deviation_any_atom_angstrom", round(max(all_devs), 6))

    ok = max_heavy <= args.max_deviation
    print("docked_pose_preserved", ok)

    if args.out:
        record = {
            "sdf": args.sdf,
            "mol2": args.mol2,
            "atoms": len(sdf_atoms),
            "heavy_atoms_compared": len(heavy_devs),
            "max_heavy_atom_deviation_angstrom": max_heavy,
            "rmsd_heavy_atoms_angstrom": rmsd,
            "max_deviation_any_atom_angstrom": max(all_devs),
            "max_deviation_allowed_angstrom": args.max_deviation,
            "docked_pose_preserved": ok,
        }
        with open(args.out, "w") as handle:
            json.dump(record, handle, indent=2, sort_keys=True)
            handle.write("\n")
        print("wrote", args.out)
    return 0 if ok else 5


if __name__ == "__main__":
    sys.exit(main())
