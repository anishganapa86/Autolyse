#!/usr/bin/env python3
import argparse
import json
import os
import sys

import numpy as np
import parmed

PROTEIN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HYP", "ACE", "NME", "NHE",
}
SOLVENT_RESNAMES = {"WAT", "HOH", "NA+", "CL-", "NA", "CL"}
DONOR_ELEMENTS = {"N", "O", "S"}


def element_of(atom):
    name = getattr(atom, "element_name", None)
    if name:
        return name.upper()
    return "".join(ch for ch in atom.name if ch.isalpha())[:1].upper()


def find_zinc(parm):
    return [a for a in parm.atoms if element_of(a) == "ZN"]


def place(args):
    if os.path.exists(args.out):
        print("error output_exists", args.out)
        return 6
    parm = parmed.load_file(args.prmtop, xyz=args.inpcrd)
    coords = np.array(parm.coordinates, dtype=float).reshape(-1, 3)
    print("prmtop", args.prmtop)
    print("inpcrd", args.inpcrd)
    print("atoms", len(parm.atoms))
    zinc = find_zinc(parm)
    print("zinc_atoms", len(zinc))
    if len(zinc) != 1:
        print("error zinc_atom_count_not_one", len(zinc))
        return 2
    zi = zinc[0].idx
    zpos = coords[zi]
    ligand = [a for a in parm.atoms if a.residue.name == args.ligand_resname]
    print("ligand_resname", args.ligand_resname)
    print("ligand_atoms", len(ligand))
    if not ligand:
        print("error ligand_not_found", args.ligand_resname)
        return 2
    lig_idx = np.array([a.idx for a in ligand])
    donors = [a for a in ligand if element_of(a) in DONOR_ELEMENTS]
    print("ligand_donor_atoms", len(donors))
    if not donors:
        print("error ligand_has_no_donor_atom")
        return 3
    print("listing_before_any_change")
    rows = []
    for atom in donors:
        dist = float(np.linalg.norm(coords[atom.idx] - zpos))
        rows.append((dist, atom))
    rows.sort(key=lambda item: item[0])
    for dist, atom in rows:
        print("ligand_donor %.3f idx=%d %s %s %s" % (
            dist, atom.idx, atom.residue.name, atom.name, element_of(atom)))
    dist0, nearest = rows[0]
    print("nearest_donor_before %.3f idx=%d %s" % (dist0, nearest.idx, nearest.name))
    direction = (coords[nearest.idx] - zpos) / dist0
    shift = direction * (args.distance - dist0)
    print("translation_angstrom %.4f %.4f %.4f norm=%.4f" % (
        shift[0], shift[1], shift[2], float(np.linalg.norm(shift))))
    moved = coords.copy()
    moved[lig_idx] = moved[lig_idx] + shift

    donor_after = float(np.linalg.norm(moved[nearest.idx] - zpos))
    print("nearest_donor_after %.4f" % donor_after)
    lig_heavy = np.array([a.idx for a in ligand if element_of(a) != "H"])
    rec_heavy = np.array([
        a.idx for a in parm.atoms
        if element_of(a) not in ("H", "ZN")
        and a.residue.name.upper() not in SOLVENT_RESNAMES
        and a.residue.name != args.ligand_resname
    ])
    wat_heavy = np.array([
        a.idx for a in parm.atoms
        if element_of(a) != "H" and a.residue.name.upper() in SOLVENT_RESNAMES
    ])
    zinc_to_lig = np.linalg.norm(moved[lig_heavy] - zpos, axis=1)
    closest_to_zinc = int(np.argmin(zinc_to_lig))
    print("closest_ligand_heavy_to_zinc %.3f %s" % (
        float(zinc_to_lig[closest_to_zinc]), parm.atoms[int(lig_heavy[closest_to_zinc])].name))
    diff = moved[lig_heavy][:, None, :] - moved[rec_heavy][None, :, :]
    dmat = np.linalg.norm(diff, axis=2)
    li, ri = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
    rec_min = float(dmat[li, ri])
    rec_atom = parm.atoms[int(rec_heavy[ri])]
    print("closest_ligand_to_receptor_heavy %.3f ligand=%s receptor=%s %s %s" % (
        rec_min, parm.atoms[int(lig_heavy[li])].name, rec_atom.residue.name,
        rec_atom.residue.number, rec_atom.name))
    if len(wat_heavy):
        wdiff = moved[lig_heavy][:, None, :] - moved[wat_heavy][None, :, :]
        wd = np.linalg.norm(wdiff, axis=2)
        print("solvent_heavy_within_2.0A_of_ligand", int((wd.min(axis=0) < 2.0).sum()))
        print("closest_ligand_to_solvent_heavy %.3f" % float(wd.min()))
    print("refuse_below_angstrom", args.refuse_below)
    if rec_min < args.refuse_below:
        print("error ligand_overlaps_receptor_below_refuse_distance", rec_min)
        return 4

    parm.coordinates = moved
    parm.save(args.out)
    print("wrote", args.out)
    return 0


def verify(args):
    parm = parmed.load_file(args.prmtop)
    zinc = find_zinc(parm)
    print("prmtop", args.prmtop)
    print("zinc_atoms", len(zinc))
    if len(zinc) != 1:
        print("error zinc_atom_count_not_one", len(zinc))
        return 2
    zinc_atom = zinc[0]

    term_attrs = (
        ("bonds", ("atom1", "atom2")),
        ("angles", ("atom1", "atom2", "atom3")),
        ("dihedrals", ("atom1", "atom2", "atom3", "atom4")),
        ("impropers", ("atom1", "atom2", "atom3", "atom4")),
    )
    counts = {}
    for name, attrs in term_attrs:
        hit = 0
        for term in getattr(parm, name, []):
            if any(getattr(term, attr) is zinc_atom for attr in attrs):
                hit += 1
        counts[name] = hit
        print("topology_terms_involving_zinc", name, hit)
    topology_clean = all(v == 0 for v in counts.values())

    with open(args.run_json) as handle:
        record = json.load(handle)
    restraints = record.get("restraints", [])
    excluded = record.get("excluded_donors", [])
    print("run_json", args.run_json)
    print("restraints_in_run", len(restraints))
    for item in restraints:
        print("restraint", item["resname"], item["resnum"], item["atom"], item["r0_angstrom"])
    print("excluded_donors_in_run", len(excluded))
    for item in excluded:
        print("excluded", item["resname"], item["resnum"], item["atom"], item["distance_angstrom"])
    protein_only = all(item["resname"].upper() in PROTEIN_RESNAMES for item in restraints)
    ligand_excluded = [item for item in excluded if item["resname"] == args.ligand_resname]
    print("ligand_atoms_excluded_from_restraints", len(ligand_excluded))
    print("ligand_atoms_restrained", sum(1 for item in restraints if item["resname"] == args.ligand_resname))
    print("restraint_count_matches_expected", len(restraints) == args.expected_restraints)
    print("all_restraints_on_protein_residues", protein_only)
    print("topology_has_no_term_involving_zinc", topology_clean)
    ok = (
        len(restraints) == args.expected_restraints
        and protein_only
        and len(ligand_excluded) >= 1
        and topology_clean
    )
    print("nf6_2_3_branch_check_passed", ok)
    return 0 if ok else 5


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("place")
    p.add_argument("--prmtop", required=True)
    p.add_argument("--inpcrd", required=True)
    p.add_argument("--ligand-resname", required=True)
    p.add_argument("--distance", type=float, required=True)
    p.add_argument("--refuse-below", type=float, required=True)
    p.add_argument("--out", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--prmtop", required=True)
    v.add_argument("--run-json", required=True)
    v.add_argument("--ligand-resname", required=True)
    v.add_argument("--expected-restraints", type=int, required=True)
    args = ap.parse_args()
    if args.mode == "place":
        return place(args)
    return verify(args)


if __name__ == "__main__":
    sys.exit(main())
