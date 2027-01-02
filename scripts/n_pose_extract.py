#!/usr/bin/env python3
import argparse
import collections
import gzip
import json
import math
import os
import sys

from rdkit import Chem
from rdkit.Chem import Descriptors, rdCIPLabeler, rdMolDescriptors


def open_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def explicit_hydrogens(mol):
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 1)


def implied_hydrogens(mol):
    return sum(a.GetTotalNumHs(includeNeighbors=True)
               for a in mol.GetAtoms() if a.GetAtomicNum() != 1)


def electron_count(mol):
    return sum(a.GetAtomicNum() for a in mol.GetAtoms()) - Chem.GetFormalCharge(mol)


def cip_labels(mol):
    work = Chem.Mol(mol)
    Chem.AssignStereochemistry(work, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(work)
    atoms = sorted((a.GetIdx(), a.GetProp("_CIPCode"))
                   for a in work.GetAtoms() if a.HasProp("_CIPCode"))
    bonds = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetStereo().name)
                   for b in work.GetBonds()
                   if b.GetStereo().name not in ("STEREONONE", "STEREOANY"))
    return atoms, bonds


def zinc_from_site(path):
    with open(path) as handle:
        site = json.load(handle)
    zinc = site.get("zinc")
    if not zinc or "xyz" not in zinc:
        return None
    return tuple(float(v) for v in zinc["xyz"])


def nearest_donor(mol, zinc_xyz):
    if mol.GetNumConformers() < 1:
        return None
    conf = mol.GetConformer()
    best = None
    for atom in mol.GetAtoms():
        if atom.GetSymbol().upper() not in ("N", "O", "S"):
            continue
        pos = conf.GetAtomPosition(atom.GetIdx())
        d = math.sqrt((pos.x - zinc_xyz[0]) ** 2 + (pos.y - zinc_xyz[1]) ** 2
                      + (pos.z - zinc_xyz[2]) ** 2)
        if best is None or d < best[0]:
            best = (d, atom.GetIdx(), atom.GetSymbol().upper())
    return best


def census(mol):
    counts = collections.Counter(a.GetSymbol().upper() for a in mol.GetAtoms())
    return dict(sorted(counts.items()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--poses", required=True)
    ap.add_argument("--mode", type=int, default=1)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--expect-heavy-atoms", type=int, default=0)
    ap.add_argument("--expect-formal-charge", type=int, default=0)
    ap.add_argument("--expect-smiles", default=None)
    ap.add_argument("--site", default=None)
    ap.add_argument("--contact-cutoff", type=float, default=2.5)
    ap.add_argument("--require-zinc-contact", action="store_true")
    args = ap.parse_args()

    outdir = os.path.dirname(args.out_prefix)
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    print("poses_file", args.poses)
    if not os.path.exists(args.poses):
        print("error missing_poses_file")
        return 2
    print("poses_bytes", os.path.getsize(args.poses))

    with open_maybe_gzip(args.poses) as handle:
        supplier = Chem.ForwardSDMolSupplier(handle, removeHs=False, sanitize=True)
        mols = [m for m in supplier]

    zinc_xyz = None
    if args.site:
        zinc_xyz = zinc_from_site(args.site)
        if zinc_xyz is None:
            print("error site_file_has_no_zinc_xyz", args.site)
            return 2
        print("site_file", args.site)
        print("zinc_xyz %.3f %.3f %.3f" % zinc_xyz)
        print("contact_cutoff_angstrom", args.contact_cutoff)
    print("require_zinc_contact", bool(args.require_zinc_contact))
    if args.require_zinc_contact and zinc_xyz is None:
        print("error require_zinc_contact_needs_site")
        return 2

    print("records_read", len(mols))
    print("listing_before_any_filter")
    for index, mol in enumerate(mols, 1):
        if mol is None:
            print("pose %d unparsable" % index)
            continue
        props = {k: mol.GetProp(k) for k in mol.GetPropNames()}
        contact = "na"
        if zinc_xyz is not None:
            near = nearest_donor(mol, zinc_xyz)
            if near is not None:
                contact = "%.3f(%s idx=%d, meets=%s)" % (
                    near[0], near[2], near[1], near[0] <= args.contact_cutoff)
        print("pose %d atoms=%d heavy=%d explicit_h=%d implied_h=%d charge=%d conformers=%d zn_nearest_donor=%s props=%s" % (
            index, mol.GetNumAtoms(), mol.GetNumHeavyAtoms(), explicit_hydrogens(mol),
            implied_hydrogens(mol), Chem.GetFormalCharge(mol), mol.GetNumConformers(),
            contact, json.dumps(props, sort_keys=True)))

    usable = [(i, m) for i, m in enumerate(mols, 1) if m is not None]
    print("usable_poses", len(usable))
    if not usable:
        print("error no_parsable_pose")
        return 3
    if args.require_zinc_contact:
        qualifying = []
        for rank, (idx, candidate) in enumerate(usable, 1):
            near = nearest_donor(candidate, zinc_xyz)
            if near is not None and near[0] <= args.contact_cutoff:
                qualifying.append((rank, idx, candidate, near))
        print("poses_meeting_contact_criterion", len(qualifying))
        for rank, idx, _, near in qualifying:
            print("qualifying_pose rank=%d file_index=%d nearest=%.3f element=%s" % (
                rank, idx, near[0], near[2]))
        if not qualifying:
            print("error no_pose_meets_zinc_contact_criterion", args.contact_cutoff)
            return 9
        rank, index, mol, near = qualifying[0]
        print("selected_by_contact_criterion rank=%d nearest=%.3f" % (rank, near[0]))
    else:
        if args.mode < 1 or args.mode > len(usable):
            print("error mode_out_of_range", args.mode, len(usable))
            return 3
        index, mol = usable[args.mode - 1]
    print("selected_pose_index", index)
    print("selected_pose_is_first_in_file", index == 1)

    heavy_before = mol.GetNumHeavyAtoms()
    explicit_before = explicit_hydrogens(mol)
    implied_before = implied_hydrogens(mol)
    charge_before = Chem.GetFormalCharge(mol)
    electrons_before = electron_count(mol)
    cip_atoms_before, cip_bonds_before = cip_labels(mol)
    print("selected_heavy_atoms", heavy_before)
    print("selected_explicit_hydrogens", explicit_before)
    print("selected_implied_hydrogens", implied_before)
    print("selected_missing_hydrogens", implied_before - explicit_before)
    print("selected_formal_charge", charge_before)
    print("electron_count_before_hydrogen_restore", electrons_before)
    print("electron_count_even_before_hydrogen_restore", electrons_before % 2 == 0)
    print("selected_smiles", Chem.MolToSmiles(mol))
    print("selected_formula_rdkit", rdMolDescriptors.CalcMolFormula(mol))
    print("selected_exact_mass", round(Descriptors.ExactMolWt(mol), 4))
    print("selected_census", json.dumps(census(mol), sort_keys=True))
    print("selected_cip_atoms", json.dumps(cip_atoms_before))
    print("selected_cip_bonds", json.dumps(cip_bonds_before))

    added = 0
    if implied_before > explicit_before:
        print("adding_missing_hydrogens_with_coordinates", implied_before - explicit_before)
        mol = Chem.AddHs(mol, addCoords=True)
        added = explicit_hydrogens(mol) - explicit_before
    else:
        print("adding_missing_hydrogens_with_coordinates", 0)

    heavy_after = mol.GetNumHeavyAtoms()
    explicit_after = explicit_hydrogens(mol)
    implied_after = implied_hydrogens(mol)
    charge_after = Chem.GetFormalCharge(mol)
    electrons_after = electron_count(mol)
    cip_atoms_after, cip_bonds_after = cip_labels(mol)
    print("hydrogens_added", added)
    print("heavy_atoms_after", heavy_after)
    print("explicit_hydrogens_after", explicit_after)
    print("implied_hydrogens_after", implied_after)
    print("formal_charge_after", charge_after)
    print("electron_count_after_hydrogen_restore", electrons_after)
    print("electron_count_even_after_hydrogen_restore", electrons_after % 2 == 0)
    print("conformers_after", mol.GetNumConformers())
    print("census_after", json.dumps(census(mol), sort_keys=True))

    checks = []
    checks.append(("conformer_present", mol.GetNumConformers() >= 1))
    checks.append(("explicit_hydrogens_match_implied", explicit_after == implied_after))
    checks.append(("electron_count_even", electrons_after % 2 == 0))
    checks.append(("heavy_atom_count_unchanged_by_hydrogen_fix", heavy_after == heavy_before))
    checks.append(("formal_charge_unchanged_by_hydrogen_fix", charge_after == charge_before))
    checks.append(("cip_atom_labels_unchanged", cip_atoms_after == cip_atoms_before))
    checks.append(("cip_bond_labels_unchanged", cip_bonds_after == cip_bonds_before))
    if args.expect_heavy_atoms:
        checks.append(("heavy_atom_count_matches_expected", heavy_after == args.expect_heavy_atoms))
    checks.append(("formal_charge_matches_expected", charge_after == args.expect_formal_charge))

    pose_smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))
    print("pose_canonical_smiles", pose_smiles)
    if args.expect_smiles:
        reference = Chem.MolFromSmiles(args.expect_smiles)
        if reference is None:
            print("error expect_smiles_unparsable", args.expect_smiles)
            return 7
        reference_smiles = Chem.MolToSmiles(reference)
        print("expected_canonical_smiles", reference_smiles)
        checks.append(("pose_matches_expected_smiles", pose_smiles == reference_smiles))
    else:
        print("expected_canonical_smiles none_given")

    ok = True
    for name, value in checks:
        print("check %s %s" % (name, value))
        ok = ok and value

    if not checks[0][1]:
        print("error no_conformer_on_selected_pose")
        return 4
    if not checks[1][1]:
        print("error explicit_hydrogen_count_does_not_match_formula",
              explicit_after, implied_after)
        return 5
    if not checks[2][1]:
        print("error electron_count_is_odd", electrons_after)
        return 5
    named = dict(checks)
    if named.get("pose_matches_expected_smiles") is False:
        print("error pose_does_not_match_expected_smiles")
        print("pose", pose_smiles)
        print("expected", Chem.MolToSmiles(Chem.MolFromSmiles(args.expect_smiles)))
        return 8

    sdf_path = "%s.sdf" % args.out_prefix
    writer = Chem.SDWriter(sdf_path)
    writer.write(mol)
    writer.close()
    print("wrote", sdf_path)

    pdb_path = "%s.pdb" % args.out_prefix
    Chem.MolToPDBFile(mol, pdb_path)
    print("wrote", pdb_path)

    record = {
        "poses_file": args.poses,
        "records_read": len(mols),
        "usable_poses": len(usable),
        "selected_pose_index": index,
        "zinc_xyz": list(zinc_xyz) if zinc_xyz else None,
        "contact_cutoff_angstrom": args.contact_cutoff,
        "required_zinc_contact": bool(args.require_zinc_contact),
        "selected_pose_nearest_donor_angstrom": (
            nearest_donor(mol, zinc_xyz)[0] if zinc_xyz else None),
        "heavy_atoms": heavy_after,
        "explicit_hydrogens_before": explicit_before,
        "explicit_hydrogens_after": explicit_after,
        "implied_hydrogens": implied_after,
        "hydrogens_added": added,
        "formal_charge": charge_after,
        "electron_count": electrons_after,
        "smiles": Chem.MolToSmiles(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "census": census(mol),
        "cip_atoms": cip_atoms_after,
        "cip_bonds": cip_bonds_after,
        "pose_canonical_smiles": pose_smiles,
        "expected_smiles": args.expect_smiles,
        "checks": dict(checks),
        "sdf": sdf_path,
        "pdb": pdb_path,
        "checks_passed": ok,
    }
    with open("%s_pose.json" % args.out_prefix, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", "%s_pose.json" % args.out_prefix)
    print("checks_passed", ok)
    return 0 if ok else 6


if __name__ == "__main__":
    sys.exit(main())
