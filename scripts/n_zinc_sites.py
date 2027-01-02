#!/usr/bin/env python3
import argparse
import json
import math
import sys

PROTEIN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HYP", "ACE", "NME", "NHE",
}
DONOR_ELEMENTS = {"N", "O", "S"}
HIS_NAMES = {"HIS", "HID", "HIE", "HIP"}


def parse_pdb(path):
    atoms = []
    with open(path) as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if len(line) < 54:
                continue
            name = line[12:16].strip()
            resname = line[17:20].strip().upper()
            chain = line[21].strip()
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26].strip()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not element:
                stripped = name.lstrip("0123456789")
                element = stripped[:1].upper() if stripped else ""
            atoms.append({
                "lineno": lineno,
                "record": line[:6].strip(),
                "name": name,
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "icode": icode,
                "xyz": xyz,
                "element": element,
            })
    return atoms


def distance(a, b):
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def residue_key(atom):
    return (atom["chain"], atom["resseq"], atom["icode"], atom["resname"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--zinc-resname", default="ZN")
    ap.add_argument("--cutoff", type=float, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    atoms = parse_pdb(args.pdb)
    print("pdb", args.pdb)
    print("atoms_parsed", len(atoms))

    zincs = [a for a in atoms if a["resname"] == args.zinc_resname or a["element"] == "ZN"]
    print("zinc_atoms_found", len(zincs))
    for z in zincs:
        print("zinc", z["record"], z["chain"], z["resseq"], z["resname"], z["name"], z["element"],
              "%.3f %.3f %.3f" % z["xyz"])
    if len(zincs) != 1:
        print("error zinc_atom_count_not_one", len(zincs))
        return 2
    zinc = zincs[0]

    print("cutoff_angstrom", args.cutoff)
    candidates = []
    for atom in atoms:
        if atom is zinc:
            continue
        if atom["element"] not in DONOR_ELEMENTS:
            continue
        d = distance(atom["xyz"], zinc["xyz"])
        if d <= args.cutoff:
            candidates.append((d, atom))
    candidates.sort(key=lambda item: item[0])

    print("donor_candidates_within_cutoff", len(candidates))
    print("listing_before_any_filter")
    for d, atom in candidates:
        is_protein = atom["resname"] in PROTEIN_RESNAMES
        print("donor %.3f %s %s %s %s %s %s protein=%s" % (
            d, atom["record"], atom["chain"], atom["resseq"], atom["resname"],
            atom["name"], atom["element"], is_protein))

    protein_donors = []
    excluded = []
    for d, atom in candidates:
        if atom["resname"] in PROTEIN_RESNAMES:
            protein_donors.append((d, atom))
        else:
            excluded.append((d, atom))

    print("protein_donors_kept", len(protein_donors))
    print("non_protein_donors_excluded", len(excluded))
    for d, atom in excluded:
        print("excluded %.3f %s %s %s %s %s" % (
            d, atom["chain"], atom["resseq"], atom["resname"], atom["name"], atom["element"]))

    his_residues = sorted({residue_key(a) for a in atoms if a["resname"] in HIS_NAMES})
    print("histidine_residues_in_structure", len(his_residues))

    his_protons = {}
    for atom in atoms:
        if atom["resname"] not in HIS_NAMES:
            continue
        if atom["name"] in ("HD1", "HE2"):
            his_protons.setdefault(residue_key(atom), set()).add(atom["name"])
    print("histidines_with_ring_protons_in_file", len(his_protons))

    coordinating_his = {}
    for d, atom in protein_donors:
        if atom["resname"] in HIS_NAMES and atom["name"] in ("ND1", "NE2"):
            key = residue_key(atom)
            if key not in coordinating_his or d < coordinating_his[key][0]:
                coordinating_his[key] = (d, atom["name"])

    protonation = []
    from_file_count = 0
    defaulted_count = 0
    overridden_count = 0
    for key in his_residues:
        chain, resseq, icode, resname = key
        protons = sorted(his_protons.get(key, set()))
        if protons == ["HD1", "HE2"]:
            from_file = "HIP"
        elif protons == ["HD1"]:
            from_file = "HID"
        elif protons == ["HE2"]:
            from_file = "HIE"
        else:
            from_file = None
        if key in coordinating_his:
            d, nearest = coordinating_his[key]
            from_coord = "HID" if nearest == "NE2" else "HIE"
            if from_file is None:
                proposed = from_coord
                basis = "coordinating_via_%s_at_%.3f_no_ring_protons_in_file" % (nearest, d)
                defaulted_count += 1
            elif from_file == from_coord:
                proposed = from_file
                basis = "coordinating_via_%s_at_%.3f_file_agrees" % (nearest, d)
                from_file_count += 1
            else:
                proposed = from_coord
                basis = "coordinating_via_%s_at_%.3f_overrides_file_%s" % (
                    nearest, d, from_file)
                overridden_count += 1
        elif from_file is None:
            proposed = "HIE"
            basis = "not_coordinating_no_ring_protons_in_file_default"
            defaulted_count += 1
        else:
            proposed = from_file
            basis = "not_coordinating_from_file_protons_%s" % ",".join(protons)
            from_file_count += 1
        protonation.append({
            "chain": chain, "resseq": resseq, "icode": icode,
            "current": resname, "proposed": proposed, "basis": basis,
            "ring_protons_in_file": protons,
        })
        print("his %s %s %s current=%s protons=%s proposed=%s %s" % (
            chain, resseq, icode or "-", resname,
            ",".join(protons) or "none", proposed, basis))
    print("histidines_taken_from_file", from_file_count)
    print("histidines_defaulted", defaulted_count)
    print("histidines_coordination_overrode_file", overridden_count)

    cys_keys = sorted({residue_key(a) for a in atoms if a["resname"] in ("CYS", "CYM", "CYX")})
    coordinating_cys = {residue_key(a) for _, a in protein_donors
                        if a["resname"] in ("CYS", "CYM", "CYX") and a["name"] == "SG"}
    print("cysteine_residues_in_structure", len(cys_keys))
    for key in cys_keys:
        chain, resseq, icode, resname = key
        if key in coordinating_cys:
            proposed = "CYM"
            basis = "sg_within_cutoff_of_zinc"
        else:
            proposed = resname
            basis = "unchanged"
        if proposed != resname:
            protonation.append({
                "chain": chain, "resseq": resseq, "icode": icode,
                "current": resname, "proposed": proposed, "basis": basis,
            })
        print("cys %s %s %s current=%s proposed=%s %s" % (
            chain, resseq, icode or "-", resname, proposed, basis))

    carboxylate = [(d, a) for d, a in protein_donors
                   if a["resname"] in ("ASP", "GLU", "ASH", "GLH")]
    print("carboxylate_donors_within_cutoff", len(carboxylate))
    for d, atom in carboxylate:
        print("carboxylate %.3f %s %s %s %s" % (
            d, atom["chain"], atom["resseq"], atom["resname"], atom["name"]))

    record = {
        "pdb": args.pdb,
        "cutoff_angstrom": args.cutoff,
        "zinc": {
            "chain": zinc["chain"], "resseq": zinc["resseq"], "resname": zinc["resname"],
            "name": zinc["name"], "xyz": list(zinc["xyz"]),
        },
        "protein_donors": [
            {
                "chain": a["chain"], "resseq": a["resseq"], "icode": a["icode"],
                "resname": a["resname"], "name": a["name"], "element": a["element"],
                "distance_angstrom": round(d, 4),
            }
            for d, a in protein_donors
        ],
        "excluded_donors": [
            {
                "chain": a["chain"], "resseq": a["resseq"], "icode": a["icode"],
                "resname": a["resname"], "name": a["name"], "element": a["element"],
                "distance_angstrom": round(d, 4), "reason": "not_a_protein_residue",
            }
            for d, a in excluded
        ],
        "protonation_proposals": protonation,
        "restraint_policy": "zinc_to_protein_donors_only_no_ligand_atom_restrained",
    }
    with open(args.out, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", args.out)
    print("restraint_count", len(protein_donors))
    return 0


if __name__ == "__main__":
    sys.exit(main())
