"""
Verify the AmiE zinc coordination geometry in PDB 3LAT.

Handoff doc says the site is:
    H60, H165, D179 + one water, tetrahedral around Zn
    E119 ~4.9 A from Zn (not coordinating)
    H177 ~4.5 A from Zn (not coordinating)

This measures all of that in EVERY chain of the structure, rather than
trusting the first match. It reports:
  - which side-chain atom of each residue is closest to the Zn (His can
    coordinate through NE2 or ND1; Asp through OD1 or OD2 - don't assume)
  - the Zn-ligand distances
  - the closest waters to the Zn
  - the six ligand-Zn-ligand angles (tetrahedral = ~109.5 deg)

No PyMOL required, and no dependencies beyond numpy. You should STILL
look at the site in PyMOL or ChimeraX once, but this gives you numbers
you can cite rather than an eyeball impression.

Usage:
    python scripts/check_zinc_geometry.py
    python scripts/check_zinc_geometry.py --pdb structures/3LAT.pdb
"""
import argparse
import itertools
import math
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
DEFAULT_PDB = REPO / "structures" / "3LAT.pdb"

EXPECTED_LIGANDS = {
    60: ("HIS", ["NE2", "ND1"]),
    165: ("HIS", ["NE2", "ND1"]),
    179: ("ASP", ["OD1", "OD2"]),
}

EXPECTED_NEARBY = {
    119: ("GLU", ["OE1", "OE2"], 4.9),
    177: ("HIS", ["NE2", "ND1"], 4.5),
}

COORDINATION_CUTOFF = 2.6
WATER_CUTOFF = 3.0


def parse_atoms(pdb_path):
    """Return a list of atom dicts. Keeps altloc ' ' or 'A' only."""
    atoms = []
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            try:
                xyz = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                )
            except ValueError:
                continue
            atoms.append(
                {
                    "record": line[:6].strip(),
                    "name": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21],
                    "resnum_raw": line[22:26].strip(),
                    "xyz": xyz,
                    "element": line[76:78].strip().upper(),
                }
            )
    for a in atoms:
        try:
            a["resnum"] = int(a["resnum_raw"])
        except ValueError:
            a["resnum"] = None
    return atoms


def find_zincs(atoms):
    return [
        a
        for a in atoms
        if a["record"] == "HETATM"
        and (a["element"] == "ZN" or a["resname"] == "ZN")
    ]


def angle_deg(a, center, b):
    v1, v2 = a - center, b - center
    cos = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def report_zinc(zn, atoms):
    zpos = zn["xyz"]
    print(f"\n{'=' * 70}")
    print(f"ZINC  chain {zn['chain']}  resnum {zn['resnum_raw']}")
    print(f"  coordinates: {zpos[0]:.3f} {zpos[1]:.3f} {zpos[2]:.3f}")
    print("=" * 70)

    print("\n  Expected zinc-coordinating residues")
    print(f"  {'residue':<12}{'atom':<7}{'dist(A)':>9}   status")
    ligand_points = {}
    for resnum, (resname, cand_atoms) in sorted(EXPECTED_LIGANDS.items()):
        matches = [
            a
            for a in atoms
            if a["resnum"] == resnum
            and a["chain"] == zn["chain"]
            and a["name"] in cand_atoms
        ]
        if not matches:
            print(f"  {resname}{resnum:<9}{'-':<7}{'n/a':>9}   NOT FOUND in this chain")
            continue
        best = min(matches, key=lambda a: np.linalg.norm(a["xyz"] - zpos))
        d = float(np.linalg.norm(best["xyz"] - zpos))
        actual_resname = best["resname"]
        if actual_resname != resname:
            status = f"RESIDUE MISMATCH (found {actual_resname})"
        elif d <= COORDINATION_CUTOFF:
            status = "coordinating"
            ligand_points[f"{resname}{resnum}:{best['name']}"] = best["xyz"]
        else:
            status = "TOO FAR to be a ligand"
        print(f"  {resname}{resnum:<9}{best['name']:<7}{d:>9.2f}   {status}")
        for alt in matches:
            if alt is best:
                continue
            dalt = float(np.linalg.norm(alt["xyz"] - zpos))
            print(f"  {'':<12}{alt['name']:<7}{dalt:>9.2f}   (alternative atom)")

    print(f"\n  Waters within {WATER_CUTOFF} A of the zinc")
    waters = [
        a
        for a in atoms
        if a["resname"] in ("HOH", "WAT")
        and a["name"] in ("O", "OW")
        and np.linalg.norm(a["xyz"] - zpos) <= WATER_CUTOFF
    ]
    if not waters:
        print("    none found -- the deposited structure may not model it,")
        print("    which matters for how you prepare the receptor.")
    for w in sorted(waters, key=lambda a: np.linalg.norm(a["xyz"] - zpos)):
        d = float(np.linalg.norm(w["xyz"] - zpos))
        tag = "coordinating" if d <= COORDINATION_CUTOFF else "second shell"
        print(f"    HOH {w['resnum_raw']:>5} chain {w['chain']}  {d:>6.2f} A   {tag}")
        if d <= COORDINATION_CUTOFF:
            ligand_points[f"HOH{w['resnum_raw']}"] = w["xyz"]

    print("\n  Catalytic residues (should be NEAR but NOT coordinating)")
    print(f"  {'residue':<12}{'atom':<7}{'dist(A)':>9}{'expected':>10}   status")
    for resnum, (resname, cand_atoms, expected) in sorted(EXPECTED_NEARBY.items()):
        matches = [
            a
            for a in atoms
            if a["resnum"] == resnum
            and a["chain"] == zn["chain"]
            and a["name"] in cand_atoms
        ]
        if not matches:
            print(f"  {resname}{resnum:<9}{'-':<7}{'n/a':>9}{expected:>10.1f}   NOT FOUND")
            continue
        best = min(matches, key=lambda a: np.linalg.norm(a["xyz"] - zpos))
        d = float(np.linalg.norm(best["xyz"] - zpos))
        if best["resname"] != resname:
            status = f"RESIDUE MISMATCH (found {best['resname']})"
        elif d <= COORDINATION_CUTOFF:
            status = "UNEXPECTED: close enough to coordinate"
        elif abs(d - expected) <= 1.0:
            status = "matches handoff doc"
        else:
            status = "differs from handoff doc -- check"
        print(
            f"  {resname}{resnum:<9}{best['name']:<7}{d:>9.2f}{expected:>10.1f}   {status}"
        )

    n = len(ligand_points)
    print(f"\n  Coordination number found: {n} (expected 4, tetrahedral)")
    if n >= 2:
        print("  Ligand-Zn-ligand angles (tetrahedral = 109.5 deg):")
        angles = []
        for (n1, p1), (n2, p2) in itertools.combinations(ligand_points.items(), 2):
            ang = angle_deg(p1, zpos, p2)
            angles.append(ang)
            print(f"    {n1:>16} - Zn - {n2:<16} {ang:>7.1f}")
        lo, hi = min(angles), max(angles)
        worst = max(abs(a - 109.5) for a in angles)
        print(f"    range: {lo:.1f} to {hi:.1f} deg;"
              f" largest deviation from 109.5: {worst:.1f} deg")
        print("    NOTE: the MEAN of the six angles stays near 109.5 whenever the four")
        print("    ligands are spread evenly around the metal, even if individual angles")
        print("    are quite distorted, so it is not reported. Quote the range, and")
        print("    describe a spread like this as 'distorted tetrahedral'.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    args = ap.parse_args()

    if not args.pdb.exists():
        raise SystemExit(
            f"{args.pdb} not found. Run scripts/fetch_structure.py first."
        )

    atoms = parse_atoms(args.pdb)
    zincs = find_zincs(atoms)
    chains = sorted({a["chain"] for a in atoms if a["record"] == "ATOM"})

    print(f"File: {args.pdb}")
    print(f"Protein chains present: {', '.join(chains)}")
    print(f"Zinc ions found: {len(zincs)}")
    if not zincs:
        raise SystemExit("No zinc found -- wrong file, or Zn recorded unusually.")

    def n_coord(zn):
        n = 0
        for resnum, (resname, cand) in EXPECTED_LIGANDS.items():
            ds = [np.linalg.norm(a["xyz"] - zn["xyz"]) for a in atoms
                  if a["resnum"] == resnum and a["chain"] == zn["chain"]
                  and a["name"] in cand]
            if ds and min(ds) <= COORDINATION_CUTOFF:
                n += 1
        return n

    catalytic = [z for z in zincs if n_coord(z) >= 3]
    others = [z for z in zincs if n_coord(z) < 3]

    if not catalytic:
        print("\nNo zinc is coordinated by H60, H165 and D179 -- full reports "
              "for every zinc follow so you can see what is going on.")
        catalytic, others = zincs, []

    for zn in catalytic:
        report_zinc(zn, atoms)

    if others:
        prot = [a for a in atoms if a["record"] == "ATOM"]
        print(f"\n{'=' * 70}")
        print(f"{len(others)} OTHER ZINC ION(S) (not the catalytic zinc)")
        print("Zoll et al. 2010 attribute six extra zincs per monomer in 3LAT to")
        print("the zinc acetate in the crystallisation solution.")
        print("=" * 70)
        print(f"  {'chain':<6}{'res':>5}  {'d(cat Zn)':>10}  nearest protein atom")
        for zn in others:
            near = min(prot, key=lambda a: np.linalg.norm(a["xyz"] - zn["xyz"]))
            dn = float(np.linalg.norm(near["xyz"] - zn["xyz"]))
            cats = [c for c in catalytic if c["chain"] == zn["chain"]]
            dc = min((float(np.linalg.norm(c["xyz"] - zn["xyz"])) for c in cats),
                     default=float("nan"))
            flag = "   <-- binds a residue near the active site" if (
                dn <= COORDINATION_CUTOFF and dc <= 8.0) else ""
            print(f"  {zn['chain']:<6}{zn['resnum_raw']:>5}  {dc:>9.1f}A  "
                  f"{near['resname']}{near['resnum']} {near['name']} ({dn:.2f} A){flag}")

    print(f"\n{'=' * 70}")
    print("Next: if BOTH chains agree and the geometry is tetrahedral, pick one")
    print("chain and move on to prep_receptor.py. If they disagree, look at the")
    print("site in PyMOL/ChimeraX before going further -- pick the better-ordered")
    print("chain rather than just taking chain A by default.")


if __name__ == "__main__":
    main()
