"""
Prepare the AmiE receptor for docking, and derive the docking box from the
catalytic zinc position rather than hand-typing numbers.

ZINC SELECTION (important for 3LAT)
  3LAT contains 7 zinc ions per chain: the catalytic one plus six that
  Zoll et al. 2010 attribute to the high zinc acetate concentration in the
  crystallisation solution. This script does NOT assume one zinc. It picks
  the catalytic zinc as the one coordinated by H60, H165 and D179, drops
  the rest by default, and prints a table of everything it dropped so the
  decision is visible and citable. Use --keep-zinc RESNUM to keep an extra
  ion (e.g. for a sensitivity check).

What this DOES:
  - keeps one chain
  - keeps the catalytic zinc (and any --keep-zinc ions)
  - keeps only zinc-coordinating waters (or all, with --keep-all-waters)
  - drops crystallisation additives, listing what was dropped
  - writes a cleaned PDB and a docking box config centred on the zinc
  - warns if a dropped zinc was coordinated by a protein residue, because
    that residue's conformation was determined in the presence of the metal

What this does NOT do:
  - add hydrogens or assign protonation states (see the command printed at
    the end; protonation is a scientific decision, not a file conversion)

Usage:
    python scripts/prep_receptor.py
    python scripts/prep_receptor.py --chain B --box-size 24
    python scripts/prep_receptor.py --keep-zinc 216
"""
import argparse
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
DEFAULT_PDB = REPO / "structures" / "3LAT.pdb"

WATER_RESNAMES = {"HOH", "WAT"}
KNOWN_ADDITIVES = {"IMD", "GOL", "EDO", "SO4", "PO4", "CL", "NA", "ACT", "MPD", "PEG", "BU1"}

# Residues that define the catalytic zinc, and which side-chain atoms can bind
EXPECTED_LIGANDS = {
    60: ("NE2", "ND1"),
    165: ("NE2", "ND1"),
    179: ("OD1", "OD2"),
}
ZN_COORD_CUTOFF = 2.6  # A


def xyz(line):
    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])


def is_zinc(line):
    return line.startswith("HETATM") and (
        line[17:20].strip() == "ZN" or line[76:78].strip().upper() == "ZN"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    ap.add_argument("--chain", default="A")
    ap.add_argument("--box-size", type=float, default=26.0,
                    help="cubic box edge in A (default 26; the groove is ~28 x 10 A)")
    ap.add_argument("--keep-all-waters", action="store_true")
    ap.add_argument("--keep-zinc", type=int, action="append", default=[],
                    help="residue number of an extra zinc to keep (repeatable)")
    ap.add_argument("--out-prefix", default="amiE_receptor")
    args = ap.parse_args()

    if not args.pdb.exists():
        raise SystemExit(f"{args.pdb} not found. Run scripts/fetch_structure.py first.")

    raw = [l for l in args.pdb.read_text().splitlines()
           if l.startswith(("ATOM", "HETATM")) and l[16] in (" ", "A")]

    prot = [(int(l[22:26]), l[17:20].strip(), l[12:16].strip(), xyz(l))
            for l in raw if l.startswith("ATOM") and l[21] == args.chain]

    def n_coord(z):
        n = 0
        for resnum, atoms in EXPECTED_LIGANDS.items():
            ds = [np.linalg.norm(z - p) for rn, _, name, p in prot
                  if rn == resnum and name in atoms]
            if ds and min(ds) <= ZN_COORD_CUTOFF:
                n += 1
        return n

    zn_lines = [l for l in raw if is_zinc(l) and l[21] == args.chain]
    scored = [(l, xyz(l), n_coord(xyz(l))) for l in zn_lines]
    catalytic = [s for s in scored if s[2] >= 3]

    if len(catalytic) != 1:
        print(f"Zinc ions found in chain {args.chain}: {len(zn_lines)}")
        for l, z, n in scored:
            print(f"   ZN {l[22:26].strip():>4}  occ {l[54:60].strip():>5}  "
                  f"coordinated by {n}/3 of H60/H165/D179")
        raise SystemExit(
            f"\nExpected exactly 1 zinc coordinated by H60, H165 and D179 in chain "
            f"{args.chain}; found {len(catalytic)}. Check the structure/chain with "
            "check_zinc_geometry.py before going further."
        )

    cat_line, zn_xyz, _ = catalytic[0]
    cat_serial = cat_line[6:11]
    half = args.box_size / 2
    keep_extra = set(args.keep_zinc)

    kept, kept_waters, dropped_waters, dropped_additives = [], 0, 0, {}
    for line in raw:
        chain, resname = line[21], line[17:20].strip()
        if line.startswith("ATOM"):
            if chain == args.chain:
                kept.append(line)
            continue
        if is_zinc(line):
            if chain == args.chain and (
                line[6:11] == cat_serial or int(line[22:26]) in keep_extra
            ):
                kept.append(line)
            continue
        if resname in WATER_RESNAMES:
            if chain != args.chain and not args.keep_all_waters:
                continue
            if line[12:16].strip() not in ("O", "OW"):
                continue
            if args.keep_all_waters or np.linalg.norm(xyz(line) - zn_xyz) <= ZN_COORD_CUTOFF:
                kept.append(line)
                kept_waters += 1
            else:
                dropped_waters += 1
            continue
        dropped_additives[resname] = dropped_additives.get(resname, 0) + 1

    out_pdb = REPO / "structures" / f"{args.out_prefix}_chain{args.chain}.pdb"
    out_pdb.write_text("\n".join(kept) + "\nEND\n")

    # ---- report -------------------------------------------------------
    print(f"Input:  {args.pdb}\nChain kept: {args.chain}")
    print(f"Catalytic zinc: residue {cat_line[22:26].strip()}  "
          f"({zn_xyz[0]:.3f} {zn_xyz[1]:.3f} {zn_xyz[2]:.3f}), "
          f"occupancy {cat_line[54:60].strip()}")
    print(f"Waters kept: {kept_waters}   waters discarded: {dropped_waters}")
    if kept_waters == 0:
        print("  WARNING: no zinc-coordinating water kept. Check check_zinc_geometry.py.")

    others = [s for s in scored if s[0][6:11] != cat_serial]
    dropped_notes = []
    if others:
        print(f"\nOther zinc ions in chain {args.chain} "
              "(Zoll et al. 2010 attribute six extra zincs per monomer to zinc "
              "acetate in the crystallisation solution):")
        print("   res   occ   kept?   d(cat Zn)  in box?   nearest protein atom")
        for l, z, _ in others:
            rn = int(l[22:26])
            near = min(((np.linalg.norm(z - p), f"{r}{n} {a}") for n, r, a, p in prot))
            dcat = float(np.linalg.norm(z - zn_xyz))
            inbox = bool(np.all(np.abs(z - zn_xyz) <= half))
            kept_flag = "KEPT" if rn in keep_extra else "dropped"
            print(f"  {rn:>4} {l[54:60].strip():>5}   {kept_flag:<8}{dcat:>7.1f}   "
                  f"{'YES' if inbox else 'no':<8}  {near[1]} ({near[0]:.2f} A)")
            if rn not in keep_extra:
                for n, r, a, p in prot:
                    if np.linalg.norm(z - p) <= ZN_COORD_CUTOFF:
                        dropped_notes.append(
                            f"dropped zinc {rn} was coordinated by {r}{n} {a}")
    if dropped_notes:
        print("\nCHECK THESE: a residue next to a removed ion may sit in a "
              "conformation shaped by that ion rather than by catalysis:")
        for note in sorted(set(dropped_notes)):
            print(f"   - {note}")

    if dropped_additives:
        print("\nCrystallisation additives dropped (verify none are biologically real):")
        for name, count in sorted(dropped_additives.items()):
            flag = "" if name in KNOWN_ADDITIVES else "   <-- UNRECOGNISED, check this"
            print(f"    {name}: {count} atoms{flag}")
    print(f"\nWrote: {out_pdb}")

    cfg = REPO / "configs" / f"{args.out_prefix}_chain{args.chain}_box.txt"
    cfg.parent.mkdir(exist_ok=True)
    dropped_list = ", ".join(str(int(l[22:26])) for l, _, _ in others
                             if int(l[22:26]) not in keep_extra) or "none"
    cfg.write_text(
        f"# Docking box for AmiE, centred on the catalytic zinc (residue "
        f"{cat_line[22:26].strip()}, chain {args.chain})\n"
        f"# Source structure: {args.pdb.name}; extra zincs dropped: {dropped_list}\n"
        f"# Box edge {args.box_size} A. The substrate groove is ~28 x 10 A, walled\n"
        f"# by helices a2, a3, a5. Confirm visually that the box covers the groove.\n"
        f"center_x = {zn_xyz[0]:.3f}\ncenter_y = {zn_xyz[1]:.3f}\ncenter_z = {zn_xyz[2]:.3f}\n"
        f"size_x = {args.box_size}\nsize_y = {args.box_size}\nsize_z = {args.box_size}\n"
    )
    print(f"Wrote: {cfg}")
    print(f"Box spans x {zn_xyz[0]-half:.1f} to {zn_xyz[0]+half:.1f}, "
          f"y {zn_xyz[1]-half:.1f} to {zn_xyz[1]+half:.1f}, "
          f"z {zn_xyz[2]-half:.1f} to {zn_xyz[2]+half:.1f}")

    print(f"""
NEXT STEP - protonation (not done by this script)

    pdb2pqr --ff=AMBER --with-ph=7.0 --titration-state-method=propka \\
        --keep-chain --pdb-output {out_pdb.stem}_h.pdb \\
        {out_pdb} {out_pdb.stem}.pqr

    (install with: conda install -c conda-forge pdb2pqr)

THEN CHECK H177 BY HAND. Zoll et al. propose that the PROTONATED H177 side
chain stabilises the transition state. PROPKA predicts a state from
electrostatics alone and does not know that. If you override it, say so in
your methods and give the reason. Also confirm the zinc survived the
conversion with its charge intact (PDB2PQR may drop ions it has no
parameters for).
""")


if __name__ == "__main__":
    main()
