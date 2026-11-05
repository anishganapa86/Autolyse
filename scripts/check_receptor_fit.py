import argparse

import numpy as np
import biotite.structure as struc
import biotite.structure.io.pdb as pdb

SKIP = {"HOH", "WAT", "DOD"}


def load(path):
    return pdb.PDBFile.read(path).get_structure(model=1)


def heavy_lig(path):
    rows, xyz = [], []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rn = line[17:20].strip()
        if rn in SKIP:
            continue
        e = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
        if e in ("H", "ZN"):
            continue
        rows.append((rn, line[12:16].strip()))
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return rows, np.array(xyz)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--alt", required=True)
    ap.add_argument("--alt-chain", default="A")
    ap.add_argument("--ligand", required=True)
    args = ap.parse_args()

    ref = load(args.ref)
    alt = load(args.alt)
    a = ref[struc.filter_amino_acids(ref) & (ref.chain_id == "A")]
    b = alt[struc.filter_amino_acids(alt) & (alt.chain_id == args.alt_chain)]
    tf, fi, mi = struc.superimpose_structural_homologs(a, b, max_iterations=3)
    moved = tf.apply(b)
    print("%s chain %s onto %s: %d anchors, RMSD %.2f A"
          % (args.alt, args.alt_chain, args.ref, len(fi),
             float(struc.rmsd(a[fi], moved[mi]))))

    rows, lx = heavy_lig(args.ligand)
    hv = moved[moved.element != "H"]
    d = np.linalg.norm(lx[:, None, :] - hv.coord[None, :, :], axis=2)
    mind = d.min(axis=1)
    j = d.argmin(axis=1)
    bad = np.where(mind < 2.2)[0]
    print("ligand %s: %d heavy atoms, %d clashing below 2.2 A"
          % (args.ligand, len(lx), len(bad)))
    for i in np.argsort(mind)[:8]:
        print("  %-4s %-5s -> %s%s %-5s  %5.2f A"
              % (rows[i][0], rows[i][1], hv.res_name[j[i]], hv.res_id[j[i]],
                 hv.atom_name[j[i]], mind[i]))


main()
