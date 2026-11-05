import argparse

import numpy as np
import biotite.structure as struc
import biotite.structure.io.pdb as pdb

WATER = {"HOH", "WAT", "DOD"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--alt", default="structures/9dgx.pdb")
    ap.add_argument("--alt-chain", default="A")
    ap.add_argument("--out", default="structures/rec_9dgx_in.pdb")
    args = ap.parse_args()

    ref = pdb.PDBFile.read(args.ref).get_structure(model=1)
    alt = pdb.PDBFile.read(args.alt).get_structure(model=1)

    a = ref[struc.filter_amino_acids(ref) & (ref.chain_id == "A")]
    b = alt[struc.filter_amino_acids(alt) & (alt.chain_id == args.alt_chain)]
    tf, fi, mi = struc.superimpose_structural_homologs(a, b, max_iterations=3)
    print("superposition: %d anchors, RMSD %.2f A"
          % (len(fi), float(struc.rmsd(a[fi], tf.apply(b)[mi]))))

    sel = alt[(alt.chain_id == args.alt_chain) & (alt.element != "H")
              & ~np.isin(alt.res_name, list(WATER))]
    moved = tf.apply(sel)

    is_zn = moved.element == "ZN"
    is_ca = (moved.element == "CA") & (moved.res_name == "CA")
    refzn = ref[ref.element == "ZN"]

    if is_zn.sum() and refzn.array_length():
        print("9DGX zinc vs 3LAT zinc after superposition: %.2f A"
              % float(np.linalg.norm(moved.coord[is_zn][0] - refzn.coord[0])))
    else:
        print("WARNING: zinc missing from one of the structures")

    if is_ca.sum() and is_zn.sum():
        d = float(np.linalg.norm(moved.coord[is_ca][0] - moved.coord[is_zn][0]))
        print("9DGX calcium -> zinc: %.2f A%s"
              % (d, "   IN THE SITE, do not drop blindly" if d < 10 else "   distal"))

    keep = moved[~is_ca]
    het = sorted(set(keep.res_name[keep.hetero])) if hasattr(keep, "hetero") else []
    print("writing %d atoms, hetero residues kept: %s"
          % (keep.array_length(), ", ".join(het) if het else "none"))
    f = pdb.PDBFile()
    f.set_structure(keep)
    f.write(args.out)
    print("wrote %s" % args.out)


main()
