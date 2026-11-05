import argparse
import os

import numpy as np
import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import biotite.structure.io.pdbx as pdbx

SKIP = {"HOH", "WAT", "DOD"}
SUGAR = "AMU"


def load(path):
    if path.endswith(".cif"):
        return pdbx.get_structure(pdbx.CIFFile.read(path), model=1)
    return pdb.PDBFile.read(path).get_structure(model=1)


def protein(st, chain):
    return st[struc.filter_amino_acids(st) & (st.chain_id == chain)]


def ligand(st, chain):
    m = (st.chain_id == chain) & (st.element != "H")
    m &= ~np.isin(st.res_name, list(SKIP))
    return st[m]


def metal(st, sym):
    m = st[st.element == sym]
    return m.coord[0] if m.array_length() else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--amie", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--amie-chain", default="A")
    ap.add_argument("--donor", required=True)
    ap.add_argument("--donor-protein-chain", default="A")
    ap.add_argument("--donor-ligand-chain", required=True)
    ap.add_argument("--compare", default="results/substrate_on_amiE.pdb")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    amie = load(args.amie)
    donor = load(args.donor)

    fixed = protein(amie, args.amie_chain)
    mobile = protein(donor, args.donor_protein_chain)
    print("amiE %s: %d atoms   donor %s: %d atoms"
          % (args.amie_chain, fixed.array_length(),
             args.donor_protein_chain, mobile.array_length()))

    tf, fi, mi = struc.superimpose_structural_homologs(fixed, mobile, max_iterations=3)
    moved = tf.apply(mobile)
    rms = float(struc.rmsd(fixed[fi], moved[mi]))
    print("fold superposition: %d anchors, RMSD %.2f A" % (len(fi), rms))

    lig = ligand(donor, args.donor_ligand_chain)
    if lig.array_length() == 0:
        raise SystemExit("no ligand atoms in chain %s" % args.donor_ligand_chain)
    lig_fit = tf.apply(lig)
    print("ligand: %d atoms, residues %s"
          % (lig_fit.array_length(), ", ".join(sorted(set(lig_fit.res_name)))))

    zn = metal(amie, "ZN")
    if zn is None:
        raise SystemExit("no zinc in %s" % args.amie)

    print()
    print("VALIDATION, none of this was fitted for")
    ni = metal(donor, "NI")
    if ni is not None:
        ni_fit = tf.apply(donor[donor.element == "NI"]).coord[0]
        print("  donor Ni -> AmiE Zn: %.2f A" % float(np.linalg.norm(ni_fit - zn)))
    d = np.linalg.norm(lig_fit.coord - zn, axis=1)
    print("  closest ligand atoms to the AmiE zinc:")
    for i in np.argsort(d)[:6]:
        print("    %-4s %-5s %-2s %6.2f A"
              % (lig_fit.res_name[i], lig_fit.atom_name[i], lig_fit.element[i], d[i]))
    sug = lig_fit[lig_fit.res_name == SUGAR]
    if sug.array_length():
        c = sug.coord.mean(axis=0)
        print("  %s centroid -> zinc: %.2f A" % (SUGAR, float(np.linalg.norm(c - zn))))

    if args.compare and os.path.exists(args.compare):
        ref = load(args.compare)
        ref = ref[ref.element != "H"]
        print()
        print("  agreement with the 3D2Y-derived pose (%s):" % args.compare)
        for rn in sorted(set(lig_fit.res_name) & set(ref.res_name)):
            a = lig_fit[lig_fit.res_name == rn].coord.mean(axis=0)
            b = ref[ref.res_name == rn].coord.mean(axis=0)
            print("    %-4s centroid separation %6.2f A" % (rn, float(np.linalg.norm(a - b))))
        allmin = np.linalg.norm(
            lig_fit.coord[:, None, :] - ref.coord[None, :, :], axis=2).min(axis=1)
        print("    median per-atom distance to nearest reference atom: %.2f A"
              % float(np.median(allmin)))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    f = pdb.PDBFile()
    f.set_structure(lig_fit)
    f.write(args.out)
    print()
    print("wrote %s" % args.out)


main()
