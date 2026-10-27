import argparse
import os

import numpy as np
import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import biotite.structure.io.pdbx as pdbx

AMIE_TRIAD = [(60, ["ND1", "CE1", "CG", "NE2"]),
              (165, ["ND1", "CE1", "CG", "NE2"]),
              (179, ["CG", "OD1", "OD2"])]
AMID_TRIAD = [(35, ["ND1", "CE1", "CG", "NE2"]),
              (151, ["ND1", "CE1", "CG", "NE2"]),
              (161, ["CG", "OD1", "OD2"])]
SUBSTRATE_ORDER = ["AH0", "ALA", "FGA", "LYS"]


def load(path):
    if path.endswith(".cif"):
        return pdbx.get_structure(pdbx.CIFFile.read(path), model=1)
    return pdb.PDBFile.read(path).get_structure(model=1)


def pick(st, chain, spec):
    idx = []
    for rid, names in spec:
        for n in names:
            m = (st.res_id == rid) & (st.chain_id == chain) & (st.atom_name == n)
            if m.sum() != 1:
                raise SystemExit("anchor atom %d/%s not unique in chain %s" % (rid, n, chain))
            idx.append(int(np.where(m)[0][0]))
    return np.array(idx)


def pocket_points(pocket_dir, pid):
    p = os.path.join(pocket_dir, "pockets", "pocket%d_atm.pdb" % pid)
    if not os.path.exists(p):
        return None
    pts = []
    for line in open(p):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() == "HOH" or line[76:78].strip().upper() == "H":
            continue
        pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(pts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--amie", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--amid", default="structures/3d2y.cif")
    ap.add_argument("--amie-chain", default="A")
    ap.add_argument("--amid-chain", default="A")
    ap.add_argument("--pockets", default="results/pockets/amiE_out")
    ap.add_argument("--pocket-ids", type=int, nargs="+", default=[17, 8, 6, 9, 11])
    ap.add_argument("--contact", type=float, default=4.5)
    ap.add_argument("--out", default="results/substrate_on_amiE.pdb")
    args = ap.parse_args()

    amie = load(args.amie)
    amid = load(args.amid)

    fixed = amie[pick(amie, args.amie_chain, AMIE_TRIAD)]
    mobile = amid[pick(amid, args.amid_chain, AMID_TRIAD)]
    transform = struc.superimpose(fixed, mobile)
    rms = float(struc.rmsd(fixed, transform.apply(mobile)))
    print("catalytic-triad superposition: RMSD %.2f A over %d atoms" % (rms, fixed.array_length()))

    anchor = amid[np.isin(amid.res_name, ["AH0"])]
    if anchor.array_length() == 0:
        raise SystemExit("no AH0 residue in " + args.amid)
    lig = amid[(amid.chain_id == anchor.chain_id[0]) & (amid.element != "H")]
    lig_fit = transform.apply(lig)
    print("substrate atoms: %d  residues: %s" %
          (lig_fit.array_length(), ", ".join(sorted(set(lig_fit.res_name)))))

    zn = amie[amie.element == "ZN"]
    if zn.array_length() == 0:
        raise SystemExit("no zinc in " + args.amie)
    d = np.linalg.norm(lig_fit.coord - zn.coord[0], axis=1)
    print()
    print("closest substrate atoms to the AmiE zinc:")
    for i in np.argsort(d)[:8]:
        print("   %-4s %-5s %-2s %6.2f A" %
              (lig_fit.res_name[i], lig_fit.atom_name[i], lig_fit.element[i], d[i]))

    store = {}
    print()
    print("%8s %10s %12s" % ("pocket", "min_dist", "atoms<%.1fA" % args.contact))
    for pid in args.pocket_ids:
        pts = pocket_points(args.pockets, pid)
        if pts is None:
            print("%8d   no data" % pid)
            continue
        per_atom = np.linalg.norm(lig_fit.coord[:, None, :] - pts[None, :, :], axis=2).min(axis=1)
        store[pid] = per_atom
        print("%8d %10.2f %12d" % (pid, per_atom.min(), int((per_atom <= args.contact).sum())))

    if store:
        print()
        print("per substrate residue, minimum distance to each pocket (A):")
        header = "%-6s" % "res"
        for pid in store:
            header += "%9s" % ("P%d" % pid)
        print(header)
        for rn in SUBSTRATE_ORDER:
            m = lig_fit.res_name == rn
            if m.sum() == 0:
                continue
            row = "%-6s" % rn
            for pid in store:
                row += "%9.2f" % store[pid][m].min()
            print(row)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    f = pdb.PDBFile()
    f.set_structure(lig_fit)
    f.write(args.out)
    print()
    print("wrote %s" % args.out)


main()
