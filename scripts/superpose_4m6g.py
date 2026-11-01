import argparse
import glob
import math
import os
import re
import urllib.request

import pymol
pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

PDB_URL = "https://files.rcsb.org/download/4M6G.pdb"


def ensure_pdb(path):
    if os.path.exists(path):
        return
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    urllib.request.urlretrieve(PDB_URL, path)


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def pocket_atoms(out_dir, pid):
    path = os.path.join(out_dir, "pockets", "pocket%d_atm.pdb" % pid)
    pts, res = [], set()
    if not os.path.exists(path):
        return pts, res
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() == "HOH" or line[76:78].strip().upper() == "H":
            continue
        pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        res.add((line[22:26].strip(), line[17:20].strip()))
    return pts, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--mobile", default="structures/4M6G.pdb")
    ap.add_argument("--pockets", default="results/pockets/amiE_out")
    ap.add_argument("--out", default="results/4m6g_product_on_amiE.pdb")
    ap.add_argument("--contact", type=float, default=4.5)
    args = ap.parse_args()

    ensure_pdb(args.mobile)

    cmd.load(args.receptor, "amie")
    cmd.load(args.mobile, "mob")

    try:
        res = cmd.cealign("amie", "mob")
        print("cealign RMSD %.2f A over %d residues" % (res["RMSD"], res["alignment_length"]))
    except Exception:
        res = cmd.super("mob", "amie")
        print("super RMSD %.2f A over %d atoms" % (res[0], res[1]))

    lig_sel = "mob and hetatm and not resn HOH and not elem ZN"
    n_lig = cmd.count_atoms(lig_sel)
    if n_lig == 0:
        print("no ligand atoms found in mobile structure")
        return
    print("transformed ligand atoms: %d" % n_lig)

    model = cmd.get_model(lig_sel)
    lig = [(a.resn, a.name, tuple(a.coord)) for a in model.atom]
    resns = sorted(set(a[0] for a in lig))
    print("ligand residues: %s" % ", ".join(resns))

    zn_model = cmd.get_model("amie and elem ZN")
    if not zn_model.atom:
        print("no zinc in receptor")
        return
    zn = tuple(zn_model.atom[0].coord)

    dz = sorted((dist(c, zn), rn, an) for rn, an, c in lig)
    print()
    print("closest product atoms to the AmiE zinc:")
    for d, rn, an in dz[:6]:
        print("  %-4s %-4s %6.2f A" % (rn, an, d))

    print()
    print("%8s %10s %12s %s" % ("pocket", "min_dist", "atoms<%.1fA" % args.contact, "n_lining"))
    for pid in (17, 8, 9, 6):
        pts, resset = pocket_atoms(args.pockets, pid)
        if not pts:
            print("%8d %10s" % (pid, "no data"))
            continue
        dists = [min(dist(c, p) for p in pts) for _, _, c in lig]
        near = sum(1 for d in dists if d <= args.contact)
        print("%8d %10.2f %12d %d" % (pid, min(dists), near, len(resset)))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    cmd.create("product", lig_sel)
    cmd.save(args.out, "product")
    print()
    print("wrote %s" % args.out)


main()
