import argparse
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
SKIP = {"HOH", "WAT", "DOD"}


def element_of(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def read_pdb(path):
    rows = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() in SKIP:
            continue
        if element_of(line) == "H":
            continue
        rows.append(line.rstrip("\n"))
    return rows


def coords_of(rows):
    return np.array([[float(r[30:38]), float(r[38:46]), float(r[46:54])] for r in rows])


def sdf_heavy(path):
    sup = Chem.SDMolSupplier(path, removeHs=False, sanitize=False)
    for m in sup:
        if m is None:
            continue
        conf = m.GetConformer()
        idx = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() != "H"]
        return np.array([list(conf.GetAtomPosition(i)) for i in idx])
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--original", required=True)
    ap.add_argument("--minimized", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rows = read_pdb(args.original)
    oc = coords_of(rows)
    mc = sdf_heavy(args.minimized)
    if mc is None:
        print("no molecule in %s" % args.minimized)
        return
    print("%s: %d heavy atoms   %s: %d heavy atoms"
          % (os.path.basename(args.original), len(oc),
             os.path.basename(args.minimized), len(mc)))
    if len(oc) != len(mc):
        print("ATOM COUNT MISMATCH, cannot map by index, stopping")
        return

    d = np.linalg.norm(oc - mc, axis=1)
    print("displacement: mean %.2f A  median %.2f A  max %.2f A"
          % (d.mean(), np.median(d), d.max()))
    byres = {}
    for r, dd in zip(rows, d):
        byres.setdefault(r[17:20].strip(), []).append(dd)
    print("per residue:")
    for k in sorted(byres, key=lambda x: -np.mean(byres[x])):
        v = byres[k]
        print("  %-5s n=%-3d mean %.2f A  max %.2f A" % (k, len(v), np.mean(v), max(v)))

    with open(args.out, "w") as h:
        for r, c in zip(rows, mc):
            h.write("%s%8.3f%8.3f%8.3f%s\n" % (r[:30], c[0], c[1], c[2], r[54:]))
        h.write("END\n")
    print("wrote %s" % args.out)


main()
