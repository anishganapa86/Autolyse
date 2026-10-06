import argparse
import glob
import gzip
import math
import os
import sys
from rdkit import Chem


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in receptor")


def load(path):
    if path.endswith(".gz"):
        sup = Chem.SDMolSupplier()
        sup.SetData(gzip.open(path, "rt").read(), removeHs=False)
    else:
        sup = Chem.SDMolSupplier(path, removeHs=False)
    return [m for m in sup if m is not None]


def nearest(mol, zn):
    conf = mol.GetConformer()
    best = None
    for a in mol.GetAtoms():
        if a.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(a.GetIdx())
            d = math.dist((p.x, p.y, p.z), zn)
            if best is None or d < best[0]:
                best = (d, a.GetSymbol())
    return best


def n_close(mol, zn, cutoff=2.8):
    conf = mol.GetConformer()
    count = 0
    for a in mol.GetAtoms():
        if a.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(a.GetIdx())
            if math.dist((p.x, p.y, p.z), zn) <= cutoff:
                count += 1
    return count


def prop(mol, name):
    return mol.GetProp(name)[:6] if mol.HasProp(name) else "NA"


ap = argparse.ArgumentParser()
ap.add_argument("--receptor", required=True)
ap.add_argument("--poses", required=True)
args = ap.parse_args()

zn = zinc_xyz(args.receptor)
print("zinc at %.2f %.2f %.2f" % zn)
header = "%-28s %-8s %5s %8s %8s %6s %5s %5s" % ("ligand", "which", "pose", "CNNscore", "CNNaff", "dist", "atom", "n<2.8")
print(header)

files = sorted(f for f in glob.glob(os.path.join(args.poses, "*")) if ".sdf" in f)
if not files:
    print("no .sdf pose files in", args.poses)
    print(sorted(os.listdir(args.poses))[:10])
    sys.exit(1)

for f in files:
    rows = []
    for i, m in enumerate(load(f)):
        n = nearest(m, zn)
        if n:
            rows.append((i, m, n))
    if not rows:
        print("%-28s no usable poses" % os.path.basename(f).split(".")[0])
        continue
    name = os.path.basename(f).split(".")[0]
    closest = min(rows, key=lambda r: r[2][0])
    for label, r in (("first", rows[0]), ("closest", closest)):
        i, m, n = r
        print("%-28s %-8s %5d %8s %8s %6.2f %5s %5d" % (name, label, i, prop(m, "CNNscore"), prop(m, "CNNaffinity"), n[0], n[1], n_close(m, zn)))
