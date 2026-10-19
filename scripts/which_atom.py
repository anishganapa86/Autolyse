import argparse
import gzip

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN in " + path)


def describe(mol, idx):
    a = mol.GetAtomWithIdx(idx)
    if a.GetSymbol() != "O":
        return a.GetSymbol()
    nbrs = [n for n in a.GetNeighbors()]
    heavy = [n for n in nbrs if n.GetAtomicNum() > 1]
    nh = a.GetTotalNumHs() + sum(1 for n in nbrs if n.GetAtomicNum() == 1)
    if len(heavy) == 1:
        c = heavy[0]
        arom = c.GetIsAromatic()
        dbl = any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds())
        if dbl:
            return "carbonyl O (C=O)"
        if nh:
            return "phenolic OH (aromatic ring)" if arom else "aliphatic OH"
        return "deprotonated O- on %s carbon" % ("aromatic" if arom else "sp3")
    if len(heavy) == 2:
        return "ester / ether O (bridging two carbons)"
    return "O with %d heavy neighbours" % len(heavy)


ap = argparse.ArgumentParser()
ap.add_argument("--receptor", required=True)
ap.add_argument("--pose", required=True)
ap.add_argument("--mode", type=int, default=1)
args = ap.parse_args()

zn = zinc_xyz(args.receptor)
opener = gzip.open if args.pose.endswith(".gz") else open
sup = Chem.SDMolSupplier()
sup.SetData(opener(args.pose, "rt").read(), removeHs=False, sanitize=True)
mols = [m for m in sup if m is not None]
if args.mode > len(mols):
    raise SystemExit("only %d modes in file" % len(mols))
mol = mols[args.mode - 1]
conf = mol.GetConformer()

rows = []
for a in mol.GetAtoms():
    if a.GetAtomicNum() == 1:
        continue
    p = conf.GetAtomPosition(a.GetIdx())
    d = ((p.x - zn[0]) ** 2 + (p.y - zn[1]) ** 2 + (p.z - zn[2]) ** 2) ** 0.5
    rows.append((d, a.GetIdx(), a.GetSymbol()))
rows.sort()

print("mode %d of %d   %s" % (args.mode, len(mols), args.pose.split("/")[-1]))
print()
print("%-8s %-6s %s" % ("dist A", "atom", "what it is"))
for d, idx, sym in rows[:6]:
    print("%-8.2f %-6s %s" % (d, sym + str(idx), describe(mol, idx)))
