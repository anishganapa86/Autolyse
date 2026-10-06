import argparse
import gzip
import math

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in receptor")


def read_mols(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False)
    return [m for m in sup if m is not None]


def heavy_rmsd(pose, ref):
    probe = Chem.RemoveHs(pose)
    target = Chem.RemoveHs(ref)
    try:
        return rdMolAlign.CalcRMS(probe, target)
    except Exception:
        pa = [a.GetSymbol() for a in probe.GetAtoms()]
        ra = [a.GetSymbol() for a in target.GetAtoms()]
        if pa != ra:
            return float("nan")
        pc = probe.GetConformer()
        rc = target.GetConformer()
        total = 0.0
        for i in range(len(pa)):
            a = pc.GetAtomPosition(i)
            b = rc.GetAtomPosition(i)
            total += (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
        return math.sqrt(total / len(pa))


def zinc_contacts(mol, zn):
    conf = mol.GetConformer()
    dists = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(atom.GetIdx())
            dists.append(math.dist((p.x, p.y, p.z), zn))
    return min(dists), sum(1 for d in dists if d <= 2.8)


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    conv = sub.add_parser("convert")
    conv.add_argument("--mol2", required=True)
    conv.add_argument("--out", required=True)
    conv.add_argument("--embedded-out", required=True)
    rms = sub.add_parser("rmsd")
    rms.add_argument("--crystal-sdf", required=True)
    rms.add_argument("--poses", required=True)
    rms.add_argument("--receptor", required=True)
    args = parser.parse_args()

    if args.mode == "convert":
        mol = Chem.MolFromMol2File(args.mol2, removeHs=False)
        if mol is None:
            raise SystemExit("RDKit could not parse the mol2")
        mol.SetProp("_Name", "crystal")
        writer = Chem.SDWriter(args.out)
        writer.write(mol)
        writer.close()
        fresh = Chem.Mol(mol)
        fresh.RemoveAllConformers()
        if AllChem.EmbedMolecule(fresh, randomSeed=7) != 0:
            raise SystemExit("could not embed a fresh conformer")
        AllChem.MMFFOptimizeMolecule(fresh)
        fresh.SetProp("_Name", "crystal")
        writer = Chem.SDWriter(args.embedded_out)
        writer.write(fresh)
        writer.close()
        print("wrote %s (crystal coordinates) and %s (fresh conformer), %d atoms" % (args.out, args.embedded_out, mol.GetNumAtoms()))
        return

    ref = Chem.SDMolSupplier(args.crystal_sdf, removeHs=False)[0]
    zn = zinc_xyz(args.receptor)
    rd, rn = zinc_contacts(ref, zn)
    print("crystal ligand: nearest O/N/S to zinc %.2f A, %d atoms within 2.8 A" % (rd, rn))
    print()
    print("%5s %9s %8s %6s %7s" % ("pose", "CNNscore", "RMSD", "dist", "n<2.8"))
    best = None
    for i, mol in enumerate(read_mols(args.poses)):
        r = heavy_rmsd(mol, ref)
        d, n = zinc_contacts(mol, zn)
        score = mol.GetProp("CNNscore")[:6] if mol.HasProp("CNNscore") else "NA"
        print("%5d %9s %8.2f %6.2f %7d" % (i, score, r, d, n))
        if not math.isnan(r) and (best is None or r < best):
            best = r
    print()
    print("best RMSD over poses: %.2f A (poses within 2.0 A are usually counted as correct)" % best)


main()
