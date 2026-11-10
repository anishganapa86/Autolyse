import argparse
import glob
import gzip
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

RECEPTORS = {
    "amiE": os.environ.get("AMIE_RECEPTOR", "structures/rec_primary_nowat_h.pdb"),
    "ace_dekois": "benchmark/ace_dekois/receptor_clean.pdb",
    "ace2_dekois": "benchmark/ace2_dekois/receptor_clean.pdb",
    "adam17_dekois": "benchmark/adam17_dekois/receptor_clean.pdb",
    "hdac8": "benchmark/hdac8/receptor_clean.pdb",
    "hdac8_dekois": "benchmark/hdac8_dekois/receptor_clean.pdb",
    "qpct_dekois": "benchmark/qpct_dekois/receptor_clean.pdb",
}
ORDER = ["amiE", "ace_dekois", "ace2_dekois", "adam17_dekois",
         "hdac8", "hdac8_dekois", "qpct_dekois"]
DONORS = ("N", "O", "S")


def zincs(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out


def poses(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def closest(mols, zn, first):
    pool = mols[:1] if first else mols
    best = None
    for mol in pool:
        conf = mol.GetConformer()
        for atom in mol.GetAtoms():
            sym = atom.GetSymbol()
            if sym not in DONORS:
                continue
            p = conf.GetAtomPosition(atom.GetIdx())
            d = ((p.x - zn[0]) ** 2 + (p.y - zn[1]) ** 2 + (p.z - zn[2]) ** 2) ** 0.5
            if best is None or d < best[0]:
                best = (d, sym)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="results/counterscreen")
    ap.add_argument("--out", default="results/counterscreen_distances.csv")
    args = ap.parse_args()

    rows = []
    print("%-16s %-24s %8s %9s %6s %5s" %
          ("target", "ligand", "top", "allpose", "elem", "nZn"))
    for target in ORDER:
        rec = RECEPTORS.get(target)
        if rec is None or not os.path.exists(rec):
            print("%-16s missing receptor" % target)
            continue
        zs = zincs(rec)
        if not zs:
            print("%-16s no ZN" % target)
            continue
        pattern = os.path.join(args.root, target, "poses", "*.sdf.gz")
        skipped = 0
        for f in sorted(glob.glob(pattern)):
            mols = poses(f)
            if not mols:
                continue
            name = os.path.basename(f).replace(".sdf.gz", "")
            tops = [c for c in (closest(mols, z, True) for z in zs) if c]
            alls = [c for c in (closest(mols, z, False) for z in zs) if c]
            if not tops or not alls:
                skipped += 1
                continue
            tp = min(tops)
            ap_ = min(alls)
            print("%-16s %-24s %8.3f %9.3f %6s %5d" %
                  (target, name[:24], tp[0], ap_[0], ap_[1], len(zs)))
            rows.append((target, name, tp[0], ap_[0], ap_[1], len(zs)))
        if skipped:
            print("%-16s skipped %d ligand(s) with no N/O/S donor atom" % (target, skipped))

    if rows:
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
        with open(args.out, "w") as h:
            h.write("target,ligand,top_pose_dist,all_pose_dist,element,n_zinc\n")
            for r in rows:
                h.write("%s,%s,%.3f,%.3f,%s,%d\n" % r)
        print()
        print("wrote %s" % args.out)


main()
