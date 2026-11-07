import argparse
import glob
import gzip
import itertools
import os
import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def load(tag, ligand):
    out = []
    for seed in range(5):
        for path in sorted(glob.glob("results/%s_s%d/amiE/poses/*%s.sdf.gz" % (tag, seed, ligand))):
            stem = os.path.basename(path)[: -len(".sdf.gz")]
            stem = stem.split("_", 1)[1] if stem[:5].isdigit() else stem
            if stem != ligand:
                continue
            with gzip.open(path, "rt") as fh:
                text = fh.read()
            sup = Chem.SDMolSupplier()
            sup.SetData(text, removeHs=False, sanitize=False)
            for k, m in enumerate(sup):
                if m is None:
                    continue
                try:
                    Chem.FastFindRings(m)
                except Exception:
                    pass
                out.append((seed, k, m))
    return out


def coords(m):
    c = m.GetConformer()
    idx = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    return np.array([list(c.GetAtomPosition(i)) for i in idx]), idx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="r4dgx")
    ap.add_argument("--ligand", default="mannac_o3_hydroxamate__anion")
    ap.add_argument("--top", type=int, default=8)
    a = ap.parse_args()

    ref = []
    for line in open("results/substrate_on_amiE.pdb"):
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == "AH0":
            if line[12:16].strip() in {"C1", "C2", "C3", "C4", "C5", "O5"}:
                ref.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    ref = np.array(ref).mean(axis=0)

    hits = load(a.tag, a.ligand)
    scored = []
    for seed, k, m in hits:
        rings = [r for r in m.GetRingInfo().AtomRings() if len(r) == 6]
        if not rings:
            continue
        c = m.GetConformer()
        best = min(rings, key=lambda r: np.linalg.norm(
            np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0) - ref))
        cen = np.array([list(c.GetAtomPosition(i)) for i in best]).mean(axis=0)
        scored.append((float(np.linalg.norm(cen - ref)), seed, k, m))
    scored.sort(key=lambda x: x[0])
    sel = scored[: a.top]

    print("top %d poses by gate distance" % len(sel))
    for d, seed, k, _ in sel:
        print("  %.3f A   seed %d pose %d" % (d, seed, k))

    print()
    print("pairwise heavy-atom RMSD (same molecule, so atom order is shared)")
    print("%6s" % "", end="")
    for i in range(len(sel)):
        print("%7d" % i, end="")
    print()
    for i in range(len(sel)):
        print("%6d" % i, end="")
        ci, _ = coords(sel[i][3])
        for j in range(len(sel)):
            cj, _ = coords(sel[j][3])
            r = float(np.sqrt(((ci - cj) ** 2).sum(axis=1).mean()))
            print("%7.2f" % r, end="")
        print("    (%.3f A gate)" % sel[i][0])

    print()
    ci, _ = coords(sel[0][3])
    near = [j for j in range(1, len(sel))
            if float(np.sqrt(((ci - coords(sel[j][3])[0]) ** 2).sum(axis=1).mean())) < 2.0]
    print("poses within 2.0 A RMSD of the best pose: %d of %d" % (len(near), len(sel) - 1))
    if near:
        print("  ", ", ".join("seed %d pose %d (%.3f A gate)" % (sel[j][1], sel[j][2], sel[j][0]) for j in near))


if __name__ == "__main__":
    main()
