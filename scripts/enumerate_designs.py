import argparse
import itertools
import os

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski

RDLogger.DisableLog("rdApp.*")

ZBG = {
    "hydroxamate": ("ONC(=O)", "[CX3](=[OX1])[NX3][OX2H1]", "O"),
    "thiol": ("S", "[SX2H1]", "S"),
}
LINKER = {
    "direct": "",
    "ch2": "C",
    "ch2ch2": "CC",
    "amide": "C(=O)N",
    "och2": "OC",
}
CORE = {
    "phenyl": ("c1ccc(cc1)", "c1ccccc1"),
    "pyridin4": ("c1cc(ncc1)", "c1ccncc1"),
    "thiophene": ("c1cc(cs1)", "c1ccsc1"),
}
SUBST = {
    "none": "",
    "oh": "O",
    "nhac": "NC(C)=O",
    "ch2oh": "CO",
    "cooh": "C(=O)O",
    "conh2": "C(N)=O",
}


def build(zbg, linker, core, sub):
    zs = ZBG[zbg][0]
    ls = LINKER[linker]
    cs, _ = CORE[core]
    ss = SUBST[sub]
    smi = zs + ls + cs + ss if ss else zs + ls + cs.replace("(cc1)", "cc1").replace("(ncc1)", "ncc1").replace("(cs1)", "cs1")
    return smi


def donor_to_ring(mol, donor_sym):
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=0xC0FFEE) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    conf = mol.GetConformer()
    ri = mol.GetRingInfo()
    rings = [r for r in ri.AtomRings() if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    if not rings:
        return None
    donors = [a.GetIdx() for a in mol.GetAtoms()
              if a.GetSymbol() == donor_sym and a.GetTotalNumHs() > 0]
    if not donors:
        donors = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == donor_sym]
    if not donors:
        return None
    import numpy as np
    best = None
    for r in rings:
        cen = np.mean([list(conf.GetAtomPosition(i)) for i in r], axis=0)
        for d in donors:
            p = np.array(list(conf.GetAtomPosition(d)))
            dist = float(np.linalg.norm(p - cen))
            if best is None or dist > best:
                best = dist
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="library/designs.csv")
    ap.add_argument("--min-dist", type=float, default=4.5)
    ap.add_argument("--max-dist", type=float, default=7.0)
    ap.add_argument("--max-mw", type=float, default=350.0)
    args = ap.parse_args()

    rows = []
    seen = set()
    for zbg, linker, core, sub in itertools.product(ZBG, LINKER, CORE, SUBST):
        smi = build(zbg, linker, core, sub)
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        can = Chem.MolToSmiles(mol)
        if can in seen:
            continue
        seen.add(can)
        patt = Chem.MolFromSmarts(ZBG[zbg][1])
        if patt is None or not mol.HasSubstructMatch(patt):
            continue
        mw = Descriptors.MolWt(mol)
        if mw > args.max_mw:
            continue
        d = donor_to_ring(mol, ZBG[zbg][2])
        if d is None:
            continue
        rows.append({
            "name": "%s_%s_%s_%s" % (zbg, linker, core, sub),
            "smiles": can,
            "zbg": zbg,
            "linker": linker,
            "core": core,
            "subst": sub,
            "mw": round(mw, 1),
            "clogp": round(Descriptors.MolLogP(mol), 2),
            "hbd": Lipinski.NumHDonors(mol),
            "hba": Lipinski.NumHAcceptors(mol),
            "rotb": Lipinski.NumRotatableBonds(mol),
            "donor_ring_A": round(d, 2),
        })

    keep = [r for r in rows if args.min_dist <= r["donor_ring_A"] <= args.max_dist]
    print("enumerated %d unique valid molecules" % len(rows))
    print("within donor-ring window %.1f-%.1f A: %d" % (args.min_dist, args.max_dist, len(keep)))
    print()
    print("%-34s %8s %7s %6s %6s %6s %8s" % ("name", "MW", "clogP", "HBD", "HBA", "rotB", "d(A)"))
    for r in sorted(keep, key=lambda x: x["donor_ring_A"]):
        print("%-34s %8.1f %7.2f %6d %6d %6d %8.2f" %
              (r["name"], r["mw"], r["clogp"], r["hbd"], r["hba"], r["rotb"], r["donor_ring_A"]))

    if keep:
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
        import csv
        with open(args.out, "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=list(keep[0].keys()), lineterminator="\n")
            w.writeheader()
            for r in sorted(keep, key=lambda x: x["donor_ring_A"]):
                w.writerow(r)
        print()
        print("wrote %s" % args.out)


main()
