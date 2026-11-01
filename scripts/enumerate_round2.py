import argparse
import csv
import itertools
import os

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski

RDLogger.DisableLog("rdApp.*")

SCAFFOLD = {
    "murnac_lactyl": "CC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C){Z}",
    "glcnac_o3": "CC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1OC{Z}",
    "glcnac_c6": "CC(=O)N[C@@H]1[C@@H](O)O[C@H](C{Z})[C@@H](O)[C@@H]1O",
    "thp_diol": "O[C@@H]1CCO[C@@H](C{Z})[C@@H]1O",
    "chx_triol": "O[C@@H]1C[C@@H](O)[C@@H](O)[C@@H](C{Z})C1",
    "polyol": "OC[C@@H](O)[C@@H](O)C{Z}",
    "deoxy_murnac": "CC(=O)N[C@@H]1CC[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C){Z}",
}
ZBG = {
    "hydroxamate": ("C(=O)NO", "[CX3](=[OX1])[NX3][OX2H1]"),
    "thiol": ("CS", "[SX2H1]"),
    "mercaptoamide": ("C(=O)NCS", "[SX2H1]"),
    "carboxylate": ("C(=O)O", "[CX3](=[OX1])[OX2H1]"),
}
CONTROLS = {
    "ctrl_r1_best": "O=C(NO)c1ccnc(O)c1",
    "ctrl_octyl_gallate": "CCCCCCCCOC(=O)c1cc([O-])c(O)c(O)c1",
    "ctrl_shba": "O=C(NO)c1ccccc1O",
}
FORBIDDEN = ["[#16]-[#8]", "[#8]-[#8]", "[#7]-[#7]", "[#16]-[#16]"]


def sane(mol):
    for s in FORBIDDEN:
        p = Chem.MolFromSmarts(s)
        if p is not None and mol.HasSubstructMatch(p):
            return False
    return True


def embeds(mol):
    m = Chem.AddHs(Chem.Mol(mol))
    if AllChem.EmbedMolecule(m, randomSeed=0xC0FFEE) != 0:
        return False
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    except Exception:
        return False
    return True


def describe(name, smi, scaf, zbg, mol):
    return {
        "name": name, "smiles": Chem.MolToSmiles(mol), "scaffold": scaf, "zbg": zbg,
        "mw": round(Descriptors.MolWt(mol), 1),
        "clogp": round(Descriptors.MolLogP(mol), 2),
        "hbd": Lipinski.NumHDonors(mol), "hba": Lipinski.NumHAcceptors(mol),
        "rotb": Lipinski.NumRotatableBonds(mol),
        "tpsa": round(Descriptors.TPSA(mol), 1),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="library/designs_r2.csv")
    ap.add_argument("--max-mw", type=float, default=450.0)
    ap.add_argument("--min-hbd", type=int, default=3)
    args = ap.parse_args()

    rows, seen = [], set()
    rej = {"parse": 0, "insane": 0, "zbg": 0, "mw": 0, "hbd": 0, "embed": 0}
    for scaf, zbg in itertools.product(SCAFFOLD, ZBG):
        smi = SCAFFOLD[scaf].replace("{Z}", ZBG[zbg][0])
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            rej["parse"] += 1
            continue
        can = Chem.MolToSmiles(mol)
        if can in seen:
            continue
        seen.add(can)
        if not sane(mol):
            rej["insane"] += 1
            continue
        patt = Chem.MolFromSmarts(ZBG[zbg][1])
        if patt is None or not mol.HasSubstructMatch(patt):
            rej["zbg"] += 1
            continue
        if Descriptors.MolWt(mol) > args.max_mw:
            rej["mw"] += 1
            continue
        if Lipinski.NumHDonors(mol) < args.min_hbd:
            rej["hbd"] += 1
            continue
        if not embeds(mol):
            rej["embed"] += 1
            continue
        rows.append(describe("%s_%s" % (scaf, zbg), can, scaf, zbg, mol))

    for cname, csmi in CONTROLS.items():
        mol = Chem.MolFromSmiles(csmi)
        if mol is None or not embeds(mol):
            continue
        rows.append(describe(cname, csmi, "control", "control", mol))

    print("round 2: %d designs + controls" % len(rows))
    if any(v for v in rej.values()):
        print("rejected: %s" % ", ".join("%s=%d" % kv for kv in rej.items() if kv[1]))
    print()
    print("%-28s %8s %7s %5s %5s %5s %7s" % ("name", "MW", "clogP", "HBD", "HBA", "rotB", "TPSA"))
    for r in sorted(rows, key=lambda x: (x["scaffold"], x["zbg"])):
        print("%-28s %8.1f %7.2f %5d %5d %5d %7.1f" %
              (r["name"], r["mw"], r["clogp"], r["hbd"], r["hba"], r["rotb"], r["tpsa"]))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda x: (x["scaffold"], x["zbg"])):
            w.writerow(r)
    print()
    print("wrote %s" % args.out)


main()
