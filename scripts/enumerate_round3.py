import argparse
import csv
import itertools
import os

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski

RDLogger.DisableLog("rdApp.*")

CORES = [
    ("glcnac_o3", "nacetyl",
     "CC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1OC{Z}"),
    ("murnac_lactyl", "nacetyl",
     "CC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C){Z}"),
    ("deoxy_murnac", "nacetyl",
     "CC(=O)N[C@@H]1CC[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C){Z}"),
    ("glcnac_c6", "nacetyl",
     "CC(=O)N[C@@H]1[C@@H](O)O[C@H](C{Z})[C@@H](O)[C@@H]1O"),
    ("galnac_o3", "nacetyl",
     "CC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@H](O)[C@@H]1OC{Z}"),
    ("mannac_o3", "nacetyl",
     "CC(=O)N[C@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1OC{Z}"),
    ("thio_glcnac_o3", "nacetyl",
     "CC(=O)N[C@@H]1[C@@H](O)S[C@H](CO)[C@@H](O)[C@@H]1OC{Z}"),
    ("glcnformyl_o3", "nacetyl",
     "O=CN[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1OC{Z}"),
    ("glcnpropanoyl_o3", "nacetyl",
     "CCC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1OC{Z}"),
    ("glc_o3", "no_nacetyl",
     "O[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1OC{Z}"),
    ("murnac_lactyl_deN", "no_nacetyl",
     "O[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C){Z}"),
    ("deoxy_murnac_deN", "no_nacetyl",
     "O[C@@H]1CC[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C){Z}"),
    ("glc_c6", "no_nacetyl",
     "O[C@@H]1[C@@H](O)O[C@H](C{Z})[C@@H](O)[C@@H]1O"),
    ("thp_diol", "surrogate",
     "O[C@@H]1CCO[C@@H](C{Z})[C@@H]1O"),
    ("chx_triol", "surrogate",
     "O[C@@H]1C[C@@H](O)[C@@H](O)[C@@H](C{Z})C1"),
]

ZBG = {
    "hydroxamate": ("C(=O)NO", "[CX3](=[OX1])[NX3][OX2H1]"),
    "thiol": ("CS", "[SX2H1]"),
}

CONTROLS = {
    "ctrl_r1_best": "O=C(NO)c1ccnc(O)c1",
    "ctrl_shba": "O=C(NO)c1ccccc1O",
    "ctrl_octyl_gallate": "CCCCCCCCOC(=O)c1cc([O-])c(O)c(O)c1",
    "ctrl_r2_murnac_lactyl_mercaptoamide":
        "CC(=O)N[C@@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O[C@@H](C)C(=O)NCS",
}

FORBIDDEN = ["[#16]-[#8]", "[#8]-[#8]", "[#7]-[#7]", "[#16]-[#16]"]
N_ACYL = "[CX3](=[OX1])[NX3][CX4;R]"
CAPPED_HYDROXAMATE = "[CX3](=[OX1])[NX3][OX2;H0]"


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


def ring_summary(mol):
    out = []
    for r in mol.GetRingInfo().AtomRings():
        het = sorted(set(mol.GetAtomWithIdx(i).GetSymbol() for i in r
                         if mol.GetAtomWithIdx(i).GetSymbol() != "C"))
        out.append("%d%s" % (len(r), "".join(het) if het else "C"))
    return "/".join(out) if out else "none"


def describe(name, scaf, group, zbg, mol):
    return {
        "name": name, "smiles": Chem.MolToSmiles(mol), "scaffold": scaf,
        "group": group, "zbg": zbg,
        "mw": round(Descriptors.MolWt(mol), 1),
        "clogp": round(Descriptors.MolLogP(mol), 2),
        "hbd": Lipinski.NumHDonors(mol), "hba": Lipinski.NumHAcceptors(mol),
        "rotb": Lipinski.NumRotatableBonds(mol),
        "tpsa": round(Descriptors.TPSA(mol), 1),
        "rings": ring_summary(mol),
        "n_acyl": int(mol.HasSubstructMatch(Chem.MolFromSmarts(N_ACYL))),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="library/designs_r3.csv")
    ap.add_argument("--max-mw", type=float, default=450.0)
    ap.add_argument("--min-hbd", type=int, default=3)
    args = ap.parse_args()

    rows, seen = [], set()
    rej = {}
    flags = []

    for (scaf, group, tmpl), zbg in itertools.product(CORES, ZBG):
        smi = tmpl.replace("{Z}", ZBG[zbg][0])
        name = "%s_%s" % (scaf, zbg)
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            rej[name] = "unparseable"
            continue
        can = Chem.MolToSmiles(mol)
        if can in seen:
            rej[name] = "duplicate"
            continue
        if not sane(mol):
            rej[name] = "forbidden substructure"
            continue
        patt = Chem.MolFromSmarts(ZBG[zbg][1])
        if patt is None or not mol.HasSubstructMatch(patt):
            rej[name] = "ZBG motif absent"
            continue
        if Descriptors.MolWt(mol) > args.max_mw:
            rej[name] = "MW %.1f" % Descriptors.MolWt(mol)
            continue
        if Lipinski.NumHDonors(mol) < args.min_hbd:
            rej[name] = "HBD %d" % Lipinski.NumHDonors(mol)
            continue
        if not embeds(mol):
            rej[name] = "3D embedding failed"
            continue
        seen.add(can)
        d = describe(name, scaf, group, zbg, mol)
        expect = 1 if group == "nacetyl" else 0
        if d["n_acyl"] != expect:
            flags.append("%s: group=%s but N-acyl-on-ring detected=%d" %
                         (name, group, d["n_acyl"]))
        if mol.HasSubstructMatch(Chem.MolFromSmarts(CAPPED_HYDROXAMATE)):
            flags.append("%s: capped hydroxamate, no free donor" % name)
        rows.append(d)

    for cname, csmi in CONTROLS.items():
        mol = Chem.MolFromSmiles(csmi)
        if mol is None:
            rej[cname] = "unparseable"
            continue
        if not embeds(mol):
            rej[cname] = "3D embedding failed"
            continue
        rows.append(describe(cname, "control", "control", "control", mol))

    print("round 3: %d structures (%d designs + %d controls)"
          % (len(rows),
             sum(1 for r in rows if r["group"] != "control"),
             sum(1 for r in rows if r["group"] == "control")))
    print()
    print("%-34s %-12s %-12s %8s %7s %5s %5s %5s %7s %-10s %3s"
          % ("name", "group", "zbg", "MW", "clogP", "HBD", "HBA", "rotB",
             "TPSA", "rings", "nAc"))
    for r in sorted(rows, key=lambda x: (x["group"], x["scaffold"], x["zbg"])):
        print("%-34s %-12s %-12s %8.1f %7.2f %5d %5d %5d %7.1f %-10s %3d"
              % (r["name"][:34], r["group"], r["zbg"], r["mw"], r["clogp"],
                 r["hbd"], r["hba"], r["rotb"], r["tpsa"], r["rings"], r["n_acyl"]))

    if rej:
        print()
        print("REJECTED")
        for k in sorted(rej):
            print("  %-34s %s" % (k, rej[k]))

    print()
    if flags:
        print("CHEMISTRY FLAGS")
        for f in flags:
            print("  %s" % f)
    else:
        print("CHEMISTRY FLAGS: none")

    cores = {}
    for r in rows:
        if r["group"] == "control":
            continue
        cores.setdefault(r["scaffold"], r["group"])
    n_ac = sum(1 for g in cores.values() if g == "nacetyl")
    n_no = sum(1 for g in cores.values() if g != "nacetyl")
    print()
    print("distinct cores: %d N-acetyl, %d without" % (n_ac, n_no))
    print()
    print("PRE-REGISTERED ANALYSIS, fixed before any round-3 docking")
    print("  unit of analysis: the core, not the molecule (round 2 was pseudo-replicated)")
    print("  statistic: per-core median p from scripts/murnac_gate_null.py")
    print("  test: Mann-Whitney, one-sided, N-acetyl cores vs cores without")
    print("  n = %d vs %d, minimum attainable p = %.5f"
          % (n_ac, n_no, 1.0 / _comb(n_ac + n_no, n_no)))
    print("  matched pairs isolating the N-acetyl group:")
    pairs = [("glcnac_o3", "glc_o3"), ("murnac_lactyl", "murnac_lactyl_deN"),
             ("deoxy_murnac", "deoxy_murnac_deN"), ("glcnac_c6", "glc_c6")]
    have = set(cores)
    for a, b in pairs:
        print("    %-20s vs %-20s %s" % (a, b, "ok" if a in have and b in have else "MISSING"))
    print("  secondary, not gating: N-acyl size (formyl < acetyl < propanoyl),")
    print("    ring stereochemistry (glcnac vs galnac vs mannac), ring O vs S")
    print("  round 2 for reference: 4 vs 2 cores, floor p = 0.0667, observed 0.0667")

    if not rows:
        return
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    keys = list(rows[0].keys())
    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda x: (x["group"], x["scaffold"], x["zbg"])):
            w.writerow(r)
    print()
    print("wrote %s" % args.out)


def _comb(n, k):
    from math import factorial
    return factorial(n) // (factorial(k) * factorial(n - k))


main()
