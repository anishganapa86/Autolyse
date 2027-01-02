import argparse
import csv
import sys
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

CONSTRUCTION_JOIN_ELEMENT = {
    "ester_at_acid": 8,
    "amide_at_acid": 7,
    "amide_at_amine": 6,
}


def core_and_join(scaffold_smiles):
    mol = Chem.MolFromSmiles(scaffold_smiles)
    if mol is None:
        raise ValueError("scaffold does not parse: " + scaffold_smiles)
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1:
        raise ValueError("scaffold needs exactly one attachment point: " + scaffold_smiles)
    dummy = dummies[0]
    neighbours = mol.GetAtomWithIdx(dummy).GetNeighbors()
    if len(neighbours) != 1:
        raise ValueError("attachment point must have one neighbour: " + scaffold_smiles)
    join = neighbours[0].GetIdx()
    rw = Chem.RWMol(mol)
    rw.RemoveAtom(dummy)
    core = rw.GetMol()
    Chem.SanitizeMol(core)
    return core, join - 1 if join > dummy else join


def is_acyl_centre(atom):
    for bond in atom.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            if bond.GetOtherAtom(atom).GetAtomicNum() in (8, 16):
                return True
    return False


def join_check(product, core, join_in_core, construction):
    match = product.GetSubstructMatch(core)
    if not match:
        query = Chem.AdjustQueryProperties(
            Chem.Mol(core),
            Chem.AdjustQueryParameters.NoAdjustments(),
        )
        for atom in query.GetAtoms():
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
        match = product.GetSubstructMatch(query)
    if not match:
        return False, "scaffold core not found in product"

    core_atoms = set(match)
    join_atom = product.GetAtomWithIdx(match[join_in_core])

    wanted = CONSTRUCTION_JOIN_ELEMENT[construction]
    if join_atom.GetAtomicNum() != wanted:
        return False, "join atom is element " + str(join_atom.GetAtomicNum()) + ", expected " + str(wanted)

    outside = [nb for nb in join_atom.GetNeighbors() if nb.GetIdx() not in core_atoms]
    if len(outside) != 1:
        return False, "expected one decoration atom at the join, found " + str(len(outside))

    neighbour = outside[0]
    if neighbour.GetAtomicNum() != 6:
        return False, "decoration atom at the join is element " + str(neighbour.GetAtomicNum()) + ", not carbon"
    if is_acyl_centre(neighbour):
        return False, "decoration atom at the join is a carbonyl or thiocarbonyl centre"
    return True, "pass"


def load_scaffolds(path):
    out = {}
    for row in csv.DictReader(open(path)):
        core, join = core_and_join(row["smiles"])
        out[row["scaffold_id"]] = (core, join, row["construction"])
    return out


SELFTEST = [
    ("Z01_E", "CCOC(=O)c1ccc(O)c(O)c1", True, "ethyl ester, clean"),
    ("Z01_E", "O=C(OC(=O)c1ccccc1)c1ccc(O)c(O)c1", False, "benzoyl, acid anhydride"),
    ("Z01_E", "O=C(OC(=O)c1ccc(Cl)cc1Cl)c1ccc(O)c(O)c1", False, "dichlorobenzoyl, the smoke-run case"),
    ("Z01_E", "O=C(Oc1ccccc1)c1ccc(O)c(O)c1", True, "phenyl ester, clean"),
    ("Z01_A", "CCNC(=O)c1ccc(O)c(O)c1", True, "N-ethyl amide, clean"),
    ("Z01_A", "O=C(NC(=O)c1ccccc1)c1ccc(O)c(O)c1", False, "imide"),
    ("Z01_A", "O=C(NS(=O)(=O)c1ccccc1)c1ccc(O)c(O)c1", False, "N-acylsulfonamide"),
    ("Z01_A", "O=C(NCS(=O)(=O)c1ccccc1)c1ccc(O)c(O)c1", True, "sulfone one atom out, clean"),
    ("Z02_E_beta", "NC(=N)NCC(=O)OC(=O)C[C@H](O)C(=O)O", False, "guanidinoacetyl, the smoke-run case"),
    ("Z02_E_beta", "CCCOC(=O)C[C@H](O)C(=O)O", True, "propyl ester, clean"),
    ("Z08_N", "CC(=O)N[C@@H](CS)C(=O)O", True, "N-acetyl cysteine, clean"),
    ("Z08_N", "O=C(O)[C@H](CS)NC(=O)C(=O)c1ccccc1", False, "alpha-keto amide"),
    ("Z08_N", "O=C(O)[C@H](CS)NC(=O)OCC", False, "carbamate, join neighbour is oxygen"),
    ("Z07_N", "CC(=O)N[C@@H](Cc1cnc[nH]1)C(=O)O", True, "N-acetyl histidine, clean"),
    ("Z07_N", "O=C(O)[C@H](Cc1cnc[nH]1)NC(=O)NCC", False, "urea, join neighbour is nitrogen"),
]


def selftest(scaffolds):
    bad = 0
    for scaffold_id, smiles, expected, label in SELFTEST:
        core, join, construction = scaffolds[scaffold_id]
        product = Chem.MolFromSmiles(smiles)
        if product is None:
            print("FAIL parse", scaffold_id, label)
            bad += 1
            continue
        ok, reason = join_check(product, core, join, construction)
        mark = "ok " if ok == expected else "FAIL"
        if ok != expected:
            bad += 1
        print(mark, scaffold_id.ljust(12), ("pass" if ok else "drop").ljust(5),
              label.ljust(34), reason)
    print()
    print("self-test cases:", len(SELFTEST), " wrong:", bad)
    return bad


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scaffolds", required=True)
    parser.add_argument("--products")
    parser.add_argument("--out")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    scaffolds = load_scaffolds(args.scaffolds)

    if args.selftest:
        sys.exit(1 if selftest(scaffolds) else 0)

    rows = list(csv.DictReader(open(args.products)))
    kept = 0
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) + ["join_filter", "join_reason"])
        writer.writeheader()
        for row in rows:
            core, join, construction = scaffolds[row["scaffold_id"]]
            product = Chem.MolFromSmiles(row["smiles"])
            if product is None:
                ok, reason = False, "product does not parse"
            else:
                ok, reason = join_check(product, core, join, construction)
            row["join_filter"] = "pass" if ok else "drop"
            row["join_reason"] = reason
            kept += 1 if ok else 0
            writer.writerow(row)
    print("products:", len(rows), " passed join filter:", kept, " dropped:", len(rows) - kept)


if __name__ == "__main__":
    main()
