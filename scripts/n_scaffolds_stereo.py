import csv
import hashlib
import sys
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

try:
    from rdkit.Chem.rdEnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
except ImportError:
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

PARENTS = {
    "Z01": ("protocatechuic acid", "OC(=O)c1ccc(O)c(O)c1", ()),
    "Z02": ("L-malic acid", "OC(=O)C(O)CC(=O)O", ("S",)),
    "Z03": ("citric acid", "OC(=O)CC(O)(CC(=O)O)C(=O)O", ()),
    "Z04": ("L-tartaric acid", "OC(=O)C(O)C(O)C(=O)O", ("R", "R")),
    "Z07": ("L-histidine", "NC(Cc1cnc[nH]1)C(=O)O", ("S",)),
    "Z08": ("L-cysteine", "NC(CS)C(=O)O", ("R",)),
}

BINDING_GROUP_SMARTS = {
    "catechol": ["[OX2H]-c:c-[OX2H]"],
    "carboxylate": ["[CX3](=[OX1])[OX2H1]"],
    "imidazole": ["c1c[nH]cn1", "c1cnc[nH]1"],
    "thiol": ["[SX2H]"],
}

ACID_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")
PRIMARY_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2][CX4]")

JOIN_SMARTS = {
    "ester_at_acid": Chem.MolFromSmarts("[#0]-[OX2]-[CX3]=[OX1]"),
    "amide_at_acid": Chem.MolFromSmarts("[#0]-[NX3]-[CX3]=[OX1]"),
    "amide_at_amine": Chem.MolFromSmarts("[#0]-[CX3](=[OX1])-[NX3]"),
}

EXPECTED_KIND = {
    ("ester", "COOH"): "ester_at_acid",
    ("amide", "COOH"): "amide_at_acid",
    ("amide", "NH2"): "amide_at_amine",
}


def cip_codes(mol):
    m = Chem.Mol(mol)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(m)
    return tuple(sorted(a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")))


def undefined_centres(mol):
    m = Chem.Mol(mol)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    centres = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    return [i for i, code in centres if code == "?"]


def build_parent(flat_smiles, expected):
    flat = Chem.MolFromSmiles(flat_smiles)
    if flat is None:
        raise SystemExit("parent SMILES does not parse: " + flat_smiles)
    if not expected:
        Chem.AssignStereochemistry(flat, cleanIt=True, force=True)
        return flat
    options = StereoEnumerationOptions(onlyUnassigned=True, unique=True)
    hits = sorted({Chem.MolToSmiles(iso) for iso in EnumerateStereoisomers(flat, options=options)
                   if cip_codes(iso) == tuple(sorted(expected))})
    if len(hits) != 1:
        raise SystemExit("parent stereo not unique for " + flat_smiles + ": " + repr(hits))
    return Chem.MolFromSmiles(hits[0])


def add_dummy(rwmol, anchor_idx):
    dummy = Chem.Atom(0)
    dummy.SetAtomMapNum(1)
    idx = rwmol.AddAtom(dummy)
    rwmol.AddBond(anchor_idx, idx, Chem.BondType.SINGLE)
    return idx


def make_ester(mol, oh_idx):
    rw = Chem.RWMol(mol)
    o = rw.GetAtomWithIdx(oh_idx)
    o.SetNoImplicit(True)
    o.SetNumExplicitHs(0)
    add_dummy(rw, oh_idx)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def make_amide_at_acid(mol, oh_idx):
    rw = Chem.RWMol(mol)
    a = rw.GetAtomWithIdx(oh_idx)
    a.SetAtomicNum(7)
    a.SetNoImplicit(True)
    a.SetNumExplicitHs(1)
    add_dummy(rw, oh_idx)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def make_amide_at_amine(mol, n_idx):
    rw = Chem.RWMol(mol)
    nitrogen = rw.GetAtomWithIdx(n_idx)
    nitrogen.SetNoImplicit(True)
    nitrogen.SetNumExplicitHs(1)
    carbon = rw.AddAtom(Chem.Atom(6))
    oxygen = rw.AddAtom(Chem.Atom(8))
    rw.AddBond(n_idx, carbon, Chem.BondType.SINGLE)
    rw.AddBond(carbon, oxygen, Chem.BondType.DOUBLE)
    add_dummy(rw, carbon)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def flat_key(mol):
    m = Chem.Mol(mol)
    Chem.RemoveStereochemistry(m)
    for atom in m.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(m)


def emit(mol):
    smiles = Chem.MolToSmiles(mol).replace("[*:1]", "[*:0]")
    if Chem.MolFromSmiles(smiles) is None:
        raise SystemExit("emitted SMILES does not parse: " + smiles)
    return smiles


def candidate_products(head_id):
    name, flat, expected = PARENTS[head_id]
    parent = build_parent(flat, expected)
    if cip_codes(parent) != tuple(sorted(expected)):
        raise SystemExit("parent CIP mismatch for " + head_id)
    products = []
    for match in parent.GetSubstructMatches(ACID_SMARTS):
        products.append(("ester_at_acid", make_ester(parent, match[2])))
        products.append(("amide_at_acid", make_amide_at_acid(parent, match[2])))
    for match in parent.GetSubstructMatches(PRIMARY_AMINE_SMARTS):
        products.append(("amide_at_amine", make_amide_at_amine(parent, match[0])))
    return parent, products


def main(in_path, out_path):
    rows = list(csv.DictReader(open(in_path)))
    cache = {}
    out_rows = []
    problems = []

    for row in rows:
        head = row["head_id"]
        if head not in cache:
            cache[head] = candidate_products(head)
        parent, products = cache[head]

        want = flat_key(Chem.MolFromSmiles(row["smiles"]))
        seen = {}
        for kind, prod in products:
            if flat_key(prod) == want:
                seen[(kind, Chem.MolToSmiles(prod))] = prod
        kinds = {k for k, _ in seen}
        if len(seen) != 1 or len(kinds) != 1:
            problems.append(row["scaffold_id"] + ": " + str(len(seen)) + " distinct constructions " + str(sorted(kinds)))
            continue
        (kind, _), prod = next(iter(seen.items()))

        smiles = emit(prod)
        mol = Chem.MolFromSmiles(smiles)

        n_dummy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 0)
        bg_free = any(mol.HasSubstructMatch(Chem.MolFromSmarts(s))
                      for s in BINDING_GROUP_SMARTS[row["binding_group"]])
        join_ok = mol.HasSubstructMatch(JOIN_SMARTS[kind])
        site = "NH2" if row["join_site"] == "NH2" else "COOH"
        kind_ok = EXPECTED_KIND[(row["join_atom"], site)] == kind
        undef = undefined_centres(mol)
        parent_cip = cip_codes(parent)
        scaffold_cip = cip_codes(mol)
        stereo_ok = len(scaffold_cip) >= len(parent_cip)

        if n_dummy != 1 or not bg_free or not join_ok or not kind_ok or not stereo_ok:
            problems.append(row["scaffold_id"] + ": dummy=" + str(n_dummy) +
                            " binding_free=" + str(bg_free) + " join=" + str(join_ok) +
                            " kind=" + str(kind_ok) + " stereo=" + str(stereo_ok))

        out_rows.append({
            "scaffold_id": row["scaffold_id"],
            "head_id": head,
            "head_name": row["head_name"],
            "join_atom": row["join_atom"],
            "join_site": row["join_site"],
            "binding_group": row["binding_group"],
            "smiles": smiles,
            "construction": kind,
            "parent_cip": "/".join(parent_cip) if parent_cip else "none",
            "scaffold_cip": "/".join(scaffold_cip) if scaffold_cip else "none",
            "undefined_centres_in_scaffold": len(undef),
        })

    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    print("source", in_path)
    print("source sha256:", hashlib.sha256(open(in_path, "rb").read()).hexdigest())
    print("rows in:", len(rows), " rows out:", len(out_rows))
    print("output sha256:", hashlib.sha256(open(out_path, "rb").read()).hexdigest())
    print("rdkit", Chem.rdBase.rdkitVersion)
    print()
    for r in out_rows:
        print(r["scaffold_id"].ljust(12), r["construction"].ljust(15),
              "cip", r["scaffold_cip"].ljust(6), "parent", r["parent_cip"].ljust(6),
              "undef", r["undefined_centres_in_scaffold"], "|", r["smiles"])
    print()
    if problems:
        print("PROBLEMS:")
        for p in problems:
            print(" ", p)
    else:
        print("all", len(out_rows), "rows: one attachment point, binding group free,")
        print("join type as stated, head stereocentres present")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
