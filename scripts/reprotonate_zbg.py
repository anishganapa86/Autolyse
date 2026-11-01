#!/usr/bin/env python3
import argparse
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

RULES = [
    ("hydroxamate", "[CX3](=[OX1])[NX3][OX2;H1]", 3),
    ("mercaptoamide", "[CX3](=[OX1])[NX3][CX4][SX2;H1]", 4),
    ("thiol", "[SX2;H1][#6]", 0),
    ("carboxylate", "[CX3](=[OX1])[OX2;H1]", 2),
    ("catechol", "[OX2;H1][c]:[c][OX2;H1]", 0),
]

COMPILED = [(name, Chem.MolFromSmarts(sma), idx) for name, sma, idx in RULES]

SUSPECT = [
    ("capped hydroxamate (scaffold on the N-O oxygen)",
     "[CX3](=[OX1])[NX3][OX2;H0]"),
    ("thioether, not thiol", "[#6][SX2;H0][#6]"),
    ("sulfenate ester", "[#16]-[#8]"),
    ("peroxide", "[#8;X2]-[#8;X2]"),
]

SUSPECT_C = [(n, Chem.MolFromSmarts(s)) for n, s in SUSPECT]


def check_patterns():
    bad = [n for n, p, _ in COMPILED if p is None]
    bad += [n for n, p in SUSPECT_C if p is None]
    if bad:
        sys.exit(f"bad SMARTS: {', '.join(bad)}")


def audit(mol):
    found = []
    for name, patt in SUSPECT_C:
        hits = len(mol.GetSubstructMatches(patt))
        if hits:
            found.append(f"{name} x{hits}")
    return found


def deprotonate(mol):
    rw = Chem.RWMol(mol)
    hit = None
    for name, patt, idx in COMPILED:
        matches = rw.GetSubstructMatches(patt)
        if not matches:
            continue
        target = matches[0][idx]
        atom = rw.GetAtomWithIdx(target)
        if atom.GetTotalNumHs() == 0:
            continue
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(max(0, atom.GetTotalNumHs() - 1))
        atom.SetFormalCharge(-1)
        hit = name
        break
    if hit is None:
        return None, None
    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:
        return None, None
    return out, hit


def embed(mol, seed):
    mh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mh, params) != 0:
        return None
    try:
        AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
    except Exception:
        pass
    return mh


def load(path):
    p = Path(path)
    if p.suffix.lower() == ".sdf":
        supp = Chem.SDMolSupplier(str(p), removeHs=False)
        return [(m.GetProp("_Name") if m.HasProp("_Name") else f"mol{i}", m)
                for i, m in enumerate(supp) if m is not None]
    out = []
    for i, line in enumerate(p.read_text().splitlines()):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        smi = parts[0]
        name = parts[1].strip() if len(parts) > 1 else f"mol{i}"
        m = Chem.MolFromSmiles(smi)
        if m is None:
            print(f"skip unparseable: {name}", file=sys.stderr)
            continue
        out.append((name, m))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--states", default="both",
                    choices=["neutral", "anion", "both"])
    ap.add_argument("--seed", type=int, default=0xf00d)
    args = ap.parse_args()

    check_patterns()
    mols = load(args.input)
    if not mols:
        sys.exit("no molecules read")

    writer = Chem.SDWriter(args.output)
    written = 0
    no_zbg = []
    embed_fail = []
    tally = {}
    flagged = []

    for name, mol in mols:
        mol = Chem.RemoveHs(mol)
        problems = audit(mol)
        if problems:
            flagged.append((name, problems))
        variants = []
        if args.states in ("neutral", "both"):
            variants.append((f"{name}__neutral", mol, "none"))
        if args.states in ("anion", "both"):
            anion, hit = deprotonate(mol)
            if anion is None:
                no_zbg.append(name)
            else:
                variants.append((f"{name}__anion", anion, hit))

        for vname, vmol, hit in variants:
            mh = embed(vmol, args.seed)
            if mh is None:
                embed_fail.append(vname)
                continue
            mh.SetProp("_Name", vname)
            mh.SetProp("parent", name)
            mh.SetProp("zbg", hit)
            mh.SetProp("formal_charge", str(Chem.GetFormalCharge(mh)))
            writer.write(mh)
            written += 1
            tally[hit] = tally.get(hit, 0) + 1

    writer.close()

    print(f"read {len(mols)} molecules")
    if flagged:
        print(f"\nCHEMISTRY FLAGS ({len(flagged)} molecules):")
        for name, problems in flagged:
            print(f"  {name}: {'; '.join(problems)}")
        print()
    print(f"wrote {written} structures to {args.output}")
    for k in sorted(tally):
        print(f"  {k}: {tally[k]}")
    if no_zbg:
        print(f"no deprotonatable ZBG ({len(no_zbg)}): {', '.join(no_zbg[:12])}"
              + (" ..." if len(no_zbg) > 12 else ""))
    if embed_fail:
        print(f"embed failed ({len(embed_fail)}): {', '.join(embed_fail[:12])}"
              + (" ..." if len(embed_fail) > 12 else ""))


if __name__ == "__main__":
    main()
