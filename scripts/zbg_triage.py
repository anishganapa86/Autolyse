import argparse
import csv
import os
import sys

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    sys.exit("needs rdkit: conda install -c conda-forge rdkit")

ZBG = [
    ("hydroxypyranone ring", "[OX2H1][#6]1=,:[#6][#8][#6]=,:[#6][#6]1=[OX1]", "O,O bidentate"),
    ("catechol", "c([OX2H1])c([OX2H1])", "O,O bidentate"),
    ("galloyl / pyrogallol", "c([OX2H1])c([OX2H1])c([OX2H1])", "O,O bidentate"),
    ("salicylate", "[OX2H1]c1ccccc1[CX3](=[OX1])[OX2H1,OX1-]", "O,O bidentate"),
    ("salicylaldehyde", "[OX2H1]c1ccccc1[CX3H1]=[OX1]", "O,O bidentate"),
    ("hydroxamate", "[CX3](=[OX1])[NX3][OX2H1]", "O,O bidentate"),
    ("thiol", "[SX2H1]", "S monodentate"),
    ("thioether", "[#6][SX2][#6]", "S weak"),
    ("alpha-hydroxy acid", "[OX2H1][CX4][CX3](=[OX1])[OX2H1,OX1-]", "O,O bidentate"),
    ("beta-diketone / enol", "[#6][CX3](=[OX1])[CX4H2][CX3](=[OX1])[#6]", "O,O bidentate"),
    ("picolinic acid", "n1ccccc1[CX3](=[OX1])[OX2H1,OX1-]", "N,O bidentate"),
    ("hydroxypyridinone", "[OX2H1][#6]1=,:[#6][#7][#6]=,:[#6][#6]1=[OX1]", "O,O bidentate"),
    ("tropolone", "[OX2H1]c1cccccc1=O", "O,O bidentate"),
    ("ene-diol (reductone/ascorbate)", "[OX2H][CX3]=[CX3][OX2H]", "O,O bidentate"),
    ("carboxylate (mono)", "[CX3](=[OX1])[OX2H1,OX1-]", "O monodentate"),
    ("1,2-aminoalcohol", "[NX3;H2,H1][CX4][CX4][OX2H1]", "N,O bidentate"),
]

BLOCKERS = [
    ("phenol ester", "c[OX2][CX3]=[OX1]"),
    ("phenol ether", "c[OX2][CX4]"),
    ("acetal", "[CX4]([OX2][#6])([OX2][#6])"),
    ("carboxylic ester", "[CX3](=[OX1])[OX2][CX4]"),
]

STRONG = {"hydroxypyranone ring", "catechol",
          "galloyl / pyrogallol", "salicylate", "salicylaldehyde", "hydroxamate",
          "thiol", "alpha-hydroxy acid", "beta-diketone / enol", "picolinic acid",
          "hydroxypyridinone", "tropolone", "ene-diol (reductone/ascorbate)"}


def compile_all(pairs):
    out = []
    for item in pairs:
        name, smarts = item[0], item[1]
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            print("WARNING: bad SMARTS for %s, skipped" % name)
            continue
        out.append((name, patt) + tuple(item[2:]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--smiles-col", default="smiles")
    ap.add_argument("--name-col", default="compound")
    ap.add_argument("--out", default="results/zbg_census.csv")
    ap.add_argument("--list", default="",
                    help="print every compound matching this ZBG name")
    args = ap.parse_args()

    if not os.path.exists(args.library):
        sys.exit("missing " + args.library)
    zbgs = compile_all(ZBG)
    blockers = compile_all(BLOCKERS)

    rows = list(csv.DictReader(open(args.library)))
    if not rows:
        sys.exit(args.library + " is empty")
    if args.smiles_col not in rows[0]:
        sys.exit("no '%s' column; headers: %s" % (args.smiles_col, ", ".join(rows[0])))

    counts = {}
    strong_free = []
    bad = 0
    out_rows = []
    for r in rows:
        smi = (r.get(args.smiles_col) or "").strip()
        name = (r.get(args.name_col) or "").strip()
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            bad += 1
            continue
        hits = []
        hit_atoms = {}
        for n, p, _d in zbgs:
            ms = mol.GetSubstructMatches(p)
            if ms:
                hits.append(n)
                hit_atoms[n] = set(a for m in ms for a in m
                                   if mol.GetAtomWithIdx(a).GetAtomicNum() != 6)
        strong_hits = [h for h in hits if h in STRONG]
        strong_atoms = set()
        for h in strong_hits:
            strong_atoms |= hit_atoms[h]
        blocks = []
        for n, p in blockers:
            for m in mol.GetSubstructMatches(p):
                if strong_atoms & set(m):
                    blocks.append(n)
                    break
        for h in hits:
            counts[h] = counts.get(h, 0) + 1
        out_rows.append({"compound": name, "smiles": smi,
                         "zbg": ";".join(hits), "strong_zbg": ";".join(strong_hits),
                         "blocking_groups": ";".join(blocks),
                         "n_strong": len(strong_hits),
                         "mw": r.get("mw", ""), "used_for": r.get("used_for", "")})
        if strong_hits:
            strong_free.append((name, strong_hits, blocks))

    print("library: %d rows, %d unparsable SMILES" % (len(rows), bad))
    print()
    print("%-32s %6s  %s" % ("zinc-binding motif", "count", "coordination"))
    for n, p, d in zbgs:
        c = counts.get(n, 0)
        mark = " *" if n in STRONG else "  "
        print("%-32s %6d%s %s" % (n, c, mark, d))
    print()
    print("* = chelating motif of the kind used in metalloenzyme inhibitor design")
    print()
    print("compounds carrying at least one starred motif: %d of %d (%.1f%%)"
          % (len(strong_free), len(out_rows),
             100.0 * len(strong_free) / len(out_rows) if out_rows else 0))
    unblocked = [t for t in strong_free if not t[2]]
    if len(unblocked) != len(strong_free):
        print("  of those, %d have no blocking group on the chelating motif itself" % len(unblocked))
    print()

    if args.list:
        want = args.list.lower()
        print("compounds matching '%s' (by motif or compound name):" % args.list)
        shown = 0
        for name, hits, blocks in strong_free:
            if any(want in h.lower() for h in hits) or want in name.lower():
                print("  %-46s %s%s" % (name[:46], ";".join(hits),
                                        "   BLOCKED: " + ";".join(blocks) if blocks else ""))
                shown += 1
        if not shown:
            print("  none")
        print()

    d = os.path.dirname(args.out)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, lineterminator="\n",
                           fieldnames=["compound", "smiles", "zbg", "strong_zbg",
                                       "blocking_groups", "n_strong", "mw", "used_for"])
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    print("wrote %s" % args.out)
    print()
    print("a blocking group does not always disable the motif it sits on; this flags")
    print("candidates to inspect, it does not prove the chelator is unavailable.")


if __name__ == "__main__":
    main()
