import argparse
import csv
import hashlib
import os
import re
import sys
import time

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    sys.exit("needs rdkit: conda install -c conda-forge rdkit")

FIELDS = [
    ("Formula", [r"^formula$"]),
    ("MW (g/mol)", [r"^mw$", r"molecular weight"]),
    ("TPSA (A^2)", [r"^tpsa"]),
    ("Consensus Log P", [r"consensus log\s*p"]),
    ("iLOGP", [r"^ilogp"]),
    ("ESOL Log S", [r"esol log s"]),
    ("ESOL class", [r"esol class"]),
    ("H-bond donors", [r"h-bond donors", r"hbd"]),
    ("H-bond acceptors", [r"h-bond acceptors", r"hba"]),
    ("Rotatable bonds", [r"rotatable bonds"]),
    ("GI absorption", [r"gi absorption"]),
    ("BBB permeant", [r"bbb permeant"]),
    ("Pgp substrate", [r"pgp substrate"]),
    ("CYP1A2 inhibitor", [r"cyp1a2"]),
    ("CYP2C19 inhibitor", [r"cyp2c19"]),
    ("CYP2C9 inhibitor", [r"cyp2c9"]),
    ("CYP2D6 inhibitor", [r"cyp2d6"]),
    ("CYP3A4 inhibitor", [r"cyp3a4"]),
    ("Lipinski violations", [r"lipinski"]),
    ("Veber violations", [r"veber"]),
    ("Bioavailability score", [r"bioavailability score"]),
    ("PAINS alerts", [r"pains"]),
    ("Brenk alerts", [r"brenk"]),
    ("Synthetic accessibility", [r"synthetic accessibility"]),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def read_input(path):
    out = []
    for raw in open(path):
        raw = raw.strip()
        if not raw:
            continue
        parts = raw.split(None, 1)
        smi = parts[0]
        name = parts[1].strip() if len(parts) > 1 else smi
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            sys.exit("input SMILES does not parse: " + smi)
        out.append({"name": name, "smiles": smi, "canon": Chem.MolToSmiles(mol)})
    if not out:
        sys.exit("no compounds in " + path)
    return out


def pick_columns(headers):
    chosen = {}
    for label, pats in FIELDS:
        for h in headers:
            low = h.strip().lower()
            if any(re.search(p, low) for p in pats):
                chosen[label] = h
                break
    return chosen


def md_table(names, rows_by_label, labels):
    lines = ["| property | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for label in labels:
        lines.append("| %s | " % label + " | ".join(rows_by_label[label]) + " |")
    return "\n".join(lines)


def standin(compounds):
    names = [c["name"] for c in compounds]
    rows = {k: [] for k in ["MW (g/mol)", "Crippen cLogP", "TPSA (A^2)", "H-bond donors", "H-bond acceptors", "Rotatable bonds", "Lipinski violations"]}
    for c in compounds:
        m = Chem.MolFromSmiles(c["smiles"])
        mw = Descriptors.MolWt(m)
        lp = Crippen.MolLogP(m)
        hbd = Lipinski.NumHDonors(m)
        hba = Lipinski.NumHAcceptors(m)
        viol = int(mw > 500) + int(lp > 5) + int(hbd > 5) + int(hba > 10)
        rows["MW (g/mol)"].append("%.2f" % mw)
        rows["Crippen cLogP"].append("%.2f" % lp)
        rows["TPSA (A^2)"].append("%.1f" % rdMolDescriptors.CalcTPSA(m))
        rows["H-bond donors"].append(str(hbd))
        rows["H-bond acceptors"].append(str(hba))
        rows["Rotatable bonds"].append(str(rdMolDescriptors.CalcNumRotatableBonds(m)))
        rows["Lipinski violations"].append(str(viol))
    return md_table(names, rows, list(rows.keys()))


def main():
    ap = argparse.ArgumentParser(description="Parse a SwissADME CSV download for the four purchase compounds.")
    ap.add_argument("csv", nargs="?", help="SwissADME CSV (the 'Download CSV' file)")
    ap.add_argument("--input", default="results/swissadme/input_smiles.txt")
    ap.add_argument("--out", default="docs/swissadme_four_compounds.md")
    ap.add_argument("--standin", action="store_true",
                    help="print RDKit descriptors for the input compounds, labelled as RDKit and not SwissADME, and exit")
    args = ap.parse_args()

    if not os.path.exists(args.input):
        sys.exit("missing " + args.input)
    compounds = read_input(args.input)
    print("input: %s, %d compounds" % (args.input, len(compounds)))
    for c in compounds:
        print("  %-26s %s" % (c["name"], c["smiles"]))
    print()

    if args.standin:
        print("RDKit descriptors, NOT SwissADME. Crippen cLogP and the Lipinski count here are RDKit's own and differ from SwissADME's consensus values.")
        print(standin(compounds))
        return

    if not args.csv:
        sys.exit("give the SwissADME CSV path, or use --standin")
    if not os.path.exists(args.csv):
        sys.exit("missing " + args.csv)

    with open(args.csv, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
        headers = list(rows[0].keys()) if rows else []
    print("SwissADME file: %s" % args.csv)
    print("rows: %d, columns: %d" % (len(rows), len(headers)))
    print("headers found, before any filtering:")
    for i, h in enumerate(headers):
        print("  %3d  %s" % (i, h))
    print()
    if not rows:
        sys.exit("the file has no data rows")

    mol_col = next((h for h in headers if h.strip().lower() == "molecule"), None)
    smi_col = next((h for h in headers if "smiles" in h.lower()), None)
    print("name column: %s; SMILES column: %s" % (mol_col, smi_col))

    by_name = {}
    by_canon = {}
    for r in rows:
        if mol_col:
            by_name[r[mol_col].strip().lower()] = r
        if smi_col:
            m = Chem.MolFromSmiles(r[smi_col].strip())
            if m is not None:
                by_canon[Chem.MolToSmiles(m)] = r

    matched = []
    for c in compounds:
        r = by_name.get(c["name"].lower())
        how = "name"
        if r is None:
            r = by_canon.get(c["canon"])
            how = "SMILES"
        if r is None:
            print("  NOT MATCHED: %s" % c["name"])
        else:
            print("  matched %-26s by %s" % (c["name"], how))
        matched.append((c, r))
    missing = [c["name"] for c, r in matched if r is None]
    if missing:
        sys.exit("unmatched compounds: %s. Nothing written." % ", ".join(missing))
    print()

    chosen = pick_columns(headers)
    print("columns used:")
    for label, _p in FIELDS:
        print("  %-26s <- %s" % (label, chosen.get(label, "NOT FOUND")))
    unused = [label for label, _p in FIELDS if label not in chosen]
    print()

    names = [c["name"] for c, _r in matched]
    table_rows = {}
    labels = [label for label, _p in FIELDS if label in chosen]
    for label in labels:
        table_rows[label] = [(r[chosen[label]].strip() or "n/a") for _c, r in matched]
    table = md_table(names, table_rows, labels)
    print(table)
    print()

    lines = [
        "# SwissADME predictions for four purchase compounds",
        "",
        "Parsed %s from `%s` (sha256 %s)." % (time.strftime("%Y-%m-%d", time.gmtime()), os.path.basename(args.csv), sha256(args.csv)[:16]),
        "Input SMILES are in `%s`; the tartaric acid entry is the (2R,3R) form, L-(+)." % args.input,
        "",
        table,
        "",
        "These are model predictions from the SwissADME web tool for the neutral forms. They say nothing about activity against AmiE.",
    ]
    if unused:
        lines += ["", "Columns not found in the download, so not shown: %s." % ", ".join(unused)]
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
