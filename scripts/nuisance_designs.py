import argparse
import csv
import os
import sys
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

CATALOGS = ("PAINS_A", "PAINS_B", "PAINS_C", "BRENK", "NIH")
LOGP_CUT = 3.0
ZBG_ALERTS = {"hydroxamate_warhead", "hydroxamic_acid", "Oxygen-nitrogen_single_bond", "thiol_2",
              "catechol", "catechol_A(92)"}
FIELDS = ["source", "role", "name", "MW", "cLogP", "HBD", "HBA", "TPSA", "RotB", "LipViol",
          "nAlert", "nAlert_non_zbg", "logP_flag", "alerts", "canonical_smiles"]


def build_catalog():
    params = FilterCatalogParams()
    for name in CATALOGS:
        params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog(params)


def records(path):
    if path.lower().endswith(".sdf"):
        for mol in Chem.SDMolSupplier(path):
            if mol is not None:
                yield (mol.GetProp("_Name") if mol.HasProp("_Name") else ""), mol
        return
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            name = (row.get("name") or row.get("compound") or row.get("Name") or "").strip()
            smiles = (row.get("smiles") or row.get("SMILES") or "").strip()
            if name and smiles:
                yield name, Chem.MolFromSmiles(smiles)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="*", default=["library/designs_r4.csv"])
    ap.add_argument("--out", default="results/nuisance_filters_designs_zbg_split.csv")
    ap.add_argument("--control-prefix", default="ctrl_")
    args = ap.parse_args()

    catalog = build_catalog()
    rows, seen_names, seen_struct = [], set(), {}
    read_total = 0
    unparsed = 0
    for path in args.inputs:
        if not os.path.exists(path):
            print("missing input, skipped: %s" % path)
            continue
        count = 0
        for name, mol in records(path):
            count += 1
            read_total += 1
            if mol is None:
                unparsed += 1
                continue
            key = name.strip().lower()
            if not key or key in seen_names:
                continue
            seen_names.add(key)
            smiles = Chem.MolToSmiles(mol)
            seen_struct.setdefault(smiles, []).append(name)
            hits = sorted({h.GetDescription() for h in catalog.GetMatches(mol)})
            mw, logp = Descriptors.MolWt(mol), Crippen.MolLogP(mol)
            hbd, hba = Descriptors.NumHDonors(mol), Descriptors.NumHAcceptors(mol)
            rows.append({
                "source": os.path.basename(path),
                "role": "control" if name.startswith(args.control_prefix) else "design",
                "name": name, "MW": round(mw, 1), "cLogP": round(logp, 2), "HBD": hbd, "HBA": hba,
                "TPSA": round(Descriptors.TPSA(mol), 1), "RotB": Descriptors.NumRotatableBonds(mol),
                "LipViol": sum([mw > 500, logp > 5, hbd > 5, hba > 10]),
                "nAlert": len(hits), "nAlert_non_zbg": len([h for h in hits if h not in ZBG_ALERTS]),
                "logP_flag": int(logp > LOGP_CUT),
                "alerts": "; ".join(hits) or "-", "canonical_smiles": smiles})
        print("read %-34s %d records" % (path, count))
    if not rows:
        sys.exit("no molecules read")

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    print("")
    print("denominators, printed before any filtering")
    print("  records read:                %d (unparsed SMILES: %d)" % (read_total, unparsed))
    print("  distinct names:              %d" % len(rows))
    print("  distinct canonical SMILES:   %d" % len(seen_struct))
    print("  controls (prefix %s):        %d" % (args.control_prefix, sum(1 for r in rows if r["role"] == "control")))
    print("  designs:                     %d" % sum(1 for r in rows if r["role"] == "design"))
    dup = {s: n for s, n in seen_struct.items() if len(n) > 1}
    if dup:
        print("  names sharing one structure: %d groups" % len(dup))
        for s, names in list(dup.items())[:10]:
            print("    %s  <- %s" % (s, ", ".join(names)))
    print("  the '118 designs' in other documents are 109 protonation-state rows of 55 base designs plus 9 round-6 designs;")
    print("  this table is per distinct design name, not per protonation state")
    print("")

    for label, subset in (("all", rows),
                          ("designs only", [r for r in rows if r["role"] == "design"]),
                          ("controls only", [r for r in rows if r["role"] == "control"])):
        n = len(subset)
        if not n:
            continue
        struct = sum(1 for r in subset if r["nAlert"])
        lp = sum(1 for r in subset if r["logP_flag"])
        union = sum(1 for r in subset if r["nAlert"] or r["logP_flag"])
        lip = sum(1 for r in subset if r["LipViol"])
        print("--- %s, n=%d ---" % (label, n))
        print("  PAINS/Brenk/NIH flagged       %4d  %5.1f%%" % (struct, 100.0 * struct / n))
        non_zbg = sum(1 for r in subset if r["nAlert_non_zbg"])
        print("  flagged beyond the zinc-binding group itself %4d  %5.1f%%" % (non_zbg, 100.0 * non_zbg / n))
        print("  cLogP > %.0f                   %4d  %5.1f%%" % (LOGP_CUT, lp, 100.0 * lp / n))
        print("  either                        %4d  %5.1f%%" % (union, 100.0 * union / n))
        print("  clean on both                 %4d  %5.1f%%" % (n - union, 100.0 * (n - union) / n))
        print("  Lipinski violations > 0       %4d  %5.1f%%" % (lip, 100.0 * lip / n))
        print("")

    tally = Counter()
    for r in rows:
        if r["alerts"] != "-":
            tally.update(r["alerts"].split("; "))
    print("zinc-binding-group alerts set aside in the non-ZBG count: %s" % ", ".join(sorted(ZBG_ALERTS)))
    print("alerts by number of designs carrying them")
    for alert, count in tally.most_common():
        print("  %-40s %3d" % (alert[:40], count))
    print("")
    print("wrote %s (%d rows)" % (args.out, len(rows)))
    print("round-6 designs are not in library/designs_r4.csv; pass the round-6 SMILES CSV or SDF as a further input once results/designs_r6.sdf is on this machine")


if __name__ == "__main__":
    main()
