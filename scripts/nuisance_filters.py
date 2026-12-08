import argparse
import csv
import os
import sys
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

SCREEN = ["results/library_safe.sdf", "library/gallate_neutral.csv"]
CENSUS = ["library/library_all.csv"]
OUT = "results/nuisance_filters.csv"
LOGP_CUT = 3.0
FOCUS = ["gallic", "gallate", "salicylhydroxamic", "kojic", "maltol", "murnac",
         "edta", "vanillin", "eugenol", "gal_c", "tartaric", "captopril",
         "glucosamine", "baicalein"]

ap = argparse.ArgumentParser()
ap.add_argument("paths", nargs="*")
ap.add_argument("--out", default=OUT)
ap.add_argument("--label", default="screen")
ap.add_argument("--no-census", action="store_true")
args = ap.parse_args()
if args.paths:
    SCREEN = args.paths
OUT = args.out
LABEL = args.label
if args.no_census:
    CENSUS = []

p = FilterCatalogParams()
for c in ("PAINS_A", "PAINS_B", "PAINS_C", "BRENK", "NIH"):
    p.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, c))
cat = FilterCatalog(p)


def records(path):
    if path.lower().endswith(".sdf"):
        for m in Chem.SDMolSupplier(path):
            if m is not None:
                yield (m.GetProp("_Name") if m.HasProp("_Name") else ""), m
        return
    with open(path) as fh:
        for r in csv.DictReader(fh):
            n = (r.get("name") or r.get("compound") or r.get("Name") or "").strip()
            s = (r.get("smiles") or r.get("SMILES") or "").strip()
            if n and s:
                yield n, Chem.MolFromSmiles(s)


def build(paths, label):
    rows, seen, tally = [], set(), Counter()
    for path in paths:
        if not os.path.exists(path):
            print("skip (missing): %s" % path)
            continue
        for name, m in records(path):
            key = name.strip().lower()
            if not key or key in seen or m is None:
                continue
            seen.add(key)
            hit = sorted({h.GetDescription() for h in cat.GetMatches(m)})
            tally.update(hit)
            mw, lp = Descriptors.MolWt(m), Crippen.MolLogP(m)
            hbd, hba = Descriptors.NumHDonors(m), Descriptors.NumHAcceptors(m)
            rows.append({"set": label, "name": name, "MW": round(mw, 1),
                         "cLogP": round(lp, 2), "HBD": hbd, "HBA": hba,
                         "TPSA": round(Descriptors.TPSA(m), 1),
                         "RotB": Descriptors.NumRotatableBonds(m),
                         "LipViol": sum([mw > 500, lp > 5, hbd > 5, hba > 10]),
                         "nAlert": len(hit),
                         "logP_flag": int(lp > LOGP_CUT),
                         "alerts": "; ".join(hit) or "-"})
    return rows, tally


screen, t_screen = build(SCREEN, LABEL)
census, t_census = build(CENSUS, "library")
if not screen and not census:
    raise SystemExit("no molecules read")

allrows = census + screen
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["set", "name", "MW", "cLogP", "HBD", "HBA",
                                       "TPSA", "RotB", "LipViol", "nAlert",
                                       "logP_flag", "alerts"])
    w.writeheader()
    w.writerows(allrows)

HDR = "%-26s %7s %7s %4s %4s %6s %5s %4s %6s %6s  %s"
FMT = "%-26s %7.1f %7.2f %4d %4d %6.1f %5d %4d %6d %6s  %s"
focus = [r for r in screen if any(k in r["name"].lower() for k in FOCUS)]
if focus:
    print(HDR % ("name", "MW", "cLogP", "HBD", "HBA", "TPSA", "RotB", "Lip",
                 "nAlert", "logP>3", "alerts"))
    for r in sorted(focus, key=lambda x: x["name"].lower()):
        print(FMT % (r["name"][:26], r["MW"], r["cLogP"], r["HBD"], r["HBA"],
                     r["TPSA"], r["RotB"], r["LipViol"], r["nAlert"],
                     "yes" if r["logP_flag"] else "-", r["alerts"]))
    print("")


def census_block(label, rows):
    if not rows:
        return
    n = len(rows)
    struct = sum(1 for r in rows if r["nAlert"])
    lp = sum(1 for r in rows if r["logP_flag"])
    union = sum(1 for r in rows if r["nAlert"] or r["logP_flag"])
    both = sum(1 for r in rows if r["nAlert"] and r["logP_flag"])
    lip = sum(1 for r in rows if r["LipViol"])
    print("--- %s, n=%d ---" % (label, n))
    print("  PAINS/Brenk/NIH flagged       %5d  %5.1f%%" % (struct, 100.0 * struct / n))
    print("  cLogP > %.0f (aggregation)     %5d  %5.1f%%"
          % (LOGP_CUT, lp, 100.0 * lp / n))
    print("  both                          %5d  %5.1f%%" % (both, 100.0 * both / n))
    print("  EITHER (combined flagged)     %5d  %5.1f%%" % (union, 100.0 * union / n))
    print("  clean on both                 %5d  %5.1f%%"
          % (n - union, 100.0 * (n - union) / n))
    print("  Lipinski violations > 0       %5d  %5.1f%%" % (lip, 100.0 * lip / n))
    print("")


census_block("full food-additive library", census)
census_block("%s" % LABEL, screen)

if census and screen:
    nc, ns = len(census), len(screen)
    print("--- alert enrichment, screening set vs full library ---")
    print("%-34s %7s %7s %8s" % ("alert", "lib %", "screen %", "fold"))
    keys = sorted(set(t_screen) | set(t_census),
                  key=lambda a: -(t_screen.get(a, 0) / ns))
    for a in keys:
        fl = 100.0 * t_census.get(a, 0) / nc
        fs = 100.0 * t_screen.get(a, 0) / ns
        if fs == 0:
            continue
        fold = (fs / fl) if fl else float("inf")
        print("%-34s %6.2f%% %6.1f%% %8s"
              % (a[:34], fl, fs, "inf" if fl == 0 else "%.1fx" % fold))
    print("")
    lc = 100.0 * sum(1 for r in census if r["logP_flag"]) / nc
    ls = 100.0 * sum(1 for r in screen if r["logP_flag"]) / ns
    print("%-34s %6.2f%% %6.1f%% %8s"
          % ("cLogP > %.0f" % LOGP_CUT, lc, ls,
             "inf" if lc == 0 else "%.1fx" % (ls / lc)))
    print("")

print("cLogP > %.0f is the Aggregator Advisor's coarse screen, not the real thing:" % LOGP_CUT)
print("that tool scores similarity to Shoichet's measured-aggregator set and needs")
print("the database. Report this as a proxy and say so.")
print("")
print("wrote %s  (%d rows: %d library, %d screening set)"
      % (OUT, len(allrows), len(census), len(screen)))
