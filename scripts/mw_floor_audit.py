import argparse
import csv
import os
import re
import sys

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    sys.exit("needs rdkit: conda install -c conda-forge rdkit")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zbg_triage import ZBG, STRONG, compile_all

BELOW = re.compile(r"MW\s+([0-9.]+)\s+below\s+([0-9.]+)")


def strong_hits(mol, zbgs):
    return [n for n, p, _d in zbgs if n in STRONG and mol.HasSubstructMatch(p)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rejected", default="library/gras_rejected.csv")
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--out", default="results/mw_floor_audit.csv")
    args = ap.parse_args()

    for p in (args.rejected, args.library):
        if not os.path.exists(p):
            sys.exit("missing " + p)

    zbgs = compile_all(ZBG)

    with open(args.rejected, newline="") as f:
        rej = list(csv.DictReader(f))
    print("rejected file: %s" % args.rejected)
    print("headers found: %s" % ", ".join(rej[0].keys()))
    print("rows: %d" % len(rej))
    print()

    kinds = {}
    for r in rej:
        key = BELOW.sub("MW # below #", r["reason"])
        key = re.sub(r"[0-9]+(\.[0-9]+)?", "#", key)
        kinds[key] = kinds.get(key, 0) + 1
    print("rejection reasons, numbers masked:")
    for k, n in sorted(kinds.items(), key=lambda kv: -kv[1]):
        print("  %4d  %s" % (n, k))
    print()

    floor_alone = []
    floor_with_other = []
    for r in rej:
        m = BELOW.search(r["reason"])
        if not m:
            continue
        rest = BELOW.sub("", r["reason"]).strip(" ;")
        (floor_with_other if rest else floor_alone).append((r, float(m.group(1)), float(m.group(2))))

    floors = sorted({fl for _, _, fl in floor_alone + floor_with_other})
    print("rejected for MW below the floor: %d (%d on that reason alone, %d with another reason)"
          % (len(floor_alone) + len(floor_with_other), len(floor_alone), len(floor_with_other)))
    print("floor value(s) in the reason text: %s" % ", ".join("%g" % x for x in floors))
    print()

    out_rows = []
    unparsed = 0
    for r, mw, fl in floor_alone + floor_with_other:
        smi = (r.get("smiles") or "").strip()
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            unparsed += 1
            hits = []
        else:
            hits = strong_hits(mol, zbgs)
        out_rows.append({"name": r["name"], "cas": r["cas"], "mw": mw, "smiles": smi,
                         "chelating_motifs": ";".join(hits)})
    chel = [o for o in out_rows if o["chelating_motifs"]]
    print("of those, SMILES missing or unparseable: %d" % unparsed)
    print("of those, carrying at least one starred chelating motif (zbg_triage.STRONG): %d" % len(chel))
    by_motif = {}
    for o in chel:
        for m in o["chelating_motifs"].split(";"):
            by_motif[m] = by_motif.get(m, 0) + 1
    for m, n in sorted(by_motif.items(), key=lambda kv: -kv[1]):
        print("    %-34s %d" % (m, n))
    print()
    print("%-44s %7s  %s" % ("name", "MW", "motifs"))
    for o in sorted(chel, key=lambda o: o["name"].lower()):
        print("%-44s %7.1f  %s" % (o["name"][:44], o["mw"], o["chelating_motifs"]))
    print()

    with open(args.library, newline="") as f:
        lib = list(csv.DictReader(f))
    kept_chel = 0
    kept_n = 0
    for r in lib:
        mol = Chem.MolFromSmiles((r.get("smiles") or "").strip())
        if mol is None:
            continue
        kept_n += 1
        if strong_hits(mol, zbgs):
            kept_chel += 1
    print("same SMARTS test on the committed library (no blocking-group logic): %d of %d parsed entries carry a starred motif" % (kept_chel, kept_n))
    print("the floor removed %d compounds with a starred motif; the committed library holds %d" % (len(chel), kept_chel))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["name", "cas", "mw", "smiles", "chelating_motifs"])
        w.writeheader()
        w.writerows(sorted(out_rows, key=lambda o: (o["chelating_motifs"] == "", o["name"].lower())))
    print("wrote %s (%d rows)" % (args.out, len(out_rows)))


if __name__ == "__main__":
    main()
