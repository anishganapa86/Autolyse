import argparse
import csv
import os
import re
import subprocess
import sys
from collections import Counter, OrderedDict

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

MAP = "library/ligand_map.csv"
SDF = "library/ligands_3d.sdf"
OUT_SDF = "library/ligands_neutral_3d.sdf"
MANIFEST = "library/screen_state_manifest.csv"
NEW_CSV = "library/screen_neutral_new.csv"
NEW_SDF = "library/screen_neutral_new_3d.sdf"
NEW_STATE = 9

UNC = rdMolStandardize.Uncharger(canonicalOrder=True)
BALANCED = [
    Chem.MolFromSmarts("[N+](=O)[O-]"),
    Chem.MolFromSmarts("[#7+][O-]"),
    Chem.MolFromSmarts("[N-]=[N+]=[N]"),
]


def read_records(path):
    out = OrderedDict()
    block = []
    for line in open(path):
        block.append(line)
        if line.startswith("$$$$"):
            title = block[0].strip()
            if title in out:
                raise SystemExit("duplicate title in %s: %s" % (path, title))
            out[title] = "".join(block)
            block = []
    if any(l.strip() for l in block):
        raise SystemExit("%s ends with an unterminated record" % path)
    return out


def idx_of(title):
    m = re.match(r"^(\d{4})_", title)
    if not m:
        raise SystemExit("cannot read a library index from %r" % title)
    return m.group(1)


def sanitize(name):
    return re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_")


def classify(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"kind": "unparseable", "neutral": None, "same": False}
    un = UNC.uncharge(mol)
    neutral = Chem.MolToSmiles(un)
    net = sum(a.GetFormalCharge() for a in un.GetAtoms())
    balanced = set()
    for patt in BALANCED:
        for match in un.GetSubstructMatches(patt):
            balanced.update(match)
    residual = [a.GetIdx() for a in un.GetAtoms()
                if a.GetFormalCharge() != 0 and a.GetIdx() not in balanced]
    kind = "permanent_charge" if (net != 0 or residual) else "neutral"
    return {"kind": kind, "neutral": neutral, "same": Chem.MolToSmiles(mol) == neutral}


def decide(rows):
    scored = []
    for r in rows:
        c = classify(r["smiles"])
        if c["kind"] != "unparseable":
            scored.append((int(r["state"]), r, c))
    if not scored:
        return {"source": "excluded", "row": rows[0], "smiles": rows[0]["smiles"],
                "reason": "no parseable state"}
    for st, r, c in scored:
        if c["kind"] == "neutral" and c["same"]:
            return {"source": "reused", "row": r, "smiles": r["smiles"], "reason": ""}
    st, r, c = min(scored, key=lambda t: (abs(int(t[1]["charge"])), t[0]))
    if c["kind"] == "neutral":
        return {"source": "neutralised", "row": r, "smiles": c["neutral"],
                "reason": "from state %d, charge %s" % (st, r["charge"])}
    return {"source": "excluded", "row": r, "smiles": r["smiles"],
            "reason": "permanent charge after neutralisation"}


def main():
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--n-conformers", type=int, default=10)
    args = ap.parse_args()

    for p in (MAP, SDF):
        if not os.path.exists(p):
            raise SystemExit("missing %s" % p)

    rows = list(csv.DictReader(open(MAP)))
    recs = read_records(SDF)
    print("ligand_map states:           %d" % len(rows))
    print("SDF records:                 %d" % len(recs))
    absent = [r["title"] for r in rows if r["title"] not in recs]
    print("map titles absent from SDF:  %d" % len(absent))
    if absent:
        raise SystemExit("map and SDF disagree, first: %s" % absent[:3])
    print("net charge over all states:  %s"
          % dict(sorted(Counter(int(r["charge"]) for r in rows).items())))

    groups = OrderedDict()
    for r in rows:
        groups.setdefault(idx_of(r["title"]), []).append(r)
    print("library indices:             %d" % len(groups))

    plan = OrderedDict((idx, decide(rs)) for idx, rs in groups.items())
    counts = Counter(p["source"] for p in plan.values())
    print("decisions:                   %s" % dict(counts))

    to_embed = []
    for idx, p in plan.items():
        if p["source"] == "neutralised":
            p["title"] = "%s_%s__s%d" % (idx, sanitize(p["row"]["compound"]), NEW_STATE)
            to_embed.append((p["title"], p["smiles"]))
        elif p["source"] == "reused":
            p["title"] = p["row"]["title"]
        else:
            p["title"] = ""
    titles = [p["title"] for p in plan.values() if p["title"]]
    if len(set(titles)) != len(titles):
        raise SystemExit("duplicate output titles")

    print()
    print("excluded:")
    for idx, p in plan.items():
        if p["source"] == "excluded":
            print("  %s  %-40s %s" % (idx, p["row"]["compound"][:40], p["reason"]))
    watch = ("Propyl Gallate", "Citric acid", "EDTA", "L(+)-tartaric acid", "glycerophosphate")
    print()
    print("watched compounds:")
    for idx, p in plan.items():
        if p["row"]["compound"] in watch:
            print("  %s  %-22s %-12s %s" % (idx, p["row"]["compound"], p["source"], p["smiles"]))

    if args.dry:
        print()
        print("dry run: %d compounds would be embedded, nothing written" % len(to_embed))
        return

    with open(NEW_CSV, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["name", "smiles"])
        for t, s in to_embed:
            w.writerow([t, s])
    print()
    print("embedding %d neutralised structures" % len(to_embed))
    subprocess.run([sys.executable, "scripts/generate_conformers.py", "--input", NEW_CSV,
                    "--out", NEW_SDF, "--smiles-col", "smiles", "--name-col", "name",
                    "--n-conformers", str(args.n_conformers)], check=True)
    new = read_records(NEW_SDF)
    failed = [t for t, s in to_embed if t not in new]
    print("embedded: %d of %d; failed: %d" % (len(to_embed) - len(failed), len(to_embed), len(failed)))
    for t in failed:
        print("  embed failed: %s" % t)

    written = 0
    with open(OUT_SDF, "w") as out:
        for idx, p in plan.items():
            if p["source"] == "reused":
                out.write(recs[p["title"]])
                written += 1
            elif p["source"] == "neutralised":
                if p["title"] in new:
                    out.write(new[p["title"]])
                    written += 1
                else:
                    p["source"] = "excluded"
                    p["reason"] = "3D embedding failed"
    with open(MANIFEST, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["idx", "compound", "cas", "source", "title", "original_title",
                    "original_charge", "smiles", "reason"])
        for idx, p in plan.items():
            r = p["row"]
            w.writerow([idx, r["compound"], r["cas"], p["source"], p["title"] if p["source"] != "excluded" else "",
                        r["title"], r["charge"], p["smiles"], p["reason"]])
    final = Counter(p["source"] for p in plan.values())
    print()
    print("final: %s" % dict(final))
    print("wrote %s (%d records)" % (OUT_SDF, written))
    print("wrote %s" % MANIFEST)
    check = read_records(OUT_SDF)
    if len(check) != written or written != final["reused"] + final["neutralised"]:
        raise SystemExit("record count mismatch after write")


if __name__ == "__main__":
    main()
