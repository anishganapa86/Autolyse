import argparse
import csv
import math
import os

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

MIXTURE_WORDS = [
    "OIL", "EXTRACT", "OLEORESIN", "RESIN", "ROSIN", "GUM", "WAX", "TAR",
    "DISTILLATE", "ESSENTIAL", "TINCTURE", "CONCENTRATE", "HYDROLYZED",
    "HYDROLYSATE", "PROTEIN", "ENZYME", "STARCH", "FLOUR", "MEAL", "BRAN",
    "RUM", "WHISKEY", "WHISKY", "BRANDY", "WINE", "COGNAC", "SHERRY",
    "DELISTED", "ABSOLUTE", "BALSAM", "TALLOW", "LECITHIN", "DEXTRIN",
    "CELLULOSE", "SOLIDS", "POWDER", "DRIED", "JUICE", "SYRUP", "PEEL",
    "LEAF", "LEAVES", "ROOT", "BARK", "SEED", "FLOWER", "HERB", "SPICE",
    "SORBITAN", "POLYSORBATE",
]

DESCRIPTORS = [
    ("heavy atoms", lambda m: m.GetNumHeavyAtoms()),
    ("mol weight", Descriptors.MolWt),
    ("cLogP", Crippen.MolLogP),
    ("rotatable bonds", rdMolDescriptors.CalcNumRotatableBonds),
    ("TPSA", rdMolDescriptors.CalcTPSA),
    ("H-bond donors", rdMolDescriptors.CalcNumHBD),
    ("H-bond acceptors", rdMolDescriptors.CalcNumHBA),
    ("rings", rdMolDescriptors.CalcNumRings),
]


def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers are: %s" % (path, " or ".join(wanted), ", ".join(fields)))


def ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        shared = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            out[order[k]] = shared
        i = j + 1
    return out


def pearson(a, b):
    n = len(a)
    if n < 3:
        return float("nan")
    ma = sum(a) / n
    mb = sum(b) / n
    sa = math.sqrt(sum((x - ma) ** 2 for x in a))
    sb = math.sqrt(sum((x - mb) ** 2 for x in b))
    if sa == 0 or sb == 0:
        return float("nan")
    return sum((a[i] - ma) * (b[i] - mb) for i in range(n)) / (sa * sb)


def spearman(a, b):
    return pearson(ranks(a), ranks(b))


def mean(values):
    return sum(values) / len(values) if values else float("nan")


def looks_like_mixture(name):
    upper = " " + name.upper().replace("-", " ").replace(",", " ").replace("(", " ").replace(")", " ") + " "
    return [w for w in MIXTURE_WORDS if " " + w + " " in upper]


def load_smiles(path):
    out = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        comp = pick_column(fields, ["compound", "name", "title"], path)
        smi = pick_column(fields, ["smiles", "SMILES", "canonical_smiles"], path)
        for row in reader:
            out[row[comp]] = row[smi]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranked", default="results/screen_ranked.csv")
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--min-heavy", type=int, default=10)
    ap.add_argument("--out", default="results/screen_ranked_le.csv")
    args = ap.parse_args()

    need(args.ranked, "ranked screen output")
    need(args.library, "library")

    smiles = load_smiles(args.library)

    rows = []
    with open(args.ranked, newline="") as handle:
        for row in csv.DictReader(handle):
            score = to_float(row.get("cnn_affinity"))
            smi = smiles.get(row["compound"])
            if score is None or not smi:
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            rec = {
                "compound": row["compound"],
                "rank": int(row["rank"]),
                "cnn_affinity": score,
                "is_chelator": row.get("is_chelator", "") == "True",
                "chelating_groups": row.get("chelating_groups", ""),
                "zn_dist": row.get("zn_dist", ""),
                "zn_atoms": row.get("zn_atoms", ""),
                "pose_id": row.get("pose_id", ""),
            }
            for label, fn in DESCRIPTORS:
                rec[label] = float(fn(mol))
            rec["ligand efficiency"] = score / rec["heavy atoms"] if rec["heavy atoms"] else float("nan")
            rec["mixture words"] = "; ".join(looks_like_mixture(row["compound"]))
            rows.append(rec)

    if len(rows) < 10:
        raise SystemExit("only %d compounds had usable SMILES; check --library" % len(rows))

    scores = [r["cnn_affinity"] for r in rows]
    print("compounds with usable structures: %d" % len(rows))
    print()
    print("what the CNN affinity ranking tracks")
    print("%-20s %8s %8s %10s %10s" % ("descriptor", "Pearson", "Spearman", "mean top%d" % args.top, "mean all"))
    top = sorted(rows, key=lambda r: -r["cnn_affinity"])[: args.top]
    for label, _ in DESCRIPTORS:
        col = [r[label] for r in rows]
        print("%-20s %8.3f %8.3f %10.1f %10.1f" % (
            label, pearson(scores, col), spearman(scores, col),
            mean([r[label] for r in top]), mean(col)))
    print()

    big = [r for r in rows if r["heavy atoms"] >= args.min_heavy]
    small = [r for r in rows if r["heavy atoms"] < args.min_heavy]
    print("size split at %d heavy atoms: %d at or above, %d below" % (args.min_heavy, len(big), len(small)))
    if big and small:
        print("mean CNN affinity: %.3f at or above, %.3f below" % (
            mean([r["cnn_affinity"] for r in big]), mean([r["cnn_affinity"] for r in small])))
    print()

    mixes = [r for r in top if r["mixture words"]]
    print("top %d entries whose name suggests a mixture, extract or delisted substance: %d" % (args.top, len(mixes)))
    for r in mixes:
        print("  rank %4d  %-42s %s" % (r["rank"], r["compound"][:42], r["mixture words"]))
    print()

    le = [r for r in rows if r["heavy atoms"] >= args.min_heavy and not r["mixture words"]]
    le.sort(key=lambda r: -r["ligand efficiency"])
    print("TOP %d BY LIGAND EFFICIENCY (CNN affinity per heavy atom)" % args.top)
    print("excludes names that look like mixtures and anything under %d heavy atoms" % args.min_heavy)
    print("%4s  %-34s %7s %6s %6s %6s %5s  %s" % (
        "rank", "compound", "CNNaff", "heavy", "LE", "Zn", "n<2.8", "chelating group"))
    for r in le[: args.top]:
        print("%4d  %-34s %7.3f %6.0f %6.3f %6s %5s  %s" % (
            r["rank"], r["compound"][:34], r["cnn_affinity"], r["heavy atoms"],
            r["ligand efficiency"],
            r["zn_dist"] if r["zn_dist"] != "" else "-",
            r["zn_atoms"] if r["zn_atoms"] != "" else "-",
            r["chelating_groups"] or "-"))
    print()

    fields = (["compound", "rank", "cnn_affinity", "ligand efficiency", "zn_dist", "zn_atoms",
               "is_chelator", "chelating_groups", "mixture words"]
              + [label for label, _ in DESCRIPTORS] + ["pose_id"])
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for r in sorted(rows, key=lambda r: -r["ligand efficiency"]):
            writer.writerow(r)
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
