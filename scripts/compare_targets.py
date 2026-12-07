import argparse
import csv
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REACTIVE = [
    ("thiol", "[SX2H1]"),
    ("disulfide", "[SX2][SX2]"),
    ("polysulfide", "[SX2][SX2][SX2]"),
    ("isothiocyanate", "[NX2]=[CX2]=[SX1]"),
    ("thiocyanate", "[SX2][CX2]#[NX1]"),
    ("aldehyde", "[CX3H1](=O)[#6]"),
    ("epoxide", "[CX4]1[OX2][CX4]1"),
    ("michael acceptor", "[CX3]=[CX3][CX3]=[OX1]"),
    ("acyl halide", "[CX3](=O)[F,Cl,Br,I]"),
    ("quinone", "[OX1]=[CX3]1[CX3]=[CX3][CX3](=[OX1])[CX3]=[CX3]1"),
    ("nitrile", "[NX1]#[CX2]"),
    ("geminal dihalide", "[CX4]([F,Cl,Br,I])[F,Cl,Br,I]"),
    ("alkyl halide", "[CX4;!$(C(F)(F)F)][Cl,Br,I]"),
    ("alpha-halo carbonyl", "[CX3](=O)[CX4][F,Cl,Br,I]"),
    ("nitro", "[NX3](=[OX1])=[OX1]"),
    ("azide", "[NX1]~[NX2]~[NX2]"),
    ("thioester", "[SX2][CX3]=[OX1]"),
]

MIXTURE_WORDS = [
    "OIL", "EXTRACT", "OLEORESIN", "RESIN", "ROSIN", "GUM", "WAX", "TAR",
    "DISTILLATE", "ESSENTIAL", "TINCTURE", "CONCENTRATE", "HYDROLYZED",
    "HYDROLYSATE", "PROTEIN", "ENZYME", "STARCH", "FLOUR", "MEAL", "BRAN",
    "RUM", "WHISKEY", "WHISKY", "BRANDY", "WINE", "COGNAC", "SHERRY",
    "DELISTED", "ABSOLUTE", "BALSAM", "TALLOW", "LECITHIN", "DEXTRIN",
    "CELLULOSE", "SOLIDS", "POWDER", "DRIED", "JUICE", "SYRUP", "PEEL",
    "LEAF", "LEAVES", "ROOT", "BARK", "SEED", "FLOWER", "HERB", "SPICE",
]
MIXTURE_SUBSTRINGS = ["STEARIN", "OLEIN", "PALMITIN", "GLYCERIDE", "ROSIN", "LANOLIN",
                      "SORBITAN", "POLYSORBATE"]

PATTERNS = [(name, Chem.MolFromSmarts(s)) for name, s in REACTIVE]


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def to_int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers: %s" % (path, " or ".join(wanted), ", ".join(fields)))


def looks_like_mixture(name):
    upper = name.upper()
    padded = " " + upper.replace("-", " ").replace(",", " ").replace("(", " ").replace(")", " ") + " "
    hits = [w for w in MIXTURE_WORDS if " " + w + " " in padded]
    hits += [w for w in MIXTURE_SUBSTRINGS if w in upper and w not in hits]
    return hits


def load_shortlist(path):
    out = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            out[row["compound"]] = row
    return out


def load_smiles(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        comp = pick_column(fields, ["compound", "name", "title"], path)
        smi = pick_column(fields, ["smiles", "SMILES"], path)
        for row in reader:
            out[row[comp]] = row[smi]
    return out


def reactive_groups(smiles):
    mol = Chem.MolFromSmiles(str(smiles)) if smiles else None
    if mol is None:
        return []
    return [name for name, patt in PATTERNS if patt is not None and mol.HasSubstructMatch(patt)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--amie", default="results/shortlist_oct_superseded.csv")
    ap.add_argument("--amib", default="results/shortlist_amiB.csv")
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--contact", type=float, default=2.8)
    ap.add_argument("--show", type=int, default=25)
    ap.add_argument("--out", default="results/target_comparison.csv")
    args = ap.parse_args()

    for path in (args.amie, args.amib):
        if not os.path.exists(path):
            raise SystemExit("missing " + path)

    a = load_shortlist(args.amie)
    b = load_shortlist(args.amib)
    smiles = load_smiles(args.library)

    rows = []
    for compound in sorted(set(a) | set(b)):
        ra, rb = a.get(compound, {}), b.get(compound, {})
        smi = smiles.get(compound, "")
        reactive = reactive_groups(smi)
        mixture = looks_like_mixture(compound)
        da, na = to_float(ra.get("zn_dist")), to_int(ra.get("zn_atoms")) or 0
        db, nb = to_float(rb.get("zn_dist")), to_int(rb.get("zn_atoms")) or 0
        reach_a = da is not None and na >= 1
        reach_b = db is not None and nb >= 1
        if na >= 2 and nb >= 2:
            verdict = "bidentate in both"
        elif reach_a and reach_b:
            verdict = "reaches both"
        elif reach_a:
            verdict = "AmiE only"
        elif reach_b:
            verdict = "AmiB only"
        else:
            verdict = "neither"
        rows.append({
            "compound": compound,
            "verdict": verdict,
            "amie_dist": da, "amie_atoms": na,
            "amib_dist": db, "amib_atoms": nb,
            "corrected_rank": to_int(ra.get("corrected_rank") or rb.get("corrected_rank")),
            "raw_rank": to_int(ra.get("raw_rank") or rb.get("raw_rank")),
            "substrate_groups": ra.get("substrate_groups") or rb.get("substrate_groups") or "",
            "reactive_groups": "; ".join(reactive),
            "mixture_words": "; ".join(mixture),
            "smiles": smi,
        })

    counts = {}
    for r in rows:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    print("compounds compared: %d" % len(rows))
    for name in ("bidentate in both", "reaches both", "AmiE only", "AmiB only", "neither"):
        if name in counts:
            print("  %-18s %d" % (name, counts[name]))
    print()

    def clean(r):
        return not r["reactive_groups"] and not r["mixture_words"]

    def rank_key(r):
        return r["corrected_rank"] if r["corrected_rank"] else 10 ** 6

    header = "%4s  %-34s %6s %5s %6s %5s  %s"
    for verdict in ("bidentate in both", "reaches both"):
        sel = sorted([r for r in rows if r["verdict"] == verdict and clean(r)], key=rank_key)
        print("%s — %d after removing reactive and mixture entries" % (verdict.upper(), len(sel)))
        print(header % ("rank", "compound", "AmiE", "n", "AmiB", "n", "substrate groups"))
        for r in sel[: args.show]:
            print(header % (
                r["corrected_rank"] or "-", r["compound"][:34],
                "%.2f" % r["amie_dist"] if r["amie_dist"] is not None else "-", r["amie_atoms"],
                "%.2f" % r["amib_dist"] if r["amib_dist"] is not None else "-", r["amib_atoms"],
                (r["substrate_groups"] or "-")[:40]))
        print()

    dropped = [r for r in rows if not clean(r)]
    tally = {}
    for r in dropped:
        for g in (r["reactive_groups"].split("; ") if r["reactive_groups"] else []):
            tally[g] = tally.get(g, 0) + 1
        for g in (r["mixture_words"].split("; ") if r["mixture_words"] else []):
            tally["name: " + g] = tally.get("name: " + g, 0) + 1
    print("excluded as reactive or non-compound: %d of %d" % (len(dropped), len(rows)))
    for name, n in sorted(tally.items(), key=lambda kv: -kv[1])[:12]:
        print("  %-24s %d" % (name, n))
    print()

    fields = ["compound", "verdict", "corrected_rank", "raw_rank", "amie_dist", "amie_atoms",
              "amib_dist", "amib_atoms", "substrate_groups", "reactive_groups", "mixture_words", "smiles"]
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        order = {"bidentate in both": 0, "reaches both": 1, "AmiE only": 2, "AmiB only": 3, "neither": 4}
        for r in sorted(rows, key=lambda r: (order[r["verdict"]], rank_key(r))):
            writer.writerow(r)
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
