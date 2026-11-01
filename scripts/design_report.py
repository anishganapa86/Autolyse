import argparse
import collections
import csv
import os
import statistics

ORDER = ["amiE", "hdac8", "hdac8_dekois", "ace_dekois", "ace2_dekois",
         "adam17_dekois", "qpct_dekois"]
PREFIXES = tuple("%05d_" % i for i in range(1, 2001))

MAX_AMIE_DIST = 2.5
REQUIRED_RANK = 1
MIN_SEEDS_PASSING = 3


def clean(name):
    for p in PREFIXES:
        if name.startswith(p):
            return name[len(p):]
    return name


def load(tag, seed, column):
    path = os.path.join("results", "%s_s%s" % (tag, seed), "distances.csv")
    out = collections.defaultdict(dict)
    if not os.path.exists(path):
        return None
    for r in csv.DictReader(open(path)):
        try:
            out[clean(r["ligand"])][r["target"]] = float(r[column])
        except (ValueError, KeyError):
            continue
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="designs")
    ap.add_argument("--seeds", nargs="+", default=["0"])
    ap.add_argument("--column", default="top_pose_dist")
    ap.add_argument("--show", type=int, default=25)
    args = ap.parse_args()

    per_seed = {}
    for s in args.seeds:
        d = load(args.tag, s, args.column)
        if d is None:
            print("seed %s: no distances.csv" % s)
            continue
        per_seed[s] = d
    if not per_seed:
        raise SystemExit("no data")

    ligands = sorted(set(l for d in per_seed.values() for l in d))
    print("designs scored: %d   seeds: %s   metric: %s" %
          (len(ligands), ",".join(per_seed), args.column))
    print("criteria: AmiE distance <= %.2f A, AmiE rank == %d, in >= %d seed(s)"
          % (MAX_AMIE_DIST, REQUIRED_RANK, MIN_SEEDS_PASSING))
    print()

    rows = []
    for lig in ligands:
        dists, ranks, passes = [], [], 0
        for s, d in per_seed.items():
            vals = d.get(lig, {})
            if "amiE" not in vals:
                continue
            ordered = sorted((v, t) for t, v in vals.items())
            rank = next(i + 1 for i, (_, t) in enumerate(ordered) if t == "amiE")
            dists.append(vals["amiE"])
            ranks.append(rank)
            if vals["amiE"] <= MAX_AMIE_DIST and rank == REQUIRED_RANK:
                passes += 1
        if not dists:
            continue
        rows.append({
            "name": lig,
            "amie": statistics.median(dists),
            "rank": statistics.median(ranks),
            "best_rank": min(ranks),
            "n_pass": passes,
            "n_seed": len(dists),
        })

    rows.sort(key=lambda r: (-r["n_pass"], r["rank"], r["amie"]))
    print("%-38s %9s %7s %9s %8s" % ("design", "amiE_A", "rank", "best_rank", "passes"))
    for r in rows[: args.show]:
        print("%-38s %9.3f %7.1f %9d %4d/%-3d" %
              (r["name"][:38], r["amie"], r["rank"], r["best_rank"], r["n_pass"], r["n_seed"]))

    survivors = [r for r in rows if r["n_pass"] >= MIN_SEEDS_PASSING]
    print()
    print("meeting all criteria: %d of %d" % (len(survivors), len(rows)))
    if len(args.seeds) < MIN_SEEDS_PASSING:
        print("note: only %d seed(s) run; criteria need %d. This pass is a filter, not a verdict."
              % (len(args.seeds), MIN_SEEDS_PASSING))
    near = [r for r in rows if r["best_rank"] == 1]
    print("ranked first of seven in at least one seed: %d" % len(near))


main()
