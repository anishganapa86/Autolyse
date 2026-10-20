import argparse
import collections
import csv
import os
import statistics

ORDER = ["amiE", "hdac8", "hdac8_dekois", "ace_dekois", "ace2_dekois",
         "adam17_dekois", "qpct_dekois"]
PREFIXES = tuple("%05d_" % i for i in range(1, 51))


def clean(name):
    for p in PREFIXES:
        if name.startswith(p):
            return name[len(p):]
    return name


def load(seeds, column):
    vals = collections.defaultdict(lambda: collections.defaultdict(list))
    for s in seeds:
        path = os.path.join("results", "chainseries_s%s" % s, "distances.csv")
        if not os.path.exists(path):
            continue
        for r in csv.DictReader(open(path)):
            vals[clean(r["ligand"])][r["target"]].append(float(r[column]))
    return vals


def show(vals, label, seeds):
    ligs = sorted(vals)
    targets = [t for t in ORDER if any(t in vals[l] for l in ligs)]
    print(label)
    print()
    head = "%-22s" % "ligand"
    for t in targets:
        head += "%16s" % t[:15]
    head += "%12s" % "amiE_rank"
    print(head)
    ranks = []
    for lig in ligs:
        row = "%-22s" % lig[:22]
        meds = []
        for t in targets:
            v = vals[lig].get(t)
            if not v:
                row += "%16s" % "-"
                continue
            med = statistics.median(v)
            spread = max(v) - min(v)
            row += "%16s" % ("%.2f±%.2f" % (med, spread / 2.0))
            meds.append((med, t))
        meds.sort()
        rank = next((i + 1 for i, (_, t) in enumerate(meds) if t == "amiE"), None)
        row += "%12s" % ("%d/%d" % (rank, len(meds)) if rank else "-")
        if rank:
            ranks.append((lig, rank))
        print(row)
    print()
    if len(ranks) > 2:
        xs = list(range(len(ranks)))
        ys = [r for _, r in ranks]
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
        den = (sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys)) ** 0.5
        print("chain-length vs amiE rank correlation: %+.3f (negative = short chains favour amiE)"
              % (num / den if den else 0.0))
        print()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", nargs="+", default=["0", "1", "2", "3", "4"])
    args = ap.parse_args()
    for col, label in [("top_pose_dist", "top pose, median over seeds (A)"),
                       ("all_pose_dist", "best of nine poses, median over seeds (A)")]:
        v = load(args.seeds, col)
        if v:
            show(v, label, args.seeds)
        else:
            print("no data for " + col)


main()
