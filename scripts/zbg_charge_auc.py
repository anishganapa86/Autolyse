import argparse
import collections
import csv
import os


from auc_lib import auc_groups


def auc(pos, neg):
    return auc_groups(pos, neg, lower_is_better=True)


def pearson(xs, ys):
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    den = (sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys)) ** 0.5
    return num / den if den else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--distances", default="results/zn_distances_allposes.csv")
    args = ap.parse_args()

    for path in (args.census, args.map, args.distances):
        if not os.path.exists(path):
            raise SystemExit("missing " + path)

    strong = set()
    for r in csv.DictReader(open(args.census)):
        if r.get("n_strong") not in ("", "0", None):
            strong.add(r["compound"].strip().upper())

    charge = {}
    variants = collections.Counter()
    for r in csv.DictReader(open(args.map)):
        charge[r["title"]] = int(r["charge"])
        variants[r["compound"].strip().upper()] += 1

    best = {}
    for r in csv.DictReader(open(args.distances)):
        pid = r["pose_id"]
        title = pid.split("_", 1)[1] if "_" in pid else pid
        if title not in charge:
            continue
        try:
            d = float(r["dist"])
        except (ValueError, KeyError):
            continue
        key = (r["compound"].strip().upper(), charge[title])
        if key not in best or d < best[key]:
            best[key] = d

    capped = sum(1 for v in variants.values() if v >= 4)
    print("compounds at the 4-variant cap: %d of %d" % (capped, len(variants)))
    print()
    print("%-8s %8s %8s %10s %8s" % ("charge", "n_chel", "n_rest", "med_chel", "AUC"))
    groups = collections.defaultdict(lambda: ([], []))
    for (name, c), d in best.items():
        groups[c][0 if name in strong else 1].append(d)
    for c in sorted(groups):
        pos, neg = groups[c]
        a = auc(pos, neg)
        med = sorted(pos)[len(pos) // 2] if pos else float("nan")
        print("%-8d %8d %8d %10.3f %8s" %
              (c, len(pos), len(neg), med, "%.3f" % a if a is not None else "-"))

    all_pos = [d for (n, _), d in best.items() if n in strong]
    all_neg = [d for (n, _), d in best.items() if n not in strong]
    print()
    pooled = auc(all_pos, all_neg)
    print("pooled AUC chelator closer: %.3f (n=%d/%d)" %
          (pooled, len(all_pos), len(all_neg)))
    charges = [c for (_, c) in best]
    dists = list(best.values())
    print("corr(formal charge, min distance): %+.3f" % pearson(charges, dists))


main()
