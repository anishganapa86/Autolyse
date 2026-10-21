import argparse
import collections
import csv
import os
import statistics

PREFIX_LEN = 6


def strip_prefix(name):
    if len(name) > PREFIX_LEN and name[:5].isdigit() and name[5] == "_":
        return name[PREFIX_LEN:]
    return name


def auc_closer(pos, neg):
    if not pos or not neg:
        return None
    vals = sorted([(v, 0) for v in pos] + [(v, 1) for v in neg])
    ranks = {}
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1][0] == vals[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rank_pos = sum(ranks[k] for k in range(len(vals)) if vals[k][1] == 0)
    n1, n2 = len(pos), len(neg)
    return 1.0 - (rank_pos - n1 * (n1 + 1) / 2.0) / (n1 * n2)


def load_reference(census, mapping):
    strong = set()
    for r in csv.DictReader(open(census)):
        if r.get("n_strong") not in ("", "0", None):
            strong.add(r["compound"].strip().upper())
    charge = {}
    compound = {}
    for r in csv.DictReader(open(mapping)):
        charge[r["title"]] = int(r["charge"])
        compound[r["title"]] = r["compound"].strip().upper()
    return strong, charge, compound


def seed_auc(path, strong, charge, compound, column):
    pos, neg = [], []
    strata = collections.defaultdict(lambda: ([], []))
    for r in csv.DictReader(open(path)):
        title = strip_prefix(r["ligand"])
        if title not in compound:
            continue
        try:
            d = float(r[column])
        except (ValueError, KeyError):
            continue
        is_chel = compound[title] in strong
        (pos if is_chel else neg).append(d)
        strata[charge[title]][0 if is_chel else 1].append(d)
    return auc_closer(pos, neg), strata, len(pos), len(neg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", nargs="+", default=["0", "1", "2", "3", "4"])
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--tag", default="subset")
    args = ap.parse_args()

    strong, charge, compound = load_reference(args.census, args.map)

    for column, label in [("top_pose_dist", "TOP POSE"),
                          ("all_pose_dist", "BEST OF NINE POSES")]:
        print("=" * 62)
        print(label)
        print("=" * 62)
        pooled = []
        per_charge = collections.defaultdict(list)
        counts = None
        for s in args.seeds:
            path = os.path.join("results", "screen_%s_s%s" % (args.tag, s), "distances.csv")
            if not os.path.exists(path):
                print("seed %s: missing %s" % (s, path))
                continue
            a, strata, npos, nneg = seed_auc(path, strong, charge, compound, column)
            counts = (npos, nneg)
            if a is not None:
                pooled.append(a)
                print("seed %-3s pooled AUC %.3f" % (s, a))
            for c, (p, n) in strata.items():
                v = auc_closer(p, n)
                if v is not None:
                    per_charge[c].append((v, len(p), len(n)))
        if pooled:
            print()
            print("pooled AUC over %d seeds: mean %.3f  sd %.3f  min %.3f  max %.3f  (n=%d/%d)" %
                  (len(pooled), statistics.mean(pooled),
                   statistics.pstdev(pooled) if len(pooled) > 1 else 0.0,
                   min(pooled), max(pooled), counts[0], counts[1]))
        if per_charge:
            print()
            print("%-8s %8s %8s %8s %8s %8s" %
                  ("charge", "mean", "sd", "min", "max", "n_chel"))
            for c in sorted(per_charge):
                vals = [v for v, _, _ in per_charge[c]]
                nchel = per_charge[c][0][1]
                print("%-8d %8.3f %8.3f %8.3f %8.3f %8d" %
                      (c, statistics.mean(vals),
                       statistics.pstdev(vals) if len(vals) > 1 else 0.0,
                       min(vals), max(vals), nchel))
        print()


main()
