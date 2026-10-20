import argparse
import collections
import csv

ORDER = ["amiE", "hdac8", "hdac8_dekois", "ace_dekois", "ace2_dekois",
         "adam17_dekois", "qpct_dekois"]


def load(path, column):
    table = collections.defaultdict(dict)
    for r in csv.DictReader(open(path)):
        lig = r["ligand"]
        for prefix in ("00001_", "00002_", "00003_", "00004_",
                       "00005_", "00006_", "00007_"):
            if lig.startswith(prefix):
                lig = lig[len(prefix):]
                break
        table[lig][r["target"]] = float(r[column])
    return table


def show(table, label):
    ligs = sorted(table)
    targets = [t for t in ORDER if any(t in table[l] for l in ligs)]
    print(label)
    print()
    head = "%-22s" % "ligand"
    for t in targets:
        head += "%15s" % t[:14]
    head += "%12s" % "amiE_rank"
    print(head)
    for lig in ligs:
        row = "%-22s" % lig[:22]
        vals = []
        for t in targets:
            v = table[lig].get(t)
            row += "%15s" % ("%.3f" % v if v is not None else "-")
            if v is not None:
                vals.append((v, t))
        vals.sort()
        rank = next((i + 1 for i, (_, t) in enumerate(vals) if t == "amiE"), None)
        row += "%12s" % ("%d/%d" % (rank, len(vals)) if rank else "-")
        print(row)
    print()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--distances", default="results/chainseries_distances.csv")
    args = ap.parse_args()
    show(load(args.distances, "top_pose_dist"),
         "top pose: closest donor to catalytic zinc (A)")
    show(load(args.distances, "all_pose_dist"),
         "best of nine poses: closest donor to catalytic zinc (A)")


main()
