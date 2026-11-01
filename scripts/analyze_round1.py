import argparse
import collections
import csv
import math
import os

PREFIXES = tuple("%05d_" % i for i in range(1, 2001))
ORDER = ["amiE", "hdac8", "hdac8_dekois", "ace_dekois", "ace2_dekois",
         "adam17_dekois", "qpct_dekois"]


def clean(name):
    for p in PREFIXES:
        if name.startswith(p):
            return name[len(p):]
    return name


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    den = math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
    return num / den if den else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--designs", default="library/designs.csv")
    ap.add_argument("--distances", default="results/designs_s0/distances.csv")
    ap.add_argument("--column", default="top_pose_dist")
    ap.add_argument("--drop-linker", default="och2")
    args = ap.parse_args()

    props = {}
    for r in csv.DictReader(open(args.designs)):
        props[r["name"]] = r

    per = collections.defaultdict(dict)
    for r in csv.DictReader(open(args.distances)):
        try:
            per[clean(r["ligand"])][r["target"]] = float(r[args.column])
        except (ValueError, KeyError):
            continue

    rows = []
    for name, vals in per.items():
        p = props.get(name)
        if p is None or "amiE" not in vals:
            continue
        if args.drop_linker and p.get("linker") == args.drop_linker:
            continue
        ordered = sorted((v, t) for t, v in vals.items())
        rank = next(i + 1 for i, (_, t) in enumerate(ordered) if t == "amiE")
        best_other = min(v for t, v in vals.items() if t != "amiE")
        rows.append({
            "name": name, "rank": rank, "amie": vals["amiE"],
            "margin": best_other - vals["amiE"],
            "clogp": float(p["clogp"]), "mw": float(p["mw"]),
            "hbd": float(p["hbd"]), "hba": float(p["hba"]),
            "rotb": float(p["rotb"]), "d": float(p["donor_ring_A"]),
            "zbg": p["zbg"], "linker": p["linker"], "core": p["core"], "subst": p["subst"],
        })

    print("designs analysed: %d (linker '%s' excluded)" % (len(rows), args.drop_linker))
    print("AmiE ranked first: %d" % sum(1 for r in rows if r["rank"] == 1))
    print()
    print("correlation of descriptor with AmiE selectivity margin")
    print("(margin = best off-target distance minus AmiE distance; higher is better)")
    print("%-10s %10s %10s" % ("descriptor", "r(margin)", "r(rank)"))
    for key in ("clogp", "mw", "hbd", "hba", "rotb", "d"):
        xs = [r[key] for r in rows]
        print("%-10s %10.3f %10.3f" %
              (key, pearson(xs, [r["margin"] for r in rows]),
               pearson(xs, [float(r["rank"]) for r in rows])))

    for field in ("zbg", "core", "subst", "linker"):
        print()
        print("%-14s %7s %10s %10s %8s" % (field, "n", "mean_rank", "mean_marg", "n_rank1"))
        groups = collections.defaultdict(list)
        for r in rows:
            groups[r[field]].append(r)
        for k, g in sorted(groups.items(), key=lambda kv: sum(x["rank"] for x in kv[1]) / len(kv[1])):
            print("%-14s %7d %10.2f %10.3f %8d" %
                  (k, len(g), sum(x["rank"] for x in g) / len(g),
                   sum(x["margin"] for x in g) / len(g),
                   sum(1 for x in g if x["rank"] == 1)))

    print()
    print("top 10 by selectivity margin:")
    print("%-36s %6s %9s %9s %8s" % ("design", "rank", "amiE_A", "margin", "clogP"))
    for r in sorted(rows, key=lambda x: -x["margin"])[:10]:
        print("%-36s %6d %9.3f %9.3f %8.2f" % (r["name"][:36], r["rank"], r["amie"], r["margin"], r["clogp"]))


main()
