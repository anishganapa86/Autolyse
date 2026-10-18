import argparse
import csv
import math
import os
import re
import sys

STRONG = ["thiol", "catechol", "galloyl / pyrogallol", "salicylate", "salicylaldehyde",
          "alpha-hydroxy acid", "beta-diketone / enol", "hydroxamate",
          "picolinic acid", "hydroxypyridinone", "tropolone"]


def title_of(pose_id):
    m = re.match(r"^\d+_(.+)$", (pose_id or "").strip())
    return m.group(1) if m else (pose_id or "").strip()


def ranks(vals):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    out = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def mannwhitney(a, b):
    if not a or not b:
        return None, None
    allv = a + b
    r = ranks(allv)
    ra = sum(r[: len(a)])
    na, nb = len(a), len(b)
    u = ra - na * (na + 1) / 2.0
    mu = na * nb / 2.0
    sd = math.sqrt(na * nb * (na + nb + 1) / 12.0)
    if sd == 0:
        return u, None
    z = (u - mu) / sd
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return u / (na * nb), p


def med(v):
    s = sorted(v)
    return s[len(s) // 2] if s else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--dist", action="append", default=[],
                    help="label:path.csv, repeatable")
    ap.add_argument("--cutoff", type=float, default=2.5)
    args = ap.parse_args()

    if not args.dist:
        args.dist = ["AmiE:results/zn_distances.csv",
                     "AmiB:results/zn_distances_amiB.csv"]
    for p in (args.census, args.map):
        if not os.path.exists(p):
            sys.exit("missing " + p)

    cen = {}
    for r in csv.DictReader(open(args.census)):
        cen[r["compound"].strip()] = r
    titles = {}
    for r in csv.DictReader(open(args.map)):
        titles[r["title"].strip()] = r["compound"].strip()

    print("census: %d compounds   ligand_map: %d titles" % (len(cen), len(titles)))
    print()

    for spec in args.dist:
        if ":" not in spec:
            print("skipping malformed --dist %s" % spec)
            continue
        label, path = spec.split(":", 1)
        if not os.path.exists(path):
            print("%s: missing %s" % (label, path))
            print()
            continue
        rows = list(csv.DictReader(open(path)))
        if not rows:
            print("%s: %s is empty" % (label, path))
            continue
        dcol = next((c for c in ("dist", "zn_dist", "min_dist", "distance")
                     if c in rows[0]), None)
        best = {}
        unmatched = 0
        for r in rows:
            t = title_of(r.get("pose_id", ""))
            comp = titles.get(t)
            if comp is None or comp not in cen:
                unmatched += 1
                continue
            try:
                d = float(r[dcol])
            except (TypeError, ValueError):
                continue
            if comp not in best or d < best[comp]:
                best[comp] = d

        if not best:
            print("%s: nothing joined" % label)
            print()
            continue

        has = {c: cen[c] for c in best}
        strong = [d for c, d in best.items() if has[c].get("strong_zbg")]
        none_ = [d for c, d in best.items() if not has[c].get("strong_zbg")]

        print("%s  -  %d compounds joined%s"
              % (label, len(best),
                 ", %d rows unmatched" % unmatched if unmatched else ""))
        auc, p = mannwhitney([-x for x in strong], [-x for x in none_])
        print("  any chelating motif   n=%4d  median %.2f A  within %.1f A: %5.1f%%"
              % (len(strong), med(strong), args.cutoff,
                 100.0 * sum(1 for d in strong if d <= args.cutoff) / len(strong)
                 if strong else float("nan")))
        print("  no chelating motif    n=%4d  median %.2f A  within %.1f A: %5.1f%%"
              % (len(none_), med(none_), args.cutoff,
                 100.0 * sum(1 for d in none_ if d <= args.cutoff) / len(none_)
                 if none_ else float("nan")))
        if auc is not None:
            print("  closer-than, rank AUC %.3f%s"
                  % (auc, "   p = %.3g" % p if p is not None else ""))
            print("  (0.5 = chelators are no closer to the zinc than everything else)")
        print()

        print("  %-26s %5s %9s %12s" % ("by motif", "n", "median A", "<=%.1f A" % args.cutoff))
        for motif in STRONG:
            vals = [d for c, d in best.items()
                    if motif in (has[c].get("strong_zbg") or "")]
            if not vals:
                continue
            print("  %-26s %5d %9.2f %11.0f%%"
                  % (motif, len(vals), med(vals),
                     100.0 * sum(1 for d in vals if d <= args.cutoff) / len(vals)))
        print()

        best_list = sorted(((d, c) for c, d in best.items()
                            if has[c].get("strong_zbg")), key=lambda t: t[0])[:15]
        if best_list:
            print("  closest chelator-bearing compounds:")
            for d, c in best_list:
                print("    %6.2f  %-42s %s" % (d, c[:42], has[c]["strong_zbg"]))
        print()


if __name__ == "__main__":
    main()
