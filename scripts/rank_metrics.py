#!/usr/bin/env python3
import argparse
import csv
import statistics
from collections import defaultdict
from pathlib import Path

PRIMARY = "amiE"


def read_seed(path):
    rows = defaultdict(dict)
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            tgt = r["target"]
            lig = r["ligand"]
            name = lig.split("_", 1)[1] if lig[:5].isdigit() else lig
            try:
                top = float(r["top_pose_dist"])
                allp = float(r["all_pose_dist"])
            except (TypeError, ValueError):
                continue
            rows[name][tgt] = (top, allp)
    return rows


def rank_and_margin(per_target, which):
    idx = 0 if which == "top" else 1
    vals = {t: v[idx] for t, v in per_target.items()}
    if PRIMARY not in vals:
        return None, None
    ordered = sorted(vals.items(), key=lambda kv: kv[1])
    rank = [t for t, _ in ordered].index(PRIMARY) + 1
    others = [v for t, v in ordered if t != PRIMARY]
    margin = (others[0] - vals[PRIMARY]) if others else 0.0
    return rank, margin


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--seeds", nargs="+", required=True)
    ap.add_argument("--root", default="results")
    ap.add_argument("--max-dist", type=float, default=2.5)
    ap.add_argument("--min-margin", type=float, default=0.3)
    ap.add_argument("--min-seeds", type=int, default=3)
    args = ap.parse_args()

    seeds = {}
    for s in args.seeds:
        p = Path(args.root) / f"{args.tag}_s{s}" / "distances.csv"
        if not p.exists():
            print(f"missing: {p}")
            continue
        seeds[s] = read_seed(p)
    if not seeds:
        raise SystemExit("no seed files read")

    names = sorted({n for d in seeds.values() for n in d})
    per = defaultdict(lambda: defaultdict(list))

    for s, data in seeds.items():
        for n in names:
            if n not in data:
                continue
            for which in ("top", "allpose"):
                rank, margin = rank_and_margin(data[n], which)
                if rank is None:
                    continue
                dist = data[n][PRIMARY][0 if which == "top" else 1]
                per[n][which].append((rank, margin, dist))

    margins_first = [m for n in names for w in ("top", "allpose")
                     for r, m, _ in per[n].get(w, []) if r == 1]
    if margins_first:
        qs = statistics.quantiles(margins_first, n=4) if len(margins_first) > 3 \
            else [float("nan")] * 3
        print(f"margin distribution among rank-1 cases (n={len(margins_first)}):")
        print(f"  median {statistics.median(margins_first):.3f} A   "
              f"q1 {qs[0]:.3f}   q3 {qs[2]:.3f}   max {max(margins_first):.3f}")
        print()

    print(f"criteria: AmiE closest on BOTH metrics, dist <= {args.max_dist} A, "
          f"margin >= {args.min_margin} A, in >= {args.min_seeds} of "
          f"{len(seeds)} seeds")
    print()
    hdr = (f"{'design':<42}{'top_d':>7}{'top_r':>6}{'top_m':>7}"
           f"{'all_d':>7}{'all_r':>6}{'all_m':>7}{'pass':>7}")
    print(hdr)
    print("-" * len(hdr))

    scored = []
    for n in names:
        t = per[n].get("top", [])
        a = per[n].get("allpose", [])
        if not t or not a:
            continue
        ok = 0
        for i in range(min(len(t), len(a))):
            tr, tm, td = t[i]
            ar, am, ad = a[i]
            if (tr == 1 and ar == 1 and td <= args.max_dist
                    and ad <= args.max_dist
                    and tm >= args.min_margin and am >= args.min_margin):
                ok += 1
        scored.append((
            ok,
            -statistics.mean([r for r, _, _ in t]),
            n,
            statistics.mean([d for _, _, d in t]),
            statistics.mean([r for r, _, _ in t]),
            statistics.mean([m for _, m, _ in t]),
            statistics.mean([d for _, _, d in a]),
            statistics.mean([r for r, _, _ in a]),
            statistics.mean([m for _, m, _ in a]),
        ))

    scored.sort(key=lambda x: (-x[0], -x[1]))
    passes = 0
    for ok, _, n, td, tr, tm, ad, ar, am in scored:
        flag = f"{ok}/{len(seeds)}"
        if ok >= args.min_seeds:
            passes += 1
            flag += " *"
        print(f"{n:<42}{td:>7.3f}{tr:>6.1f}{tm:>7.3f}"
              f"{ad:>7.3f}{ar:>6.1f}{am:>7.3f}{flag:>7}")

    print()
    print(f"meeting all criteria: {passes} of {len(scored)}")
    if len(seeds) < args.min_seeds:
        print(f"note: {len(seeds)} seed(s) available, criteria need "
              f"{args.min_seeds}. Filter, not verdict.")


if __name__ == "__main__":
    main()
