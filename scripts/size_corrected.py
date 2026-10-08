import argparse
import csv
import math
import os

WATCH = [
    "NEOTAME", "ADVANTAME", "ASPARTAME", "GAMMA-GLUTAMYL-VALYL-GLYCINE",
    "Glycocholic acid", "Cholic acid", "Desoxycholic acid",
    "EDTA", "Citric acid", "L(+)-tartaric acid", "L-Ascorbic acid",
    "Caffeine", "VANILLIN", "Quercetin", "Curcumin",
]


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def fit_line(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return 0.0, my, 0.0
    slope = sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / sxx
    intercept = my - slope * mx
    pred = [intercept + slope * x for x in xs]
    ss_res = sum((ys[i] - pred[i]) ** 2 for i in range(n))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot else 0.0
    return slope, intercept, r2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranked", default="results/screen_ranked_le.csv")
    ap.add_argument("--size-column", default="heavy atoms")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--min-heavy", type=float, default=8)
    ap.add_argument("--out", default="results/screen_ranked_sizecorrected.csv")
    args = ap.parse_args()

    if not os.path.exists(args.ranked):
        raise SystemExit("missing ranked file: %s" % args.ranked)

    rows = []
    with open(args.ranked, newline="") as handle:
        reader = csv.DictReader(handle)
        if args.size_column not in (reader.fieldnames or []):
            raise SystemExit("%s has no '%s' column; headers are: %s" % (
                args.ranked, args.size_column, ", ".join(reader.fieldnames or [])))
        for row in reader:
            score = to_float(row.get("cnn_affinity"))
            size = to_float(row.get(args.size_column))
            if score is None or size is None or size <= 0:
                continue
            row["_score"] = score
            row["_size"] = size
            rows.append(row)

    if len(rows) < 20:
        raise SystemExit("only %d usable rows" % len(rows))

    slope, intercept, r2 = fit_line([r["_size"] for r in rows], [r["_score"] for r in rows])
    for r in rows:
        r["_pred"] = intercept + slope * r["_size"]
        r["_resid"] = r["_score"] - r["_pred"]

    resids = [r["_resid"] for r in rows]
    mean_r = sum(resids) / len(resids)
    sd_r = math.sqrt(sum((x - mean_r) ** 2 for x in resids) / (len(resids) - 1))
    for r in rows:
        r["_z"] = (r["_resid"] - mean_r) / sd_r if sd_r else 0.0

    clean = [r for r in rows if not r.get("mixture words") and r["_size"] >= args.min_heavy]
    clean.sort(key=lambda r: -r["_z"])
    for i, r in enumerate(clean, 1):
        r["_newrank"] = i
    mixes = sum(1 for r in rows if r.get("mixture words"))
    tiny = sum(1 for r in rows if r["_size"] < args.min_heavy and not r.get("mixture words"))

    print("compounds: %d  (ranking excludes %d mixture or delisted names and %d under %g heavy atoms)" % (
        len(rows), mixes, tiny, args.min_heavy))
    print("fit: CNN affinity = %.4f x %s + %.3f    R2 = %.3f" % (slope, args.size_column, intercept, r2))
    print("size explains %.0f%% of the variance in score; the rest is what the residual ranks" % (100 * r2))
    print()

    print("TOP %d BY SIZE-CORRECTED SCORE" % args.top)
    print("%4s %5s  %-34s %7s %6s %7s %6s %5s  %s" % (
        "new", "old", "compound", "CNNaff", "heavy", "resid", "Zn", "n<2.8", "chelating group"))
    for r in clean[: args.top]:
        print("%4d %5s  %-34s %7.3f %6.0f %+7.3f %6s %5s  %s" % (
            r["_newrank"], r.get("rank", "-"), r["compound"][:34], r["_score"], r["_size"], r["_resid"],
            r.get("zn_dist") or "-", r.get("zn_atoms") or "-", r.get("chelating_groups") or "-"))
    print()

    lookup = {r["compound"].lower(): r for r in rows}
    newrank = {r["compound"].lower(): r["_newrank"] for r in clean}
    print("tracked compounds: raw rank vs size-corrected rank")
    print("%-34s %8s %8s %7s %6s %6s" % ("compound", "raw", "corrected", "CNNaff", "heavy", "resid"))
    for name in WATCH:
        r = lookup.get(name.lower())
        if r is None:
            print("%-34s %8s" % (name[:34], "absent"))
            continue
        print("%-34s %8s %8s %7.3f %6.0f %+6.3f" % (
            name[:34], r.get("rank", "-"), newrank.get(name.lower(), "excluded"),
            r["_score"], r["_size"], r["_resid"]))
    print()

    bins = [(0, 10), (10, 15), (15, 20), (20, 25), (25, 35), (35, 1000)]
    print("library composition and mean score by size")
    print("%-14s %7s %9s %12s" % ("heavy atoms", "count", "mean CNN", "mean resid"))
    for lo, hi in bins:
        sub = [r for r in rows if lo <= r["_size"] < hi]
        if not sub:
            continue
        label = "%d-%d" % (lo, hi - 1) if hi < 1000 else "%d+" % lo
        print("%-14s %7d %9.3f %+12.3f" % (
            label, len(sub), sum(r["_score"] for r in sub) / len(sub),
            sum(r["_resid"] for r in sub) / len(sub)))
    print()

    fields = ["compound", "size_corrected_rank", "raw_rank", "cnn_affinity", args.size_column,
              "predicted", "residual", "residual_z", "zn_dist", "zn_atoms",
              "is_chelator", "chelating_groups", "mixture words", "pose_id"]
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for r in sorted(rows, key=lambda r: -r["_z"]):
            writer.writerow({
                "compound": r["compound"],
                "size_corrected_rank": r.get("_newrank", ""),
                "raw_rank": r.get("rank", ""),
                "cnn_affinity": "%.3f" % r["_score"],
                args.size_column: "%.0f" % r["_size"],
                "predicted": "%.3f" % r["_pred"],
                "residual": "%.3f" % r["_resid"],
                "residual_z": "%.2f" % r["_z"],
                "zn_dist": r.get("zn_dist", ""),
                "zn_atoms": r.get("zn_atoms", ""),
                "is_chelator": r.get("is_chelator", ""),
                "chelating_groups": r.get("chelating_groups", ""),
                "mixture words": r.get("mixture words", ""),
                "pose_id": r.get("pose_id", ""),
            })
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
