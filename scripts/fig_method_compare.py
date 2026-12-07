import argparse
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figmeta

figmeta.install()

GNINA_ORANGE = "#eb6834"
GPDOCK_BLUE = "#2a78d6"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
GRID = "#dcdbd6"
REF_ZN_O = 2.24
REF_ZN_O_SURVEY = 1.97


def pick_column(fields, wanted, path, label):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers are: %s"
                     % (path, label, ", ".join(fields)))


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def load_gnina(path, dist_col, comp_col):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        dcol = dist_col or pick_column(
            fields, ["dist", "zn_dist", "distance", "min_dist", "nearest", "donor_min",
                     "zn_distance", "nearest_dist"], path, "distance")
        ccol = comp_col or None
        if not ccol:
            for cand in ("compound", "name", "title", "ligand"):
                if cand in fields:
                    ccol = cand
                    break
        best = {}
        loose = []
        for row in reader:
            d = to_float(row.get(dcol))
            if d is None:
                continue
            if ccol:
                key = row.get(ccol) or ""
                if key not in best or d < best[key]:
                    best[key] = d
            else:
                loose.append(d)
    if ccol:
        print("GNINA: %d compounds, closest approach per compound from column '%s'"
              % (len(best), dcol))
        return sorted(best.values())
    print("GNINA: no compound column found; using every row of '%s' as-is (%d values)"
          % (dcol, len(loose)))
    return sorted(loose)


def load_gpdock(path):
    out = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            if not row["status"].startswith("ok"):
                continue
            if row.get("has_donor") == "no":
                continue
            d = to_float(row.get("donor_min"))
            if d is not None:
                out.append(d)
    print("GPDOCK: %d compounds with a clash-free coordinating pose" % len(out))
    return sorted(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gnina", default="results/zn_distances.csv")
    ap.add_argument("--gpdock", default="results/zn_distances_gpdock_ens.csv")
    ap.add_argument("--gnina-dist-col", default="")
    ap.add_argument("--gnina-compound-col", default="")
    ap.add_argument("--out", default="figures/fig_method_compare")
    ap.add_argument("--xmax", type=float, default=6.0)
    ap.add_argument("--bin", type=float, default=0.1)
    args = ap.parse_args()

    for path in (args.gnina, args.gpdock):
        if not os.path.exists(path):
            raise SystemExit("missing " + path)

    gn = load_gnina(args.gnina, args.gnina_dist_col, args.gnina_compound_col)
    gp = load_gpdock(args.gpdock)
    if not gn or not gp:
        raise SystemExit("one of the two inputs produced no distances")

    xmin = 1.8
    edges = []
    x = xmin
    while x <= args.xmax + 1e-9:
        edges.append(round(x, 4))
        x += args.bin

    def inside(vals):
        return [v for v in vals if xmin <= v <= args.xmax]

    gn_in, gp_in = inside(gn), inside(gp)
    gn_out, gp_out = len(gn) - len(gn_in), len(gp) - len(gp_in)

    fig, ax = plt.subplots(figsize=(7.8, 4.9))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    wn = [100.0 / len(gn)] * len(gn_in)
    wp = [100.0 / len(gp)] * len(gp_in)
    ax.hist(gn_in, bins=edges, weights=wn, color=GNINA_ORANGE, alpha=0.85,
            edgecolor="white", linewidth=0.6, zorder=3,
            label="GNINA (CNN docking), n=%d" % len(gn))
    ax.hist(gp_in, bins=edges, weights=wp, color=GPDOCK_BLUE, alpha=0.85,
            edgecolor="white", linewidth=0.6, zorder=4,
            label="GPDOCK (geometry-based), n=%d" % len(gp))

    ax.axvline(REF_ZN_O, color=INK, linewidth=1.4, linestyle=(0, (4, 3)), zorder=5,
               label="Zn–O in the 2Y2B product state, %.2f Å (measured)" % REF_ZN_O)
    ax.axvline(REF_ZN_O_SURVEY, color=INK_SOFT, linewidth=1.0, linestyle=":", zorder=5,
               label="survey mean, %.2f Å (literature, not a project structure)" % REF_ZN_O_SURVEY)

    gn_below = sum(1 for v in gn if v < REF_ZN_O)
    gp_below = sum(1 for v in gp if v < REF_ZN_O)
    gn_below_s = sum(1 for v in gn if v < REF_ZN_O_SURVEY)
    gp_below_s = sum(1 for v in gp if v < REF_ZN_O_SURVEY)
    gp_sorted = sorted(gp)
    gp_p10 = gp_sorted[len(gp_sorted) // 10]
    gp_p90 = gp_sorted[(9 * len(gp_sorted)) // 10]
    gn_min = min(gn)
    gn_med = sorted(gn)[len(gn) // 2]
    gp_med = sorted(gp)[len(gp) // 2]

    ax.set_xlim(xmin, args.xmax)
    ax.set_xlabel("closest ligand O/N/S to the catalytic zinc, per compound (Å)",
                  fontsize=10, color=INK_SOFT)
    ax.set_ylabel("% of that method's compounds", fontsize=10, color=INK_SOFT)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(axis="both", length=0, labelsize=9, colors=INK_SOFT)

    leg = ax.legend(loc="upper right", frameon=False, fontsize=10)
    for text in leg.get_texts():
        text.set_color(INK)

    fig.text(0.013, 0.945,
             "The same compounds, the same zinc, two docking methods",
             fontsize=12, color=INK, ha="left", va="top")
    fig.text(0.013, 0.027,
             "GNINA (October protocol): %d compounds, median %.2f Å, closest %.2f Å.\n"
             "GPDOCK: %d compounds, median %.2f Å, 10th to 90th percentile %.2f to %.2f Å.\n"
             "Below the measured %.2f Å: GNINA %d, GPDOCK %d. Below the %.2f Å survey mean: GNINA %d, GPDOCK %d.\n"
             "Each distribution is scaled to its own compound count, since the two sets differ in size.\n"
             "Beyond %.1f Å and not shown: %d GNINA compounds (%.0f%%), %d GPDOCK (%.0f%%).\n"
             "GNINA has no metal term, so its contacts stop at the steric limit. GPDOCK places donor atoms by\n"
             "metal-site geometry, so its distances reflect that placement rule and are not a per-compound\n"
             "prediction. Neither distribution ranks compounds."
             % (len(gn), gn_med, gn_min, len(gp), gp_med, gp_p10, gp_p90,
                REF_ZN_O, gn_below, gp_below, REF_ZN_O_SURVEY, gn_below_s, gp_below_s,
                args.xmax, gn_out, 100.0 * gn_out / len(gn), gp_out, 100.0 * gp_out / len(gp)),
             fontsize=7.6, color=INK_SOFT, va="bottom")

    fig.subplots_adjust(left=0.095, right=0.985, top=0.86, bottom=0.46)
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    fig.savefig(args.out + ".png", dpi=300, facecolor="white")
    fig.savefig(args.out + ".pdf", facecolor="white")
    print("wrote %s.png and %s.pdf" % (args.out, args.out))
    print("  GNINA  n=%d  median %.2f  min %.2f  below %.2f: %d  below %.2f: %d"
          % (len(gn), gn_med, gn_min, REF_ZN_O, gn_below, REF_ZN_O_SURVEY, gn_below_s))
    print("  GPDOCK n=%d  median %.2f  p10 %.2f  p90 %.2f  below %.2f: %d  below %.2f: %d"
          % (len(gp), gp_med, gp_p10, gp_p90, REF_ZN_O, gp_below, REF_ZN_O_SURVEY, gp_below_s))
    print("  beyond %.1f A, not plotted: GNINA %d, GPDOCK %d" % (args.xmax, gn_out, gp_out))


if __name__ == "__main__":
    main()
