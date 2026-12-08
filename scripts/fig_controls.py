import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import figmeta
    figmeta.install()
except ImportError:
    pass

DONOR_BLUE = "#2a78d6"
CONTROL_ORANGE = "#eb6834"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
GRID = "#dcdbd6"

ORDER = [
    ("shortlist", "GNINA shortlist", "donor"),
    ("library control", "Random library sample", "donor"),
    ("reference", "Known chelators", "donor"),
    ("no-donor control", "Library compounds\nwith no O, N or S", "control"),
    ("hydrocarbon control", "Hydrocarbons\n(external negatives)", "control"),
]


def load(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpdock", default="results/zn_distances_gpdock_ens.csv")
    ap.add_argument("--out", default="figures/fig_gpdock_controls")
    ap.add_argument("--title", default="Only compounds with an O, N or S reach the zinc \u2014 but nearly all of them do")
    args = ap.parse_args()

    if not os.path.exists(args.gpdock):
        raise SystemExit("missing " + args.gpdock)
    rows = load(args.gpdock)

    groups = {}
    for r in rows:
        groups.setdefault(r["group"], []).append(r)

    labels, fracs, counts, kinds = [], [], [], []
    for key, label, kind in ORDER:
        sel = groups.get(key)
        if not sel:
            continue
        coord = [r for r in sel
                 if r["status"].startswith("ok") and to_float(r["donor_min"]) is not None]
        labels.append(label)
        fracs.append(100.0 * len(coord) / len(sel))
        counts.append((len(coord), len(sel)))
        kinds.append(kind)

    if not labels:
        raise SystemExit("no recognised groups in " + args.gpdock)

    fig, ax = plt.subplots(figsize=(7.6, 3.9))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    ypos = list(range(len(labels)))[::-1]
    colors = [DONOR_BLUE if k == "donor" else CONTROL_ORANGE for k in kinds]
    bars = ax.barh(ypos, fracs, height=0.52, color=colors, zorder=3)

    for y, frac, (hit, total) in zip(ypos, fracs, counts):
        if frac >= 8:
            ax.text(frac - 1.6, y, "%d of %d" % (hit, total), va="center", ha="right",
                    color="white", fontsize=9.5, zorder=4)
            ax.text(frac + 1.8, y, "%.0f%%" % frac, va="center", ha="left",
                    color=INK, fontsize=10.5, fontweight="bold", zorder=4)
        else:
            ax.text(1.8, y, "0 of %d" % total, va="center", ha="left",
                    color=INK, fontsize=10.5, fontweight="bold", zorder=4)

    for b in bars:
        if b.get_width() < 0.6:
            b.set_width(0.6)

    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=10, color=INK)
    ax.set_xlim(0, 112)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0", "25", "50", "75", "100%"], fontsize=9, color=INK_SOFT)
    ax.set_xlabel("compounds reaching zinc coordination geometry", fontsize=10, color=INK_SOFT)
    ax.xaxis.grid(True, color=GRID, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="both", length=0)

    fig.text(0.013, 0.945, args.title, fontsize=12, color=INK, ha="left", va="top")
    fig.text(0.013, 0.025,
             "GPDOCK, 5 cached conformers per compound. A compound counts as reaching coordination if any\n"
             "conformer yields a pose with no atom inside 1.90 Å of the zinc and no non-O/N/S heavy atom inside 2.60 Å.\n"
             "Orange groups contain no oxygen, nitrogen or sulfur and so cannot coordinate zinc.",
             fontsize=7.6, color=INK_SOFT, va="bottom")

    fig.subplots_adjust(left=0.27, right=0.985, top=0.84, bottom=0.30)
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    fig.savefig(args.out + ".png", dpi=300, facecolor="white")
    fig.savefig(args.out + ".pdf", facecolor="white")
    print("wrote %s.png and %s.pdf" % (args.out, args.out))
    for label, frac, (hit, total) in zip(labels, fracs, counts):
        print("  %-34s %3d/%3d  %5.1f%%" % (label.replace("\n", " "), hit, total, frac))


if __name__ == "__main__":
    main()
