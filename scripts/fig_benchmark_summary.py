import argparse
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

try:
    import figmeta
    figmeta.install()
except ImportError:
    pass

ACTIVE = "#2a78d6"
DECOY = "#eb6834"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
INK_MUTED = "#86847f"
GRID = "#dcdbd6"
BAND = "#eef1f4"
SURFACE = "#fcfcfb"
REF_ZN_O = 2.24

TARGETS = [
    ("HDAC8 (DUD-E)", "benchmark/hdac8/labels_stage1.csv", "results/zn_distances_hdac8.csv"),
    ("ADAM17", "benchmark/adam17_dekois/labels_stage1.csv", "results/zn_distances_adam17.csv"),
    ("ACE2", "benchmark/ace2_dekois/labels_stage1.csv", "results/zn_distances_ace2_dekois.csv"),
    ("HDAC8 (DEKOIS)", "benchmark/hdac8_dekois/labels_stage1.csv", "results/zn_distances_hdac8_dekois.csv"),
    ("ACE", "benchmark/ace_dekois/labels_stage1.csv", "results/zn_distances_ace.csv"),
    ("QPCT", "benchmark/qpct_dekois/labels_stage1.csv", "results/zn_distances_qpct_dekois.csv"),
]


def as_label(value, key):
    v = (value or "").strip().lower()
    if v in ("1", "active", "a", "true", "yes"):
        return 1
    if v in ("0", "decoy", "d", "false", "no"):
        return 0
    if key.upper().startswith("A_"):
        return 1
    if key.upper().startswith("D_"):
        return 0
    return None


def variants(value):
    value = (value or "").strip()
    out = [value, os.path.splitext(value)[0], os.path.splitext(os.path.basename(value))[0]]
    for s in list(out):
        out.append(re.sub(r"_(pose)?\d+$", "", s))
        out.append(re.sub(r"^\d+_", "", s))
    return [v for v in dict.fromkeys(out) if v]


def load(labels_path, dist_path):
    lab_rows = list(csv.DictReader(open(labels_path)))
    lf = list(lab_rows[0].keys())
    name_col = next(c for c in ("name", "compound", "id") if c in lf)
    lab_col = next((c for c in ("label", "active", "class") if c in lf), None)
    labels = {}
    for r in lab_rows:
        k = (r[name_col] or "").strip()
        v = as_label(r[lab_col] if lab_col else "", k)
        if k and v is not None:
            labels[k] = v
    rows = list(csv.DictReader(open(dist_path)))
    dcol = next(c for c in ("dist", "zn_dist", "min_dist", "distance") if c in rows[0])
    col = next((c for c in ("pose_id", "compound", "name") if c in rows[0]
                and sum(1 for r in rows if any(v in labels for v in variants(r[c]))) > 0), None)
    if col is None:
        return [], []
    per = {}
    for r in rows:
        k = next((v for v in variants(r[col]) if v in labels), None)
        if k is None:
            continue
        try:
            d = float(r[dcol])
        except (TypeError, ValueError):
            continue
        if k not in per or d < per[k]:
            per[k] = d
    act = sorted(d for k, d in per.items() if labels[k] == 1)
    dec = sorted(d for k, d in per.items() if labels[k] == 0)
    return act, dec


def med(v):
    return sorted(v)[len(v) // 2] if v else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="figures/fig_shell_across_targets")
    ap.add_argument("--xmax", type=float, default=7.2)
    args = ap.parse_args()

    rows = []
    for label, lp, dp in TARGETS:
        if not (os.path.exists(lp) and os.path.exists(dp)):
            print("skipping %s (missing %s)" % (label, lp if not os.path.exists(lp) else dp))
            continue
        act, dec = load(lp, dp)
        if not act or not dec:
            print("skipping %s (join produced nothing)" % label)
            continue
        rows.append({"label": label, "act": med(act), "dec": med(dec),
                     "n_act": len(act), "n_dec": len(dec),
                     "n_below": sum(1 for d in act if d < REF_ZN_O)})
        print("%-16s actives %5.2f (n=%d)   decoys %5.2f (n=%d)"
              % (label, rows[-1]["act"], len(act), rows[-1]["dec"], len(dec)))
    if not rows:
        sys.exit("no targets loaded")

    rows.sort(key=lambda r: r["act"])
    y = list(range(len(rows)))

    fig, ax = plt.subplots(figsize=(8.0, 0.62 * len(rows) + 2.6))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    ax.axvspan(2.4, 2.8, color=BAND, zorder=0)
    ax.text(2.6, len(rows) - 0.34, "2.4–2.8 Å", ha="center", va="bottom",
            fontsize=8.5, color=INK_MUTED)
    ax.axvline(REF_ZN_O, color=INK_SOFT, lw=1.2, ls=(0, (4, 3)), zorder=2)
    ax.text(REF_ZN_O + 0.07, -0.66, "Zn–O %.2f Å\n(2Y2B cleaved-product complex)" % REF_ZN_O,
            ha="left", va="center", fontsize=8.5, color=INK_SOFT, linespacing=1.3)

    for i, r in enumerate(rows):
        lo, hi = sorted((r["act"], r["dec"]))
        ax.plot([lo, hi], [i, i], color=GRID, lw=2, zorder=3,
                solid_capstyle="round")
        ax.plot(r["dec"], i, "o", ms=10, color=DECOY, zorder=4,
                markeredgecolor=SURFACE, markeredgewidth=2)
        ax.plot(r["act"], i, "o", ms=10, color=ACTIVE, zorder=5,
                markeredgecolor=SURFACE, markeredgewidth=2)
        ax.text(r["act"], i + 0.30, "%.2f" % r["act"], ha="center", va="bottom",
                fontsize=8.5, color=INK)
        if abs(r["dec"] - r["act"]) > 0.25:
            ax.text(min(r["dec"], args.xmax - 0.05), i + 0.30, "%.2f" % r["dec"],
                    ha="center", va="bottom", fontsize=8.5, color=INK)

    ax.set_yticks(y)
    ax.set_yticklabels([r["label"] for r in rows], fontsize=10, color=INK)
    ax.set_ylim(-1.1, len(rows) - 0.1)
    ax.set_xlim(1.6, args.xmax)
    ax.set_xlabel("median closest ligand O/N/S to the catalytic zinc (Å)",
                  fontsize=10, color=INK_SOFT)
    ax.xaxis.grid(True, color=GRID, lw=0.8, zorder=1)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="both", length=0, labelsize=9, colors=INK_SOFT)
    for t in ax.get_yticklabels():
        t.set_color(INK)

    leg = ax.legend(handles=[
        Line2D([], [], marker="o", ls="", ms=9, color=ACTIVE, label="known actives"),
        Line2D([], [], marker="o", ls="", ms=9, color=DECOY, label="decoys"),
    ], loc="lower right", frameon=False, fontsize=9.5)
    for t in leg.get_texts():
        t.set_color(INK)

    fig.text(0.013, 0.97, "Known zinc binders land just outside coordination distance",
             fontsize=12.5, color=INK, ha="left", va="top")
    far = max(rows, key=lambda r: r["act"])
    rest = [r["act"] for r in rows if r is not far]
    n_below = sum(r["n_below"] for r in rows)
    n_all = sum(r["n_act"] for r in rows)
    sub = ("Median closest approach of known actives: %.2f–%.2f Å on %d of %d targets, %.2f Å on %s.\n"
           "%d of %d actives have a pose inside the %.2f Å reference."
           % (min(rest), max(rest), len(rest), len(rows), far["act"], far["label"],
              n_below, n_all, REF_ZN_O))
    print(sub)
    fig.text(0.013, 0.925, sub, fontsize=9.5, color=INK_SOFT, ha="left", va="top", linespacing=1.35)
    gap_hi = max(rows, key=lambda r: r["dec"] - r["act"])
    gap_lo = min(rows, key=lambda r: r["dec"] - r["act"])
    fig.text(0.013, 0.022,
             "Each point is the median over that target's compounds, taking each compound's closest pose. "
             "October protocol: CNN rescoring, no metal term.\nThe gap between the two points is what "
             "distance-based ranking can detect: %.2f Å on %s and %.2f Å on %s."
             % (gap_hi["dec"] - gap_hi["act"], gap_hi["label"], gap_lo["dec"] - gap_lo["act"], gap_lo["label"]),
             fontsize=8, color=INK_MUTED, ha="left", va="bottom")

    fig.subplots_adjust(left=0.19, right=0.985, top=0.83, bottom=0.20)
    d = os.path.dirname(args.out)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.savefig(args.out + ".png", dpi=300, facecolor=SURFACE)
    fig.savefig(args.out + ".pdf", facecolor=SURFACE)
    print()
    print("wrote %s.png and %s.pdf" % (args.out, args.out))


if __name__ == "__main__":
    main()
