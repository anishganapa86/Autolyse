import csv
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figmeta

figmeta.install()

import refs

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
BASE = "#c3c2b7"

CACHE = "results/pose_metrics.csv"
REFCACHE = "results/pose_metrics_refs.csv"
OUT = "results/fig_two_arm.png"

SERIES = [
    ("lib", "Purchasable food compounds", MUTED, "o"),
    ("gal", "Gallate series", INK2, "s"),
    ("r6", "Round-6 designs", FOCUS, "^"),
]

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
                     "axes.labelsize": 11, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})


def read(path):
    if not os.path.exists(path):
        sys.exit("missing %s; run from the repo root" % path)
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def num(row, key):
    try:
        return float(row[key])
    except (KeyError, ValueError):
        return float("nan")


def main():
    rows = read(CACHE)
    ref_rows = read(REFCACHE)
    print("read %s: %d rows; sources %s" % (CACHE, len(rows), {s: sum(1 for r in rows if r["src"] == s) for s, *_ in SERIES}))
    print("read %s: %d reference rows" % (REFCACHE, len(ref_rows)))
    print("zinc references from scripts/refs.py: measured Zn-O in 2Y2B %.2f A, survey mean %.2f A" % (refs.REF_ZN_O, refs.REF_ZN_O_SURVEY))
    print()

    fig, ax = plt.subplots(figsize=(11.4, 7.0))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.91, bottom=0.36)
    ax.grid(True, color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)

    ax.axvline(refs.REF_ZN_O, color=INK, linewidth=1.3, linestyle=(0, (4, 3)), zorder=2)
    ax.axvline(refs.REF_ZN_O_SURVEY, color=INK3, linewidth=1.0, linestyle=":", zorder=2)
    ax.text(refs.REF_ZN_O + 0.04, 101.5, "Zn–O in the 2Y2B product state, %.2f Å (measured)" % refs.REF_ZN_O,
            ha="left", va="bottom", fontsize=9, color=INK)
    ax.text(refs.REF_ZN_O_SURVEY - 0.025, 55, "survey mean %.2f Å (literature)" % refs.REF_ZN_O_SURVEY,
            ha="right", va="center", rotation=90, fontsize=8, color=INK3)

    ref_lines = []
    for rr in ref_rows:
        lab = rr["label"]
        ov = 100 * num(rr, "overlap")
        if lab.startswith("MUB residue only"):
            ref_lines.append(("MUB sugar alone, %.0f%%" % ov, ov))
        elif lab.startswith("2Y2B product"):
            ref_lines.append(("2Y2B product state, %.0f%%" % ov, ov))
        elif lab.startswith("FULL muropeptide"):
            ref_lines.append(("full 4KNL substrate, %.0f%%" % ov, ov))
    for text, ov in ref_lines:
        ax.axhline(ov, color=BASE, linewidth=1.0, linestyle=(0, (2, 3)), zorder=1)
        ax.text(6.97, ov + 0.8, text, ha="right", va="bottom", fontsize=8.5, color=INK3)

    print("%-7s %-34s %8s %9s %4s  %s" % ("series", "compound", "dz (A)", "overlap %", "HA", "pose mode"))
    summary = []
    allx, ally, allha = [], [], []
    for src, label, color, marker in SERIES:
        sel = [r for r in rows if r["src"] == src]
        sel.sort(key=lambda r: num(r, "dz"))
        x = np.array([num(r, "dz") for r in sel])
        y = np.array([100 * num(r, "overlap") for r in sel])
        ha = np.array([num(r, "nha") for r in sel])
        for r, xi, yi, hi in zip(sel, x, y, ha):
            print("%-7s %-34s %8.2f %9.1f %4.0f  %s" % (src, re.sub(r"^\d+_", "", r["name"])[:34], xi, yi, hi, r["mode"]))
        ax.scatter(x, y, s=18 + 7 * ha, color=color, marker=marker, alpha=0.82, linewidth=0.6,
                   edgecolor=SURFACE, zorder=4, label="%s (n=%d)" % (label, len(sel)))
        summary.append((label, len(sel), float(np.median(x)), float(x.min()), int((x < refs.REF_ZN_O).sum()),
                        float(np.median(y)), float(np.median(ha))))
        allx.extend(x.tolist())
        ally.extend(y.tolist())
        allha.extend(ha.tolist())
    print()
    print("%-30s %3s %10s %10s %12s %12s %10s" % ("series", "n", "median dz", "min dz", "dz < 2.24 A", "median ovl %", "median HA"))
    for lab, n, mdz, mn, nb, mov, mha in summary:
        print("%-30s %3d %10.2f %10.2f %12d %12.1f %10.0f" % (lab, n, mdz, mn, nb, mov, mha))

    xs = np.array(allx)
    ys = np.array(ally)
    hs = np.array(allha)
    def rank(v):
        order = v.argsort(kind="mergesort")
        r = np.empty(len(v))
        r[order] = np.arange(len(v))
        for val in np.unique(v):
            m = v == val
            r[m] = r[m].mean()
        return r
    rho = float(np.corrcoef(rank(ys), rank(hs))[0, 1])
    print()
    print("Spearman, subsite overlap against heavy-atom count, all %d compounds: %+.2f" % (len(ys), rho))

    ax.set_xlim(1.62, 7.0)
    ax.set_ylim(0, 107)
    ax.set_xlabel("Closest ligand heavy atom to the catalytic zinc (Å), mean over 5 seeds")
    ax.set_ylabel("Subsite overlap (% of close contacts)")
    ax.set_title("Zinc approach and subsite overlap: food compounds, gallates and designs", loc="left")
    leg = ax.legend(loc="upper left", bbox_to_anchor=(0.30, 0.86), fontsize=10, markerscale=0.6, labelcolor=INK2)
    for h in leg.legend_handles:
        h.set_sizes([60])

    foot = [
        "Pose set: subsite, canonical protocol (GNINA v1.3.3, receptor 9DGX, custom zinc term at weight 0.50, no CNN rescoring), seeds 0–4, averaged per compound.",
        "Source table: %s." % CACHE,
        "Closest zinc approach is the nearest ligand heavy atom of any element. Subsite overlap is the share of ligand–protein heavy-atom pairs within 4.0 Å that fall on the eight declared subsite residues",
        "(62, 63, 64, 68, 72, 75, 76, 88; a declared set, not contact-derived). Marker area is proportional to heavy-atom (HA) count; Spearman correlation of overlap with HA across all 55 compounds is %+.2f." % rho,
        "MUB is the sugar residue of the 4KNL substrate placement superposed on AmiE; grey dashed lines are the overlap of that placement and of the 2Y2B product state, shown for scale.",
        "Not shown: the 1,389-compound canonical library screen and the 118 designs. Their pose-derived metrics are not in the cached table; they can be added once the pose-based gate tables exist.",
        "Nothing here has been tested against AmiE activity; a pose position is a docking outcome, not a binding result.",
    ]
    for i, t in enumerate(foot):
        fig.text(0.013, 0.215 - 0.031 * i, t, ha="left", va="top", fontsize=8.5, color=INK2)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    fig.savefig(OUT, dpi=200)
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
