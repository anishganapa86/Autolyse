import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figmeta

FOCUS = "#2a78d6"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
BASE = "#c3c2b7"

EDGES = [12, 18, 25]
BAND_TITLES = ["12 or fewer heavy atoms", "13 to 18 heavy atoms", "19 to 25 heavy atoms", "26 or more heavy atoms"]
SERIES = [
    ("round-6 designs", "round-6 designs", "o", FOCUS, (9, 9), "left"),
    ("round-4 designs", "round-4 designs (other protocol, states)", "D", INK3, (-9, -11), "right"),
    ("purchasables", "purchasable compounds", "s", INK3, (9, -11), "left"),
    ("gallate series", "gallates", "^", INK3, (9, 9), "left"),
]
TICKS = [1, 3, 10, 30, 100, 300]


def band_index(h):
    return np.searchsorted(EDGES, np.asarray(h), side="left")


def draw_curve(pool, boot, rng):
    n = len(pool)
    order = np.argsort(rng.random((boot, n)), axis=1)
    run_min = np.minimum.accumulate(pool[order], axis=1)
    return np.arange(1, n + 1), np.percentile(run_min, [5, 50, 95], axis=0)


def closest_in_band(gc, key, b):
    sub = gc[(gc.series == key) & gc.raw_gate.notna()]
    sub = sub[band_index(sub.n_heavy) == b]
    if sub.empty:
        return None
    i = sub.raw_gate.idxmin()
    return len(sub), float(sub.raw_gate[i]), int(sub.n_heavy[i])


def build(results, boot, seed):
    rng = np.random.default_rng(seed)
    gc = pd.read_csv(os.path.join(results, "gate_comparison.csv"))
    lib = gc[(gc.series == "library") & gc.raw_gate.notna()]
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
                         "axes.labelsize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9,
                         "legend.fontsize": 9, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                         "text.color": INK, "axes.edgecolor": INK3, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2, "savefig.facecolor": SURFACE,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.8))
    numbers = {}
    ymax = 6.0
    for b, ax in enumerate(axes.ravel()):
        pool = np.sort(lib.raw_gate.values[band_index(lib.n_heavy.values) == b].astype(float))
        n, q = draw_curve(pool, boot, rng)
        ax.fill_between(n, q[0], q[2], color=FAINT, lw=0)
        ax.plot(n, q[1], color=INK3, lw=1.8)
        ax.axhline(2.5, color=INK2, lw=1.0, ls=(0, (4, 3)))
        lib_row = lib[band_index(lib.n_heavy.values) == b]
        i = lib_row.raw_gate.idxmin()
        numbers["library_band_%d" % b] = {"compounds_with_ring": int(len(pool)), "closest": round(float(pool.min()), 3),
                                          "closest_heavy_atoms": int(lib_row.n_heavy[i]),
                                          "median_of_closest_n9": round(float(q[1][min(8, len(pool) - 1)]), 3),
                                          "p05_p95_of_closest_n9": [round(float(q[0][min(8, len(pool) - 1)]), 3), round(float(q[2][min(8, len(pool) - 1)]), 3)]}
        print("%s: %d library compounds with a ring, closest %.3f A (HA %d); 9 random draws: median closest %.3f A, 5th to 95th %.3f to %.3f A" %
              (BAND_TITLES[b], len(pool), pool.min(), lib_row.n_heavy[i], q[1][min(8, len(pool) - 1)],
               q[0][min(8, len(pool) - 1)], q[2][min(8, len(pool) - 1)]))
        for key, label, marker, color, off, ha in SERIES:
            hit = closest_in_band(gc, key, b)
            if hit is None:
                continue
            cnt, dist, ha_count = hit
            ax.plot([cnt], [dist], marker=marker, ms=9, mfc=color, mec=INK, mew=0.9, ls="none", zorder=6, clip_on=False)
            ax.annotate("HA %d" % ha_count, (cnt, dist), xytext=off, textcoords="offset points", fontsize=9,
                        color=INK2, ha=ha, va="center", zorder=7,
                        bbox=dict(boxstyle="round,pad=0.12", fc=SURFACE, ec="none", alpha=0.85))
            numbers["%s_band_%d" % (key, b)] = {"compounds_with_ring": cnt, "closest": round(dist, 3), "closest_heavy_atoms": ha_count}
            print("  %-16s %3d compounds in the band, closest %.3f A (HA %d)" % (key, cnt, dist, ha_count))
        ax.set_xscale("log")
        ticks = [t for t in TICKS if t <= len(pool) * 1.2]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%d" % v))
        ax.set_xlim(0.8, len(pool) * 1.35)
        ax.set_ylim(0, ymax)
        ax.set_title("%s, %d compounds" % (BAND_TITLES[b], len(pool)), loc="left")
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        if b % 2 == 1:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Closest gate distance (Å)")
        if b >= 2:
            ax.set_xlabel("Library compounds drawn at random (log scale)")
    handles = [Patch(facecolor=FAINT, edgecolor="none", label="middle 90% of random draws from the library"),
               Line2D([0], [0], color=INK3, lw=1.8, label="median of random draws"),
               Line2D([0], [0], color=INK2, lw=1.0, ls=(0, (4, 3)), label="2.5 Å within-gate threshold")]
    for key, label, marker, color, off, ha in SERIES:
        handles.append(Line2D([0], [0], marker=marker, ms=9, mfc=color, mec=INK, mew=0.9, ls="none", label=label))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0), columnspacing=1.6)
    fig.suptitle("Drawing more compounds moves the closest distance toward zero by chance alone", x=0.012, ha="left",
                 fontsize=13, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.19, wspace=0.07, hspace=0.3)
    return fig, numbers


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results")
    p.add_argument("--out", default="results/fig_chance_baseline.png")
    p.add_argument("--boot", type=int, default=4000)
    p.add_argument("--seed", type=int, default=20261215)
    a = p.parse_args()
    figmeta.install()
    fig, numbers = build(a.results, a.boot, a.seed)
    figmeta.note("bands_heavy_atoms", "12 or fewer, 13 to 18, 19 to 25, 26 or more")
    figmeta.note("random_draws_per_curve", a.boot)
    figmeta.note("seed", a.seed)
    figmeta.note("threshold_A", 2.5)
    figmeta.note("by_band", numbers)
    fig.savefig(a.out, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
