import argparse
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figmeta

figmeta.install()
from matplotlib.lines import Line2D

CHEL = "#2a78d6"
NONE = "#eb6834"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
INK_MUTED = "#86847f"
GRID = "#dcdbd6"
BAND = "#eef1f4"
SURFACE = "#fcfcfb"
REF = 2.24

ORDER = ["galloyl / pyrogallol", "salicylate", "catechol", "alpha-hydroxy acid",
         "thiol", "beta-diketone / enol", "salicylaldehyde"]
SHORT = {"galloyl / pyrogallol": "galloyl", "alpha-hydroxy acid": "α-hydroxy acid",
         "beta-diketone / enol": "β-diketone"}


def med(v):
    return sorted(v)[len(v) // 2] if v else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--dist", default="results/zn_distances.csv")
    ap.add_argument("--out", default="figures/fig_zbg_motifs_amiE")
    ap.add_argument("--xmax", type=float, default=7.4)
    args = ap.parse_args()

    for p in (args.census, args.map, args.dist):
        if not os.path.exists(p):
            sys.exit("missing " + p)

    cen = {r["compound"].strip(): r for r in csv.DictReader(open(args.census))}
    titles = {r["title"].strip(): r["compound"].strip()
              for r in csv.DictReader(open(args.map))}
    rows = list(csv.DictReader(open(args.dist)))
    dcol = next(c for c in ("dist", "zn_dist", "min_dist", "distance") if c in rows[0])

    best = {}
    for r in rows:
        m = re.match(r"^\d+_(.+)$", (r.get("pose_id") or "").strip())
        t = m.group(1) if m else (r.get("pose_id") or "").strip()
        comp = titles.get(t)
        if comp is None or comp not in cen:
            continue
        try:
            d = float(r[dcol])
        except (TypeError, ValueError):
            continue
        if comp not in best or d < best[comp]:
            best[comp] = d

    bars = []
    for motif in ORDER:
        vals = [d for c, d in best.items()
                if motif in (cen[c].get("strong_zbg") or "")]
        if vals:
            bars.append({"label": SHORT.get(motif, motif), "med": med(vals),
                         "n": len(vals), "chel": True})
    none_vals = [d for c, d in best.items() if not cen[c].get("strong_zbg")]
    bars.append({"label": "no chelating motif", "med": med(none_vals),
                 "n": len(none_vals), "chel": False})

    bars.sort(key=lambda b: b["med"])
    for b in bars:
        print("%-22s n=%4d  median %.2f A" % (b["label"], b["n"], b["med"]))

    chel_vals = [d for c, d in best.items() if cen[c].get("strong_zbg")]
    from auc_lib import auc as _auc
    _scores = [-d for d in chel_vals] + [-d for d in none_vals]
    _labels = [1] * len(chel_vals) + [0] * len(none_vals)
    chel_auc = _auc(_scores, _labels, min_group=3)
    print("rank AUC, chelating motif closer than no motif: %.3f (n=%d vs %d), distances from %s"
          % (chel_auc, len(chel_vals), len(none_vals), args.dist))
    n_compounds = len(best)

    fig, ax = plt.subplots(figsize=(8.0, 0.56 * len(bars) + 2.7))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    ax.axvspan(2.4, 2.8, color=BAND, zorder=0)
    ax.text(2.6, len(bars) - 0.34, "2.4–2.8 Å\nbenchmark actives", ha="center",
            va="bottom", fontsize=8, color=INK_MUTED, linespacing=1.35)
    ax.axvline(REF, color=INK_SOFT, lw=1.2, ls=(0, (4, 3)), zorder=2)
    ax.text(REF - 0.07, -0.75, "Zn–O in 2Y2B, %.2f Å" % REF, ha="right", va="bottom",
            fontsize=8, color=INK_MUTED, linespacing=1.35)

    for i, b in enumerate(bars):
        c = CHEL if b["chel"] else NONE
        ax.plot([1.6, b["med"]], [i, i], color=GRID, lw=2, zorder=3,
                solid_capstyle="round")
        ax.plot(b["med"], i, "o", ms=10, color=c, zorder=5,
                markeredgecolor=SURFACE, markeredgewidth=2)
        ax.text(b["med"] + 0.13, i, "%.2f  (n=%d)" % (b["med"], b["n"]),
                ha="left", va="center", fontsize=8.5, color=INK)

    ax.set_yticks(range(len(bars)))
    ax.set_yticklabels([b["label"] for b in bars], fontsize=10, color=INK)
    ax.set_ylim(-0.8, len(bars) + 0.2)
    ax.set_xlim(1.6, args.xmax)
    ax.set_xlabel("median closest approach to the AmiE catalytic zinc (Å)",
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
        Line2D([], [], marker="o", ls="", ms=9, color=CHEL, label="chelating motif"),
        Line2D([], [], marker="o", ls="", ms=9, color=NONE, label="no chelating motif"),
    ], loc="lower right", frameon=False, fontsize=9.5)
    for t in leg.get_texts():
        t.set_color(INK)

    fig.text(0.013, 0.97,
             "Closest approach to the AmiE zinc, grouped by metal-binding motif",
             fontsize=12.5, color=INK, ha="left", va="top")
    fig.text(0.013, 0.925,
             "%d food-additive compounds, October pose set (%s)." % (n_compounds, args.dist),
             fontsize=9.5, color=INK_SOFT, ha="left", va="top")
    fig.text(0.013, 0.022,
             "Rank AUC for chelating-motif compounds sitting closer than the rest: %.3f on this pose set (n=%d vs %d).\n"
             "docs/2026-10-21_seed_variance_and_pockets.md retracts the 0.700 once quoted here. The canonical re-dock does not\n"
             "reproduce a chelator signal (docs/screen_compare.md), so this describes the October poses and is not evidence\n"
             "of chelator enrichment. Thiols here are long-chain flavour mercaptans."
             % (chel_auc, len(chel_vals), len(none_vals)),
             fontsize=8, color=INK_MUTED, ha="left", va="bottom")

    fig.subplots_adjust(left=0.235, right=0.985, top=0.86, bottom=0.25)
    d = os.path.dirname(args.out)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.savefig(args.out + ".png", dpi=300, facecolor=SURFACE)
    fig.savefig(args.out + ".pdf", facecolor=SURFACE)
    print()
    print("wrote %s.png and %s.pdf" % (args.out, args.out))


if __name__ == "__main__":
    main()
