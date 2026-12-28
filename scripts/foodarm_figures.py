import argparse
import json
import os
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figmeta

figmeta.install()

SIZES = (9, 8, 7)
INK = "#222222"
INK2 = "#6B6B6B"
GATE_LINE = 2.5

SERIES = [
    ("null arm: library", "Library states", "#B8B8B8", "o", 5, 0.45, 1),
    ("random pairings", "Random pairings", "#009E73", "v", 6, 0.28, 2),
    ("head-swap controls", "Head-swap controls", "#E69F00", "^", 6, 0.35, 3),
    ("parts docked alone", "Parts docked alone", "#CC79A7", "D", 16, 0.95, 4),
    ("designs, amide set", "Amide designs", "#56B4E9", "s", 8, 0.65, 5),
    ("designs, ester set", "Ester designs", "#0072B2", "o", 9, 0.80, 6),
    ("null arm: purchasables", "Purchasables", "#333333", "X", 22, 0.95, 7),
    ("null arm: gallates", "Gallates", "#D55E00", "P", 22, 0.95, 8),
]
SET_STYLE = {
    "designs, ester set": ("Ester designs", "#0072B2", "o", True),
    "designs, amide set": ("Amide designs", "#56B4E9", "s", True),
    "designs, all": ("All designs", "#333333", "o", False),
}
ARM_ROWS = [("library", "Library, decides"), ("purchasables", "Purchasables"), ("gallates", "Gallates")]
NULL_FILES = {
    "null arm: library": "results/murnac_gate_library_screen.csv",
    "null arm: purchasables": "results/murnac_gate_library_safe.csv",
    "null arm: gallates": "results/murnac_gate_gallates.csv",
}


def style():
    plt.rcParams.update({
        "font.size": SIZES[0], "axes.labelsize": SIZES[0], "axes.titlesize": SIZES[0],
        "legend.fontsize": SIZES[1], "xtick.labelsize": SIZES[2], "ytick.labelsize": SIZES[2],
        "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "axes.titleweight": "regular", "axes.titlelocation": "left",
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
        "hatch.linewidth": 0.5, "figure.labelsize": SIZES[0],
    })


def panel_letter(ax, letter):
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, fontsize=SIZES[0] + 1, fontweight="bold", va="bottom", ha="right")


def short_pose(ps):
    if not isinstance(ps, str) or not ps:
        return "pose set not recorded"
    parts = []
    for chunk in ps.split("; "):
        name = re.sub(r"\s*\(\d+\)$", "", chunk)
        parts.append(re.sub(r"_?s0 to s4$", "", name).strip())
    if len(parts) == 1 and parts[0].startswith("foodarm_"):
        return parts[0] + "_s0 to s4"
    if all(p.startswith("foodarm_") for p in parts):
        return " + ".join(parts) + ", s0 to s4"
    return ", ".join(parts)


def pose_wrap(text, width=40):
    words = text.split(" ")
    lines, cur = [], ""
    for w in words:
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = (cur + " " + w).strip()
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def load_inputs(d5):
    summary = json.load(open(d5 / "foodarm_d5_summary.json"))
    mol = pd.read_csv(d5 / "foodarm_d5_molecules.csv")
    des = pd.read_csv(d5 / "foodarm_d5_designs.csv")
    vs = pd.read_csv(d5 / "foodarm_d5_series_vs_nulls.csv")
    ser = {r["series"]: r for r in summary["series"]}
    return summary, mol, des, vs, ser


def series_points(mol, des, ser):
    ring = mol[mol["gate_ok"]].copy()
    roles = ring["roles"].fillna("").str.split(";")
    has = lambda r: roles.apply(lambda x: r in x)
    ester = set(des[des["link_set"] == "ester"]["dock_name"])
    amide = set(des[des["link_set"] == "amide"]["dock_name"])
    out = {
        "designs, ester set": ring[ring["name"].isin(ester)],
        "designs, amide set": ring[ring["name"].isin(amide)],
        "head-swap controls": ring[has("head_swap_control")],
        "random pairings": ring[has("random_pair")],
        "parts docked alone": ring[has("part")],
    }
    frames = {k: v[["n_heavy", "all_best"]].rename(columns={"n_heavy": "ha", "all_best": "d"}) for k, v in out.items()}
    for key, path in NULL_FILES.items():
        t = pd.read_csv(path)
        t = t[t["all_best"].notna()]
        frames[key] = t[["n_heavy", "all_best"]].rename(columns={"n_heavy": "ha", "all_best": "d"})
    return frames


def fig_gate_vs_size(frames, ser):
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    rng = np.random.default_rng(20261219)
    handles = []
    for key, label, colour, marker, size, alpha, z in SERIES:
        f = frames[key]
        x = f["ha"].values + rng.uniform(-0.3, 0.3, len(f))
        ax.scatter(x, f["d"].values, s=size, c=colour, marker=marker, alpha=alpha, linewidths=0.0 if marker in "ovs^D" else 0.4,
                   edgecolors="none" if marker in "ovs^D" else colour, zorder=z)
        r = ser[key]
        pose = pose_wrap(short_pose(r["pose_sets"]), 42)
        handles.append(Line2D([0], [0], marker=marker, linestyle="none", markersize=4.6, markerfacecolor=colour, markeredgecolor=colour,
                              label="%s, n = %d\n%s" % (label, len(f), pose)))
        figmeta.note("n_" + re.sub(r"\W+", "_", key), int(len(f)))
        figmeta.note("closest_" + re.sub(r"\W+", "_", key), round(float(f["d"].min()), 3))
        figmeta.note("closest_ha_" + re.sub(r"\W+", "_", key), int(f.loc[f["d"].idxmin(), "ha"]))
        print("%-26s n %5d  closest %.3f Å at HA %d   median %.3f Å" % (key, len(f), f["d"].min(), f.loc[f["d"].idxmin(), "ha"], f["d"].median()))
    ax.axhline(GATE_LINE, color=INK2, lw=0.8, ls=(0, (4, 3)), zorder=0)
    ester = frames["designs, ester set"]
    i = ester["d"].idxmin()
    ax.annotate("best-ranked of %d ester\ndesigns: %.2f Å, %d heavy atoms" % (len(ester), ester.loc[i, "d"], ester.loc[i, "ha"]),
                xy=(ester.loc[i, "ha"], ester.loc[i, "d"]), xytext=(1.04, 0.15), textcoords="axes fraction", fontsize=SIZES[1], color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=2, shrinkB=3), va="bottom", ha="left")
    rnd = frames["random pairings"]
    j = rnd["d"].idxmin()
    ax.annotate("closest of %d random\npairings: %.2f Å, %d heavy atoms" % (len(rnd), rnd.loc[j, "d"], rnd.loc[j, "ha"]),
                xy=(rnd.loc[j, "ha"], rnd.loc[j, "d"]), xytext=(1.04, 0.03), textcoords="axes fraction", fontsize=SIZES[1], color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=2, shrinkB=3), va="bottom", ha="left")
    ax.set_xlabel("Heavy-atom count")
    ax.set_ylabel("Gate distance, all_best (Å)\nlower is closer")
    ticks = [0, 1, 2, GATE_LINE, 3, 4, 5, 6, 7]
    ax.set_yticks(ticks)
    ax.set_yticklabels(["0", "1", "2", "2.5 gate", "3", "4", "5", "6", "7"])
    ax.set_ylim(-0.25, None)
    ax.margins(x=0.03)
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.03, 1.03), labelspacing=0.55, handletextpad=0.5, borderaxespad=0.0)
    fig.subplots_adjust(left=0.1, right=0.6, bottom=0.12, top=0.97)
    return fig


def fig_arms(vs, ser):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
    sets = [s for s in SET_STYLE if s in set(vs["series"])]
    rows = []
    y = 0.0
    for s in sets:
        rows.append((s, "header", y))
        for arm, _ in ARM_ROWS:
            y -= 1.0
            rows.append((s, arm, y))
        y -= 1.9
    stats = [("closest", "Closest member", "closest_p", "closest_shift", "resampled_closest_p05", "resampled_closest_p95", "resampled_closest_median"),
             ("median", "Median", "median_p", "median_shift", "resampled_median_p05", "resampled_median_p95", "resampled_median_median")]
    for k, (ax, (stat, title, pcol, shcol, lo, hi, med)) in enumerate(zip(axes, stats)):
        sub_all = vs[vs["series"].isin(sets)]
        span_vals = np.concatenate([sub_all[lo].values, sub_all[hi].values, sub_all[stat].values, sub_all[med].values])
        pad = 0.035 * float(span_vals.max() - span_vals.min() + 1e-9)
        for s, arm, yy in rows:
            if arm == "header":
                continue
            sel = vs[(vs["series"] == s) & (vs["null_arm"] == arm)]
            if not len(sel):
                continue
            r = sel.iloc[0]
            decides = arm == "library"
            ax.plot([r[lo], r[hi]], [yy, yy], color="#8A8A8A" if decides else "#C9C9C9", lw=5.0 if decides else 3.5, solid_capstyle="butt", zorder=1)
            ax.plot([r[med], r[med]], [yy - 0.28, yy + 0.28], color=INK, lw=1.0, zorder=2)
            label, colour, marker, _ = SET_STYLE[s]
            filled = SET_STYLE[s][3]
            ax.scatter([r[stat]], [yy], s=26, marker=marker, zorder=3, facecolors=colour if filled else "white",
                       edgecolors="white" if filled else colour, linewidths=0.7)
            if decides:
                txt = "p = %s%s" % (("%.4f" % r[pcol]) if r[pcol] >= 1e-4 else ("%.1e" % r[pcol]), " \u2020" if r["pool_limited"] else "")
                ax.text(max(r[hi], r[stat], r[med]) + pad, yy, txt, va="center", ha="left", fontsize=SIZES[1], color=INK)
            figmeta.note("%s_%s_%s_p" % (stat, re.sub(r"\W+", "_", s), arm), float(r[pcol]))
            figmeta.note("%s_%s_%s_shift" % (stat, re.sub(r"\W+", "_", s), arm), float(r[shcol]))
        for s, arm, yy in rows:
            if arm != "header":
                continue
            sel = vs[(vs["series"] == s) & (vs["null_arm"] == "library")]
            if not len(sel):
                continue
            r = sel.iloc[0]
            label = SET_STYLE[s][0]
            if stat == "closest":
                head = "%s: %.2f Å, %d heavy atoms" % (label, r["closest"], int(r["closest_ha"]))
            else:
                head = "%s: %.2f Å, median %g heavy atoms" % (label, r["median"], r["median_ha"])
            ax.text(0.0, yy, head, transform=matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData), ha="left", va="center",
                    fontsize=SIZES[0], color=INK)
        ax.set_title(title)
        ax.set_xlabel("Gate distance (Å)")
        ax.margins(x=0.04)
        x0, x1 = ax.get_xlim()
        ax.set_xlim(x0, x1 + (0.2 if k == 0 else 0.55) * (x1 - x0))
        ax.set_ylim(min(yy for _, _, yy in rows) - 0.7, max(yy for _, _, yy in rows) + 0.7)
        panel_letter(ax, "ab"[k])
    axes[0].set_yticks([yy for s, arm, yy in rows if arm != "header"])
    axes[0].set_yticklabels([dict(ARM_ROWS)[arm] for s, arm, yy in rows if arm != "header"])
    axes[0].tick_params(axis="y", length=0)
    axes[1].tick_params(axis="y", length=0)
    axes[0].spines["left"].set_visible(False)
    axes[1].spines["left"].set_visible(False)
    handles = [Line2D([0], [0], color="#8A8A8A", lw=5, solid_capstyle="butt", label="central 90% of size-matched library draws"),
               Line2D([0], [0], color="#C9C9C9", lw=3.5, solid_capstyle="butt", label="same, context arms"),
               Line2D([0], [0], color=INK, lw=1.0, label="median of the draws"),
               Line2D([0], [0], marker="o", linestyle="none", markersize=4.6, markerfacecolor="#555555", markeredgecolor="white", label="observed value of the design set")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, handlelength=1.8, columnspacing=1.6)
    fig.text(0.5, -0.17, "A set is called closer only if p is at most 0.05 and its value lies at least 0.5 Å\nbelow the median of the draws (Section 8.6). \u2020 pool-limited: a library size band\nholds fewer compounds than the design set has there.",
             ha="center", va="top", fontsize=SIZES[1], color=INK2)
    fig.subplots_adjust(left=0.13, right=0.99, bottom=0.18, top=0.9, wspace=0.06)
    return fig


def fig_paired(des, summary):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.7), sharey=True)
    blue, orange, grey = "#0072B2", "#E69F00", "#B8B8B8"
    xlabels = ["Best of its own\nparts, docked alone", "Design", "Median of its size-matched\nrandom pairings"]
    ymax = 0.0
    for k, (ax, lset) in enumerate(zip(axes, ("ester", "amide"))):
        d = des[des["link_set"] == lset].copy()
        d["rand_med"] = np.where(d["ps_eligible"].astype(bool), d["random_all_best_median"], np.nan)
        d = d[d["all_best"].notna()]
        full = d["parts_best"].notna() & d["rand_med"].notna()
        beats = full & d["beats_both"].astype(bool)
        groups = [("beats both", d[beats], blue, 0.18, 1.0), ("does not beat both", d[full & ~beats], orange, 0.30, 1.0),
                  ("one comparator missing", d[~full], grey, 0.30, 0.7)]
        for name, g, colour, alpha, lw in groups:
            segs = []
            for r in g.itertuples():
                if pd.notna(r.parts_best):
                    segs.append([(0, r.parts_best), (1, r.all_best)])
                if pd.notna(r.rand_med):
                    segs.append([(1, r.all_best), (2, r.rand_med)])
            if segs:
                ax.add_collection(LineCollection(segs, colors=colour, linewidths=0.5 * lw, alpha=alpha, zorder=1))
        cols = [d["parts_best"], d["all_best"], d["rand_med"]]
        meds = [float(c.median()) for c in cols]
        for x, m in enumerate(meds):
            ax.plot([x - 0.18, x + 0.18], [m, m], color=INK, lw=2.0, zorder=3, solid_capstyle="butt")
            ax.text(x + 0.22, m, "%.2f" % m, ha="left", va="center", fontsize=SIZES[1], color=INK,
                    path_effects=[pe.withStroke(linewidth=2.2, foreground="white")], zorder=4)
        ymax = max(ymax, float(pd.concat(cols).max()))
        n, nfull, nb = len(d), int(full.sum()), int(beats.sum())
        ax.set_title("%s set, %d designs" % (lset.capitalize(), n))
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(xlabels)
        ax.set_xlim(-0.4, 2.55)
        ax.axhline(GATE_LINE, color=INK2, lw=0.7, ls=(0, (4, 3)), zorder=0)
        frac = nb / nfull if nfull else float("nan")
        ax.text(0.5, 0.97, "%d of %d evaluable beat both (%.0f%%)" % (nb, nfull, 100 * frac) if nfull else "no design has both comparators",
                transform=ax.transAxes, ha="center", va="top", fontsize=SIZES[1], color=INK)
        panel_letter(ax, "ab"[k])
        figmeta.note("%s_designs" % lset, n)
        figmeta.note("%s_with_both_comparators" % lset, nfull)
        figmeta.note("%s_beat_both" % lset, nb)
        figmeta.note("%s_median_parts_best" % lset, round(meds[0], 3))
        figmeta.note("%s_median_design" % lset, round(meds[1], 3))
        figmeta.note("%s_median_random" % lset, round(meds[2], 3))
        figmeta.note("%s_missing_one_comparator" % lset, int((~full).sum()))
        print("%s: %d designs, %d with both comparators, %d beat both; medians parts %.3f design %.3f random %.3f" % (lset, n, nfull, nb, *meds))
    axes[0].set_ylabel("Gate distance, all_best (Å)\nlower is closer")
    axes[0].set_ylim(-0.25, ymax * 1.16)
    handles = [Line2D([0], [0], color=blue, lw=1.4, label="beats both: closer than its best part and than 70% or more of its random pairings"),
               Line2D([0], [0], color=orange, lw=1.4, label="does not beat both"),
               Line2D([0], [0], color=grey, lw=1.4, label="a comparator is missing (no ring-bearing part, or fewer than 10 pairings)"),
               Line2D([0], [0], color=INK, lw=2.0, label="median over designs"),
               Line2D([0], [0], color=INK2, lw=0.8, ls=(0, (4, 3)), label="2.5 Å gate")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, handlelength=2.0, columnspacing=1.6)
    fig.subplots_adjust(left=0.1, right=0.99, bottom=0.22, top=0.9, wspace=0.05)
    return fig


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=None)
    p.add_argument("--d5-dir", default="results/foodarm_d5")
    p.add_argument("--out", default="results/foodarm_d5/figures")
    a = p.parse_args()
    root = a.root or str(Path(__file__).resolve().parent.parent)
    os.chdir(root)
    d5 = Path(a.d5_dir)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    style()
    summary, mol, des, vs, ser = load_inputs(d5)
    pose_sets = {k: r["pose_sets"] for k, r in ser.items()}
    figmeta.note("protocol_tag", summary["protocol"]["tag"])

    frames = series_points(mol, des, ser)
    fig = fig_gate_vs_size(frames, ser)
    path = out / "foodarm_d5_fig1_gate_vs_size.png"
    fig.savefig(path)
    figmeta.sidecar(str(path), fig, {"pose_sets": pose_sets, "series": [s[0] for s in SERIES]})
    plt.close(fig)

    fig = fig_arms(vs, ser)
    path = out / "foodarm_d5_fig2_arms_resampled.png"
    fig.savefig(path)
    figmeta.sidecar(str(path), fig, {"pose_sets": {k: v for k, v in pose_sets.items() if k.startswith("designs") or k.startswith("null")},
                                      "resampling": {"boot": int(vs["boot"].iloc[0]), "interval": "5th to 95th percentile of the resampled statistic"}})
    plt.close(fig)

    fig = fig_paired(des, summary)
    path = out / "foodarm_d5_fig3_parts_vs_joined.png"
    fig.savefig(path)
    figmeta.sidecar(str(path), fig, {"pose_sets": {k: v for k, v in pose_sets.items() if k in ("designs, ester set", "designs, amide set", "parts docked alone", "random pairings")}})
    plt.close(fig)


if __name__ == "__main__":
    main()
