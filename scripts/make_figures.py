#!/usr/bin/env python3
import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

PRIMARY = "amiE"
OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "skyblue": "#56B4E9",
    "green": "#009E73",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#767676",
}
MM = 1 / 25.4

RC = {
    "figure.dpi": 150,
    "savefig.dpi": 600,
    "font.size": 7,
    "axes.labelsize": 7,
    "axes.titlesize": 8,
    "xtick.labelsize": 6,
    "ytick.labelsize": 6,
    "legend.fontsize": 6,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
}


def read_seed(path):
    rows = defaultdict(dict)
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            lig = r["ligand"]
            name = lig.split("_", 1)[1] if lig[:5].isdigit() else lig
            try:
                rows[name][r["target"]] = (
                    float(r["top_pose_dist"]), float(r["all_pose_dist"]))
            except (TypeError, ValueError, KeyError):
                continue
    return rows


def rank_margin(per_target, idx):
    vals = {t: v[idx] for t, v in per_target.items()}
    if PRIMARY not in vals:
        return None
    ordered = sorted(vals.items(), key=lambda kv: kv[1])
    rank = [t for t, _ in ordered].index(PRIMARY) + 1
    others = [v for t, v in ordered if t != PRIMARY]
    margin = (others[0] - vals[PRIMARY]) if others else float("nan")
    return rank, margin, vals[PRIMARY]


def load(root, tag, seeds):
    out = {}
    for s in seeds:
        p = Path(root) / f"{tag}_s{s}" / "distances.csv"
        if p.exists():
            out[s] = read_seed(p)
        else:
            print(f"missing {p}")
    if not out:
        raise SystemExit("no seed files")
    return out


def collect(data):
    per = defaultdict(lambda: defaultdict(list))
    for s, d in data.items():
        for name, tg in d.items():
            for label, idx in (("top", 0), ("all", 1)):
                rm = rank_margin(tg, idx)
                if rm:
                    per[name][label].append(rm)
    return per


def fig_margins(per, nseeds, outdir, threshold):
    rows = [(lab, m) for n in per for lab in ("top", "all")
            for r, m, _ in per[n][lab] if r == 1]
    if not rows:
        print("fig1 skipped: no rank-1 cases")
        return None
    vals = np.array([m for _, m in rows])
    total = sum(len(per[n][lab]) for n in per for lab in ("top", "all"))

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(183 * MM, 62 * MM), layout="constrained",
        gridspec_kw={"width_ratios": [1.1, 1]})

    bins = np.histogram_bin_edges(vals, bins="auto")
    ax.hist(vals, bins=bins, color=OI["skyblue"],
            edgecolor=OI["black"], linewidth=0.5)
    med = float(np.median(vals))
    ax.axvline(med, color=OI["vermillion"], linewidth=1.2, linestyle="-",
               label=f"median {med:.3f} " + r"$\mathrm{\AA}$")
    ax.axvline(threshold, color=OI["black"], linewidth=1.0, linestyle="--",
               label=f"threshold {threshold:.2f} " + r"$\mathrm{\AA}$")
    ax.set_xlabel(r"margin to next-best target ($\mathrm{\AA}$)")
    ax.set_ylabel("rank-1 cases")
    ax.set_title(f"a  AmiE ranked first in {len(vals)} of {total} observations",
                 loc="left")
    ax.legend(frameon=False, loc="upper right")

    order = np.sort(vals)
    ecdf = np.arange(1, order.size + 1) / order.size
    bx.step(order, ecdf, where="post", color=OI["blue"], linewidth=1.2)
    bx.plot(order, ecdf, marker="o", markersize=2.5, linestyle="none",
            color=OI["blue"])
    bx.axvline(threshold, color=OI["black"], linewidth=1.0, linestyle="--")
    frac = float((vals >= threshold).mean())
    bx.annotate(f"{frac * 100:.0f}% clear the threshold",
                xy=(threshold, 0.5), xytext=(6, 0),
                textcoords="offset points", va="center", fontsize=6)
    bx.set_xlabel(r"margin to next-best target ($\mathrm{\AA}$)")
    bx.set_ylabel("cumulative fraction")
    bx.set_ylim(0, 1.02)
    bx.set_title("b  distribution of winning margins", loc="left")

    return save(fig, outdir / "fig1_panel_resolution", {
        "n_rank1": int(vals.size),
        "n_observations": int(total),
        "median_margin_A": med,
        "q1_A": float(np.percentile(vals, 25)),
        "q3_A": float(np.percentile(vals, 75)),
        "max_A": float(vals.max()),
        "threshold_A": threshold,
        "seeds": nseeds,
    })


def fig_protonation(per, outdir):
    pairs = {}
    for name in per:
        if name.endswith("__neutral"):
            stem = name[: -len("__neutral")]
            other = stem + "__anion"
            if other in per:
                pairs[stem] = (name, other)
    if not pairs:
        print("fig2 skipped: no matched pairs")
        return None

    recs = []
    for stem, (nname, aname) in pairs.items():
        nr = statistics.mean([r for r, _, _ in per[nname]["top"]])
        ar = statistics.mean([r for r, _, _ in per[aname]["top"]])
        recs.append((stem, nr, ar))
    recs.sort(key=lambda x: x[2] - x[1])

    fig, ax = plt.subplots(figsize=(119 * MM, 4.2 * len(recs) * MM + 22 * MM),
                           layout="constrained")
    y = np.arange(len(recs))
    for i, (_, nr, ar) in enumerate(recs):
        improves = ar < nr
        ax.plot([nr, ar], [i, i], color=OI["grey"], linewidth=0.8, zorder=1)
        ax.annotate("", xy=(ar, i), xytext=(nr, i), zorder=2,
                    arrowprops=dict(
                        arrowstyle="-|>", linewidth=0.0, shrinkA=0, shrinkB=0,
                        color=OI["green"] if improves else OI["vermillion"],
                        mutation_scale=6))
    ax.plot([r[1] for r in recs], y, "o", markersize=4,
            color="white", markeredgecolor=OI["black"],
            markeredgewidth=0.8, label="neutral", zorder=3)
    ax.plot([r[2] for r in recs], y, "s", markersize=4,
            color=OI["blue"], markeredgecolor=OI["black"],
            markeredgewidth=0.4, label="deprotonated", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in recs], fontsize=5.5)
    ax.set_xlabel("mean AmiE rank among 7 targets (top pose; 1 = closest)")
    ax.set_xlim(0.5, 7.5)
    ax.set_xticks(range(1, 8))
    ax.invert_yaxis()
    ax.axvline(1, color=OI["black"], linewidth=0.5, linestyle=":")
    ax.legend(frameon=False, loc="lower right")
    ax.set_title("Deprotonating the zinc-binding group changes target ranking",
                 loc="left")

    return save(fig, outdir / "fig2_protonation_effect", {
        "n_pairs": len(recs),
        "improved_on_deprotonation": sum(1 for _, n, a in recs if a < n),
        "worsened": sum(1 for _, n, a in recs if a > n),
        "metric": "mean top_pose_dist rank of amiE across seeds",
    })


def fig_dynamic_range(per, outdir):
    tops = [statistics.mean([d for _, _, d in per[n]["top"]]) for n in per
            if per[n]["top"]]
    alls = [statistics.mean([d for _, _, d in per[n]["all"]]) for n in per
            if per[n]["all"]]
    if not tops or not alls:
        print("fig3 skipped")
        return None

    fig, ax = plt.subplots(figsize=(89 * MM, 70 * MM), layout="constrained")
    rng = np.random.default_rng(20261101)
    for i, (vals, colour, lab) in enumerate(
            ((tops, OI["orange"], "top pose"),
             (alls, OI["purple"], "best of 9 poses"))):
        x = i + rng.uniform(-0.12, 0.12, len(vals))
        ax.plot(x, vals, "o", markersize=3, color=colour,
                markeredgecolor=OI["black"], markeredgewidth=0.3,
                alpha=0.85, label=lab)
        lo, hi = min(vals), max(vals)
        ax.plot([i - 0.28, i - 0.28], [lo, hi], color=OI["black"],
                linewidth=1.0, solid_capstyle="butt")
        ax.annotate(f"span\n{hi - lo:.2f} " + r"$\mathrm{\AA}$",
                    xy=(i - 0.32, (lo + hi) / 2), ha="right", va="center",
                    fontsize=5.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["top pose", "best of 9 poses"])
    ax.set_xlim(-0.75, 1.45)
    ax.set_ylabel(r"AmiE donor-to-zinc distance ($\mathrm{\AA}$)")
    ax.set_title("The all-poses metric is range-limited", loc="left")

    return save(fig, outdir / "fig3_metric_dynamic_range", {
        "n_designs": len(tops),
        "top_span_A": float(max(tops) - min(tops)),
        "all_span_A": float(max(alls) - min(alls)),
        "note": "each point is one design, averaged over seeds",
    })


def fig_seed_stability(per, data, outdir, show=14):
    seeds = sorted(data)
    ranked = sorted(
        ((statistics.mean([r for r, _, _ in per[n]["top"]]), n)
         for n in per if len(per[n]["top"]) == len(seeds)),
        key=lambda x: x[0])[:show]
    if not ranked:
        print("fig4 skipped")
        return None
    names = [n for _, n in ranked]
    grid = np.full((len(names), len(seeds)), np.nan)
    for j, s in enumerate(seeds):
        for i, n in enumerate(names):
            if n in data[s]:
                rm = rank_margin(data[s][n], 0)
                if rm:
                    grid[i, j] = rm[0]

    fig, ax = plt.subplots(
        figsize=(104 * MM, 5.2 * len(names) * MM + 24 * MM),
        layout="constrained")
    cmap = mpl.colormaps["cividis"].with_extremes(bad="#DDDDDD")
    im = ax.imshow(grid, cmap=cmap, vmin=1, vmax=7, aspect="auto",
                   interpolation="nearest")
    for i in range(len(names)):
        for j in range(len(seeds)):
            if not np.isnan(grid[i, j]):
                v = int(grid[i, j])
                ax.text(j, i, str(v), ha="center", va="center", fontsize=5.5,
                        color="white" if v > 4 else "black")
    ax.set_xticks(range(len(seeds)))
    ax.set_xticklabels([f"seed {s}" for s in seeds], fontsize=6)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=5.5)
    cb = fig.colorbar(im, ax=ax, ticks=range(1, 8), pad=0.02)
    cb.set_label("AmiE rank among 7 targets", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    ax.set_title("Per-seed AmiE rank, best 14 designs by mean rank", loc="left")

    return save(fig, outdir / "fig4_seed_stability", {
        "n_designs_shown": len(names),
        "seeds": seeds,
        "metric": "top_pose_dist",
        "missing_rendered_as": "grey",
    })


def save(fig, stem, provenance):
    stem.parent.mkdir(parents=True, exist_ok=True)
    written = []
    for ext in ("pdf", "png"):
        p = stem.with_suffix("." + ext)
        fig.savefig(p, bbox_inches=None)
        written.append(str(p))
    plt.close(fig)
    meta = stem.with_suffix(".json")
    meta.write_text(json.dumps(provenance, indent=2) + "\n")
    print("wrote " + ", ".join(written))
    return written


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--seeds", nargs="+", required=True)
    ap.add_argument("--root", default="results")
    ap.add_argument("--outdir", default="figures")
    ap.add_argument("--threshold", type=float, default=0.3)
    args = ap.parse_args()

    data = load(args.root, args.tag, args.seeds)
    per = collect(data)
    outdir = Path(args.outdir)

    with mpl.rc_context(RC):
        fig_margins(per, sorted(data), outdir, args.threshold)
        fig_protonation(per, outdir)
        fig_dynamic_range(per, outdir)
        fig_seed_stability(per, data, outdir)

    print(f"\n{len(per)} designs, {len(data)} seeds, source {args.root}/"
          f"{args.tag}_s*/distances.csv")


if __name__ == "__main__":
    main()
