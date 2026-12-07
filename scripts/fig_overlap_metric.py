import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figmeta

figmeta.install()

from pose_metrics import load, residual, pearson, spearman, pretty

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
OUT = "results/fig_overlap_metric.png"
ORDER = ["subsite", "C8pocket", "elsewhere", "noring"]
COLOR = {"subsite": FOCUS, "C8pocket": INK2, "elsewhere": MUTED,
         "noring": FAINT}
LABEL = {"subsite": "substrate\nposition", "C8pocket": "C8 methyl\npocket",
         "elsewhere": "elsewhere\n(on the metal)", "noring": "no ring\n(unclassifiable)"}

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                     "axes.titleweight": "bold", "axes.labelsize": 11,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})

rows, refs = load(rebuild="--rebuild" in sys.argv)
residual(rows)
mub = next((r for r in refs if r["label"].startswith("MUB")), None)

res = np.array([r["resid"] for r in rows], dtype=float)
ov = np.array([100 * r["overlap"] for r in rows], dtype=float)
ha = np.array([r["nha"] for r in rows], dtype=float)

fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.4, 4.8),
                             gridspec_kw={"width_ratios": [1.3, 1.0]})

ax.grid(True, color=GRID, linewidth=0.7, zorder=0)
ax.set_axisbelow(True)
if mub:
    ax.axhline(100 * mub["overlap"], color=FOCUS, linewidth=1.2,
               linestyle=(0, (2, 2)), zorder=2)
    ax.annotate("MUB = %.0f%%, the definition of the residue set"
                % (100 * mub["overlap"]),
                xy=(0.98, 100 * mub["overlap"] - 3), xycoords=("axes fraction", "data"),
                ha="right", va="top", fontsize=9, color=FOCUS)
for mode in ORDER:
    sel = [i for i, r in enumerate(rows) if r["mode"] == mode]
    if not sel:
        continue
    ax.scatter(res[sel], ov[sel], s=44, color=COLOR[mode], alpha=0.85,
               linewidth=0, zorder=3,
               label="%s (n=%d)" % (mode, len(sel)))
ax.set_xlabel("subsite residual (size-regressed)")
ax.set_ylabel("contacts on the substrate's residue set (%)")
ax.set_title("Rank predicts overlap, and not through size")
ax.legend(loc="upper left", fontsize=9, labelcolor=INK2)
ax.annotate("overlap vs residual   r = %.3f, $\\rho$ = %.3f\n"
            "overlap vs heavy atoms  r = %.3f, $\\rho$ = %.3f\n"
            "both read the same 8 residues, so the first is partly definitional"
            % (pearson(ov, res), spearman(ov, res),
               pearson(ov, ha), spearman(ov, ha)),
            xy=(0.97, 0.04), xycoords="axes fraction", fontsize=9.5,
            color=INK2, va="bottom", ha="right")
ax.set_ylim(-6, 100)

bx.grid(True, axis="y", color=GRID, linewidth=0.7, zorder=0)
bx.set_axisbelow(True)
rng = np.random.default_rng(0)
ticks, names = [], []
for k, mode in enumerate(ORDER):
    v = np.array([100 * r["overlap"] for r in rows if r["mode"] == mode],
                 dtype=float)
    ticks.append(k)
    names.append(LABEL[mode])
    if not len(v):
        continue
    bx.scatter(k + rng.uniform(-0.13, 0.13, len(v)), v, s=56,
               color=COLOR[mode], alpha=0.8, linewidth=0, zorder=3)
    bx.plot([k - 0.28, k + 0.28], [v.mean()] * 2, color=INK, linewidth=1.8,
            zorder=4)
    bx.annotate("%.0f%%\nn=%d" % (v.mean(), len(v)), xy=(k, 94),
                ha="center", va="top", fontsize=10, color=INK2)
bx.set_xticks(ticks)
bx.set_xticklabels(names, fontsize=9.5)
bx.set_ylabel("contacts on the substrate's residue set (%)")
bx.set_title("It reads region, not site occupancy")
bx.set_ylim(-6, 100)
bx.annotate("the two sites share 5 of 8 residues,\n"
            "and only one pose of 156 is at the substrate position",
            xy=(0.5, 0.03), xycoords="axes fraction", fontsize=9.5,
            color=INK2, va="bottom", ha="center")

fig.tight_layout()
fig.savefig(OUT, dpi=220)
print("wrote %s" % OUT)
print("")
for mode in ORDER:
    v = np.array([100 * r["overlap"] for r in rows if r["mode"] == mode],
                 dtype=float)
    if not len(v):
        continue
    print("%-10s n=%-3d mean %5.1f%%  median %5.1f%%  range %5.1f-%5.1f%%"
          % (mode, len(v), v.mean(), np.median(v), v.min(), v.max()))
print("")
top = sorted(rows, key=lambda r: -r["overlap"])[:6]
bot = sorted(rows, key=lambda r: r["overlap"])[:4]
for r in top + bot:
    print("   %-30s %3.0f%%  resid %6.2f  %s"
          % (pretty(r["name"]), 100 * r["overlap"], r["resid"], r["mode"]))
