import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import figmeta
    figmeta.install()
except ImportError:
    pass

from pose_metrics import load, pearson, spearman, pretty

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
OUT = "results/fig_size_confound.png"
TOPN = 10

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                     "axes.titleweight": "bold", "axes.labelsize": 11,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})

rows, _ = load(rebuild="--rebuild" in sys.argv)
rows = [r for r in rows if np.isfinite(r["affinity"])]
if len(rows) < 10:
    raise SystemExit("only %d compounds carry an affinity; nothing to plot"
                     % len(rows))

ha = np.array([r["nha"] for r in rows], dtype=float)
aff = np.array([r["affinity"] for r in rows], dtype=float)
le = aff / ha
r_ha, rho_ha = pearson(aff, ha), spearman(aff, ha)

fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.0, 4.6),
                             gridspec_kw={"width_ratios": [1.25, 1.0]})

ax.grid(True, color=GRID, linewidth=0.7, zorder=0)
ax.set_axisbelow(True)
ax.scatter(ha, aff, s=42, color=FOCUS, alpha=0.8, linewidth=0, zorder=3)
m, b = np.polyfit(ha, aff, 1)
xs = np.linspace(ha.min() - 1, ha.max() + 1, 50)
ax.plot(xs, m * xs + b, color=INK2, linewidth=1.4, linestyle=(0, (4, 3)),
        zorder=4)
ax.set_xlabel("ligand heavy atoms")
ax.set_ylabel("Vina score, minimizedAffinity (kcal/mol)")
ax.set_title("The docking score is a size ranking")
ax.annotate("Pearson r = %.3f\nSpearman $\\rho$ = %.3f\n%.0f%% of rank variance"
            % (r_ha, rho_ha, 100 * rho_ha ** 2),
            xy=(0.03, 0.06), xycoords="axes fraction", fontsize=10,
            color=INK2, va="bottom", ha="left")
ax.annotate("n = %d, AmiE, canonical protocol, top pose, 5 seeds" % len(rows),
            xy=(0.0, 1.015), xycoords="axes fraction", fontsize=9, color=INK3)

order_raw = np.argsort(aff)[:TOPN]
order_le = np.argsort(le)[:TOPN]
raw_names = {rows[i]["name"] for i in order_raw}
le_names = {rows[i]["name"] for i in order_le}
shared = len(raw_names & le_names)

bx.grid(True, axis="x", color=GRID, linewidth=0.7, zorder=0)
bx.set_axisbelow(True)
rng = np.random.default_rng(0)
for idx, y, color, lab in ((order_raw, 1.0, FOCUS, "top %d by raw score" % TOPN),
                           (order_le, 0.0, MUTED, "top %d per heavy atom" % TOPN)):
    v = np.array([rows[i]["nha"] for i in idx], dtype=float)
    bx.scatter(v, y + rng.uniform(-0.07, 0.07, len(v)), s=70, color=color,
               alpha=0.85, linewidth=0, zorder=3, label=lab)
    bx.annotate("%.0f-%.0f HA" % (v.min(), v.max()),
                xy=(v.mean(), y + 0.19), ha="center", fontsize=10, color=INK2)

bx.set_yticks([0.0, 1.0])
bx.set_yticklabels(["per heavy\natom", "raw\nscore"], fontsize=10)
bx.set_ylim(-0.45, 1.5)
bx.set_xlabel("ligand heavy atoms")
bx.set_title("Correcting for size inverts it")
bx.annotate("overlap between the two top %d: %d of %d\nSpearman(raw, per-HA) = %.3f"
            % (TOPN, shared, TOPN, spearman(aff, le)),
            xy=(0.03, 0.04), xycoords="axes fraction", fontsize=10, color=INK2,
            va="bottom", ha="left")

fig.tight_layout()
fig.savefig(OUT, dpi=220)
print("wrote %s" % OUT)
print("")
print("raw top %d" % TOPN)
for i in order_raw:
    print("   %-30s %6.2f  %3.0f HA  %7.3f per HA"
          % (pretty(rows[i]["name"]), rows[i]["affinity"], rows[i]["nha"], le[i]))
print("per-heavy-atom top %d" % TOPN)
for i in order_le:
    print("   %-30s %6.2f  %3.0f HA  %7.3f per HA"
          % (pretty(rows[i]["name"]), rows[i]["affinity"], rows[i]["nha"], le[i]))
print("")
print("overlap %d/%d   r_HA %.3f   rho_HA %.3f" % (shared, TOPN, r_ha, rho_ha))
