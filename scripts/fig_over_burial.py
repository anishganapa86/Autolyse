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
BASE = "#c3c2b7"
OUT = "results/fig_over_burial.png"
MATCHED = ["murnac", "ellagic_acid", "myricetin"]
REF_KEY = "2Y2B product state"

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                     "axes.titleweight": "bold", "axes.labelsize": 11,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})

rows, refs = load(rebuild="--rebuild" in sys.argv)
ref = next((r for r in refs if r["label"] == REF_KEY), None)
if ref is None:
    raise SystemExit("%s missing from the reference table" % REF_KEY)

ha = np.array([r["nha"] for r in rows], dtype=float)
pr = np.array([r["prha"] for r in rows], dtype=float)


def match(r):
    return any(k in r["name"].lower() for k in MATCHED)


sel = [i for i, r in enumerate(rows) if match(r)]
rest = [i for i, r in enumerate(rows) if not match(r)]

fig, ax = plt.subplots(figsize=(9.6, 5.6))
ax.grid(True, color=GRID, linewidth=0.7, zorder=0)
ax.set_axisbelow(True)

ax.scatter(ha[rest], pr[rest], s=40, color=FAINT, alpha=0.95, linewidth=0,
           zorder=2, label="docked, AmiE (n=%d)" % len(rows))
m, b = np.polyfit(ha, pr, 1)
xs = np.linspace(ha.min() - 1, 48, 60)
ax.plot(xs, m * xs + b, color=BASE, linewidth=1.3, linestyle=(0, (4, 3)),
        zorder=3)
ax.annotate("docked trend, r = %.3f\n(small ligands are intrinsically denser,\n"
            "so the raw inverse scaling is partly geometric)"
            % pearson(pr, ha),
            xy=(0.97, 0.95), xycoords="axes fraction", ha="right", va="top",
            fontsize=9.5, color=INK2)

ax.scatter(ha[sel], pr[sel], s=85, color=FOCUS, alpha=0.9, linewidth=0,
           zorder=5, label="size-matched to the reference")
for i in sel:
    ax.annotate("%s\n%.2f (%.2fx)"
                % (pretty(rows[i]["name"]), pr[i], pr[i] / ref["prha"]),
                xy=(ha[i], pr[i]), xytext=(7, 6), textcoords="offset points",
                fontsize=9.5, color=FOCUS)

for r in refs:
    if r["label"] == REF_KEY:
        ax.scatter([r["nha"]], [r["prha"]], s=150, marker="D", color=INK,
                   zorder=6, label="crystallographic reference")
        ax.annotate("2Y2B product state\n%.0f HA, %.2f pairs/HA"
                    % (r["nha"], r["prha"]),
                    xy=(r["nha"], r["prha"]), xytext=(10, -26),
                    textcoords="offset points", fontsize=10, color=INK,
                    fontweight="bold")
    elif r["label"].startswith("FULL"):
        ax.scatter([r["nha"]], [r["prha"]], s=110, marker="D", color=INK2,
                   zorder=6)
        ax.annotate("full muropeptide\n%.0f HA, %.2f" % (r["nha"], r["prha"]),
                    xy=(r["nha"], r["prha"]), xytext=(-10, 14),
                    textcoords="offset points", fontsize=9.5, color=INK2,
                    ha="right")

ax.axvspan(19, 23, color=FOCUS, alpha=0.06, zorder=1)
ax.axvline(19, color=INK3, linewidth=0.8, linestyle=(0, (1, 3)), zorder=2)
ax.annotate("no size-matched reference\nexists below 19 heavy atoms",
            xy=(18.2, pr.max() * 0.97), ha="right", va="top", fontsize=9.5,
            color=INK3)

ax.set_xlabel("ligand heavy atoms")
ax.set_ylabel("protein-ligand contact pairs per heavy atom (4.0 A, metals excluded)")
ax.set_title("Over-burial, stated at matched size")
ax.legend(loc="lower left", fontsize=9.5, labelcolor=INK2)

fig.tight_layout()
fig.savefig(OUT, dpi=220)
print("wrote %s" % OUT)
print("")
print("reference: %-24s %3.0f HA  %5.2f pairs/HA" % (REF_KEY, ref["nha"], ref["prha"]))
for i in sorted(sel, key=lambda i: ha[i]):
    print("   %-26s %3.0f HA  %5.2f pairs/HA  %.2fx"
          % (pretty(rows[i]["name"]), ha[i], pr[i], pr[i] / ref["prha"]))
print("")
print("pairs/HA vs HA across the docked set   r %.3f   rho %.3f"
      % (pearson(pr, ha), spearman(pr, ha)))
print("all references:")
for r in refs:
    print("   %-26s %3.0f HA  %5.2f pairs/HA" % (r["label"], r["nha"], r["prha"]))
