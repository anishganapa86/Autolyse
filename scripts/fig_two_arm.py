import os
import sys
import textwrap

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figmeta
figmeta.install()

import refs
from pose_metrics import load, residual, pearson, pretty

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
BASE = "#c3c2b7"

OUT = "results/fig_two_arm.png"
GATE_THRESHOLD = 2.5
DOCUMENTED_SLOPE = 0.1572
DOCUMENTED_INTERCEPT = 1.637
DOCUMENTED_R = 0.523

GATE_TABLES = {
    "food library": "results/murnac_gate_library_safe.csv",
    "gallate series": "results/murnac_gate_gallates.csv",
    "designs": "results/murnac_gate_designs_r6.csv",
}
GATE_SCREEN = "results/murnac_gate_library_screen.csv"

SERIES = [
    ("lib", "food library", MUTED, "o", 46, "Food-library purchasables"),
    ("gal", "gallate series", INK2, "s", 46, "Gallate series"),
    ("r6", "designs", FOCUS, "D", 52, "Round-6 designs (MurNAc-derived hydroxamates)"),
]

LABELS = {
    ("lib", "salicylhydroxamic acid"): ("salicylhydroxamic acid", (6, 30), "left"),
    ("lib", "propyl gallate"): ("propyl gallate", (16, 26), "left"),
    ("lib", "murnac"): ("MurNAc", (16, 22), "left"),
    ("lib", "baicalein"): ("baicalein", (0, -34), "center"),
    ("lib", "tartaric acid"): ("tartaric acid", (-10, -30), "right"),
    ("r6", "mur lactyl retrohxm"): ("lactyl retro-hydroxamate", (-14, -38), "right"),
    ("lib", "vanillin"): ("vanillin", (10, 16), "left"),
}

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                     "axes.titleweight": "bold", "axes.labelsize": 11,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})


def short(name):
    return pretty(name).replace("  ", " ")


def read_gate(path):
    import csv
    out = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                row["_best"] = float(row["all_best"])
            except (TypeError, ValueError, KeyError):
                row["_best"] = float("nan")
            try:
                row["_rings"] = int(float(row["n_rings"]))
            except (TypeError, ValueError, KeyError):
                row["_rings"] = -1
            out.append(row)
    return out


rows, _ = load(rebuild="--rebuild" in sys.argv)
if len(rows) < 10:
    raise SystemExit("only %d compounds in the pose cache; nothing to plot" % len(rows))

slope, icpt = residual(rows)
r_nha = pearson([r["nha"] for r in rows], [r["nres"] for r in rows])
print("pose cache: %d compounds  (%s)" % (len(rows), ", ".join(
    "%s %d" % (k, sum(1 for r in rows if r["src"] == k)) for k, *_ in SERIES)))
print("size regression on the subsite pose set: residues touched = %.4f x HA + %.3f   r = %.3f"
      % (slope, icpt, r_nha))
same = (abs(slope - DOCUMENTED_SLOPE) < 5e-4 and abs(icpt - DOCUMENTED_INTERCEPT) < 5e-3
        and abs(r_nha - DOCUMENTED_R) < 5e-4)
print("documented in CONTEXT: %.4f x HA + %.3f, r = %.3f  ->  %s"
      % (DOCUMENTED_SLOPE, DOCUMENTED_INTERCEPT, DOCUMENTED_R,
         "reproduced" if same else "DIFFERS, check the pose cache before using this figure"))
figmeta.note("regression_slope", round(slope, 4))
figmeta.note("regression_intercept", round(icpt, 3))
figmeta.note("regression_r", round(r_nha, 3))
figmeta.note("regression_reproduces_documented", bool(same))

order = sorted(rows, key=lambda r: -r["resid"])
for i, r in enumerate(order, 1):
    r["rank"] = i

ref_product = refs.nearest_heavy_to_zn(refs.product_atoms())
ref_substrate = refs.nearest_heavy_to_zn(refs.substrate_atoms())
print()
print("reference lines from scripts/refs.py")
print("  2Y2B product state, nearest heavy atom to Zn   %.3f A  (REF_ZN_O = %.2f, the only measured coordination reference)"
      % (ref_product, refs.REF_ZN_O))
print("  4KNL substrate state, nearest heavy atom to Zn %.3f A  (structure has no zinc; not a coordination reference)"
      % ref_substrate)
print("  %.2f A idealised survey mean is not drawn: it is not a coordination reference" % refs.REF_ZN_O_SURVEY)
figmeta.note("ref_2y2b_nearest_to_zn", round(ref_product, 3))
figmeta.note("ref_4knl_nearest_to_zn", round(ref_substrate, 3))
figmeta.note("ref_zn_o", refs.REF_ZN_O)

print()
print("%-4s %-4s %-34s %5s %8s %7s  %s" % ("rank", "set", "compound", "HA", "resid", "Zn A", "binding mode"))
for r in order:
    print("%-4d %-4s %-34s %5.0f %+8.2f %7.2f  %s" % (
        r["rank"], r["src"], short(r["name"])[:34], r["nha"], r["resid"], r["dz"], r["mode"]))

print()
print("%-14s %3s %9s %12s %10s %10s" % ("series", "n", "median Zn", "min..max", "<= 2.5 A", "<= 2.24 A"))
for key, label, *_ in SERIES:
    sub = [r for r in rows if r["src"] == key]
    d = np.array([r["dz"] for r in sub])
    print("%-14s %3d %9.2f %12s %7d/%-3d %7d/%-3d" % (
        label, len(sub), np.median(d), "%.2f..%.2f" % (d.min(), d.max()),
        int((d <= 2.5).sum()), len(sub), int((d <= refs.REF_ZN_O).sum()), len(sub)))
    figmeta.note("n_%s" % key, len(sub))
    figmeta.note("median_dz_%s" % key, round(float(np.median(d)), 3))
    figmeta.note("n_dz_le_2p5_%s" % key, int((d <= 2.5).sum()))

in_lib = {pretty(r["name"]) for r in rows if r["src"] == "lib"}
in_gal = {pretty(r["name"]).replace("gal C00 gallic", "gallic acid")
          .replace("gal C01 methyl", "methyl gallate")
          .replace("gal C03 propyl", "propyl gallate") for r in rows if r["src"] == "gal"}
both = sorted(in_lib & in_gal)
print()
print("compounds docked under both a purchasable and a gallate-series run name: %s" % ", ".join(both))
print("so the %d points are %d distinct structures" % (len(rows), len(rows) - len(both)))
figmeta.note("distinct_structures", len(rows) - len(both))

gate = {}
gate_missing = []
for label, path in GATE_TABLES.items():
    if os.path.exists(path):
        gate[label] = read_gate(path)
    else:
        gate_missing.append(path)
gate_screen = read_gate(GATE_SCREEN) if os.path.exists(GATE_SCREEN) else None
print()
if gate_missing or gate_screen is None:
    print("MurNAc gate tables not found, panel B left out:")
    for p in gate_missing + ([] if gate_screen is not None else [GATE_SCREEN]):
        print("  missing %s" % p)
    print("run the gate_set.py commands in docs/gate_comparison.md, then rerun this script")
    have_gate = len(gate) == len(GATE_TABLES)
else:
    have_gate = True

if have_gate:
    print("MurNAc gate, smallest ring-centroid distance to the 3D2Y ring position over 5 seeds x 9 poses")
    print("%-16s %4s %9s %9s %9s %12s" % ("series", "n", "no ring", "median", "min", "<= %.1f A" % GATE_THRESHOLD))
    for label, tab in gate.items():
        vals = np.array([t["_best"] for t in tab])
        ok = vals[np.isfinite(vals)]
        noring = [t["ligand"] for t in tab if not np.isfinite(t["_best"])]
        print("%-16s %4d %9d %9.2f %9.2f %8d/%-3d" % (
            label, len(tab), len(noring), np.median(ok), ok.min(), int((ok <= GATE_THRESHOLD).sum()), len(ok)))
        if noring:
            print("   ring-less, no value: %s" % ", ".join(noring))
        figmeta.note("gate_n_%s" % label.replace(" ", "_"), len(ok))
        figmeta.note("gate_le_threshold_%s" % label.replace(" ", "_"), int((ok <= GATE_THRESHOLD).sum()))
    if gate_screen is not None:
        sv = np.array([t["_best"] for t in gate_screen])
        sv = sv[np.isfinite(sv)]
        print("%-16s %4d %9s %9.2f %9.2f %8d/%-3d" % (
            "library screen", len(sv), "-", np.median(sv), sv.min(), int((sv <= GATE_THRESHOLD).sum()), len(sv)))
        figmeta.note("gate_n_library_screen", int(len(sv)))
        figmeta.note("gate_le_threshold_library_screen", int((sv <= GATE_THRESHOLD).sum()))

width = 14.2 if have_gate else 9.6
if have_gate:
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(width, 6.9), gridspec_kw={"width_ratios": [1.7, 1.0], "wspace": 0.22})
else:
    fig, ax = plt.subplots(figsize=(width, 6.9))
    bx = None

ax.axhline(ref_product, color=FOCUS, lw=1.0, ls=(0, (5, 3)), zorder=1)
ax.axhline(ref_substrate, color=INK3, lw=1.0, ls=(0, (5, 3)), zorder=1)

for key, label, colour, marker, size, legend in SERIES:
    sub = [r for r in rows if r["src"] == key]
    ax.scatter([r["rank"] for r in sub], [r["dz"] for r in sub], s=size, marker=marker,
               facecolor=colour, edgecolor=SURFACE, linewidth=0.8, zorder=3 + (key == "r6"))

for r in rows:
    spec = LABELS.get((r["src"], pretty(r["name"])))
    if spec is None:
        continue
    text, off, ha_ = spec
    ax.annotate(text, (r["rank"], r["dz"]), xytext=off, textcoords="offset points", ha=ha_,
                fontsize=10, color=INK, zorder=5,
                arrowprops=dict(arrowstyle="-", color=INK3, lw=0.7, shrinkA=0, shrinkB=3))

ax.set_xlim(0, 56)
ax.set_ylim(0.9, 7.9)
ax.set_xlabel("Subsite rank, 1 to 55  (1 = most subsite contact beyond what size predicts)")
ax.set_ylabel("Closest zinc approach of any ligand heavy atom (Å)")
ax.set_title("Closest zinc approach against subsite rank", loc="left", pad=12)
ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

handles = [Line2D([0], [0], marker=m, color="none", markerfacecolor=c, markeredgecolor=SURFACE,
                  markersize=8 + (k == "r6"), label="%s (n = %d)" % (lg, sum(1 for r in rows if r["src"] == k)))
           for k, _, c, m, _, lg in SERIES]
handles.append(Line2D([0], [0], color=FOCUS, lw=1.2, ls=(0, (5, 3)),
                      label="2Y2B product state, nearest atom to zinc: %.2f \u00c5 (measured)" % ref_product))
handles.append(Line2D([0], [0], color=INK3, lw=1.2, ls=(0, (5, 3)),
                      label="4KNL substrate state, nearest atom to zinc: %.2f \u00c5\n(structure has no zinc; not a coordination reference)" % ref_substrate))
ax.legend(handles=handles, loc="upper right", ncol=1, fontsize=10.5, handlelength=1.6, borderaxespad=0.3,
          labelspacing=0.55)

if have_gate:
    rng = np.random.default_rng(0)
    positions = {"food library": 0, "gallate series": 1, "designs": 2}
    colours = {"food library": MUTED, "gallate series": INK2, "designs": FOCUS}
    markers = {"food library": "o", "gallate series": "s", "designs": "D"}
    if gate_screen is not None:
        sv = np.array([t["_best"] for t in gate_screen])
        sv = sv[np.isfinite(sv)]
        bx.scatter(rng.uniform(-0.38, 0.38, len(sv)) + 3.15, sv, s=5, color=FAINT, linewidth=0, zorder=2)
    for label, tab in gate.items():
        vals = np.array([t["_best"] for t in tab])
        ok = np.isfinite(vals)
        x = positions[label] + rng.uniform(-0.2, 0.2, int(ok.sum()))
        bx.scatter(x, vals[ok], s=34, marker=markers[label], facecolor=colours[label],
                   edgecolor=SURFACE, linewidth=0.7, zorder=3)
    bx.axhline(GATE_THRESHOLD, color=FOCUS, lw=1.0, ls=(0, (5, 3)), zorder=1)
    bx.text(-0.55, GATE_THRESHOLD + 0.1, "gate threshold %.1f Å" % GATE_THRESHOLD, ha="left", va="bottom",
            color=FOCUS, fontsize=10)
    bx.set_xticks([0, 1, 2, 3.15])
    bx.set_xticklabels(["Food\nlibrary", "Gallate\nseries", "Designs", "Full library\nscreen"], fontsize=10)
    bx.set_xlim(-0.6, 3.8)
    bx.set_ylim(bottom=0)
    bx.set_ylabel("Closest ring approach to the MurNAc ring position (Å)")
    bx.set_title("MurNAc gate", loc="left", pad=12)
    bx.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    bx.set_axisbelow(True)
    for s in ("top", "right"):
        bx.spines[s].set_visible(False)

foot = [
    "Panel A pose set: subsite (canonical protocol, 5 seeds; each point is one compound, pose 1 averaged over the seeds). "
    "The 55 points are %d distinct structures: %s were docked under both a purchasable and a gallate-series name."
    % (len(rows) - len(both), ", ".join(both)),
    "Subsite rank orders compounds by how many of the 8 declared subsite residues (62, 63, 64, 68, 72, 75, 76, 88) the pose touches, "
    "after removing the size trend (residues = %.4f x HA + %.3f, r = %.2f). HA = heavy atoms (non-hydrogen); "
    "MurNAc = N-acetylmuramic acid, the sugar of the peptidoglycan substrate." % (slope, icpt, r_nha),
    "The scoring function carries a zinc term with its well at 2.00 Å, so approaches near 2.2 Å are partly built into the score. "
    "The zero-weight control (w000) was only partial, so this plot does not confirm a zinc-anchored mechanism.",
]
if have_gate:
    foot.append(
        "Panel B pose sets: subsite for the three series, screen_canon for the full library (1,389 docked states). Each point is the smallest "
        "ring-centroid distance over 5 seeds x 9 poses; ring-less compounds have no value. Larger ligands reach small distances "
        "more easily by chance, so read the raw distance together with the random-placement null in docs/gate_comparison.md.")
else:
    foot.append("MurNAc gate panel not drawn: the gate tables (results/murnac_gate_*.csv) are not present yet; see docs/gate_comparison.md.")
wrap = int(width * 12.6)
foot_lines = []
for para in foot:
    foot_lines.extend(textwrap.wrap(para, wrap))
fig.text(0.012, 0.012, "\n".join(foot_lines), ha="left", va="bottom", fontsize=9.5, color=INK3, linespacing=1.35)
bottom = 0.012 + len(foot_lines) * 0.0262 + 0.14
fig.subplots_adjust(left=0.075 if have_gate else 0.1, right=0.985, top=0.91, bottom=bottom)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, dpi=200)
print()
print("wrote %s and %s" % (OUT, os.path.splitext(OUT)[0] + ".json"))
