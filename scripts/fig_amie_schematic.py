import os
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figmeta

figmeta.install()

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
BASE = "#c3c2b7"

OUT = "results/fig_amie_schematic.png"

plt.rcParams.update({"font.size": 11, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "text.color": INK, "savefig.facecolor": SURFACE})

W, H = 132.0, 84.0
OFF = 6.0
BOX_W, BOX_H, GAP, X0 = 22.0, 15.0, 4.5, 2.0


def box(ax, x, y, w, h, text, edge, face=SURFACE, lw=1.3, ls="-", fs=10, wrap=26, color=INK, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", facecolor=face,
                                edgecolor=edge, linewidth=lw, linestyle=ls, zorder=3))
    ax.text(x + w / 2, y + h / 2, textwrap.fill(text, wrap), ha="center", va="center", fontsize=fs,
            color=color, fontweight=weight, zorder=4, linespacing=1.3)


def arrow(ax, x1, y1, x2, y2, color, ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=13, color=color,
                                 linewidth=1.4, linestyle=ls, zorder=2, shrinkA=0, shrinkB=0))


def tag(ax, cx, y, text, face, edge, color):
    ax.text(cx, y, text, ha="center", va="center", fontsize=9, color=color, zorder=4,
            bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.8", facecolor=face, edgecolor=edge, linewidth=1.0))


def main():
    fig = plt.figure(figsize=(13.2, 8.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    ax.text(2, 75.2 + OFF, "What AmiE is thought to do, and where the project's hypothesis could fail", fontsize=13,
            fontweight="bold", ha="left", va="center")

    ax.text(2, 70.0 + OFF, "Background: how autolysis is thought to start a biofilm on an implant", fontsize=11,
            color=INK2, ha="left", va="center")

    top = [
        "AtlE, the autolysin of S. epidermidis, sits on the cell surface. AmiE is its zinc amidase domain.",
        "AmiE cuts peptidoglycan, the cell wall mesh, at the bond joining its sugar to its peptide stem.",
        "With the wall cut, some cells lyse. This is autolysis.",
        "Lysed cells release their DNA into the surroundings (extracellular DNA, eDNA).",
        "eDNA is proposed to help cells stick to an implant surface, which starts a biofilm.",
    ]
    status = [
        ("Background", FAINT, FAINT, INK2),
        ("Background", FAINT, FAINT, INK2),
        ("Working assumption", MUTED, MUTED, INK),
        ("Open for S. epidermidis", SURFACE, FOCUS, FOCUS),
        ("Open for S. epidermidis", SURFACE, FOCUS, FOCUS),
    ]
    ytop = 50.0 + OFF
    xs = [X0 + k * (BOX_W + GAP) for k in range(5)]
    for k, (x, t) in enumerate(zip(xs, top)):
        box(ax, x, ytop, BOX_W, BOX_H, t, MUTED)
        tag(ax, x + BOX_W / 2, ytop - 3.6, status[k][0], status[k][1], status[k][2], status[k][3])
        if k < 4:
            arrow(ax, x + BOX_W + 0.4, ytop + BOX_H / 2, x + BOX_W + GAP - 0.4, ytop + BOX_H / 2, INK2)

    ax.plot([2, W - 2], [41.2 + OFF, 41.2 + OFF], color=BASE, linewidth=0.8)
    ax.text(2, 38.0 + OFF, "The project's hypothesis: block AmiE and the chain above weakens (untested)", fontsize=11,
            color=FOCUS, ha="left", va="center", fontweight="bold")

    bottom = [
        "A small molecule that binds AmiE. No compound has been shown to inhibit AmiE.",
        "The inhibitor occupies the zinc site, so fewer peptidoglycan cuts.",
        "Less autolysis.",
        "Less eDNA released.",
        "Less attachment, so biofilm initiation is reduced.",
    ]
    ybot = 19.5 + OFF
    for k, (x, t) in enumerate(zip(xs, bottom)):
        box(ax, x, ybot, BOX_W, BOX_H, t, FOCUS, lw=1.4, ls=(0, (5, 3)))
        if k < 4:
            arrow(ax, x + BOX_W + 0.4, ybot + BOX_H / 2, x + BOX_W + GAP - 0.4, ybot + BOX_H / 2, FOCUS, ls=(0, (5, 3)))

    ax.text(2, 15.6 + OFF, "Open risks to the hypothesis", fontsize=11, color=INK2, ha="left", va="center", fontweight="bold")
    risks = [
        "How much of attachment depends on eDNA in S. epidermidis is not established. It makes abundant polysaccharide matrix, "
        "including PIA (polysaccharide intercellular adhesin), which may do most of the structural work.",
        "Other S. epidermidis autolysins might compensate, in which case blocking AmiE alone changes little. "
        "Whether blocking a commensal's enzyme is desirable is also open.",
        "The approach is antivirulence, not bactericidal, and addresses biofilm initiation only, not established biofilms.",
    ]
    rw = 40.5
    for k, t in enumerate(risks):
        x = 2 + k * (rw + 2.75)
        ax.text(x, 12.4 + OFF, textwrap.fill(t, 56), fontsize=9.5, color=INK, ha="left", va="top", linespacing=1.35)

    foot = [
        "AtlE = autolysin of S. epidermidis. AmiE = its amidase domain, a zinc enzyme (PDB 3LAT, chain A). eDNA = extracellular DNA. PIA = polysaccharide intercellular adhesin.",
        "Schematic only; nothing is plotted. Status labels follow the project premise in CONTEXT.md. The hypothesis has not been tested, and the computational arm is hypothesis-generating only.",
    ]
    for k, t in enumerate(foot):
        ax.text(2, 3.4 - 2.4 * k, t, fontsize=8.3, color=INK2, ha="left", va="center")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    print("schematic: 5 background steps, 5 hypothesis steps, 3 open risks; no data plotted")
    fig.savefig(OUT, dpi=200)
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
