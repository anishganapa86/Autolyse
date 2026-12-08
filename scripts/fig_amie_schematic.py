import os
import textwrap

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, FancyArrowPatch, FancyBboxPatch, Rectangle, Wedge

import figmeta
figmeta.install()

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
BASE = "#c3c2b7"

OUT = "results/fig_amie_schematic.png"
W, H = 16.0, 9.6

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                     "axes.titleweight": "bold", "axes.labelsize": 11,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "text.color": INK, "savefig.facecolor": SURFACE})

STEPS = [
    ("1", "AmiE is a cell-wall cutting enzyme",
     "AmiE is one part of AtlE, an enzyme that Staphylococcus epidermidis makes to remodel its own cell wall. "
     "It needs a zinc atom to work.",
     ("Known", "structure solved (PDB 3LAT)")),
    ("2", "It cuts the cell wall's mesh",
     "The wall is a mesh of sugar chains joined by short peptides (peptidoglycan). "
     "AmiE cuts the link between a sugar chain and its peptide.",
     ("Known", "what this enzyme family does")),
    ("3", "Some cells burst and spill DNA",
     "Cutting the wall lets a small share of cells break open. Their DNA ends up outside the cells "
     "(extracellular DNA, or eDNA).",
     ("Reported in S. epidermidis", "Qin 2007")),
    ("4", "The DNA helps cells stick to the implant",
     "In lab tests on plastic and glass, this DNA helped the first cells attach. "
     "Attachment is the first step of a biofilm on a medical implant.",
     ("Reported in S. epidermidis", "Qin 2007; Dai 2012")),
]

HYPOTHESIS_TITLE = "Hypothesis, not tested by this project"
HYPOTHESIS_BODY = (
    "A compound that blocks AmiE would mean less eDNA, fewer cells attaching, and less biofilm on the implant. "
    "No compound has yet been shown to block AmiE, and no biofilm result exists yet.")
RISK_TITLE = "Central open risk"
RISK_BODY = (
    "S. epidermidis also builds a thick sugar-based matrix (polysaccharide) around its biofilm. "
    "If that matrix does most of the sticking, blocking eDNA release may matter little. "
    "A researcher who studies this biology raised exactly this question.")
RISK_EXTRA = (
    "Also unresolved: other wall-cutting enzymes may cover for AmiE, and the published tests removed the whole atlE gene, "
    "not just the AmiE part.")

fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")


def box(x, y, w, h, edge=BASE, face=SURFACE, lw=1.2, dashed=False, radius=0.12):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=%.2f" % radius,
                           facecolor=face, edgecolor=edge, linewidth=lw,
                           linestyle=(0, (5, 3)) if dashed else "-")
    ax.add_patch(patch)
    return patch


def paragraph(x, y, text, width, size=11, color=INK, weight="normal", spacing=1.3, va="top"):
    lines = textwrap.wrap(text, width)
    ax.text(x, y, "\n".join(lines), fontsize=size, color=color, fontweight=weight, ha="left", va=va,
            linespacing=spacing)
    return len(lines)


def arrow(p0, p1, color=INK3, lw=1.6, dashed=False, style="-|>", ms=14):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, color=color, linewidth=lw,
                                 linestyle=(0, (5, 3)) if dashed else "-", shrinkA=0, shrinkB=0))


def wavy(x0, x1, y, amp=0.07, cycles=3, color=FOCUS, lw=2.0):
    t = np.linspace(0, 1, 80)
    ax.plot(x0 + (x1 - x0) * t, y + amp * np.sin(2 * np.pi * cycles * t), color=color, lw=lw,
            solid_capstyle="round")


def icon_enzyme(cx, cy):
    ax.add_patch(Wedge((cx, cy), 0.56, 35, 325, facecolor=MUTED, edgecolor="none"))
    ax.add_patch(Circle((cx + 0.22, cy), 0.11, facecolor=INK, edgecolor="none"))
    ax.text(cx + 0.22, cy - 0.27, "zinc", fontsize=9.5, color=INK2, ha="center", va="top")


def icon_mesh(cx, cy):
    xs = np.linspace(cx - 0.95, cx + 0.95, 5)
    ys = [cy + 0.38, cy, cy - 0.38]
    for y in ys:
        ax.plot([xs[0] - 0.1, xs[-1] + 0.1], [y, y], color=MUTED, lw=3.0, solid_capstyle="round")
    for i, x in enumerate(xs):
        for y0, y1 in ((ys[0], ys[1]), (ys[1], ys[2])):
            if i == 2 and y0 == ys[0]:
                continue
            ax.plot([x, x], [y0 + 0.03, y1 - 0.03], color=FAINT, lw=3.0, solid_capstyle="round")
    ax.plot([xs[2] - 0.12, xs[2] + 0.12], [ys[0] - 0.09, ys[0] - 0.29], color=INK, lw=2.0)
    ax.plot([xs[2] + 0.12, xs[2] - 0.12], [ys[0] - 0.09, ys[0] - 0.29], color=INK, lw=2.0)


def icon_burst(cx, cy):
    ax.add_patch(Arc((cx - 0.35, cy), 0.9, 0.9, theta1=40, theta2=320, color=MUTED, lw=3.0))
    wavy(cx + 0.05, cx + 0.95, cy + 0.12, amp=0.09, cycles=2.5)
    wavy(cx + 0.05, cx + 0.95, cy - 0.16, amp=0.09, cycles=2.5)


def icon_attach(cx, cy):
    ax.add_patch(Rectangle((cx - 1.0, cy - 0.5), 2.0, 0.2, facecolor=INK2, edgecolor="none"))
    for dx in (-0.55, 0.05, 0.6):
        ax.add_patch(Circle((cx + dx, cy - 0.05), 0.2, facecolor=MUTED, edgecolor="none"))
    wavy(cx - 0.35, cx - 0.2, cy - 0.28, amp=0.04, cycles=1.0, lw=1.8)
    wavy(cx + 0.27, cx + 0.4, cy - 0.28, amp=0.04, cycles=1.0, lw=1.8)
    wavy(cx - 0.35, cx + 0.05, cy + 0.2, amp=0.06, cycles=1.5, lw=1.8)
    ax.text(cx, cy - 0.4, "implant surface", fontsize=9, color=SURFACE, ha="center", va="center")


ICONS = [icon_enzyme, icon_mesh, icon_burst, icon_attach]

ax.text(0.45, H - 0.45, "From AmiE to an implant infection: what is known and what is a hypothesis",
        fontsize=13, fontweight="bold", ha="left", va="center")
ax.text(0.45, H - 0.85, "Each box shows one step. The tag under it says where the claim comes from.",
        fontsize=11, color=INK3, ha="left", va="center")

box_w, box_h = 3.4, 4.1
gap = (W - 0.9 - 4 * box_w) / 3
x0 = 0.45
y0 = 4.15
centres = []
print("steps drawn")
for i, (num, head, body, tag) in enumerate(STEPS):
    x = x0 + i * (box_w + gap)
    box(x, y0, box_w, box_h)
    ax.add_patch(Circle((x + 0.38, y0 + box_h - 0.38), 0.2, facecolor=INK2, edgecolor="none"))
    ax.text(x + 0.38, y0 + box_h - 0.38, num, color=SURFACE, fontsize=11, fontweight="bold", ha="center", va="center")
    ICONS[i](x + box_w / 2, y0 + box_h - 1.35)
    ax.text(x + 0.25, y0 + 2.26, "\n".join(textwrap.wrap(head, 30)), fontsize=11, fontweight="bold", va="top", linespacing=1.25)
    paragraph(x + 0.25, y0 + 1.68, body, 38, size=11)
    ax.plot([x + 0.25, x + box_w - 0.25], [y0 + 0.62, y0 + 0.62], color=FAINT, lw=1.0)
    known = tag[0] == "Known"
    ax.text(x + 0.25, y0 + 0.3, "%s\n%s" % tag, fontsize=10, color=INK2 if known else INK3, ha="left", va="center",
            fontstyle="normal" if known else "italic", linespacing=1.25)
    centres.append(x + box_w / 2)
    print("  %s | %s | %s: %s" % (num, head, tag[0], tag[1]))
    print("     %s" % body)

for i in range(3):
    xa = x0 + i * (box_w + gap) + box_w
    arrow((xa + 0.06, y0 + box_h / 2), (xa + gap - 0.06, y0 + box_h / 2))

xb = x0 + box_w
ym = y0 + box_h / 2
ax.plot([xb + gap / 2, xb + gap / 2], [ym - 0.3, ym + 0.3], color=FOCUS, lw=3.0, solid_capstyle="round", zorder=5)

hy = 1.4
hh = 2.4
hx = x0
hw = 7.3
box(hx, hy, hw, hh, edge=FOCUS, lw=1.8, dashed=True)
ax.text(hx + 0.28, hy + hh - 0.3, HYPOTHESIS_TITLE, fontsize=13, fontweight="bold", color=FOCUS, ha="left", va="center")
paragraph(hx + 0.28, hy + hh - 0.65, HYPOTHESIS_BODY, 74, size=11)
arrow((xb + gap / 2, hy + hh + 0.02), (xb + gap / 2, ym - 0.42), color=FOCUS, lw=1.6, dashed=True)
ax.text(xb + gap / 2 + 0.12, y0 - 0.2, "a blocker would act here", fontsize=10, color=FOCUS, ha="left", va="center")

rx = hx + hw + 0.35
rw = W - 0.45 - rx
box(rx, hy, rw, hh, edge=INK2, lw=1.4)
ax.text(rx + 0.28, hy + hh - 0.3, RISK_TITLE, fontsize=13, fontweight="bold", ha="left", va="center")
n = paragraph(rx + 0.28, hy + hh - 0.65, RISK_BODY, 78, size=11)
paragraph(rx + 0.28, hy + hh - 0.65 - 0.2 * n - 0.22, RISK_EXTRA, 80, size=10, color=INK2)

foot = [
    "Sources: Qin et al. 2007, Microbiology 153:2083-2092 (autolysin-mediated DNA release and initial attachment on polystyrene or glass); "
    "Dai et al. 2012, BMC Microbiology 12:102; Heilmann et al. 1997, Molecular Microbiology 24:1013 (AtlE and primary attachment). "
    "AmiE is the amidase domain of AtlE; PDB 3LAT is its structure. The risk statement follows a comment from a researcher who studies this biology (personal communication, 5 November 2026).",
    "This figure is a schematic. It involves no computation and shows no result from this project's docking.",
]
wrap = 190
lines = []
for f in foot:
    lines.extend(textwrap.wrap(f, wrap))
ax.text(0.45, 0.1, "\n".join(lines), fontsize=9.5, color=INK3, ha="left", va="bottom", linespacing=1.35)

print()
print(HYPOTHESIS_TITLE)
print("  %s" % HYPOTHESIS_BODY)
print(RISK_TITLE)
print("  %s" % RISK_BODY)
print("  %s" % RISK_EXTRA)

figmeta.note("steps", len(STEPS))
figmeta.note("untested_link_labelled", True)
figmeta.note("computation", "none")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, dpi=200)
print()
print("wrote %s and %s" % (OUT, os.path.splitext(OUT)[0] + ".json"))
