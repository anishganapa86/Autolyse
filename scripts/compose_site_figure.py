import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figmeta

figmeta.install()
import numpy as np
from matplotlib.lines import Line2D

INK = "#0b0b0b"
INK_SOFT = "#52514e"
INK_MUTED = "#86847f"
SURFACE = "#fcfcfb"


def trim(img, tol=6):
    g = img[:, :, :3].mean(axis=2)
    mask = g < (255 - tol)
    if not mask.any():
        return img
    rows = np.where(mask.any(axis=1))[0]
    cols = np.where(mask.any(axis=0))[0]
    r0, r1 = rows[0], rows[-1] + 1
    c0, c1 = cols[0], cols[-1] + 1
    pr = int(0.02 * (r1 - r0)) + 4
    pc = int(0.02 * (c1 - c0)) + 4
    return img[max(0, r0 - pr):min(img.shape[0], r1 + pr),
               max(0, c0 - pc):min(img.shape[1], c1 + pc)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig", required=True)
    ap.add_argument("--title", default="")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--footnote", default="")
    ap.add_argument("--out")
    ap.add_argument("--no-trim", action="store_true")
    args = ap.parse_args()

    png = args.fig if args.fig.endswith(".png") else args.fig + ".png"
    stem = png[:-4]
    if not os.path.exists(png):
        raise SystemExit("missing " + png)

    img = plt.imread(png)
    if img.dtype != np.uint8:
        img = (img * 255).astype(np.uint8)
    if img.shape[2] == 4:
        img = img[:, :, :3]
    if not args.no_trim:
        img = trim(img)

    meta = {}
    if os.path.exists(stem + ".meta.json"):
        meta = json.load(open(stem + ".meta.json"))
    legend = meta.get("legend", [])
    zres = meta.get("zinc_residues", [])

    ih, iw = img.shape[0], img.shape[1]
    fw = 9.0
    plot_h = fw * ih / float(iw)
    head = 1.05 if args.title else 0.18
    foot = 0.86 if (args.footnote or zres) else 0.2
    fh = plot_h + head + foot

    fig = plt.figure(figsize=(fw, fh))
    fig.patch.set_facecolor(SURFACE)
    ax = fig.add_axes([0.0, foot / fh, 1.0, plot_h / fh])
    ax.imshow(img, interpolation="antialiased")
    ax.set_axis_off()
    ax.set_facecolor(SURFACE)

    if args.title:
        fig.text(0.018, 1 - 0.30 / fh, args.title, fontsize=14, color=INK,
                 ha="left", va="top")
    if args.subtitle:
        fig.text(0.018, 1 - 0.63 / fh, args.subtitle, fontsize=10, color=INK_SOFT,
                 ha="left", va="top")

    if legend:
        handles = [Line2D([], [], marker="o", ls="", ms=9, color=e["color"],
                          label="%s  —  %.2f Å" % (e["label"], e["dist"]))
                   for e in legend]
        handles.append(Line2D([], [], marker="o", ls="", ms=9, color="#6f7684",
                              label="catalytic Zn²⁺"))
        leg = ax.legend(handles=handles, loc="upper right", frameon=True,
                        framealpha=0.92, edgecolor="#dcdbd6", fontsize=9.5,
                        borderpad=0.7, labelspacing=0.55)
        leg.get_frame().set_facecolor("#ffffff")
        for t in leg.get_texts():
            t.set_color(INK)

    notes = []
    if zres:
        notes.append("Zinc-coordinating residues shown as sticks: " + ", ".join(zres) + ".")
    if args.footnote:
        notes.append(args.footnote)
    if notes:
        fig.text(0.018, 0.22 / fh, "\n".join(notes), fontsize=8, color=INK_MUTED,
                 ha="left", va="bottom", linespacing=1.5)

    out = args.out or (stem + "_captioned")
    d = os.path.dirname(out)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.savefig(out + ".png", dpi=300, facecolor=SURFACE)
    fig.savefig(out + ".pdf", facecolor=SURFACE)
    print("wrote %s.png and %s.pdf" % (out, out))


if __name__ == "__main__":
    main()
