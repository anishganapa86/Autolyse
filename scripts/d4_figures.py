import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figmeta

figmeta.install()

SIZES = (9, 8, 7)
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREY = "#B8B8B8"
INK2 = "#6B6B6B"
N1_LO, N1_HI = 19, 35

CLASSES = [
    ("design", "ester", "Ester designs (main set)"),
    ("design", "amide", "Amide designs (weaker set)"),
    ("head_swap_control", None, "Head-swap controls"),
    ("random_pair", None, "Random pairings"),
    ("part", None, "Parts"),
]
STATUS = [("dock", "eligible tier, to dock", BLUE, None),
          ("hold_pending_D3", "held pending D3", ORANGE, "////"),
          ("other", "not docked (failed a rule or limit)", GREY, None)]
WINDOW = "#EFEFEF"


def style():
    plt.rcParams.update({
        "font.size": SIZES[0], "axes.labelsize": SIZES[0], "axes.titlesize": SIZES[0],
        "legend.fontsize": SIZES[1], "xtick.labelsize": SIZES[2], "ytick.labelsize": SIZES[2],
        "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "axes.titleweight": "regular", "axes.titlelocation": "left",
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
        "hatch.linewidth": 0.5, "figure.labelsize": SIZES[0],
    })


def class_frame(df):
    rows = []
    for role, lset, label in CLASSES:
        sub = df[df["role"] == role]
        if lset:
            sub = sub[sub["link_set"] == lset]
        sub = sub.assign(status=np.where(sub["dock_status"].isin(["dock", "hold_pending_D3"]), sub["dock_status"], "other"))
        g = sub.groupby(["heavy_atoms", "status"]).size().rename("n").reset_index()
        g["class"] = label
        rows.append(g)
    return pd.concat(rows, ignore_index=True)


def fig_classes(df):
    data = class_frame(df)
    lo, hi = int(df["heavy_atoms"].min()), int(df["heavy_atoms"].max())
    xs = np.arange(lo, hi + 1)
    fig, axes = plt.subplots(len(CLASSES), 1, figsize=(3.5, 5.0), sharex=True)
    for ax, (role, lset, label) in zip(axes, CLASSES):
        sub = data[data["class"] == label]
        bottom = np.zeros(len(xs))
        for key, _, colour, hatch in STATUS:
            v = np.array([sub[(sub["heavy_atoms"] == x) & (sub["status"] == key)]["n"].sum() for x in xs], dtype=float)
            ax.bar(xs, v, bottom=bottom, width=0.85, color=colour, hatch=hatch, edgecolor="white" if hatch is None else "#7a5200",
                   linewidth=0 if hatch is None else 0.3)
            bottom += v
        ax.axvspan(N1_LO - 0.5, N1_HI + 0.5, color=WINDOW, lw=0, zorder=0)
        ax.set_title(f"{label}, n = {int(bottom.sum())}", loc="left")
        ax.margins(x=0.02, y=0.12)
        figmeta.note("n_" + label.split(" (")[0].lower().replace(" ", "_").replace("-", "_"), int(bottom.sum()))
    axes[-1].set_xlabel("Heavy-atom count")
    fig.supylabel("Molecules")
    handles = [Patch(facecolor=c, hatch=h, edgecolor="#7a5200" if h else c, linewidth=0.3, label=lab) for _, lab, c, h in STATUS]
    handles.append(Patch(facecolor=WINDOW, edgecolor="#BBBBBB", linewidth=0.5, label=f"design size window, {N1_LO} to {N1_HI}"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=1, handlelength=1.2, fontsize=SIZES[1],
               columnspacing=1.0)
    fig.subplots_adjust(hspace=0.6, left=0.17, bottom=0.1)
    return fig, data


def funnel_frame(counts):
    s = counts["by_set"]
    stage = counts["stage"]
    steps = [
        ("Constructions enumerated", "enumerated"),
        ("Constructions built", "built"),
        ("Distinct (InChIKey)", "unique_designs"),
        ("Pass E1 to E9", "pass_E_rules"),
        ("Pass N1 to N3", "pass_C3"),
        ("Eligible tier, to dock", "dock_eligible_tier"),
        ("With a head-swap control", "dock_with_control"),
        ("With 10+ random pairings", "dock_with_k_min_random"),
    ]
    rows = []
    for label, key in steps:
        vals = {k: s[k][key] for k in ("ester", "amide")}
        rows.append({"stage": label, "ester": vals["ester"], "amide": vals["amide"], "total": vals["ester"] + vals["amide"]})
    frame = pd.DataFrame(rows)
    assert int(frame.loc[0, "total"]) == stage["enumerated"]
    return frame


def fig_funnel(counts):
    frame = funnel_frame(counts)
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    y = np.arange(len(frame))[::-1]
    ax.barh(y, frame["ester"], color=BLUE, height=0.7, label="ester set")
    ax.barh(y, frame["amide"], left=frame["ester"], color=ORANGE, hatch="////", edgecolor="#7a5200", linewidth=0.3, height=0.7,
            label="amide set")
    for yy, tot in zip(y, frame["total"]):
        ax.text(tot + 30, yy, f"{int(tot)}", va="center", ha="left", fontsize=SIZES[2])
    ax.set_yticks(y)
    ax.set_yticklabels(frame["stage"], fontsize=SIZES[2])
    ax.set_xlabel("Count")
    ax.set_xlim(0, frame["total"].max() * 1.22)
    ax.legend(loc="lower right", fontsize=SIZES[1], handlelength=1.2)
    fig.subplots_adjust(left=0.40, right=0.98, bottom=0.18, top=0.98)
    for k, v in counts["stage"].items():
        if isinstance(v, (int, float)):
            figmeta.note("stage_" + k, v)
    return fig, frame


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    style()
    df = pd.read_csv(args.candidates, low_memory=False)
    counts = json.loads(Path(args.counts).read_text())
    fig, data = fig_classes(df)
    fig.savefig(out / "d4_fig1_candidate_set.png")
    plt.close(fig)
    data.to_csv(out / "d4_fig1_candidate_set.csv", index=False)
    fig, frame = fig_funnel(counts)
    fig.savefig(out / "d4_fig2_funnel.png")
    plt.close(fig)
    frame.to_csv(out / "d4_fig2_funnel.csv", index=False)


if __name__ == "__main__":
    main()
