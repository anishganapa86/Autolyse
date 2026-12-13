import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

COMPLEXES = ["2y2b", "3hs4", "hdac8"]
LABEL = {"gnina": "custom GNINA file", "ad4zn": "AutoDock4Zn"}
COLOR = {"gnina": "#0072B2", "ad4zn": "#D55E00"}
MARK = {"gnina": "o", "ad4zn": "s"}
SIZES = (9, 8, 7)


def style():
    plt.rcParams.update({
        "font.size": SIZES[0], "axes.labelsize": SIZES[0], "axes.titlesize": SIZES[0],
        "legend.fontsize": SIZES[1], "xtick.labelsize": SIZES[2], "ytick.labelsize": SIZES[2],
        "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "axes.titleweight": "regular", "axes.titlelocation": "left",
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def fig_rmsd(out, per_seed, per_complex, methods, pose_set):
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    rng = np.random.default_rng(0)
    width = 0.34
    for j, method in enumerate(methods):
        off = (j - (len(methods) - 1) / 2) * width * 1.1
        for i, cx in enumerate(COMPLEXES):
            s = per_seed[(per_seed["method"] == method) & (per_seed["complex"] == cx)]
            if s.empty:
                continue
            x = i + off + rng.uniform(-0.06, 0.06, len(s))
            ax.scatter(x, s["rmsd"], s=14, marker=MARK[method], color=COLOR[method], alpha=0.75, linewidths=0, zorder=3)
            ax.scatter(np.full(len(s), i + off) + 0.0, s["best9"], s=12, marker=MARK[method], facecolors="none",
                       edgecolors=COLOR[method], linewidths=0.6, alpha=0.9, zorder=2)
            ax.plot([i + off - 0.13, i + off + 0.13], [s["rmsd"].median()] * 2, color="black", lw=1.4, zorder=4)
    ax.axhline(2.0, color="#6B6B6B", lw=0.8, ls="--", zorder=1)
    ax.text(len(COMPLEXES) - 0.5, 2.0, "2 Å", va="bottom", ha="right", fontsize=SIZES[1], color="#6B6B6B")
    ax.set_xticks(range(len(COMPLEXES)))
    ax.set_xticklabels(["2Y2B", "3HS4", "HDAC8"])
    ax.set_ylabel("Heavy-atom RMSD to crystal ligand (Å)")
    ax.set_ylim(bottom=0)
    ax.margins(x=0.06, y=0.04)
    handles = [Line2D([], [], marker=MARK[m], ls="", color=COLOR[m], label=LABEL[m] + ", top pose") for m in methods]
    handles.append(Line2D([], [], marker="o", ls="", markerfacecolor="none", color="#444444", label="best of nine poses"))
    handles.append(Line2D([], [], color="black", lw=1.4, label="median of 5 seeds"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.02, -0.12), ncol=2, handletextpad=0.3, columnspacing=1.0)
    fig.savefig(out / "d2_fig1_redock_rmsd.png")
    plt.close(fig)


def fig_pb(out, by_test, methods, sidecar):
    tests = list(dict.fromkeys(by_test["test"]))
    cols = [(m, cx) for m in methods for cx in COMPLEXES]
    data = np.zeros((len(tests), len(cols)))
    for j, (m, cx) in enumerate(cols):
        for i, t in enumerate(tests):
            r = by_test[(by_test["method"] == m) & (by_test["test"] == t)]
            data[i, j] = float(r[f"passes_{cx}"].iloc[0]) if not r.empty else np.nan
    excluded = [bool(by_test[by_test["test"] == t]["excluded_crystal_fails"].iloc[0]) or t == sidecar["posebusters_excluded_rmsd_test"] for t in tests]
    fig, ax = plt.subplots(figsize=(3.5, 0.17 * len(tests) + 0.9))
    im = ax.imshow(data, cmap="Blues", vmin=0, vmax=5, aspect="auto")
    for i in range(len(tests)):
        for j in range(len(cols)):
            v = data[i, j]
            if np.isnan(v):
                continue
            ax.text(j, i, f"{int(v)}", ha="center", va="center", fontsize=SIZES[2], color="white" if v > 3 else "black")
    for i, ex in enumerate(excluded):
        if ex:
            ax.add_patch(plt.Rectangle((-0.5, i - 0.5), len(cols), 1, fill=False, hatch="////", edgecolor="#888888", lw=0))
    ax.set_yticks(range(len(tests)))
    ax.set_yticklabels([t.replace("_", " ") for t in tests])
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([cx.upper() for _, cx in cols], rotation=0)
    for k, m in enumerate(methods):
        ax.text((k * len(COMPLEXES) + (len(COMPLEXES) - 1) / 2), -1.2, LABEL[m], ha="center", va="bottom", fontsize=SIZES[1], color=COLOR[m])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cbar = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03)
    cbar.set_label("top poses passing (of 5 seeds)", fontsize=SIZES[1])
    cbar.ax.tick_params(labelsize=SIZES[2])
    fig.savefig(out / "d2_fig2_posebusters.png")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    a = Path(args.analysis)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    style()
    per_seed = pd.read_csv(a / "d2_per_seed.csv")
    per_complex = pd.read_csv(a / "d2_per_complex.csv")
    by_test = pd.read_csv(a / "d2_posebusters_by_test.csv")
    sidecar = json.loads((a / "d2_sidecar.json").read_text())
    methods = [m for m in sidecar["methods"] if m in set(per_seed["method"])]
    fig_rmsd(out, per_seed, per_complex, methods, sidecar["pose_set"])
    fig_pb(out, by_test, methods, sidecar)
    for name, frame in (("d2_fig1_redock_rmsd", per_seed), ("d2_fig2_posebusters", by_test)):
        frame.to_csv(out / f"{name}.csv", index=False)
        (out / f"{name}.json").write_text(json.dumps({
            "pose_set": sidecar["pose_set"], "data_file": f"{name}.csv", "methods": methods,
            "rmsd_cut_A": sidecar["rmsd_cut_A"], "seeds": sidecar["seeds"],
            "posebusters_tests_crystal_failed": sidecar["posebusters_tests_crystal_failed"],
            "pose_files": sidecar["pose_files"],
        }, indent=1))


main()
