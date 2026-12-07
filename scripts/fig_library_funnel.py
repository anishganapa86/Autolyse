import csv
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figmeta

figmeta.install()

from compare_targets import looks_like_mixture

RDLogger.DisableLog("rdApp.*")

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
BASE = "#c3c2b7"

LIBRARY = "library/library_all.csv"
REJECTED = "library/gras_rejected.csv"
MANIFEST = "library/screen_state_manifest.csv"
OCT_RAW = "results/screen_ranked.csv"
OCT_SC = "results/screen_ranked_sizecorrected.csv"
CANON = "results/screen_canon_s%d/amiE/results.csv"
SEEDS = [0, 1, 2, 3, 4]
OUT = "results/fig_library_funnel.png"
TOPN = 20

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
                     "axes.labelsize": 11, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})

GEMDIOL = Chem.MolFromSmarts("[CX4]([OX2H1])[OX2H1]")


def read(path):
    if not os.path.exists(path):
        sys.exit("missing %s; run from the repo root" % path)
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def idx_from_pose(pose_id):
    return pose_id.split("_")[1]


def short(name, n=34):
    return name if len(name) <= n else name[: n - 1] + "…"


def main():
    lib = read(LIBRARY)
    rej = read(REJECTED)
    man = read(MANIFEST)
    man_by = {r["idx"]: r for r in man}
    sources = {}
    for r in man:
        sources[r["source"]] = sources.get(r["source"], 0) + 1

    print("library_all.csv: %d rows, %d distinct CAS, %d distinct names" % (
        len(lib), len({r["cas"] for r in lib}), len({r["compound"] for r in lib})))
    print("gras_rejected.csv: %d rows" % len(rej))
    print("screen_state_manifest.csv: %d rows, sources %s" % (len(man), sources))

    per_seed = []
    for s in SEEDS:
        rows = read(CANON % s)
        per_seed.append({r["name"].split("_")[0]: float(r["best_vina"]) for r in rows if r["status"] == "ok" and r["best_vina"]})
        print("canonical seed %d: %d compounds with a best_vina" % (s, len(per_seed[-1])))
    common = set.intersection(*[set(d) for d in per_seed])
    med = {i: float(np.median([d[i] for d in per_seed])) for i in common}
    print("docked in every seed: %d" % len(med))

    ha, has_s, fdc, delisted, gem, mixture = {}, {}, {}, {}, {}, {}
    for i, r in man_by.items():
        m = Chem.MolFromSmiles(r["smiles"]) if r["smiles"] else None
        ha[i] = m.GetNumHeavyAtoms() if m is not None else None
        has_s[i] = bool(m is not None and any(a.GetSymbol() == "S" for a in m.GetAtoms()))
        gem[i] = bool(m is not None and m.HasSubstructMatch(GEMDIOL))
        up = r["compound"].upper()
        fdc[i] = "FD&C" in up
        delisted[i] = "--DELISTED" in up
        mixture[i] = bool(looks_like_mixture(r["compound"]))
    pyr = {i for i, r in man_by.items() if "DIMETHYLISOXAZOL" in r["compound"].upper()}
    mix_false = {i for i in man_by if mixture[i] and "TYROSIN" in man_by[i]["compound"].upper()}
    for i in mix_false:
        mixture[i] = False
    print("dropped from the mixture group as substring false positives (ROSIN inside TYROSINE): %s" % sorted(man_by[i]["compound"] for i in mix_false))

    docked = sorted(med)
    can_raw = sorted(docked, key=lambda i: med[i])
    can_ha = sorted([i for i in docked if ha[i]], key=lambda i: med[i] / ha[i])
    oct_raw_rows = sorted(read(OCT_RAW), key=lambda r: int(r["rank"]))
    oct_sc_all = read(OCT_SC)
    oct_sc_rows = sorted([r for r in oct_sc_all if r["size_corrected_rank"]], key=lambda r: int(r["size_corrected_rank"]))
    print("October size-corrected file: %d rows, %d ranked, %d left unranked by the correction" % (
        len(oct_sc_all), len(oct_sc_rows), len(oct_sc_all) - len(oct_sc_rows)))
    oct_raw = [idx_from_pose(r["pose_id"]) for r in oct_raw_rows]
    missing_oct = sorted(set(man_by) - set(oct_raw))
    print("library entries absent from the October raw ranking: %s" % [(i, man_by[i]["compound"]) for i in missing_oct])
    unranked = [r for r in oct_sc_all if not r["size_corrected_rank"]]
    n_unr_mix = sum(1 for r in unranked if r["mixture words"])
    unr_ha = sorted({r["heavy atoms"] for r in unranked if not r["mixture words"]})
    print("October size-corrected unranked: %d (%d with a mixture word; the rest have heavy-atom counts %s)" % (len(unranked), n_unr_mix, unr_ha))
    oct_sc = [idx_from_pose(r["pose_id"]) for r in oct_sc_rows]
    lists = [
        ("October, raw\nCNN affinity", oct_raw, "October protocol, CNN rescoring, %d ranked entries" % len(oct_raw_rows)),
        ("October,\nsize-corrected", oct_sc, "October protocol, CNN affinity corrected for heavy-atom count, %d ranked entries" % len(oct_sc_rows)),
        ("Canonical, raw\nVina score", can_raw, "canonical protocol, median best_vina over 5 seeds, 1,389 compounds"),
        ("Canonical, Vina\nper heavy atom", can_ha, "canonical protocol, median best_vina divided by HA"),
    ]

    print()
    print("check against docs/screen_compare.md: canonical raw #1-#3: %s" % "; ".join(
        "%s %.2f" % (short(man_by[i]["compound"], 28), med[i]) for i in can_raw[:3]))
    print("check against docs/screen_compare.md: canonical per-HA #1: %s %.3f" % (
        man_by[can_ha[0]]["compound"], -med[can_ha[0]] / ha[can_ha[0]]))
    print()

    base_s = 100 * sum(has_s[i] for i in docked) / len(docked)
    base_f = 100 * sum(fdc[i] for i in docked) / len(docked)
    print("base rates among the %d docked compounds: contains sulfur %.1f%% (%d), FD&C colour additive name %.1f%% (%d)" % (
        len(docked), base_s, sum(has_s[i] for i in docked), base_f, sum(fdc[i] for i in docked)))
    print()
    shares = []
    for label, lst, desc in lists:
        top = lst[:TOPN]
        ns = sum(has_s.get(i, False) for i in top)
        nf = sum(fdc.get(i, False) for i in top)
        shares.append((ns, nf))
        print("%s  [%s]" % (label.replace("\n", " "), desc))
        print("  top %d: contains sulfur %d, FD&C colour additive %d" % (TOPN, ns, nf))
        for k, i in enumerate(top, 1):
            print("   %2d  %-44s %s%s" % (k, short(man_by[i]["compound"], 44), "S " if has_s.get(i) else "  ", "FD&C" if fdc.get(i) else ""))
    print()

    def rank_in(lst, i):
        try:
            return lst.index(i) + 1
        except ValueError:
            return None

    groups = [
        ("geminal diol in SMILES", [i for i in man_by if gem[i]]),
        ("two delisted azo dyes", [i for i in man_by if delisted[i]]),
        ("pyrazolyl-imidazolidinediones", sorted(pyr)),
        ("mixture or ester-blend names", [i for i in man_by if mixture[i]]),
    ]
    print("flagged entries and their best rank in each list (blank = not in the list)")
    table = []
    for name, ids in groups:
        ranks = []
        for _l, lst, _d in lists:
            rs = [rank_in(lst, i) for i in ids]
            rs = [r for r in rs if r]
            ranks.append(min(rs) if rs else None)
        table.append((name, len(ids), ranks))
        print("  %-34s n=%-3d best ranks: %s" % (name, len(ids), ranks))
        for i in ids[:12]:
            print("      %-44s %s" % (short(man_by[i]["compound"], 44), [rank_in(lst, i) for _l, lst, _d in lists]))
    print()

    def reject_group(reason):
        if reason.startswith("no organic component"):
            return "no organic component"
        if reason.startswith("not a defined small molecule"):
            return "not a defined small molecule"
        if reason.startswith("MW") and "below" in reason and ";" not in reason:
            return "MW below 150"
        if reason.startswith("no PubChem"):
            return "no PubChem structure"
        if reason.startswith("multi-component"):
            return "multi-component mixture"
        return "outside MW, logP, HBD or HBA limits"
    order = ["no organic component", "not a defined small molecule", "MW below 150", "no PubChem structure",
             "outside MW, logP, HBD or HBA limits", "multi-component mixture"]
    tally = {k: 0 for k in order}
    for r in rej:
        tally[reject_group(r["reason"])] += 1
    groups_rej = [(k, tally[k]) for k in order]
    print("rejected at library build: " + "; ".join("%s %d" % g for g in groups_rej) + "; total %d" % sum(n for _l, n in groups_rej))

    n_lib = len(lib)
    n_dock = len(med)
    n_reused = sources.get("reused", 0)
    n_neut = sources.get("neutralised", 0)
    n_excl = sources.get("excluded", 0)
    print("funnel: library %d, docked %d (reused %d, neutralised %d), excluded %d" % (n_lib, n_dock, n_reused, n_neut, n_excl))

    fig = plt.figure(figsize=(13.2, 11.4))
    gs = fig.add_gridspec(2, 2, left=0.145, right=0.975, top=0.925, bottom=0.275, hspace=0.66, wspace=0.12,
                          height_ratios=[1.0, 1.1])
    ax = fig.add_subplot(gs[0, 0])
    cx = fig.add_subplot(gs[0, 1])
    bx = fig.add_subplot(gs[1, :])

    ax.set_title("A. From the rejected rows to the docked set", loc="left")
    ax.set_xlim(0, 1950)
    ax.set_ylim(3.6, -0.6)
    ax.grid(True, axis="x", color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    shade = [FAINT, BASE, MUTED, INK3, INK2, FOCUS]
    left = 0
    for (lab, n), c in zip(groups_rej, shade):
        ax.barh(0, n, left=left, height=0.5, color=c, edgecolor=SURFACE, linewidth=0.8, zorder=3)
        left += n
    ax.text(left + 20, 0, "%d rows rejected" % left, va="center", fontsize=9.5, color=INK2)
    ax.barh(1, n_lib, height=0.5, color=MUTED, zorder=3)
    ax.text(n_lib + 20, 1, "%s library entries" % format(n_lib, ","), va="center", fontsize=9.5, color=INK2)
    ax.barh(2, n_reused, height=0.5, color=INK2, zorder=3)
    ax.barh(2, n_neut, left=n_reused, height=0.5, color=MUTED, zorder=3)
    ax.text(n_dock + 20, 2, "%s docked" % format(n_dock, ","), va="center", fontsize=9.5, color=INK2)
    ax.barh(3, n_excl, height=0.5, color=FOCUS, zorder=3)
    ax.text(n_excl + 30, 3, "%d not docked (permanent charge)" % n_excl, va="center", fontsize=9.5, color=INK2)
    ax.set_yticks([0, 1, 2, 3])
    ax.set_yticklabels(["rejected at\nlibrary build", "library", "canonical\nscreen", "excluded"], fontsize=10)
    ax.set_xlabel("compounds", labelpad=4)
    reason_txt = "Rejected, left to right: " + "; ".join("%d %s" % (n, l) for l, n in groups_rej) + "."
    wrap = []
    line = ""
    for w in reason_txt.split(" "):
        if len(line) + len(w) + 1 > 118:
            wrap.append(line)
            line = w
        else:
            line = (line + " " + w).strip()
    wrap.append(line)
    wrap.append("Docked (dark | light): %s with a net-neutral state already prepared | %d neutralised." % (format(n_reused, ","), n_neut))
    for k, t in enumerate(wrap):
        ax.text(0, -0.285 - 0.070 * k, t, fontsize=8, color=INK3, va="top", transform=ax.transAxes, clip_on=False)

    cx.set_title("C. Flagged entries and their best rank", loc="left")
    cx.axis("off")
    cx.set_xlim(0, 1)
    cx.set_ylim(0, 1)
    heads = ["Oct.\nraw", "Oct.\nsize-corr.", "Canon.\nraw", "Canon.\nper HA"]
    xs = [0.62, 0.75, 0.87, 0.98]
    cx.text(0.0, 0.80, "flagged group (entries)", fontsize=9.5, color=INK2, va="bottom")
    for h, x in zip(heads, xs):
        cx.text(x, 0.80, h, fontsize=9, color=INK2, va="bottom", ha="center")
    cx.plot([0, 1], [0.78, 0.78], color=BASE, linewidth=0.8)
    for k, (name, n, ranks) in enumerate(table):
        y = 0.66 - 0.14 * k
        cx.text(0.0, y, "%s (%d)" % (name, n), fontsize=9.5, color=INK, va="center")
        for r, x in zip(ranks, xs):
            top20 = r is not None and r <= TOPN
            cx.text(x, y, "%d" % r if r else "–", fontsize=10, ha="center", va="center",
                    color=FOCUS if top20 else INK2, fontweight="bold" if top20 else "normal")
    cx.text(0.0, 0.04, "Number = best rank any entry of the group reaches in that list (1 = top).\nBlue = inside the top %d. A dash = no entry of the group is ranked in that list." % TOPN,
            fontsize=8.5, color=INK3, va="top")

    bx.set_title("B. What sits in the top %d of each ranked list" % TOPN, loc="left")
    ypos = np.arange(len(lists))
    h = 0.34
    sv = [100 * s_ / TOPN for s_, _f in shares]
    fv = [100 * f_ / TOPN for _s, f_ in shares]
    bx.barh(ypos - h / 2, sv, height=h, color=INK2, label="contains sulfur (dashed line: %.1f%% of the docked set)" % base_s, zorder=3)
    bx.barh(ypos + h / 2, fv, height=h, color=FOCUS, label="FD&C colour additive in the name (dashed line: %.1f%%)" % base_f, zorder=3)
    for yp, v, (s_, f_) in zip(ypos, sv, shares):
        bx.text(v + 1, yp - h / 2, "%d of %d" % (s_, TOPN), va="center", fontsize=9, color=INK2)
    for yp, v, (s_, f_) in zip(ypos, fv, shares):
        bx.text(v + 1, yp + h / 2, "%d of %d" % (f_, TOPN), va="center", fontsize=9, color=FOCUS)
    bx.axvline(base_s, color=INK2, linewidth=1.0, linestyle=(0, (4, 3)), zorder=2)
    bx.axvline(base_f, color=FOCUS, linewidth=1.0, linestyle=(0, (4, 3)), zorder=2)
    bx.set_yticks(ypos)
    bx.set_yticklabels([l for l, _x, _d in lists], fontsize=10)
    bx.set_xlim(0, 100)
    bx.set_ylim(len(lists) - 0.5, -0.6)
    bx.set_xlabel("share of the top %d (%%)" % TOPN)
    bx.grid(True, axis="x", color=GRID, linewidth=0.7, zorder=0)
    bx.set_axisbelow(True)
    bx.legend(loc="lower right", fontsize=10, labelcolor=INK2)

    miss_txt = ", ".join("%s (library index %s)" % (man_by[i]["compound"], i) for i in missing_oct)
    foot = [
        "October and canonical are two protocol versions of the same screen. October: CNN rescoring, no custom metal term, up to two charge states per compound. Canonical: neutral states, custom zinc term at",
        "weight 0.50, no CNN rescoring, seeds 0 to 4 (pose set screen_canon); canonical ranks use the median best_vina over the five seeds. October ranks are the files results/screen_ranked*.csv. HA = heavy atoms.",
        "Oct. = October protocol, Canon. = canonical protocol. Sulfur = any sulfur atom in the docked neutral SMILES, sulfonates included. FD&C and delisted status are read from compound names.",
        "Mixture group = compare_targets.looks_like_mixture minus %d substring false positives (ROSIN inside TYROSINE). Geminal diol (one carbon, two hydroxyls) = OXYSTEARIN." % len(mix_false),
        "Pyrazolyl-imidazolidinediones = the two entries whose name contains DIMETHYLISOXAZOL (CAS 1217341-48-4 and 1119831-25-2).",
        "October ranked files hold %d compounds, not %d: %s is absent (name-keying; docs/screen_audit.md)." % (len(oct_raw_rows), n_lib, miss_txt),
        "The October size-corrected list leaves %d entries unranked: %d carry a mixture word and %d have %s heavy atoms." % (
            len(unranked), n_unr_mix, len(unranked) - n_unr_mix, "/".join(unr_ha)),
        "The library has 1,393 distinct CAS numbers and 1,392 distinct names (two glycerol phosphates share a name). Library composition is not evidence of activity against AmiE.",
    ]
    for k, t in enumerate(foot):
        fig.text(0.013, 0.205 - 0.0215 * k, t, fontsize=8.1, color=INK2, va="top", ha="left")
    fig.suptitle("The library screen under two protocols: how it narrows and what reaches the top", x=0.013, ha="left", y=0.975,
                 fontsize=13, fontweight="bold")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    fig.savefig(OUT, dpi=200)
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
