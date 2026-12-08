import argparse
import csv
import glob
import gzip
import math
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

import figmeta

figmeta.install()

CLASSES = [
    ("hydroxamate", "[CX3](=O)[NX3][OX2H1,OX1-]"),
    ("carboxylate", "[CX3](=[OX1])[OX2H1,OX1-]"),
    ("catechol", "[OX2H1,OX1-]c1ccccc1[OX2H1,OX1-]"),
    ("thiol", "[SX2H1]"),
    ("amide", "[CX3](=[OX1])[NX3]"),
    ("ester", "[CX3](=[OX1])[OX2][#6]"),
    ("ketone/aldehyde", "[#6][CX3](=[OX1])[#6,H]"),
    ("alcohol", "[OX2H1][CX4]"),
    ("ether", "[#6][OX2][#6]"),
]

COORD_LO, COORD_HI = 1.9, 2.2
REF_ZN_O = 2.24
REF_ZN_O_SURVEY = 1.97
REF_ZN_N = 2.04
REF_ZN_S = 2.32


def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers are: %s" % (path, " or ".join(wanted), ", ".join(fields)))


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in " + path)


def read_first(path):
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt") as handle:
            text = handle.read()
    except OSError:
        return None
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    for mol in sup:
        if mol is not None:
            try:
                Chem.SanitizeMol(mol)
            except Exception:
                pass
            return mol
    return None


def nearest(mol, zn, elements=("O", "N", "S")):
    conf = mol.GetConformer()
    best = None
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in elements:
            p = conf.GetAtomPosition(atom.GetIdx())
            d = math.dist((p.x, p.y, p.z), zn)
            if best is None or d < best[0]:
                best = (d, atom.GetSymbol())
    return best


def load_map(path):
    rows = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        key = pick_column(fields, ["title", "name", "ligand", "id"], path)
        comp = pick_column(fields, ["compound", "parent"], path)
        smi = pick_column(fields, ["smiles", "SMILES"], path)
        for row in reader:
            rows[row[key]] = (row[comp], row[smi])
    return rows


def load_results(path):
    out = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        name_col = pick_column(fields, ["name", "title"], path)
        id_col = pick_column(fields, ["id", "run_id"], path)
        for row in reader:
            if row.get("status", "ok") == "ok":
                out[row[id_col]] = row[name_col]
    return out


def percentile(values, q):
    if not values:
        return float("nan")
    s = sorted(values)
    k = (len(s) - 1) * q / 100.0
    lo = int(math.floor(k))
    hi = int(math.ceil(k))
    if lo == hi:
        return s[lo]
    return s[lo] + (s[hi] - s[lo]) * (k - lo)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--poses", default="docking_output/gras_primary/poses")
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--results", default="docking_output/gras_primary/results.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--bin", type=float, default=0.1)
    ap.add_argument("--max-dist", type=float, default=6.0)
    ap.add_argument("--figure", default="figures/fig_zn_distance.png")
    ap.add_argument("--out", default="results/zn_distances.csv")
    args = ap.parse_args()

    need(args.poses, "pose directory")
    need(args.receptor, "receptor")
    need(args.results, "results")
    need(args.map, "ligand map")

    zn = zinc_xyz(args.receptor)
    mapping = load_map(args.map)
    names = load_results(args.results)

    patterns = [(label, Chem.MolFromSmarts(s)) for label, s in CLASSES]
    files = sorted(f for f in glob.glob(os.path.join(args.poses, "*")) if ".sdf" in f)
    if not files:
        raise SystemExit("no pose files in " + args.poses)

    records = []
    unreadable = 0
    for path in files:
        rid = os.path.basename(path).split(".")[0]
        mol = read_first(path)
        if mol is None or mol.GetNumConformers() == 0:
            unreadable += 1
            continue
        hit = nearest(mol, zn)
        if hit is None:
            continue
        dist, element = hit
        title = names.get(rid)
        compound, smiles = mapping.get(title, ("", "")) if title else ("", "")
        labels = []
        if smiles:
            ref = Chem.MolFromSmiles(smiles)
            if ref is not None:
                for label, patt in patterns:
                    if patt is not None and ref.HasSubstructMatch(patt):
                        labels.append(label)
        records.append({"pose_id": rid, "compound": compound, "dist": dist,
                        "element": element, "classes": labels})

    if not records:
        raise SystemExit("no measurable poses")

    dists = [r["dist"] for r in records]
    in_coord = [d for d in dists if COORD_LO <= d <= COORD_HI]
    print("poses measured: %d  (unreadable: %d)" % (len(records), unreadable))
    print("nearest ligand O/N/S to the catalytic zinc, across every docked compound")
    print("  median %.2f A   10th %.2f   90th %.2f   min %.2f   max %.2f" % (
        percentile(dists, 50), percentile(dists, 10), percentile(dists, 90), min(dists), max(dists)))
    print("  inside true Zn-O coordination range (%.1f-%.1f A): %d of %d (%.1f%%)" % (
        COORD_LO, COORD_HI, len(in_coord), len(dists), 100.0 * len(in_coord) / len(dists)))
    print("  reference coordination distances: Zn-O %.2f, Zn-N %.2f, Zn-S %.2f" % (
        REF_ZN_O, REF_ZN_N, REF_ZN_S))
    print()

    print("closest approach, which is what a docking floor would show")
    print("  minimum over all %d poses: %.2f A" % (len(dists), min(dists)))
    print("  1st percentile %.2f   5th percentile %.2f   10th percentile %.2f" % (
        percentile(dists, 1), percentile(dists, 5), percentile(dists, 10)))
    print("  poses closer than the Zn-O reference (%.2f A): %d" % (
        REF_ZN_O, sum(1 for d in dists if d < REF_ZN_O)))
    print()

    edges = []
    x = 1.5
    while x < args.max_dist + args.bin:
        edges.append(round(x, 3))
        x += args.bin
    counts = [0] * (len(edges) - 1)
    for d in dists:
        for i in range(len(counts)):
            if edges[i] <= d < edges[i + 1]:
                counts[i] += 1
                break
    peak = max(range(len(counts)), key=lambda i: counts[i]) if counts else 0
    offscale = sum(1 for d in dists if d >= edges[-1])
    print("most common distance bin: %.1f-%.1f A with %d poses (%.1f%% of all)" % (
        edges[peak], edges[peak + 1], counts[peak], 100.0 * counts[peak] / len(dists)))
    print("poses beyond %.1f A, not shown in the histogram: %d (%.1f%%)" % (
        edges[-1], offscale, 100.0 * offscale / len(dists)))
    print()

    print("does the functional group change how close the ligand gets?")
    print("%-18s %7s %7s %9s %9s %9s" % ("group present", "n", "min", "5th pct", "median", "in 1.9-2.2"))
    rows_for_fig = []
    floors = []
    for label, _ in CLASSES:
        sub = [r["dist"] for r in records if label in r["classes"]]
        if len(sub) < 8:
            continue
        frac = 100.0 * sum(1 for d in sub if COORD_LO <= d <= COORD_HI) / len(sub)
        print("%-18s %7d %7.2f %9.2f %9.2f %8.1f%%" % (
            label, len(sub), min(sub), percentile(sub, 5), percentile(sub, 50), frac))
        rows_for_fig.append((label, sub))
        floors.append((label, percentile(sub, 5)))
    none_of = [r["dist"] for r in records if not r["classes"]]
    if len(none_of) >= 8:
        frac = 100.0 * sum(1 for d in none_of if COORD_LO <= d <= COORD_HI) / len(none_of)
        print("%-18s %7d %7.2f %9.2f %9.2f %8.1f%%" % (
            "none of the above", len(none_of), min(none_of),
            percentile(none_of, 5), percentile(none_of, 50), frac))
        rows_for_fig.append(("none of the above", none_of))
        floors.append(("none of the above", percentile(none_of, 5)))

    floor_spread = (max(v for _, v in floors) - min(v for _, v in floors)) if floors else 0.0
    if floors:
        lo_lab, lo_v = min(floors, key=lambda kv: kv[1])
        hi_lab, hi_v = max(floors, key=lambda kv: kv[1])
        print()
        print("spread of the 5th-percentile closest approach across groups: %.2f A" % floor_spread)
        print("  closest  %-20s %.2f A" % (lo_lab, lo_v))
        print("  furthest %-20s %.2f A" % (hi_lab, hi_v))
    print()

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["pose_id", "compound", "dist", "element", "classes"],
                                lineterminator="\n")
        writer.writeheader()
        for r in sorted(records, key=lambda r: r["dist"]):
            writer.writerow({"pose_id": r["pose_id"], "compound": r["compound"],
                             "dist": "%.3f" % r["dist"], "element": r["element"],
                             "classes": "; ".join(r["classes"])})
    print("wrote %s" % args.out)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print("skipped the figure (matplotlib unavailable: %s)" % exc)
        return

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    plt.rcParams.update({"font.size": 9})

    ax = axes[0]
    centers = [0.5 * (edges[i] + edges[i + 1]) for i in range(len(counts))]
    ax.bar(centers, counts, width=args.bin * 0.92, color="#90a4c4", edgecolor="#4a5568", linewidth=0.4)
    ax.axvspan(COORD_LO, COORD_HI, color="#2c7a7b", alpha=0.20)
    ax.set_ylim(0, max(counts) * 1.26)
    ax.text(0.5 * (COORD_LO + COORD_HI), max(counts) * 1.28,
            "survey Zn-O\nwindow\n%.1f–%.1f Å" % (COORD_LO, COORD_HI), fontsize=7.5, color="#1f5758", ha="center", va="top")
    closest = min(dists)
    ax.axvline(closest, color="#c53030", ls="--", lw=1.1)
    ax.annotate("closest approach\nin %d poses: %.2f Å" % (len(dists), closest),
                xy=(closest, max(counts) * 0.72), xytext=(closest + 0.55, max(counts) * 0.92),
                fontsize=7.5, color="#c53030", ha="left", va="top",
                arrowprops=dict(arrowstyle="-", color="#c53030", lw=0.8))
    ax.set_xlabel("Nearest ligand O/N/S to catalytic zinc (Å)")
    ax.set_ylabel("Top-ranked poses")
    ax.set_title("A   Where docking puts the nearest polar atom", loc="left", fontsize=10, fontweight="bold")
    if offscale:
        ax.text(0.985, 0.955, "%d poses beyond %.0f Å not shown" % (offscale, edges[-1]),
                transform=ax.transAxes, fontsize=7, color="#4a5568", ha="right", va="top")
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    approach = 5.0
    trimmed = [(lab, [d for d in vals if d <= approach]) for lab, vals in rows_for_fig]
    trimmed = [(lab, vals) for lab, vals in trimmed if len(vals) >= 5]
    trimmed.sort(key=lambda kv: -percentile(kv[1], 5))
    if trimmed:
        labels = [t[0] for t in trimmed]
        data = [t[1] for t in trimmed]
        try:
            parts = ax.boxplot(data, orientation="horizontal", widths=0.62, patch_artist=True, showfliers=False)
        except TypeError:
            parts = ax.boxplot(data, vert=False, widths=0.62, patch_artist=True, showfliers=False)
        for box in parts["boxes"]:
            box.set(facecolor="#cbd5e0", edgecolor="#4a5568", linewidth=0.7)
        for med in parts["medians"]:
            med.set(color="#2b6cb0", linewidth=1.6)
        for i, vals in enumerate(data, 1):
            ax.plot([min(vals)], [i], marker="|", color="#c53030", ms=9, mew=1.6, zorder=4)
        ax.set_yticklabels(["%s (n=%d)" % (labels[i], len(data[i])) for i in range(len(labels))], fontsize=7.5)
    ax.axvspan(COORD_LO, COORD_HI, color="#2c7a7b", alpha=0.20)
    for value, text, color in ((REF_ZN_O, "Zn-O %.2f" % REF_ZN_O, "#1f5758"), (REF_ZN_S, "Zn-S %.2f" % REF_ZN_S, "#7b341e")):
        ax.axvline(value, color=color, ls=":", lw=1.0)
    left = min([COORD_LO] + [min(v) for _, v in trimmed]) - 0.2 if trimmed else 1.7
    ax.set_xlim(left, approach + 0.15)
    ax.set_xlabel("Nearest ligand O/N/S to catalytic zinc (Å)")
    ax.set_title("B   Closest approach by functional group, poses within %.0f Å" % approach,
                 loc="left", fontsize=10, fontweight="bold")
    ax.legend(handles=[
        plt.Line2D([], [], color="#1f5758", ls=":", lw=1.0, label="Zn-O in 2Y2B product state %.2f Å" % REF_ZN_O),
        plt.Line2D([], [], color="#7b341e", ls=":", lw=1.0, label="Zn-S literature value %.2f Å" % REF_ZN_S),
        plt.Line2D([], [], color="#c53030", marker="|", ls="", ms=9, mew=1.6, label="closest pose in group"),
    ], loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=6.8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    coord_share = 100.0 * len(in_coord) / len(dists)
    if coord_share < 5 and floor_spread < 0.8 and min(dists) > COORD_HI:
        headline = ("Docking never reaches zinc coordination distance, and the floor is the same "
                    "whatever the functional group")
    elif coord_share < 2 and floor_spread < 0.8:
        headline = ("Only %.1f%% of top poses fall in the %.1f–%.1f Å Zn-O window, and closest approach "
                    "barely depends on functional group" % (coord_share, COORD_LO, COORD_HI))
    elif coord_share >= 25:
        headline = "A substantial fraction of poses reach true Zn-O coordination distance"
    else:
        headline = "Distance from the catalytic zinc across the screened library"
    fig.suptitle(headline, fontsize=12, fontweight="bold", x=0.012, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    figdir = os.path.dirname(args.figure)
    if figdir:
        os.makedirs(figdir, exist_ok=True)
    fig.savefig(args.figure, dpi=200, bbox_inches="tight", facecolor="white")
    stem = os.path.splitext(args.figure)[0]
    fig.savefig(stem + ".pdf", bbox_inches="tight", facecolor="white")
    print("wrote %s and %s.pdf" % (args.figure, stem))


if __name__ == "__main__":
    main()
