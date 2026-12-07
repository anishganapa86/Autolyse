import argparse
import csv
import glob
import gzip
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figmeta

figmeta.install()
import numpy as np
from matplotlib.patches import Patch
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolAlign

RDLogger.DisableLog("rdApp.*")

INK = "#1a1a1a"
GREY = "#8a8a8a"
BLUE = "#2b6cb0"
ORANGE = "#dd6b20"
TEAL = "#2c7a7b"
LIGHT = "#cbd5e0"

ZBG = Chem.MolFromSmarts("[CX3](=O)[NX3][OX2H1,OX1-]")
CHELATORS = [
    "[CX3](=O)[NX3][OX2H1,OX1-]",
    "[OX2H1,OX1-]c1ccccc1[OX2H1,OX1-]",
    "[CX3](=O)[CX4][CX3]=O",
    "[OX2H1,OX1-][CX3]=[CX3][CX3]=O",
]
CHELATORS = [Chem.MolFromSmarts(p) for p in CHELATORS]

METRICS = [
    ("cnn_affinity", "CNN affinity (primary)", BLUE),
    ("cnn_score_x_affinity", "CNN score x affinity", BLUE),
    ("cnn_affinity_best_pose", "CNN affinity, best pose", BLUE),
    ("cnn_score", "CNN score", BLUE),
    ("vina_best_pose", "Vina, best pose", TEAL),
    ("vina_of_cnn_top_pose", "Vina, CNN top pose", TEAL),
    ("baseline_rotatable_bonds", "Rotatable bonds only", GREY),
    ("baseline_heavy_atoms", "Heavy atoms only", GREY),
    ("baseline_mol_weight", "Molecular weight only", GREY),
]


def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path


from auc_lib import auc as _auc


def auc(scores, labels):
    return _auc(scores, labels, min_group=3)


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def read_labels(path):
    out = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            out[row["name"]] = int(row["label"])
    return out


def load_scores(results_path, labels, sdf_path):
    getters = {
        "cnn_affinity": lambda r: to_float(r["top_cnn_affinity"]),
        "cnn_score": lambda r: to_float(r["top_cnn_score"]),
        "cnn_score_x_affinity": lambda r: None if to_float(r["top_cnn_score"]) is None or to_float(r["top_cnn_affinity"]) is None else to_float(r["top_cnn_score"]) * to_float(r["top_cnn_affinity"]),
        "vina_of_cnn_top_pose": lambda r: None if to_float(r["top_vina"]) is None else -to_float(r["top_vina"]),
        "vina_best_pose": lambda r: None if to_float(r["best_vina"]) is None else -to_float(r["best_vina"]),
        "cnn_affinity_best_pose": lambda r: to_float(r["best_cnn_affinity"]),
    }
    per_compound = {}
    with open(results_path, newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] != "ok" or row["name"] not in labels:
                continue
            entry = per_compound.setdefault(row["name"], {})
            for key, fn in getters.items():
                value = fn(row)
                if value is not None and (key not in entry or value > entry[key]):
                    entry[key] = value
    seen = set()
    for mol in Chem.SDMolSupplier(sdf_path, removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip()
        if name in seen or name not in per_compound:
            continue
        seen.add(name)
        heavy = Chem.RemoveHs(mol)
        per_compound[name]["baseline_mol_weight"] = Descriptors.MolWt(heavy)
        per_compound[name]["baseline_heavy_atoms"] = float(heavy.GetNumHeavyAtoms())
        per_compound[name]["baseline_rotatable_bonds"] = float(Descriptors.NumRotatableBonds(heavy))
    return per_compound


def auc_rows(per_compound, labels, n_boot):
    names = sorted(n for n in per_compound if n in labels)
    y = np.array([labels[n] for n in names])
    rng = np.random.default_rng(0)
    rows = []
    for key, label, color in METRICS:
        values = [per_compound[n].get(key) for n in names]
        if any(v is None for v in values):
            continue
        s = np.array(values, dtype=float)
        point = auc(s, y)
        boots = []
        for _ in range(n_boot):
            pick = rng.integers(0, len(y), len(y))
            value = auc(s[pick], y[pick])
            if not math.isnan(value):
                boots.append(value)
        if len(boots) >= 20:
            lo, hi = np.percentile(boots, [2.5, 97.5])
        else:
            lo, hi = point, point
        rows.append((label, point, lo, hi, color))
    return rows, int(y.sum()), int(len(y) - y.sum())


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in " + path)


def read_poses(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False)
    return [m for m in sup if m is not None]


def contacts(mol, zn):
    conf = mol.GetConformer()
    dists = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(atom.GetIdx())
            dists.append(math.dist((p.x, p.y, p.z), zn))
    if not dists:
        return float("nan"), 0
    return min(dists), sum(1 for d in dists if d <= 2.8)


def pose_file(pose_dir, rid):
    for cand in (os.path.join(pose_dir, rid + ".sdf.gz"), os.path.join(pose_dir, rid + ".sdf")):
        if os.path.exists(cand):
            return cand
    return None


def diagnostics(results_path, labels, sdf_path, pose_dir, receptor):
    best = {}
    with open(results_path, newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] != "ok" or row["name"] not in labels:
                continue
            score = to_float(row["top_cnn_affinity"])
            if score is None:
                continue
            if row["name"] not in best or score > best[row["name"]][0]:
                best[row["name"]] = (score, row["id"])
    flag = {}
    for mol in Chem.SDMolSupplier(sdf_path, removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip()
        if name not in flag:
            flag[name] = Chem.RemoveHs(mol).HasSubstructMatch(ZBG)
    zn = zinc_xyz(receptor)
    groups = {"act_zbg": [], "act_no": [], "dec": []}
    for name, (_, rid) in best.items():
        path = pose_file(pose_dir, rid)
        if path is None:
            continue
        mols = read_poses(path)
        if not mols:
            continue
        dmin, ncl = contacts(mols[0], zn)
        key = "dec" if labels[name] == 0 else ("act_zbg" if flag.get(name) else "act_no")
        groups[key].append((dmin, ncl))
    spec = [("act_zbg", "Actives with\nhydroxamate", ORANGE),
            ("act_no", "Actives without\nhydroxamate", ORANGE),
            ("dec", "Decoys", GREY)]
    out = []
    for key, title, color in spec:
        rows = groups[key]
        if not rows:
            continue
        n = len(rows)
        near = 100.0 * sum(1 for d, _ in rows if d <= 3.0) / n
        bident = 100.0 * sum(1 for _, c in rows if c >= 2) / n
        out.append(("%s\n(n=%d)" % (title, n), near, bident, color))
    return out


def redock(crystal_sdf, poses_path, receptor):
    ref = Chem.SDMolSupplier(crystal_sdf, removeHs=False)[0]
    if ref is None:
        raise SystemExit("could not read " + crystal_sdf)
    zn = zinc_xyz(receptor)
    cryst_d, cryst_n = contacts(ref, zn)
    probe_ref = Chem.RemoveHs(ref)
    rows = []
    for mol in read_poses(poses_path):
        try:
            rms = rdMolAlign.CalcRMS(Chem.RemoveHs(mol), probe_ref)
        except Exception:
            continue
        score = float(mol.GetProp("CNNscore")) if mol.HasProp("CNNscore") else float("nan")
        d, n = contacts(mol, zn)
        rows.append((rms, score, d, n))
    if not rows:
        raise SystemExit("no comparable poses in " + poses_path)
    return rows, cryst_d, cryst_n


def is_chelator(mol):
    heavy = Chem.RemoveHs(mol)
    return any(p is not None and heavy.HasSubstructMatch(p) for p in CHELATORS)


def top_distances(pose_dir, receptor, chel):
    zn = zinc_xyz(receptor)
    out = {}
    for path in sorted(glob.glob(os.path.join(pose_dir, "*"))):
        if ".sdf" not in path:
            continue
        mols = read_poses(path)
        if not mols:
            continue
        stem = os.path.basename(path).split(".")[0]
        name = stem.split("_", 1)[1] if "_" in stem else stem
        out[name] = contacts(mols[0], zn)[0]
        if name not in chel:
            chel[name] = is_chelator(mols[0])
    return out


def water_effect(poses_water, rec_water, poses_nowat, rec_nowat, ligands_sdf):
    chel = {}
    if ligands_sdf and os.path.exists(ligands_sdf):
        for mol in Chem.SDMolSupplier(ligands_sdf, removeHs=False):
            if mol is not None:
                chel[mol.GetProp("_Name").strip()] = is_chelator(mol)
    before = top_distances(poses_water, rec_water, chel)
    after = top_distances(poses_nowat, rec_nowat, chel)
    rows = []
    for name in before:
        if name not in after:
            continue
        pretty = name.replace("_", " ")
        pretty = pretty[0].upper() + pretty[1:] if pretty else name
        pretty = re.sub(r"\s+unverified$", "", pretty, flags=re.I)
        rows.append((pretty, before[name], after[name], chel.get(name, False)))
    rows.sort(key=lambda r: (not r[3], r[2]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench-results", default="docking_output/hdac8_stage1/results.csv")
    ap.add_argument("--bench-labels", default="benchmark/hdac8/labels_stage1.csv")
    ap.add_argument("--bench-sdf", default="benchmark/hdac8/subset_stage1.sdf")
    ap.add_argument("--bench-poses", default="docking_output/hdac8_stage1/poses")
    ap.add_argument("--bench-receptor", default="benchmark/hdac8/receptor_clean.pdb")
    ap.add_argument("--crystal-sdf", default="benchmark/hdac8/crystal_ligand.sdf")
    ap.add_argument("--redock-poses", default="docking_output/hdac8_redock/poses/00001_crystal.sdf.gz")
    ap.add_argument("--amie-rec-water", default="structures/rec_primary_h.pdb")
    ap.add_argument("--amie-poses-water", default="docking_output/smoke_primary/poses")
    ap.add_argument("--amie-rec-nowat", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--amie-poses-nowat", default="docking_output/smoke_nowat/poses")
    ap.add_argument("--smoke-sdf", default="library/smoke_test_ligands.sdf")
    ap.add_argument("--target-name", default="HDAC8")
    ap.add_argument("--target-pdb", default="3F07")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--out", default="figures/fig_benchmark")
    args = ap.parse_args()

    checks = [(args.bench_results, "benchmark results"), (args.bench_labels, "benchmark labels"),
              (args.bench_sdf, "benchmark ligand sdf"), (args.bench_poses, "benchmark pose directory"),
              (args.bench_receptor, "benchmark receptor"), (args.crystal_sdf, "crystal ligand sdf"),
              (args.redock_poses, "redock poses"), (args.amie_rec_water, "AmiE receptor with water"),
              (args.amie_poses_water, "AmiE poses with water"), (args.amie_rec_nowat, "AmiE receptor without water"),
              (args.amie_poses_nowat, "AmiE poses without water")]
    for path, what in checks:
        need(path, what)

    labels = read_labels(args.bench_labels)
    per_compound = load_scores(args.bench_results, labels, args.bench_sdf)
    rows, n_act, n_dec = auc_rows(per_compound, labels, args.boot)
    groups = diagnostics(args.bench_results, labels, args.bench_sdf, args.bench_poses, args.bench_receptor)
    poses, cryst_d, cryst_n = redock(args.crystal_sdf, args.redock_poses, args.bench_receptor)
    smoke = water_effect(args.amie_poses_water, args.amie_rec_water, args.amie_poses_nowat, args.amie_rec_nowat, args.smoke_sdf)

    print("panel A: %d metrics over %d actives and %d decoys" % (len(rows), n_act, n_dec))
    for label, point, lo, hi, _ in rows:
        print("   %-26s %.3f  (%.3f-%.3f)" % (label, point, lo, hi))
    print("panel B: %d groups" % len(groups))
    print("panel C: %d poses, crystal ligand Zn contact %.2f A, %d atoms within 2.8 A" % (len(poses), cryst_d, cryst_n))
    print("panel D: %d ligands (nearest O/N/S to zinc, A: water retained -> water removed)" % len(smoke))
    for name, before, after, binder in smoke:
        print("   %-26s %6.2f -> %6.2f   chelating motif: %s" % (name, before, after, "yes" if binder else "no"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.edgecolor": "#4a5568",
        "axes.linewidth": 0.8,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": "#4a5568",
        "ytick.color": "#4a5568",
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "figure.dpi": 200,
    })

    fig = plt.figure(figsize=(12.4, 9.2))
    gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.42, left=0.16, right=0.975, top=0.885, bottom=0.10)

    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(rows))[::-1]
    for yi, (label, point, lo, hi, color) in zip(y, rows):
        ax.plot([lo, hi], [yi, yi], color=color, lw=2.2, solid_capstyle="round", alpha=0.45)
        ax.plot([point], [yi], "o", color=color, ms=6, zorder=3)
    ax.axvline(0.5, color=GREY, ls=":", lw=1)
    ax.set_ylim(-0.8, len(rows) - 0.1)
    ax.text(0.5, len(rows) - 0.35, "chance", fontsize=7.5, color=GREY, ha="center", va="bottom")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax.set_xlim(min(0.45, min(r[2] for r in rows) - 0.03), max(r[3] for r in rows) + 0.04)
    ax.set_xlabel("AUC (95% CI)")
    ax.set_title("A   Ranking performance on %s" % args.target_name, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(facecolor=BLUE, label="GNINA CNN"),
                       Patch(facecolor=TEAL, label="Vina empirical"),
                       Patch(facecolor=GREY, label="Ligand property only")],
              loc="lower right", fontsize=7, frameon=False)

    ax = fig.add_subplot(gs[0, 1])
    x = np.arange(len(groups))
    w = 0.36
    for xi, g in zip(x, groups):
        ax.bar(xi - w / 2, g[1], w, color=g[3])
        ax.bar(xi + w / 2, g[2], w, color=g[3], alpha=0.45)
        ax.text(xi - w / 2, g[1] + 2.5, "%.0f%%" % g[1], ha="center", fontsize=8)
        ax.text(xi + w / 2, g[2] + 2.5, "%.0f%%" % g[2], ha="center", fontsize=8, color="#4a5568")
    ax.set_xticks(x)
    ax.set_xticklabels([g[0] for g in groups], fontsize=8)
    ax.set_ylim(0, 112)
    ax.set_ylabel("% of top-ranked poses")
    ax.set_title("B   Does the top pose reach the zinc?", loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(facecolor="#4a5568", label="any contact (< 3.0 Å)"),
                       Patch(facecolor="#4a5568", alpha=0.45, label="2+ atoms (< 2.8 Å)")],
              fontsize=7, frameon=False, loc="upper right")

    ax = fig.add_subplot(gs[1, 0])
    rms = np.array([p[0] for p in poses])
    sc = np.array([p[1] for p in poses])
    ax.axvspan(0, 2.0, color=TEAL, alpha=0.10)
    ax.scatter(rms, sc, s=46, color=LIGHT, edgecolor="#4a5568", lw=0.8, zorder=3)
    top = int(np.nanargmax(sc))
    bestp = int(np.argmin(rms))
    ax.scatter([rms[top]], [sc[top]], s=90, color=BLUE, edgecolor="white", lw=1.2, zorder=4)
    xhi = max(4.2, float(rms.max()) + 0.4)
    ylo = float(np.nanmin(sc)) - 0.05
    yhi = float(np.nanmax(sc)) + 0.07
    ax.set_xlim(0, xhi)
    ax.set_ylim(ylo, yhi)
    ax.text(1.0, yhi - 0.012, "correct pose\n(< 2 Å)", fontsize=7, color=TEAL, ha="center", va="top")
    ax.text(0.0, -0.27, "Supports pose placement only. The top pose's zinc contact (%.2f Å) sits at the\n"
            "steric floor seen across the screen and does not validate metal geometry." % poses[top][2],
            transform=ax.transAxes, fontsize=7, color="#4a5568", ha="left", va="top")
    ax.annotate("top-ranked pose\nRMSD %.2f Å" % rms[top], (rms[top], sc[top]),
                xytext=(xhi - 0.15, yhi - 0.025), fontsize=7.5, color=BLUE, ha="right", va="top",
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8, shrinkB=5))
    ax.annotate("best pose found\n%.2f Å" % rms[bestp], (rms[bestp], sc[bestp]),
                xytext=(0.55, ylo + 0.09), fontsize=7.5, color="#4a5568", ha="left", va="center",
                arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.8, shrinkB=5))
    ax.set_xlabel("RMSD to crystal pose (Å)")
    ax.set_ylabel("CNN pose score")
    ax.set_title("C   Redocking the %s crystal ligand: pose placement" % args.target_name, loc="left")
    ax.spines[["top", "right"]].set_visible(False)

    ax = fig.add_subplot(gs[1, 1])
    y = np.arange(len(smoke))[::-1]
    ax.axvspan(2.2, 2.8, color=TEAL, alpha=0.12)
    for yi, (name, before, after, binder) in zip(y, smoke):
        color = ORANGE if binder else GREY
        ax.annotate("", xy=(after, yi), xytext=(before, yi),
                    arrowprops=dict(arrowstyle="->", color=color, lw=1.4, alpha=0.75))
        ax.plot([before], [yi], "o", color="white", ms=5, mec=color, mew=1.3, zorder=3)
        ax.plot([after], [yi], "o", color=color, ms=5.5, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([s[0] for s in smoke], fontsize=8)
    vals = [v for s in smoke for v in (s[1], s[2])]
    ax.set_xlim(min(1.4, min(vals) - 0.3), max(vals) + 0.6)
    ax.set_ylim(-0.9, len(smoke) - 0.35)
    ax.set_xlabel("Nearest ligand O/N/S to catalytic zinc (Å)")
    ax.set_title("D   AmiE: removing the zinc-bound water", loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[
        plt.Line2D([], [], marker="o", ls="", mfc="white", mec="#4a5568", mew=1.3, ms=5, label="water retained"),
        plt.Line2D([], [], marker="o", ls="", color="#4a5568", ms=5.5, label="water removed"),
        Patch(facecolor=ORANGE, label="metal-chelating group"),
        Patch(facecolor=TEAL, alpha=0.12, label="steric floor of GNINA contacts (2.2–2.8 Å)"),
    ], loc="upper center", bbox_to_anchor=(0.5, -0.155), ncol=2, fontsize=7, frameon=False)

    fig.suptitle("Benchmarking the docking pipeline on HDAC8 before screening AmiE",
                 fontsize=13, fontweight="bold", x=0.16, ha="left", y=0.968)
    fig.text(0.16, 0.933,
             "GNINA with CNN scoring and no metal-specific term (October protocol). %s (PDB %s) from DUD-E: %d actives, %d property-matched decoys."
             % (args.target_name, args.target_pdb, n_act, n_dec),
             fontsize=8.5, color="#4a5568", ha="left")

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    fig.savefig(args.out + ".png", bbox_inches="tight", facecolor="white")
    fig.savefig(args.out + ".pdf", bbox_inches="tight", facecolor="white")
    print("wrote %s.png and %s.pdf" % (args.out, args.out))


if __name__ == "__main__":
    main()
