import argparse
import csv
import gzip
import math
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ZBG = Chem.MolFromSmarts("[CX3](=O)[NX3][OX2H1,OX1-]")


def rank_avg(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values, kind="mergesort")
    sorted_vals = values[order]
    ranks = np.empty(len(values), dtype=float)
    i = 0
    n = len(values)
    while i < n:
        j = i
        while j + 1 < n and sorted_vals[j + 1] == sorted_vals[i]:
            j += 1
        ranks[order[i : j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def auc(scores, labels):
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels)
    pos = labels == 1
    n_pos = int(pos.sum())
    n_neg = len(labels) - n_pos
    if n_pos < 3 or n_neg < 3:
        return float("nan")
    ranks = rank_avg(scores)
    return (ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in receptor")


def read_mols(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False)
    return [m for m in sup if m is not None]


def has_zbg(mol):
    return mol.HasSubstructMatch(ZBG)


def pose_contacts(mol, zn):
    conf = mol.GetConformer()
    dists = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(atom.GetIdx())
            dists.append(math.dist((p.x, p.y, p.z), zn))
    if not dists:
        return float("nan"), 0
    return min(dists), sum(1 for d in dists if d <= 2.8)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--sdf", required=True)
    parser.add_argument("--poses", required=True)
    parser.add_argument("--receptor", required=True)
    args = parser.parse_args()

    labels = {}
    with open(args.labels, newline="") as handle:
        for row in csv.DictReader(handle):
            labels[row["name"]] = int(row["label"])

    best = {}
    with open(args.results, newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] != "ok" or row["name"] not in labels:
                continue
            try:
                score = float(row["top_cnn_affinity"])
            except ValueError:
                continue
            if row["name"] not in best or score > best[row["name"]][0]:
                best[row["name"]] = (score, row["id"])

    zbg_flag = {}
    for mol in Chem.SDMolSupplier(args.sdf, removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip()
        if name not in zbg_flag:
            zbg_flag[name] = has_zbg(Chem.RemoveHs(mol))

    zn = zinc_xyz(args.receptor)
    names = sorted(best)
    pose_dir = Path(args.poses)
    rows = []
    for name in names:
        score, rid = best[name]
        path = next((p for p in (pose_dir / (rid + ".sdf.gz"), pose_dir / (rid + ".sdf")) if p.exists()), None)
        if path is None:
            continue
        mols = read_mols(path)
        if not mols:
            continue
        dmin, ncl = pose_contacts(mols[0], zn)
        rows.append((name, labels[name], score, zbg_flag.get(name, False), dmin, ncl))

    y = np.array([r[1] for r in rows])
    score = np.array([r[2] for r in rows])
    zbg = np.array([r[3] for r in rows])
    dmin = np.array([r[4] for r in rows])
    ncl = np.array([r[5] for r in rows])
    act = y == 1
    dec = ~act

    print("compounds analysed: %d actives, %d decoys" % (act.sum(), dec.sum()))
    print()
    print("hydroxamate-type group: actives %d/%d (%.0f%%), decoys %d/%d (%.0f%%)" % (
        zbg[act].sum(), act.sum(), 100.0 * zbg[act].mean(), zbg[dec].sum(), dec.sum(), 100.0 * zbg[dec].mean()))
    print()
    print("top-pose zinc contact (nearest O/N/S within 3.0 A) and bidentate-like (2+ atoms within 2.8 A)")
    print("%-28s %6s %9s %9s" % ("group", "n", "contact", "2+ atoms"))
    for label, mask in (
        ("actives with hydroxamate", act & zbg),
        ("actives without", act & ~zbg),
        ("decoys with hydroxamate", dec & zbg),
        ("decoys without", dec & ~zbg),
    ):
        n = int(mask.sum())
        if n == 0:
            print("%-28s %6d %9s %9s" % (label, 0, "-", "-"))
            continue
        print("%-28s %6d %8.0f%% %8.0f%%" % (label, n, 100.0 * np.mean(dmin[mask] <= 3.0), 100.0 * np.mean(ncl[mask] >= 2)))
    print()
    print("AUC by subset (cnn_affinity)")
    print("  all actives vs all decoys:                  %.3f" % auc(score, y))
    sub = act & zbg | dec
    print("  actives with hydroxamate vs all decoys:      %.3f (n actives %d)" % (auc(score[sub], y[sub]), (act & zbg).sum()))
    sub = act & ~zbg | dec & ~zbg
    print("  actives without hydroxamate vs decoys without: %.3f (n actives %d)" % (auc(score[sub], y[sub]), (act & ~zbg).sum()))
    print("  zinc proximity alone (-nearest distance):    %.3f" % auc(-np.nan_to_num(dmin, nan=99.0), y))


main()
