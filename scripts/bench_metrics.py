import argparse
import csv
import math

import numpy as np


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
    pos = labels == 1
    n_pos = int(pos.sum())
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rank_avg(scores)
    return (ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def enrichment(scores, labels, fraction):
    n = len(labels)
    n_top = max(1, int(math.ceil(fraction * n)))
    order = np.argsort(-scores, kind="mergesort")
    hits = labels[order[:n_top]].sum()
    return (hits / n_top) / (labels.sum() / n)


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def load_results(path):
    metrics = {
        "cnn_affinity": lambda r: to_float(r["top_cnn_affinity"]),
        "cnn_score": lambda r: to_float(r["top_cnn_score"]),
        "cnn_score_x_affinity": lambda r: None if to_float(r["top_cnn_score"]) is None or to_float(r["top_cnn_affinity"]) is None else to_float(r["top_cnn_score"]) * to_float(r["top_cnn_affinity"]),
        "vina_of_cnn_top_pose": lambda r: None if to_float(r["top_vina"]) is None else -to_float(r["top_vina"]),
        "vina_best_pose": lambda r: None if to_float(r["best_vina"]) is None else -to_float(r["best_vina"]),
        "cnn_affinity_best_pose": lambda r: to_float(r["best_cnn_affinity"]),
    }
    per_compound = {}
    failed = 0
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] != "ok":
                failed += 1
                continue
            entry = per_compound.setdefault(row["name"], {})
            for key, fn in metrics.items():
                value = fn(row)
                if value is not None and (key not in entry or value > entry[key]):
                    entry[key] = value
    return per_compound, list(metrics), failed


def load_labels(path):
    with open(path, newline="") as handle:
        return {row["name"]: int(row["label"]) for row in csv.DictReader(handle)}


def load_properties(path):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors

    RDLogger.DisableLog("rdApp.*")
    props = {}
    for mol in Chem.SDMolSupplier(str(path), removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip()
        if name not in props:
            heavy = Chem.RemoveHs(mol)
            props[name] = {
                "baseline_mol_weight": Descriptors.MolWt(heavy),
                "baseline_heavy_atoms": float(heavy.GetNumHeavyAtoms()),
                "baseline_rotatable_bonds": float(Descriptors.NumRotatableBonds(heavy)),
            }
    return props


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--sdf")
    parser.add_argument("--boot", type=int, default=1000)
    args = parser.parse_args()

    labels = load_labels(args.labels)
    per_compound, metric_names, failed = load_results(args.results)
    if args.sdf:
        props = load_properties(args.sdf)
        for name, entry in per_compound.items():
            entry.update(props.get(name, {}))
        metric_names = metric_names + ["baseline_mol_weight", "baseline_heavy_atoms", "baseline_rotatable_bonds"]

    names = sorted(n for n in per_compound if n in labels)
    y = np.array([labels[n] for n in names])
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    missing = len(labels) - len(names)
    print("compounds scored: %d (%d actives, %d decoys); missing %d; failed dockings %d" % (len(names), n_pos, n_neg, missing, failed))
    if n_pos == 0 or n_neg == 0:
        raise SystemExit("need both actives and decoys")
    print("max possible EF1%%: %.1f, EF5%%: %.1f" % (min(100.0, len(y) / n_pos), min(20.0, len(y) / n_pos)))
    print()

    rng = np.random.default_rng(0)
    print("%-26s %6s %15s %7s %7s" % ("metric", "AUC", "95% CI", "EF1%", "EF5%"))
    for key in metric_names:
        idx = [i for i, n in enumerate(names) if key in per_compound[n]]
        if len(idx) < len(names):
            print("%-26s skipped, %d compounds lack this value" % (key, len(names) - len(idx)))
            continue
        s = np.array([per_compound[names[i]][key] for i in idx])
        point = auc(s, y)
        boots = []
        for _ in range(args.boot):
            pick = rng.integers(0, len(y), len(y))
            if y[pick].sum() == 0 or y[pick].sum() == len(y):
                continue
            boots.append(auc(s[pick], y[pick]))
        lo, hi = np.percentile(boots, [2.5, 97.5])
        print("%-26s %6.3f %6.3f-%-6.3f %7.1f %7.1f" % (key, point, lo, hi, enrichment(s, y, 0.01), enrichment(s, y, 0.05)))


main()
