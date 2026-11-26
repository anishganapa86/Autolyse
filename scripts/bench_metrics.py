import argparse
import csv
import itertools
import re

import numpy as np

from auc_lib import (auc, cut_size, enrichment_detail, holm, paired_bootstrap,
                     paired_difference, percentile_interval)

FRACTIONS = (0.01, 0.05)


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def load_results(path, state):
    metrics = {
        "cnn_affinity": lambda r: to_float(r["top_cnn_affinity"]),
        "cnn_score": lambda r: to_float(r["top_cnn_score"]),
        "cnn_score_x_affinity": lambda r: None if to_float(r["top_cnn_score"]) is None or to_float(r["top_cnn_affinity"]) is None else to_float(r["top_cnn_score"]) * to_float(r["top_cnn_affinity"]),
        "vina_of_cnn_top_pose": lambda r: None if to_float(r["top_vina"]) is None else -to_float(r["top_vina"]),
        "vina_best_pose": lambda r: None if to_float(r["best_vina"]) is None else -to_float(r["best_vina"]),
        "cnn_affinity_best_pose": lambda r: to_float(r["best_cnn_affinity"]),
    }
    rows_by_name = {}
    failed = 0
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] != "ok":
                failed += 1
                continue
            rows_by_name.setdefault(row["name"], []).append(row)
    per_compound = {}
    for name, rows in rows_by_name.items():
        rows = sorted(rows, key=lambda r: r["id"])
        chosen = rows[:1] if state == "first" else rows
        entry = {}
        for key, fn in metrics.items():
            values = [v for v in (fn(r) for r in chosen) if v is not None]
            if values:
                entry[key] = max(values)
        per_compound[name] = entry
    return per_compound, list(metrics), failed, {n: len(r) for n, r in rows_by_name.items()}


def load_labels(path):
    with open(path, newline="") as handle:
        return {row["name"]: int(row["label"]) for row in csv.DictReader(handle)}


def load_distance(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    out = {}
    for row in sorted(rows, key=lambda r: r["pose_id"]):
        name = re.sub(r"^\d+_", "", row["pose_id"])
        value = to_float(row.get("dist"))
        if value is not None and name not in out:
            out[name] = -value
    return out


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
    parser.add_argument("--distance")
    parser.add_argument("--boot", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--state", choices=("first", "best"), default="first")
    parser.add_argument("--csv")
    parser.add_argument("--pairs", type=int, default=15)
    args = parser.parse_args()

    labels = load_labels(args.labels)
    per_compound, metric_names, failed, n_rows = load_results(args.results, args.state)
    n_ok_rows = sum(n_rows.values())
    multi = [n for n, k in n_rows.items() if k > 1]
    print("results.csv: %d ok rows, %d failed, %d distinct names, %d names with more than one row"
          % (n_ok_rows, failed, len(n_rows), len(multi)))
    act_rows = [n_rows[n] for n in n_rows if labels.get(n) == 1]
    dec_rows = [n_rows[n] for n in n_rows if labels.get(n) == 0]
    if act_rows and dec_rows:
        print("rows per compound: actives %.3f, decoys %.3f; state rule: %s"
              % (np.mean(act_rows), np.mean(dec_rows),
                 "first row by id" if args.state == "first" else "best row per metric (inflates compounds with more states)"))
    if args.sdf:
        props = load_properties(args.sdf)
        for name, entry in per_compound.items():
            entry.update(props.get(name, {}))
        metric_names = metric_names + ["baseline_mol_weight", "baseline_heavy_atoms", "baseline_rotatable_bonds"]
    if args.distance:
        dist = load_distance(args.distance)
        for name, entry in per_compound.items():
            if name in dist:
                entry["zn_distance_pose1"] = dist[name]
        metric_names = metric_names + ["zn_distance_pose1"]

    names = sorted(n for n in per_compound if n in labels)
    y = np.array([labels[n] for n in names])
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    missing = len(labels) - len(names)
    print("compounds scored: %d (%d actives, %d decoys); missing %d; failed dockings %d" % (len(names), n_pos, n_neg, missing, failed))
    if n_pos == 0 or n_neg == 0:
        raise SystemExit("need both actives and decoys")

    usable = []
    for key in metric_names:
        if any(key not in per_compound[n] for n in names):
            lacking = sum(1 for n in names if key not in per_compound[n])
            print("%-26s skipped, %d compounds lack this value" % (key, lacking))
        else:
            usable.append(key)
    if not usable:
        raise SystemExit("no metric is complete for every scored compound")
    scores = {key: np.array([per_compound[n][key] for n in names], dtype=float) for key in usable}

    ks = {f: cut_size(len(y), f) for f in FRACTIONS}
    ceiling = {f: (min(ks[f], n_pos) / ks[f]) / (n_pos / len(y)) for f in FRACTIONS}
    print("max possible EF1%%: %.1f, EF5%%: %.1f" % (ceiling[0.01], ceiling[0.05]))
    print()
    draws, kept = paired_bootstrap(scores, y, FRACTIONS, args.boot, args.seed)
    print("paired bootstrap: %d resamples drawn, %d usable, one shared set of indices for every metric, seed %d" % (args.boot, kept, args.seed))
    print()
    print("%-26s %6s %15s %7s %13s %7s %13s" % ("metric", "AUC", "95% CI", "EF1%", "95% CI", "EF5%", "95% CI"))
    point = {}
    for key in usable:
        s = scores[key]
        a = auc(s, y)
        e1, h1, _ = enrichment_detail(s, y, 0.01)
        e5, h5, _ = enrichment_detail(s, y, 0.05)
        point[key] = {"auc": a, 0.01: e1, 0.05: e5}
        alo, ahi = percentile_interval(draws[key]["auc"])
        l1, u1 = percentile_interval(draws[key][0.01])
        l5, u5 = percentile_interval(draws[key][0.05])
        print("%-26s %6.3f %6.3f-%-6.3f %7.1f %5.1f-%-6.1f %7.1f %5.1f-%-6.1f" % (key, a, alo, ahi, e1, l1, u1, e5, l5, u5))
    print()

    expected1 = n_pos * ks[0.01] / len(y)
    step1 = 1.0 / expected1
    print("EF1%% is computed from the top %d of %d compounds. With %d actives, %.2f of those %d would be active by chance," % (ks[0.01], len(y), n_pos, expected1, ks[0.01]))
    print("so each active in the top %d moves EF1%% by %.2f and EF1%% can only take the values 0, %.2f, %.2f and so on." % (ks[0.01], step1, step1, 2 * step1))
    if expected1 < 2.0:
        print("At this size EF1%% rests on one or two compounds. Read it as a count of hits in the top %d, never as a rate." % ks[0.01])
    print("Ties at the cut are split fractionally across the tied compounds, so EF does not depend on file order.")
    print()

    stats = [("auc", "AUC"), (0.01, "EF1%"), (0.05, "EF5%")]
    tests = []
    for key_a, key_b in itertools.combinations(usable, 2):
        for stat, label in stats:
            lo, hi, p = paired_difference(draws[key_a][stat], draws[key_b][stat])
            tests.append({"stat": label, "a": key_a, "b": key_b,
                          "diff": point[key_a][stat] - point[key_b][stat], "lo": lo, "hi": hi, "p": p})
    if tests:
        adjusted = holm([t["p"] for t in tests])
        for t, adj in zip(tests, adjusted):
            t["p_holm"] = float(adj)
        order = sorted(range(len(tests)), key=lambda i: tests[i]["p"])
        per_stat = len(list(itertools.combinations(usable, 2)))
        print("paired comparisons: %d metrics, %d pairs per statistic, family of %d tests (AUC, EF1%%, EF5%%), Holm correction over the whole family"
              % (len(usable), per_stat, len(tests)))
        print("the difference is metric A minus metric B on the same resamples; p is two-sided from the bootstrap differences")
        print("smallest attainable p with %d usable resamples is %.4f" % (kept, 2.0 / (kept + 1)))
        print("raw p < 0.05: %d of %d.  Holm-adjusted p < 0.05: %d of %d" % (
            sum(1 for t in tests if t["p"] < 0.05), len(tests), sum(1 for t in tests if t["p_holm"] < 0.05), len(tests)))
        print()
        print("%-6s %-26s %-26s %8s %17s %8s %8s" % ("stat", "A", "B", "A - B", "95% CI", "p", "p Holm"))
        for i in order[: args.pairs]:
            t = tests[i]
            print("%-6s %-26s %-26s %8.3f %7.3f..%-7.3f %8.4f %8.4f" % (t["stat"], t["a"], t["b"], t["diff"], t["lo"], t["hi"], t["p"], t["p_holm"]))
        if args.csv:
            with open(args.csv, "w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["stat", "a", "b", "diff", "lo", "hi", "p", "p_holm"], lineterminator="\n")
                writer.writeheader()
                for t in tests:
                    writer.writerow(t)
            print()
            print("all %d tests written to %s" % (len(tests), args.csv))


main()
