import argparse
import os
import py_compile
import tempfile
import time

NEW_FILES = {
    'scripts/auc_lib.py': r'''import math

import numpy as np


def avg_ranks(values):
    values = np.atleast_2d(np.asarray(values, dtype=float))
    rows, n = values.shape
    order = np.argsort(values, axis=1, kind="stable")
    sorted_vals = np.take_along_axis(values, order, axis=1)
    idx = np.broadcast_to(np.arange(n), (rows, n))
    new_group = np.ones((rows, n), dtype=bool)
    new_group[:, 1:] = sorted_vals[:, 1:] != sorted_vals[:, :-1]
    start = np.maximum.accumulate(np.where(new_group, idx, 0), axis=1)
    last = np.ones((rows, n), dtype=bool)
    last[:, :-1] = new_group[:, 1:]
    end = np.minimum.accumulate(np.where(last, idx, n)[:, ::-1], axis=1)[:, ::-1]
    averaged = (start + end) / 2.0 + 1.0
    ranks = np.empty((rows, n))
    np.put_along_axis(ranks, order, averaged, axis=1)
    return ranks


def auc_rows(scores, labels):
    scores = np.atleast_2d(np.asarray(scores, dtype=float))
    positive = np.atleast_2d(np.asarray(labels)) == 1
    n_pos = positive.sum(axis=1)
    n_neg = positive.shape[1] - n_pos
    rank_sum = (avg_ranks(scores) * positive).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    out[(n_pos == 0) | (n_neg == 0)] = np.nan
    return out


def auc(scores, labels, min_group=1):
    labels = np.asarray(labels)
    n_pos = int((labels == 1).sum())
    n_neg = len(labels) - n_pos
    if n_pos < max(1, min_group) or n_neg < max(1, min_group):
        return float("nan")
    return float(auc_rows(scores, labels)[0])


def auc_groups(pos, neg, lower_is_better=False):
    pos, neg = list(pos), list(neg)
    if not pos or not neg:
        return None
    scores = np.array(pos + neg, dtype=float)
    labels = np.array([1] * len(pos) + [0] * len(neg))
    return auc(-scores if lower_is_better else scores, labels)


def cut_size(n, fraction):
    return min(n, max(1, int(math.ceil(fraction * n - 1e-9))))


def top_hits(scores, labels, k):
    scores = np.atleast_2d(np.asarray(scores, dtype=float))
    positive = (np.atleast_2d(np.asarray(labels)) == 1).astype(float)
    kth = -np.partition(-scores, k - 1, axis=1)[:, k - 1]
    above = scores > kth[:, None]
    tied = scores == kth[:, None]
    slots = k - above.sum(axis=1)
    return (positive * above).sum(axis=1) + slots * (positive * tied).sum(axis=1) / tied.sum(axis=1)


def enrichment_rows(scores, labels, k):
    positive = np.atleast_2d(np.asarray(labels)) == 1
    n = positive.shape[1]
    n_pos = positive.sum(axis=1)
    hits = top_hits(scores, labels, k)
    with np.errstate(divide="ignore", invalid="ignore"):
        ef = (hits / k) / (n_pos / n)
    ef[n_pos == 0] = np.nan
    return ef, hits


def enrichment_detail(scores, labels, fraction):
    labels = np.asarray(labels)
    k = cut_size(len(labels), fraction)
    ef, hits = enrichment_rows(scores, labels, k)
    return float(ef[0]), float(hits[0]), k


def enrichment(scores, labels, fraction):
    return enrichment_detail(scores, labels, fraction)[0]


def paired_bootstrap(scores, labels, fractions, n_boot, seed, chunk=250):
    names = list(scores)
    arrays = {name: np.asarray(scores[name], dtype=float) for name in names}
    y = np.asarray(labels)
    n = len(y)
    ks = {f: cut_size(n, f) for f in fractions}
    rng = np.random.default_rng(seed)
    parts = {name: {"auc": [], **{f: [] for f in fractions}} for name in names}
    kept = 0
    done = 0
    while done < n_boot:
        size = min(chunk, n_boot - done)
        pick = rng.integers(0, n, size=(size, n))
        yb = y[pick]
        n_pos = (yb == 1).sum(axis=1)
        ok = (n_pos > 0) & (n_pos < n)
        pick, yb = pick[ok], yb[ok]
        for name in names:
            sb = arrays[name][pick]
            parts[name]["auc"].append(auc_rows(sb, yb))
            for f in fractions:
                parts[name][f].append(enrichment_rows(sb, yb, ks[f])[0])
        kept += int(ok.sum())
        done += size
    draws = {name: {key: np.concatenate(vals) for key, vals in d.items()} for name, d in parts.items()}
    return draws, kept


def percentile_interval(values, level=95.0):
    tail = (100.0 - level) / 2.0
    lo, hi = np.percentile(values, [tail, 100.0 - tail])
    return float(lo), float(hi)


def paired_difference(a, b):
    d = np.asarray(a) - np.asarray(b)
    lo, hi = percentile_interval(d)
    below = int((d <= 0).sum())
    above = int((d >= 0).sum())
    p = min(1.0, 2.0 * (min(below, above) + 1) / (len(d) + 1))
    return lo, hi, p


def holm(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues, kind="stable")
    m = len(pvalues)
    adjusted = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, min(1.0, (m - rank) * pvalues[idx]))
        adjusted[idx] = running
    return adjusted
''',
}

REPLACEMENTS = {
    'scripts/bench_metrics.py': (['def rank_avg(values):\n', 'rng = np.random.default_rng(0)\n', 'boots.append(auc(s[pick], y[pick]))\n'], 'paired_bootstrap', r'''import argparse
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
'''),
    'scripts/zn_distance_auc.py': (['tot += seen\n', 'auc = 1.0 - tot / float(n_a * n_d)\n', '    if key not in per or d < per[key]:\n'], 'auc_lib', r'''import argparse
import csv
import math
import os
import random
import re

import numpy as np

from auc_lib import auc, enrichment_detail, paired_bootstrap, percentile_interval

DEFAULT_LABELS = "benchmark/hdac8/labels_stage1.csv"
DEFAULT_DIST = "results/zn_distances_hdac8.csv"
RULES = ("first", "last", "mean", "median", "min")


def as_label(value, key):
    v = (value or "").strip().lower()
    if v in ("1", "active", "a", "true", "yes"):
        return 1
    if v in ("0", "decoy", "d", "false", "no"):
        return 0
    if key.upper().startswith("A_"):
        return 1
    if key.upper().startswith("D_"):
        return 0
    return None


def variants(value):
    value = (value or "").strip()
    out = [value, os.path.splitext(value)[0], os.path.splitext(os.path.basename(value))[0]]
    for s in list(out):
        out.append(re.sub(r"_(pose)?\d+$", "", s))
        out.append(re.sub(r"^\d+_", "", s))
    return [v for v in dict.fromkeys(out) if v]


ap = argparse.ArgumentParser()
ap.add_argument("--labels", default=DEFAULT_LABELS)
ap.add_argument("--dist", default=DEFAULT_DIST)
ap.add_argument("--name", default="")
ap.add_argument("--boots", type=int, default=5000)
ap.add_argument("--window", default="1.9,2.2")
ap.add_argument("--state", choices=RULES, default="first")
ap.add_argument("--draws", type=int, default=2000)
ap.add_argument("--seed", type=int, default=20270304)
args = ap.parse_args()
LABELS, DIST = args.labels, args.dist
for _p in (LABELS, DIST):
    if not os.path.exists(_p):
        raise SystemExit("missing " + _p)
LO, HI = [float(v) for v in args.window.split(",")]
print("target: %s" % (args.name or os.path.basename(DIST)))
print("labels: %s" % LABELS)
print("dists:  %s" % DIST)
print()

def pick(entries, rule):
    ordered = [d for _, d in sorted(entries)]
    if rule == "first":
        return ordered[0]
    if rule == "last":
        return ordered[-1]
    if rule == "min":
        return min(ordered)
    if rule == "mean":
        return float(np.mean(ordered))
    return float(np.median(ordered))


lab_rows = list(csv.DictReader(open(LABELS)))
lf = list(lab_rows[0].keys())
name_col = next(c for c in ("name", "compound", "id", "title", "ligand") if c in lf)
lab_col = next((c for c in ("label", "active", "class", "is_active", "y") if c in lf), None)
labels = {}
for r in lab_rows:
    key = (r[name_col] or "").strip()
    val = as_label(r[lab_col] if lab_col else "", key)
    if key and val is not None:
        labels[key] = val

rows = list(csv.DictReader(open(DIST)))
col = next(c for c in ("pose_id", "compound", "name") if c in rows[0]
           and sum(1 for r in rows if any(v in labels for v in variants(r[c]))) > 0)
dcol = next(c for c in ("dist", "zn_dist", "min_dist", "distance") if c in rows[0])

states = {}
unmatched = 0
unparsed = 0
for r in rows:
    key = next((v for v in variants(r[col]) if v in labels), None)
    if key is None:
        unmatched += 1
        continue
    try:
        d = float(r[dcol])
    except (TypeError, ValueError):
        unparsed += 1
        continue
    states.setdefault(key, []).append((r[col], d))

multi = [k for k, v in states.items() if len(v) > 1]
print("rows in file %d, matched to a label %d, unmatched %d, distance not a number %d"
      % (len(rows), sum(len(v) for v in states.values()), unmatched, unparsed))
print("labelled compounds %d, with a distance %d, with more than one state row %d"
      % (len(labels), len(states), len(multi)))
act_states = [len(v) for k, v in states.items() if labels[k] == 1]
dec_states = [len(v) for k, v in states.items() if labels[k] == 0]
print("state rows per compound: actives %.3f, decoys %.3f" % (np.mean(act_states), np.mean(dec_states)))
print("state rule for the numbers below: %s%s" % (
    args.state,
    " (takes the closest of several states, which favours compounds with more states)" if args.state == "min" else ""))
print()

per = {k: pick(v, args.state) for k, v in states.items()}

act = sorted(d for k, d in per.items() if labels[k] == 1)
dec = sorted(d for k, d in per.items() if labels[k] == 0)
print("compounds %d   actives %d   decoys %d" % (len(per), len(act), len(dec)))
print()


def pct(vals, q):
    if not vals:
        return float("nan")
    i = min(len(vals) - 1, max(0, int(round(q * (len(vals) - 1)))))
    return vals[i]


print("distance to the zinc, one value per compound (A)")
print("  %-10s %6s %6s %6s %6s %6s %6s" % ("", "min", "p10", "p25", "med", "p75", "max"))
for name, vals in (("actives", act), ("decoys", dec)):
    print("  %-10s %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f"
          % (name, vals[0], pct(vals, .10), pct(vals, .25), pct(vals, .50),
             pct(vals, .75), vals[-1]))
print()

print("fraction within a cutoff")
print("  %-8s %10s %10s %8s" % ("cutoff", "actives", "decoys", "ratio"))
for cut in (2.0, 2.2, 2.5, 3.0, 4.0, 5.0, 6.0):
    a = sum(1 for d in act if d <= cut)
    b = sum(1 for d in dec if d <= cut)
    fa, fb = a / float(len(act)), b / float(len(dec))
    print("  %-8s %4d (%4.1f%%) %4d (%4.1f%%) %8s"
          % ("<=%.1f" % cut, a, 100 * fa, b, 100 * fb,
             "%.1fx" % (fa / fb) if fb else "inf"))
print()

keys = list(per)
y = np.array([labels[k] for k in keys])
dist = np.array([per[k] for k in keys])
draws, kept = paired_bootstrap({"zn": -dist}, y, (0.01, 0.05), args.boots, args.seed)
lo, hi = percentile_interval(draws["zn"]["auc"])
print("ROC AUC using distance-to-zinc alone as the score (closer = better), ties split by average rank:")
print("  AUC %.3f   95%% CI %.3f-%.3f   (%d bootstrap resamples)" % (auc(-dist, y), lo, hi, kept))
print()
for frac, label in ((0.01, "EF 1%"), (0.05, "EF 5%")):
    ef, hits, k = enrichment_detail(-dist, y, frac)
    l, u = percentile_interval(draws["zn"][frac])
    print("  %s  %.1f  95%% CI %.1f-%.1f  (%.2f of top %d are actives, %.2f expected)"
          % (label, ef, l, u, hits, k, y.sum() * k / float(len(y))))
k1 = enrichment_detail(-dist, y, 0.01)[2]
print("  one active in the top %d moves EF 1%% by %.2f; ties at the cut are split fractionally" % (k1, len(y) / float(y.sum() * k1)))
print()

print("state rule sensitivity, one distance per compound")
print("  %-8s %7s %7s" % ("rule", "AUC", "EF 1%"))
for rule in RULES:
    d = np.array([pick(states[k], rule) for k in keys])
    print("  %-8s %7.4f %7.2f" % (rule, auc(-d, y), enrichment_detail(-d, y, 0.01)[0]))
if multi:
    rng = random.Random(args.seed)
    aucs, efs = [], []
    for _ in range(args.draws):
        d = np.array([rng.choice(states[k])[1] for k in keys])
        aucs.append(auc(-d, y))
        efs.append(enrichment_detail(-d, y, 0.01)[0])
    print("  one random state per compound, %d draws: AUC mean %.4f (%.4f-%.4f), EF 1%% mean %.2f (%.2f-%.2f)"
          % (args.draws, np.mean(aucs), np.percentile(aucs, 2.5), np.percentile(aucs, 97.5),
             np.mean(efs), np.percentile(efs, 2.5), np.percentile(efs, 97.5)))
print()
print("to compare against another score on the same compounds, use bench_metrics.py --distance, which")
print("resamples all metrics together and reports the paired difference.")

near = [(k, d) for k, d in per.items() if LO <= d <= HI]
if near:
    a = sum(labels[k] for k, _ in near)
    K = sum(labels[k] for k in per)
    N = len(per)
    n = len(near)
    p = sum(math.comb(K, i) * math.comb(N - K, n - i)
            for i in range(a, min(K, n) + 1)
            if 0 <= n - i <= N - K) / float(math.comb(N, n))
    print()
    print("compounds with closest pose in %.1f-%.1f A: %d, actives %d (%.0f%%) vs %.1f%% background"
          % (LO, HI, n, a, 100.0 * a / n, 100.0 * K / N))
    print("  enrichment %.2fx, one-sided hypergeometric p = %.4g"
          % ((a / float(n)) / (K / float(N)) if K else float("nan"), p))
else:
    print()
    print("no compound's closest pose falls in %.1f-%.1f A" % (LO, HI))
'''),
}

BLOCKS = {
    'scripts/bench_diagnostics.py': (r'''def rank_avg(values):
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
''', r'''from auc_lib import auc as _auc


def auc(scores, labels):
    return _auc(scores, labels, min_group=3)
'''),
    'scripts/fig_benchmark.py': (r'''def rank_avg(values):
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
''', r'''from auc_lib import auc as _auc


def auc(scores, labels):
    return _auc(scores, labels, min_group=3)
'''),
    'scripts/screen_seed_auc.py': (r'''def auc_closer(pos, neg):
    if not pos or not neg:
        return None
    vals = sorted([(v, 0) for v in pos] + [(v, 1) for v in neg])
    ranks = {}
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1][0] == vals[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rank_pos = sum(ranks[k] for k in range(len(vals)) if vals[k][1] == 0)
    n1, n2 = len(pos), len(neg)
    return 1.0 - (rank_pos - n1 * (n1 + 1) / 2.0) / (n1 * n2)
''', r'''from auc_lib import auc_groups


def auc_closer(pos, neg):
    return auc_groups(pos, neg, lower_is_better=True)
'''),
    'scripts/benchmark_toppose.py': (r'''def auc_closer(pos, neg):
    if not pos or not neg:
        return None
    vals = sorted([(v, 0) for v in pos] + [(v, 1) for v in neg])
    ranks = {}
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1][0] == vals[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rp = sum(ranks[k] for k in range(len(vals)) if vals[k][1] == 0)
    n1, n2 = len(pos), len(neg)
    return 1.0 - (rp - n1 * (n1 + 1) / 2.0) / (n1 * n2)
''', r'''from auc_lib import auc_groups


def auc_closer(pos, neg):
    return auc_groups(pos, neg, lower_is_better=True)
'''),
    'scripts/zbg_charge_auc.py': (r'''def auc(pos, neg):
    if not pos or not neg:
        return None
    vals = sorted([(v, 0) for v in pos] + [(v, 1) for v in neg])
    ranks = {}
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1][0] == vals[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rank_pos = sum(ranks[k] for k in range(len(vals)) if vals[k][1] == 0)
    n1, n2 = len(pos), len(neg)
    farther = (rank_pos - n1 * (n1 + 1) / 2.0) / (n1 * n2)
    return 1.0 - farther
''', r'''from auc_lib import auc_groups


def auc(pos, neg):
    return auc_groups(pos, neg, lower_is_better=True)
'''),
}


def compile_check(text, label):
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as handle:
        handle.write(text)
        path = handle.name
    try:
        py_compile.compile(path, doraise=True)
    except py_compile.PyCompileError as exc:
        raise SystemExit("%s: patched text does not compile: %s" % (label, exc))
    finally:
        os.unlink(path)


def read(path):
    with open(path, newline="") as handle:
        text = handle.read()
    if "\r\n" in text:
        raise SystemExit("%s has CRLF line endings, refusing" % path)
    return text


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", default=".")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    staged = []
    for rel, text in NEW_FILES.items():
        path = os.path.join(args.repo, rel)
        if os.path.exists(path):
            if read(path) == text:
                print("%-32s already present and identical, skipped" % rel)
                continue
            raise SystemExit("%s exists with different content, refusing" % rel)
        compile_check(text, rel)
        staged.append((path, rel, None, text))
        print("%-32s new file, %d lines" % (rel, text.count("\n")))
    for rel, (marks, done, text) in REPLACEMENTS.items():
        path = os.path.join(args.repo, rel)
        src = read(path)
        if done in src:
            raise SystemExit("%s: already patched" % rel)
        for mark in marks:
            if src.count(mark) != 1:
                raise SystemExit("%s: expected exactly one match for %r, found %d" % (rel, mark, src.count(mark)))
        compile_check(text, rel)
        staged.append((path, rel, src, text))
        print("%-32s replaced, %d lines -> %d lines" % (rel, src.count("\n"), text.count("\n")))
    for rel, (old, newb) in BLOCKS.items():
        path = os.path.join(args.repo, rel)
        src = read(path)
        if newb in src:
            raise SystemExit("%s: already patched" % rel)
        if src.count(old) != 1:
            raise SystemExit("%s: expected exactly one copy of the old AUC block, found %d" % (rel, src.count(old)))
        text = src.replace(old, newb)
        compile_check(text, rel)
        staged.append((path, rel, src, text))
        print("%-32s AUC block replaced, %d lines -> %d lines" % (rel, src.count("\n"), text.count("\n")))
    if args.dry_run:
        print("dry run: nothing written")
        return
    stamp = time.strftime("%Y%m%d-%H%M%S")
    for path, rel, src, text in staged:
        if src is not None:
            backup = "%s.bak-%s" % (path, stamp)
            with open(backup, "w", newline="") as handle:
                handle.write(src)
        with open(path, "w", newline="") as handle:
            handle.write(text)
        print("written %s%s" % (rel, "" if src is None else ", backup " + os.path.basename(backup)))


main()
