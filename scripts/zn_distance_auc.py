import argparse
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
