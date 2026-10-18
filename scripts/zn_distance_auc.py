import csv
import math
import os
import random
import re

import argparse

DEFAULT_LABELS = "benchmark/hdac8/labels_stage1.csv"
DEFAULT_DIST = "results/zn_distances_hdac8.csv"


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
ap.add_argument("--boots", type=int, default=2000)
ap.add_argument("--window", default="1.9,2.2")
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

per = {}
for r in rows:
    key = next((v for v in variants(r[col]) if v in labels), None)
    if key is None:
        continue
    try:
        d = float(r[dcol])
    except (TypeError, ValueError):
        continue
    if key not in per or d < per[key]:
        per[key] = d

act = sorted(d for k, d in per.items() if labels[k] == 1)
dec = sorted(d for k, d in per.items() if labels[k] == 0)
print("compounds %d   actives %d   decoys %d" % (len(per), len(act), len(dec)))
print()


def pct(vals, q):
    if not vals:
        return float("nan")
    i = min(len(vals) - 1, max(0, int(round(q * (len(vals) - 1)))))
    return vals[i]


print("closest approach to the zinc, per compound (A)")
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

ranked = sorted(((d, labels[k]) for k, d in per.items()), key=lambda t: t[0])
n_a, n_d = len(act), len(dec)
seen = 0
tot = 0
for _, lab in ranked:
    if lab == 1:
        tot += seen
    else:
        seen += 1
auc = 1.0 - tot / float(n_a * n_d)

rng = random.Random(20270304)
boots = []
N_BOOT = args.boots
keys = list(per)
for _ in range(N_BOOT):
    samp = [keys[rng.randrange(len(keys))] for _ in keys]
    aa = [per[k] for k in samp if labels[k] == 1]
    dd = [per[k] for k in samp if labels[k] == 0]
    if not aa or not dd:
        continue
    r2 = sorted([(d, 1) for d in aa] + [(d, 0) for d in dd], key=lambda t: t[0])
    s = t = 0
    for _, lab in r2:
        if lab == 1:
            t += s
        else:
            s += 1
    boots.append(1.0 - t / float(len(aa) * len(dd)))
boots.sort()
lo = boots[int(0.025 * len(boots))]
hi = boots[int(0.975 * len(boots))]

print("ROC AUC using distance-to-zinc alone as the score (closer = better):")
print("  AUC %.3f   95%% CI %.3f-%.3f   (%d bootstrap resamples)" % (auc, lo, hi, len(boots)))
print()

cut = max(1, int(round(0.01 * len(ranked))))
hits = sum(1 for _, lab in ranked[:cut] if lab == 1)
exp = n_a * cut / float(len(ranked))
print("  EF 1%%  %.1f  (%d of top %d are actives, %.1f expected)"
      % (hits / exp if exp else float("nan"), hits, cut, exp))
cut5 = max(1, int(round(0.05 * len(ranked))))
hits5 = sum(1 for _, lab in ranked[:cut5] if lab == 1)
exp5 = n_a * cut5 / float(len(ranked))
print("  EF 5%%  %.1f  (%d of top %d are actives, %.1f expected)"
      % (hits5 / exp5 if exp5 else float("nan"), hits5, cut5, exp5))
print()
print("compare against cnn_affinity AUC 0.884 (0.851-0.915), EF1% 12.0.")
print("if these two AUCs overlap, the CNN score and the zinc distance are")
print("not independent findings and the writeup must say so.")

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
