import csv
import math
import os
import re

HDAC8_LABELS = "benchmark/hdac8/labels_stage1.csv"
HDAC8_DIST = "results/zn_distances_hdac8.csv"
TARGETS = [("AmiE (3LAT)", "results/zn_distances.csv"),
           ("AmiB (8C0J)", "results/zn_distances_amiB.csv")]
CUTOFFS = (2.2, 2.5, 2.6, 3.0)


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


def dist_column(fields, path):
    col = next((c for c in ("dist", "zn_dist", "min_dist", "distance") if c in fields), None)
    if col is None:
        raise SystemExit("%s has no distance column; headers are: %s" % (path, ", ".join(fields)))
    return col


def per_compound(path, keyfilter=None):
    rows = list(csv.DictReader(open(path)))
    if not rows:
        raise SystemExit(path + " is empty")
    fields = list(rows[0].keys())
    dcol = dist_column(fields, path)
    cands = [c for c in ("compound", "pose_id", "name", "title", "ligand") if c in fields]
    if not cands:
        raise SystemExit("%s has no compound column; headers are: %s" % (path, ", ".join(fields)))
    best_col, best_n = None, -1
    for c in cands:
        n = sum(1 for r in rows if (r[c] or "").strip())
        if keyfilter is not None:
            n = sum(1 for r in rows if any(v in keyfilter for v in variants(r[c])))
        if n > best_n:
            best_col, best_n = c, n
    per = {}
    for r in rows:
        if keyfilter is not None:
            key = next((v for v in variants(r[best_col]) if v in keyfilter), None)
        else:
            key = (r[best_col] or "").strip() or None
        if key is None:
            continue
        try:
            d = float(r[dcol])
        except (TypeError, ValueError):
            continue
        if key not in per or d < per[key]:
            per[key] = d
    return per, best_col, len(rows)


def log_pmf(i, n, p):
    if p <= 0.0:
        return 0.0 if i == 0 else float("-inf")
    if p >= 1.0:
        return 0.0 if i == n else float("-inf")
    return (math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
            + i * math.log(p) + (n - i) * math.log1p(-p))


def binom_tails(k, n, p):
    if n == 0:
        return float("nan"), float("nan")
    terms = [log_pmf(i, n, p) for i in range(0, n + 1)]
    top = max(t for t in terms if t > float("-inf"))
    lo = sum(math.exp(t - top) for t in terms[:k + 1] if t > float("-inf"))
    hi = sum(math.exp(t - top) for t in terms[k:] if t > float("-inf"))
    tot = sum(math.exp(t - top) for t in terms if t > float("-inf"))
    return min(1.0, lo / tot), min(1.0, hi / tot)


lab_rows = list(csv.DictReader(open(HDAC8_LABELS)))
lf = list(lab_rows[0].keys())
name_col = next(c for c in ("name", "compound", "id", "title", "ligand") if c in lf)
lab_col = next((c for c in ("label", "active", "class", "is_active", "y") if c in lf), None)
labels = {}
for r in lab_rows:
    key = (r[name_col] or "").strip()
    val = as_label(r[lab_col] if lab_col else "", key)
    if key and val is not None:
        labels[key] = val

ref, ref_col, ref_rows = per_compound(HDAC8_DIST, labels)
act = [d for k, d in ref.items() if labels[k] == 1]
dec = [d for k, d in ref.items() if labels[k] == 0]
if not act or not dec:
    raise SystemExit("HDAC8 join produced no actives or no decoys")

print("calibration set: HDAC8, %d compounds (%d actives, %d decoys), joined on '%s'"
      % (len(ref), len(act), len(dec), ref_col))
print()
print("%-8s %18s %18s %8s" % ("cutoff", "sensitivity", "decoy rate", "ratio"))
rates = {}
for cut in CUTOFFS:
    a = sum(1 for d in act if d <= cut)
    b = sum(1 for d in dec if d <= cut)
    fa, fb = a / float(len(act)), b / float(len(dec))
    rates[cut] = fb
    print("%-8s %6d of %3d (%4.1f%%) %6d of %4d (%4.1f%%) %8s"
          % ("<=%.1f" % cut, a, len(act), 100 * fa, b, len(dec), 100 * fb,
             "%.1fx" % (fa / fb) if fb else "inf"))
print()
print("decoy rate is the false-positive rate expected from a set with no real")
print("zinc binders in it. that is the number each target below is tested against.")
print()

for label, path in TARGETS:
    if not os.path.exists(path):
        print("%s: missing %s, skipped" % (label, path))
        print()
        continue
    per, col, nrows = per_compound(path)
    vals = sorted(per.values())
    n = len(vals)
    med = vals[n // 2]
    print("%s  -  %d compounds from %d rows, joined on '%s'" % (label, n, nrows, col))
    print("  closest approach: min %.2f  p25 %.2f  median %.2f  max %.2f"
          % (vals[0], vals[max(0, int(0.25 * (n - 1)))], med, vals[-1]))
    print("  %-8s %8s %8s %10s %12s %12s"
          % ("cutoff", "observed", "rate", "ref rate", "p depleted", "p enriched"))
    for cut in CUTOFFS:
        k = sum(1 for d in vals if d <= cut)
        lo, hi = binom_tails(k, n, rates[cut])
        print("  %-8s %8d %7.1f%% %9.1f%% %12.4f %12.4f"
              % ("<=%.1f" % cut, k, 100.0 * k / n, 100.0 * rates[cut], lo, hi))
    print("  CAUTION: 'ref rate' is the HDAC8 decoy rate, measured in the HDAC8")
    print("  pocket. how often a random molecule lands near the metal depends on")
    print("  pocket depth and solvent exposure, so these p-values are NOT a valid")
    print("  test for this receptor. read the rate column, not the p-values, until")
    print("  decoys have been docked into this receptor with the same settings.")
    hits = sorted((d, k) for k, d in per.items() if d <= 2.5)
    if hits:
        print("  compounds within 2.5 A (%d):" % len(hits))
        for d, k in hits[:25]:
            print("    %6.2f  %s" % (d, k))
        if len(hits) > 25:
            print("    ... and %d more" % (len(hits) - 25))
    else:
        print("  no compound reaches 2.5 A")
    print()
