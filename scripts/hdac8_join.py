import csv
import math
import os
import re

LABELS = "benchmark/hdac8/labels_stage1.csv"
DIST = "results/zn_distances_hdac8.csv"
LO, HI = 1.9, 2.2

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


lab_rows = list(csv.DictReader(open(LABELS)))
if not lab_rows:
    raise SystemExit(LABELS + " is empty")
lab_fields = list(lab_rows[0].keys())
name_col = next((c for c in ("name", "compound", "id", "title", "ligand") if c in lab_fields), None)
lab_col = next((c for c in ("label", "active", "class", "is_active", "y") if c in lab_fields), None)
if name_col is None:
    raise SystemExit("%s has no name column; headers are: %s" % (LABELS, ", ".join(lab_fields)))
print("labels file: name column '%s', label column '%s'" % (name_col, lab_col or "(none, using A_/D_ prefix)"))

labels = {}
skipped = 0
for r in lab_rows:
    key = (r[name_col] or "").strip()
    if not key:
        continue
    val = as_label(r[lab_col] if lab_col else "", key)
    if val is None:
        skipped += 1
        continue
    labels[key] = val
if skipped:
    print("WARNING: %d label rows had an unrecognised label value and were skipped" % skipped)
if not labels:
    raise SystemExit("no usable labels; first row is: %s" % lab_rows[0])

rows = list(csv.DictReader(open(DIST)))
if not rows:
    raise SystemExit(DIST + " is empty")
print("labels: %d   distance rows: %d" % (len(labels), len(rows)))
print("label examples:    %s" % ", ".join(list(labels)[:3]))
print("distance columns:  %s" % ", ".join(rows[0].keys()))
for key in ("compound", "pose_id"):
    if key in rows[0]:
        print("%-18s %s" % (key + " examples:", ", ".join(r[key] for r in rows[:3])))
print()


def variants(value):
    value = value.strip()
    out = [value]
    out.append(os.path.splitext(value)[0])
    stem = os.path.splitext(os.path.basename(value))[0]
    out.append(stem)
    for s in list(out):
        out.append(re.sub(r"_(pose)?\d+$", "", s))
        out.append(re.sub(r"^\d+_", "", s))
    return [v for v in dict.fromkeys(out) if v]


best = None
for col in [c for c in ("compound", "pose_id", "name") if c in rows[0]]:
    hits = 0
    for r in rows:
        if any(v in labels for v in variants(r[col])):
            hits += 1
    print("column '%s': %d of %d rows match a label" % (col, hits, len(rows)))
    if best is None or hits > best[0]:
        best = (hits, col)

if not best or best[0] == 0:
    print()
    print("no column matches. unmatched examples, with the variants tried:")
    for r in rows[:3]:
        for col in rows[0]:
            print("  %-10s %-34s -> %s" % (col, r[col], variants(r[col])[:4]))
    raise SystemExit("cannot join; paste this output")

hits, col = best
print()
print("joining on '%s'" % col)

dcol = next((c for c in ("dist", "zn_dist", "min_dist", "distance") if c in rows[0]), None)
if dcol is None:
    raise SystemExit("%s has no distance column; headers are: %s" % (DIST, ", ".join(rows[0])))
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

near = [(k, d) for k, d in per.items() if LO <= d <= HI]
far = [(k, d) for k, d in per.items() if not (LO <= d <= HI)]
n_act_all = sum(labels[k] for k in per)
print("compounds joined: %d, actives %d (%.1f%% background)"
      % (len(per), n_act_all, 100.0 * n_act_all / len(per)))
print()
if near:
    a = sum(labels[k] for k, _ in near)
    print("compounds reaching 1.9-2.2 A: %d, actives %d (%.0f%%)"
          % (len(near), a, 100.0 * a / len(near)))
    N, K, n = len(per), n_act_all, len(near)
    p = sum(math.comb(K, i) * math.comb(N - K, n - i)
            for i in range(a, min(K, n) + 1)
            if 0 <= n - i <= N - K) / float(math.comb(N, n))
    print("  enrichment vs background: %.2fx, one-sided hypergeometric p = %.4f"
          % ((a / float(n)) / (K / float(N)) if K else float("nan"), p))
else:
    print("no compound's closest pose falls in 1.9-2.2 A")
below = [(k, d) for k, d in per.items() if d < LO]
if below:
    a = sum(labels[k] for k, _ in below)
    print("compounds closer than %.1f A (clash range): %d, actives %d" % (LO, len(below), a))
if far:
    a = sum(labels[k] for k, _ in far)
    print("compounds outside:            %d, actives %d (%.0f%%)"
          % (len(far), a, 100.0 * a / len(far)))
print()
act = sorted(d for k, d in per.items() if labels[k] == 1)
dec = sorted(d for k, d in per.items() if labels[k] == 0)
if act and dec:
    print("closest approach, actives: min %.2f  median %.2f" % (act[0], act[len(act) // 2]))
    print("closest approach, decoys:  min %.2f  median %.2f" % (dec[0], dec[len(dec) // 2]))
