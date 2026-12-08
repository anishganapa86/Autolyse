import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from auc_lib import auc, enrichment_detail, paired_bootstrap, percentile_interval

try:
    import figmeta
    figmeta.install()
except ImportError:
    figmeta = None

PANEL = [
    ("HDAC8", "DUD-E", "benchmark/hdac8/labels_stage1.csv", "results/zn_toppose_hdac8.csv"),
    ("HDAC8", "DEKOIS", "benchmark/hdac8_dekois/labels_stage1.csv", "results/zn_toppose_hdac8_dekois.csv"),
    ("ACE", "DEKOIS", "benchmark/ace_dekois/labels_stage1.csv", "results/zn_toppose_ace_dekois.csv"),
    ("ACE2", "DEKOIS", "benchmark/ace2_dekois/labels_stage1.csv", "results/zn_toppose_ace2_dekois.csv"),
    ("ADAM17", "DEKOIS", "benchmark/adam17_dekois/labels_stage1.csv", "results/zn_toppose_adam17_dekois.csv"),
    ("QPCT", "DEKOIS", "benchmark/qpct_dekois/labels_stage1.csv", "results/zn_toppose_qpct_dekois.csv"),
]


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


def load_labels(path):
    rows = list(csv.DictReader(open(path)))
    fields = list(rows[0].keys())
    name_col = next(c for c in ("name", "compound", "id", "title", "ligand") if c in fields)
    lab_col = next((c for c in ("label", "active", "class", "is_active", "y") if c in fields), None)
    out = {}
    for r in rows:
        key = (r[name_col] or "").strip()
        val = as_label(r[lab_col] if lab_col else "", key)
        if key and val is not None:
            out[key] = val
    return out


def load_distances(path, labels):
    rows = list(csv.DictReader(open(path)))
    per = {}
    for r in sorted(rows, key=lambda r: (r.get("pose_id") or "")):
        key = (r.get("compound") or "").strip()
        if key not in labels or key in per:
            continue
        try:
            per[key] = float(r["dist"])
        except (TypeError, ValueError):
            continue
    return per, len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boots", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=20270304)
    ap.add_argument("--out", default="results/dekois_panel_auc.csv")
    args = ap.parse_args()

    results = []
    print("rows in each file are read before any filtering")
    for target, source, lp, dp in PANEL:
        for p in (lp, dp):
            if not os.path.exists(p):
                sys.exit("missing " + p)
        labels = load_labels(lp)
        per, n_rows = load_distances(dp, labels)
        keys = sorted(per)
        y = np.array([labels[k] for k in keys])
        dist = np.array([per[k] for k in keys])
        print("%-7s %-7s labels %5d  distance rows %5d  compounds with a distance %5d  actives %3d  decoys %5d"
              % (target, source, len(labels), n_rows, len(keys), int(y.sum()), int(len(y) - y.sum())))
        draws, kept = paired_bootstrap({"zn": -dist}, y, (0.01, 0.05), args.boots, args.seed)
        lo, hi = percentile_interval(draws["zn"]["auc"])
        ef1, hits1, k1 = enrichment_detail(-dist, y, 0.01)
        act = sorted(dist[y == 1])
        dec = sorted(dist[y == 0])
        results.append({
            "target": target, "decoy_set": source, "n_actives": int(y.sum()),
            "n_decoys": int(len(y) - y.sum()), "auc": float(auc(-dist, y)),
            "auc_lo": lo, "auc_hi": hi, "ef1": ef1,
            "ef1_hits": hits1, "ef1_cut": k1,
            "median_active_A": float(np.median(act)),
            "median_decoy_A": float(np.median(dec)),
            "boots": kept,
        })

    fields = list(results[0].keys())
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in results:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})

    print()
    print("distance-to-zinc as the only score, top pose (pose 1), closer = better, October protocol")
    print("%-7s %-7s %9s %6s %-17s %6s %-14s %9s %9s" % (
        "target", "decoys", "actives", "AUC", "95% CI", "EF1%", "hits in top", "med act", "med dec"))
    for r in results:
        print("%-7s %-7s %4d/%-4d %6.3f %-17s %6.1f %5.2f of %-6d %8.2f %9.2f" % (
            r["target"], r["decoy_set"], r["n_actives"], r["n_decoys"], r["auc"],
            "%.3f-%.3f" % (r["auc_lo"], r["auc_hi"]), r["ef1"], r["ef1_hits"], r["ef1_cut"],
            r["median_active_A"], r["median_decoy_A"]))
    dek = [r for r in results if r["decoy_set"] == "DEKOIS"]
    print()
    print("DEKOIS mean AUC over %d targets: %.3f" % (len(dek), float(np.mean([r["auc"] for r in dek]))))
    below = [r["target"] for r in dek if r["auc_lo"] <= 0.5]
    print("DEKOIS targets whose interval includes 0.5: %s" % (", ".join(below) if below else "none"))
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
