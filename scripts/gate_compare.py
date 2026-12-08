import argparse
import csv
import glob
import os
import sys
from statistics import median

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

MARKER = "<!-- results below this line are rewritten by scripts/gate_compare.py -->"
MARGIN = 0.5
GATE = 2.5
BANDS = [(0, 12, "12 or fewer"), (13, 18, "13 to 18"), (19, 25, "19 to 25"), (26, 999, "26 or more")]

SERIES = [
    ("purchasables", "results/murnac_gate_library_safe.csv", "subsite", "canonical"),
    ("gallate series", "results/murnac_gate_gallates.csv", "subsite", "canonical"),
    ("round-6 designs", "results/murnac_gate_designs_r6.csv", "subsite", "canonical"),
    ("library", "results/murnac_gate_library_screen.csv", "screen_canon", "canonical"),
]
R4_RERUN = "results/murnac_gate_null_r4dgx_rerun.csv"
R4_OLD = "results/murnac_gate_null_r4dgx.csv"
GALLATE_IN_SAFE = ("gallic_acid", "methyl_gallate", "propyl_gallate")


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def read_series(path, label, poseset, protocol):
    rows = []
    for r in csv.DictReader(open(path)):
        raw = num(r.get("all_best") or r.get("obs_best"))
        rows.append({"series": label, "pose_set": poseset, "protocol": protocol,
                     "ligand": r["ligand"], "n_heavy": num(r.get("n_heavy")),
                     "raw": raw, "top_mean": num(r.get("top_mean")),
                     "null_median": num(r.get("null_median")), "p": num(r.get("p_value")),
                     "n_rings": num(r.get("n_rings"))})
    return rows


def design_heavy_atoms():
    from rdkit import Chem
    out = {}
    for f in sorted(glob.glob("library/designs*.csv")):
        for r in csv.DictReader(open(f)):
            m = Chem.MolFromSmiles(r["smiles"])
            if m is not None:
                out.setdefault(r["name"], m.GetNumHeavyAtoms())
    return out


def minimised(path):
    out = {}
    if not os.path.exists(path):
        return out
    for r in csv.DictReader(open(path)):
        k = r["ligand"]
        b, a = float(r["gate_before"]), float(r["gate_after"])
        cur = out.setdefault(k, {"before": b, "after": a, "n": 0})
        cur["before"] = min(cur["before"], b)
        cur["after"] = min(cur["after"], a)
        cur["n"] += 1
    return out


def ranked(rows):
    return sorted([r for r in rows if r["raw"] is not None], key=lambda r: r["raw"])


def fm(x, nd=2):
    return "-" if x is None else ("%." + str(nd) + "f") % x


def fp(x):
    if x is None:
        return "-"
    return "%.4f" % x if x >= 0.0001 else "<0.0001"


def summary_row(label, poseset, protocol, rows):
    ring = ranked(rows)
    vals = [r["raw"] for r in ring]
    has = [r for r in ring if r["n_heavy"] is not None]
    rho = None
    if len(has) >= 5:
        rho = spearmanr([r["n_heavy"] for r in has], [r["raw"] for r in has]).correlation
    return {
        "label": label, "poseset": poseset, "protocol": protocol, "n": len(rows),
        "n_ring": len(ring), "median": median(vals) if vals else None,
        "closest": ring[0] if ring else None,
        "n_gate": sum(1 for v in vals if v <= GATE),
        "n_3": sum(1 for v in vals if v <= 3.0),
        "ha_median": median([r["n_heavy"] for r in has]) if has else None,
        "rho": rho,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--doc", default="docs/gate_comparison.md")
    ap.add_argument("--out-csv", default="results/gate_comparison.csv")
    ap.add_argument("--minimised", default="results/minimized/minimization_summary.csv")
    args = ap.parse_args()

    text = open(args.doc).read()
    if text.count(MARKER) != 1:
        sys.exit("expected exactly one results marker in %s, found %d" % (args.doc, text.count(MARKER)))
    head = text.split(MARKER)[0]

    data = {}
    print("series files, read before any filtering")
    for label, path, poseset, protocol in SERIES:
        if not os.path.exists(path):
            print("  %-16s MISSING %s" % (label, path))
            continue
        data[label] = read_series(path, label, poseset, protocol)
        print("  %-16s %-48s %5d rows, %5d with a raw gate distance" %
              (label, path, len(data[label]), sum(1 for r in data[label] if r["raw"] is not None)))
    r4_path = R4_RERUN if os.path.exists(R4_RERUN) else R4_OLD
    r4_label = "round-4 designs"
    if os.path.exists(r4_path):
        rows = read_series(r4_path, r4_label, "r4dgx", "non-canonical")
        if any(r["n_heavy"] is None for r in rows):
            ha = design_heavy_atoms()
            for r in rows:
                if r["n_heavy"] is None:
                    r["n_heavy"] = ha.get(r["ligand"].split("__")[0])
        data[r4_label] = rows
        print("  %-16s %-48s %5d rows (%s null)" %
              (r4_label, r4_path, len(rows), "corrected" if r4_path == R4_RERUN else "old committed"))
    if not data:
        sys.exit("no series files found, run scripts/gate_set.py first")

    mini = minimised(args.minimised)
    out = [head.rstrip("\n"), "", MARKER, "", "## Results", ""]

    out.append("Every number below is the raw gate distance in angstroms from the best of nine poses and "
               "five seeds, unminimised, unless a column says otherwise. The gate reference is the 3D2Y "
               "ring centroid, `refs.GATE_RING`.")
    out.append("")
    out.append("### Series summary")
    out.append("")
    out.append("| series | pose set | protocol | compounds | with a ring | median raw gate | closest | within 2.5 | within 3.0 | median HA | Spearman, gate vs HA |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|")
    summaries = {}
    for label, rows in data.items():
        s = summary_row(label, rows[0]["pose_set"], rows[0]["protocol"], rows)
        summaries[label] = s
        c = s["closest"]
        out.append("| %s | %s | %s | %d | %d | %s | %s | %d | %d | %s | %s |" % (
            label, s["poseset"], s["protocol"], s["n"], s["n_ring"], fm(s["median"]),
            "%s (%s Å)" % (c["ligand"], fm(c["raw"])) if c else "-",
            s["n_gate"], s["n_3"], fm(s["ha_median"], 1), fm(s["rho"], 2)))
    out.append("")
    out.append("Ligands without a ring have no ring-centroid distance. They are counted under compounds "
               "and not under with a ring.")
    out.append("")

    ring_less = {l: [r["ligand"] for r in rows if r["raw"] is None] for l, rows in data.items()}
    for l, names in ring_less.items():
        if names and len(names) <= 12:
            out.append("- %s, no ring: %s." % (l, ", ".join(names)))
    out.append("")

    out.append("### The screening compounds and the round-6 designs, one row each")
    out.append("")
    out.append("| compound | series | HA | raw gate (Å) | pose 1, mean over seeds (Å) | null median (Å) | null p |")
    out.append("|---|---|---|---|---|---|---|")
    table_rows = []
    for label in ("purchasables", "gallate series", "round-6 designs"):
        for r in data.get(label, []):
            table_rows.append(r)
    for r in sorted(table_rows, key=lambda r: (r["raw"] is None, r["raw"] if r["raw"] is not None else 0)):
        tag = r["series"]
        if r["ligand"] in GALLATE_IN_SAFE:
            tag += " (a gallate)"
        out.append("| %s | %s | %s | %s | %s | %s | %s |" % (
            r["ligand"], tag, fm(r["n_heavy"], 0), fm(r["raw"]) if r["raw"] is not None else "no ring",
            fm(r["top_mean"]), fm(r["null_median"]), fp(r["p"])))
    out.append("")
    out.append("Propyl gallate, methyl gallate and gallic acid appear twice in the screening set, once among "
               "the purchasables and once in the gallate series, under different run names. Both rows are "
               "shown.")
    out.append("")

    if "library" in data:
        out.append("### Library, closest twenty by raw gate distance")
        out.append("")
        out.append("| compound | HA | raw gate (Å) | pose 1, mean over seeds (Å) | null median (Å) | null p |")
        out.append("|---|---|---|---|---|---|")
        for r in ranked(data["library"])[:20]:
            out.append("| %s | %s | %s | %s | %s | %s |" % (
                r["ligand"], fm(r["n_heavy"], 0), fm(r["raw"]), fm(r["top_mean"]),
                fm(r["null_median"]), fp(r["p"])))
        out.append("")

    out.append("### Size bands")
    out.append("")
    out.append("The null-relative p-value favours larger molecules for the same raw distance, so the raw "
               "distance is compared within heavy-atom bands as well.")
    out.append("")
    labels = [l for l in ("purchasables", "library", "round-6 designs", "round-4 designs") if l in data]
    out.append("| heavy atoms | " + " | ".join("%s, n / closest / median" % l for l in labels) + " |")
    out.append("|---|" + "---|" * len(labels))
    for lo, hi, name in BANDS:
        cells = []
        for l in labels:
            sel = [r for r in ranked(data[l]) if r["n_heavy"] is not None and lo <= r["n_heavy"] <= hi]
            if sel:
                cells.append("%d / %s / %s" % (len(sel), fm(sel[0]["raw"]), fm(median([r["raw"] for r in sel]))))
            else:
                cells.append("0")
        out.append("| %s | %s |" % (name, " | ".join(cells)))
    out.append("")

    out.append("### Minimisation, where it exists")
    out.append("")
    if mini:
        out.append("Only four round-4 ligands were minimised, top eight poses each, from "
                   "`%s`. The column pairs are the best of those eight poses before and after, so they are "
                   "like for like. Minimised numbers exist for no other series and are not mixed into "
                   "any table above." % args.minimised)
        out.append("")
        out.append("| ligand | poses | best before (Å) | best after (Å) | raw gate in the table above (Å) |")
        out.append("|---|---|---|---|---|")
        r4 = {r["ligand"]: r for r in data.get(r4_label, [])}
        for k, v in sorted(mini.items()):
            out.append("| %s | %d | %s | %s | %s |" % (
                k, v["n"], fm(v["before"], 3), fm(v["after"], 3),
                fm(r4[k]["raw"], 3) if k in r4 and r4[k]["raw"] is not None else "-"))
    else:
        out.append("No minimisation summary found at `%s`." % args.minimised)
    out.append("")

    out.append("### Comparison against the rule fixed in the definitions")
    out.append("")
    base = summaries.get("round-6 designs")
    if not base or not base["closest"]:
        out.append("No round-6 design has a gate distance, so the rule cannot be evaluated.")
    else:
        bc, bm = base["closest"]["raw"], base["median"]
        out.append("Round-6 designs: closest %s Å (%s), median %s Å, %d designs with a ring." %
                   (fm(bc), base["closest"]["ligand"], fm(bm), base["n_ring"]))
        out.append("")
        verdicts = {}
        for label in ("purchasables", "gallate series", "library"):
            s = summaries.get(label)
            if not s or not s["closest"]:
                continue
            by_closest = s["closest"]["raw"] <= bc + MARGIN
            by_median = s["median"] <= bm + MARGIN
            verdicts[label] = by_closest or by_median
            mw = None
            a = [r["raw"] for r in ranked(data[label])]
            b = [r["raw"] for r in ranked(data["round-6 designs"])]
            if len(a) >= 3 and len(b) >= 3:
                mw = mannwhitneyu(a, b, alternative="two-sided").pvalue
            out.append("- %s: closest %s Å (%s), median %s Å. Closest within %.1f Å of the closest design: %s. "
                       "Median within %.1f Å of the design median: %s. Mann-Whitney against the designs, "
                       "two-sided, p = %s." % (
                           label, fm(s["closest"]["raw"]), s["closest"]["ligand"], fm(s["median"]),
                           MARGIN, "yes" if by_closest else "no", MARGIN,
                           "yes" if by_median else "no", fp(mw)))
        out.append("")
        sentences = []
        for label, ok in verdicts.items():
            if ok:
                sentences.append("The %s reach the gate about as closely as the round-6 designs do, by the rule "
                                 "fixed before the run." % label)
            else:
                sentences.append("The %s do not reach the gate as closely as the round-6 designs do, by the "
                                 "rule fixed before the run." % label)
        for s in sentences:
            out.append(s)
        out.append("")
        out.append("This sits beside the census result, which is unchanged: zero of 118 designs reproduce the "
                   "substrate pose, meaning no design places a ring within 3 Å of the 4KNL sugar-ring "
                   "position. The gate here is a different reference, the 3D2Y ring centroid, and a "
                   "compound can be near one and far from the other.")
        r4s = summaries.get("round-4 designs")
        if r4s and r4s["closest"]:
            out.append("")
            out.append("Round-4 designs, shown for completeness and not part of the rule: closest %s Å (%s), "
                       "median %s Å. Their poses come from a different protocol and are not like for like "
                       "with the canonical series." % (fm(r4s["closest"]["raw"]), r4s["closest"]["ligand"],
                                                       fm(r4s["median"])))
    out.append("")

    with open(args.doc, "w") as h:
        h.write("\n".join(out).rstrip() + "\n")

    cols = ["series", "pose_set", "protocol", "ligand", "n_heavy", "raw_gate", "pose1_mean", "null_median", "null_p"]
    os.makedirs(os.path.dirname(args.out_csv) or ".", exist_ok=True)
    with open(args.out_csv, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(cols)
        for rows in data.values():
            for r in rows:
                w.writerow([r["series"], r["pose_set"], r["protocol"], r["ligand"],
                            "" if r["n_heavy"] is None else int(r["n_heavy"]),
                            "" if r["raw"] is None else "%.3f" % r["raw"],
                            "" if r["top_mean"] is None else "%.3f" % r["top_mean"],
                            "" if r["null_median"] is None else "%.3f" % r["null_median"],
                            "" if r["p"] is None else "%.4f" % r["p"]])
    print()
    for label, s in summaries.items():
        c = s["closest"]
        print("%-16s %-12s n %4d ring %4d median %s closest %s within2.5 %d" % (
            label, s["poseset"], s["n"], s["n_ring"], fm(s["median"]),
            "%s %s" % (c["ligand"], fm(c["raw"])) if c else "-", s["n_gate"]))
    print("wrote %s and %s" % (args.doc, args.out_csv))


if __name__ == "__main__":
    main()
