import argparse
import csv
import glob
import os
import re

import numpy as np
from rdkit import Chem, RDLogger
from scipy import stats

RDLogger.DisableLog("rdApp.*")

N_ACYL = "[CX3](=[OX1])[NX3][CX4;R]"
ORDER = ["amiE", "ace_dekois", "ace2_dekois", "adam17_dekois",
         "hdac8", "hdac8_dekois", "qpct_dekois"]


def strip_num(name):
    m = re.match(r"^\d+_(.+)$", name.strip())
    return m.group(1) if m else name.strip()


def base_design(lig):
    for suf in ("__anion", "__neutral"):
        if lig.endswith(suf):
            return lig[: -len(suf)]
    return lig


def load_designs(path):
    rows = {}
    patt = Chem.MolFromSmarts(N_ACYL)
    with open(path) as h:
        for r in csv.DictReader(h):
            name = r.get("name", "").strip()
            if not name:
                continue
            scaf = r.get("scaffold", "").strip() or name
            mol = Chem.MolFromSmiles(r.get("smiles", ""))
            nacyl = None
            if mol is not None and patt is not None:
                nacyl = bool(mol.HasSubstructMatch(patt))
            rows[name] = {"scaffold": scaf, "nacyl": nacyl,
                          "group": r.get("group", "").strip()}
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="r3prot")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--designs", default="library/designs_r3.csv")
    ap.add_argument("--metric", default="top_pose_dist",
                    choices=["top_pose_dist", "all_pose_dist"])
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    if not os.path.exists(args.designs):
        print("missing %s" % args.designs)
        return
    designs = load_designs(args.designs)

    per = {}
    nseed = 0
    for s in args.seeds:
        path = "results/%s_s%d/distances.csv" % (args.tag, s)
        if not os.path.exists(path):
            print("missing %s" % path)
            continue
        nseed += 1
        byl = {}
        with open(path) as h:
            for r in csv.DictReader(h):
                lig = strip_num(r["ligand"])
                try:
                    v = float(r[args.metric])
                except (KeyError, ValueError):
                    continue
                byl.setdefault(lig, {})[r["target"]] = v
        for lig, d in byl.items():
            if "amiE" not in d or len(d) < 2:
                continue
            vals = sorted((v, t) for t, v in d.items())
            rank = [t for _, t in vals].index("amiE") + 1
            per.setdefault(lig, []).append(rank)

    if not per:
        print("no data")
        return

    cores = {}
    unmatched = []
    for lig, ranks in per.items():
        base = base_design(lig)
        info = designs.get(base)
        if info is None:
            unmatched.append(lig)
            continue
        if info["scaffold"] == "control" or info["group"] == "control":
            continue
        if info["nacyl"] is None:
            continue
        cores.setdefault((info["scaffold"], info["nacyl"]), []).append(
            float(np.mean(ranks)))

    if unmatched:
        print("unmatched ligands (%d): %s" % (len(unmatched), ", ".join(sorted(unmatched)[:5])))

    print("panel AmiE rank by scaffold class")
    print("tag %s, %d seeds, metric %s" % (args.tag, nseed, args.metric))
    print("rank 1 = AmiE closest of %d targets; lower is better" % len(ORDER))
    print()
    print("EXPLORATORY, not pre-registered. Read fixed before running:")
    print("  N-acyl cores should show a lower per-core median AmiE rank")
    print("  one-sided Mann-Whitney on per-core medians, alpha 0.05")
    print()

    a_keys = sorted(k for k in cores if k[1])
    b_keys = sorted(k for k in cores if not k[1])
    print("%-24s %-10s %5s %10s" % ("core", "class", "n", "median_rank"))
    for k in a_keys + b_keys:
        print("%-24s %-10s %5d %10.3f"
              % (k[0][:24], "N-acyl" if k[1] else "no N-acyl",
                 len(cores[k]), float(np.median(cores[k]))))

    a = [float(np.median(cores[k])) for k in a_keys]
    b = [float(np.median(cores[k])) for k in b_keys]
    if len(a) < 2 or len(b) < 2:
        print()
        print("not enough cores per class to test (%d vs %d)" % (len(a), len(b)))
        return

    U, p = stats.mannwhitneyu(a, b, alternative="less")
    from math import factorial
    floor = factorial(len(a) + len(b)) // (factorial(len(a)) * factorial(len(b)))
    print()
    print("N-acyl     n=%d  median %.3f  range %.3f-%.3f" % (len(a), np.median(a), min(a), max(a)))
    print("no N-acyl  n=%d  median %.3f  range %.3f-%.3f" % (len(b), np.median(b), min(b), max(b)))
    print("Mann-Whitney one-sided p = %.5f   (floor %.5f)   AUC = %.3f"
          % (p, 1.0 / floor, U / (len(a) * len(b))))
    print()
    allr = [v for k in cores for v in cores[k]]
    print("reference: a metric blind to target identity gives mean rank %.2f" % ((1 + len(ORDER)) / 2.0))
    print("observed mean rank over all designs: %.2f" % float(np.mean(allr)))
    t, pt = stats.wilcoxon([v - (1 + len(ORDER)) / 2.0 for v in allr],
                           alternative="less") if len(allr) > 5 else (float("nan"),) * 2
    print("all designs vs that midpoint, one-sided Wilcoxon p = %s"
          % (("%.2e" % pt) if pt == pt else "-"))

    if args.out:
        with open(args.out, "w") as h:
            h.write("core,class,n_structures,median_amiE_rank\n")
            for k in a_keys + b_keys:
                h.write("%s,%s,%d,%.4f\n"
                        % (k[0], "n_acyl" if k[1] else "no_n_acyl",
                           len(cores[k]), float(np.median(cores[k]))))
        print()
        print("wrote %s" % args.out)


main()
