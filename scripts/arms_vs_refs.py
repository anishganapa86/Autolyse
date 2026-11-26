import argparse
import csv
import glob
import gzip
import os
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs

RDLogger.DisableLog("rdApp.*")

ARMS = {
    "purchasable": "results/subsite_s%d/amiE/poses/*.sdf*",
    "gallate": "results/subsite_gal_s%d/amiE/poses/*.sdf*",
    "design_r6": "results/subsite_r6_s%d/amiE/poses/*.sdf*",
    "design_r5": "results/subsite_r5_s%d/amiE/poses/*.sdf*",
}
SEEDS = [0, 1, 2, 3, 4]
MINDIR = "results/minimized"

REFS = {
    "substrate_4knl": refs.SUGAR_RING,
    "product_2y2b": refs.PRODUCT_RING,
    "gate_3d2y": refs.GATE_RING,
}


def read_all(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    out = []
    for m in sup:
        if m is None:
            continue
        try:
            Chem.FastFindRings(m)
        except Exception:
            pass
        out.append(m)
    return out


def best_ring_dist(mol, ref):
    c = mol.GetConformer()
    best = None
    for r in mol.GetRingInfo().AtomRings():
        cen = np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0)
        d = float(np.linalg.norm(cen - ref))
        if best is None or d < best:
            best = d
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-csv", default="results/arms_vs_refs.csv")
    ap.add_argument("--top-only", action="store_true")
    a = ap.parse_args()

    rows = []
    for arm, pat in sorted(ARMS.items()):
        for s in SEEDS:
            for path in sorted(glob.glob(pat % s)):
                stem = os.path.basename(path).split(".sdf")[0]
                name = stem.split("_", 1)[1] if stem[:5].isdigit() else stem
                mols = read_all(path)
                if a.top_only:
                    mols = mols[:1]
                for k, m in enumerate(mols):
                    r = {"arm": arm, "name": name, "seed": s, "pose": k,
                         "stage": "docked"}
                    for rn, rp in REFS.items():
                        d = best_ring_dist(m, rp)
                        r[rn] = "" if d is None else "%.3f" % d
                    rows.append(r)

    for path in sorted(glob.glob(os.path.join(MINDIR, "*_minimized.sdf"))):
        lig = os.path.basename(path)[: -len("_minimized.sdf")]
        for m in read_all(path):
            nm = m.GetProp("_Name") if m.HasProp("_Name") else lig
            r = {"arm": "design_minimized", "name": nm, "seed": "", "pose": "",
                 "stage": "minimized"}
            for rn, rp in REFS.items():
                d = best_ring_dist(m, rp)
                r[rn] = "" if d is None else "%.3f" % d
            rows.append(r)

    if not rows:
        raise SystemExit("no poses found; run this where the pose directories live")

    cols = ["arm", "name", "seed", "pose", "stage"] + list(REFS)
    with open(a.out_csv, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print("%-20s %6s %10s %10s %10s" % ("arm", "n", "substrate", "product", "gate"))
    for arm in sorted(set(r["arm"] for r in rows)):
        sub = [r for r in rows if r["arm"] == arm]
        cells = []
        for rn in REFS:
            v = [float(r[rn]) for r in sub if r[rn]]
            cells.append(min(v) if v else float("nan"))
        print("%-20s %6d %10.3f %10.3f %10.3f" % (arm, len(sub), cells[0], cells[1], cells[2]))
    print()
    print("closest approach per arm, over every pose and seed. The substrate column is")
    print("the 4KNL sugar position; the product and gate columns are the placement the")
    print("designs were built for. Quote minimized rows for the design arm.")
    print()
    print("wrote %s" % a.out_csv)


main()
