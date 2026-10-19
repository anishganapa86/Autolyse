import argparse
import csv
import gzip
import os
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def zinc_xyz(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if not out:
        raise SystemExit("no ZN found in " + path)
    return out


def read_all(path):
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt") as handle:
            text = handle.read()
    except OSError:
        return []
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def closest(mols, zn):
    best = None
    for idx, mol in enumerate(mols):
        conf = mol.GetConformer()
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 1:
                continue
            p = conf.GetAtomPosition(a.GetIdx())
            d = ((p.x - zn[0]) ** 2 + (p.y - zn[1]) ** 2 + (p.z - zn[2]) ** 2) ** 0.5
            if best is None or d < best[0]:
                best = (d, a.GetSymbol(), idx + 1)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--poses", required=True)
    ap.add_argument("--existing", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    zincs = zinc_xyz(args.receptor)
    if len(zincs) > 1:
        print("WARNING: %d zinc ions in receptor; using the first" % len(zincs))
    zn = zincs[0]

    rows = list(csv.DictReader(open(args.existing)))
    if not rows:
        raise SystemExit(args.existing + " is empty")
    fields = list(rows[0].keys())

    out = []
    changed = 0
    missing = 0
    for r in rows:
        pid = r["pose_id"].strip()
        path = None
        for cand in (pid + ".sdf.gz", pid + ".sdf"):
            p = os.path.join(args.poses, cand)
            if os.path.exists(p):
                path = p
                break
        if path is None:
            missing += 1
            out.append(r)
            continue
        mols = read_all(path)
        if not mols:
            missing += 1
            out.append(r)
            continue
        d, sym, mode = closest(mols, zn)
        old = float(r["dist"])
        if abs(d - old) > 0.005:
            changed += 1
        r = dict(r)
        r["dist"] = "%.3f" % d
        r["element"] = sym
        if "n_modes" in fields:
            r["n_modes"] = len(mols)
        if "best_mode" in fields:
            r["best_mode"] = mode
        out.append(r)

    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in out:
            w.writerow({k: r.get(k, "") for k in fields})

    olds = [float(r["dist"]) for r in rows]
    news = [float(r["dist"]) for r in out]
    olds.sort()
    news.sort()
    print("rows %d   pose files missing %d   distances changed %d"
          % (len(rows), missing, changed))
    print("median closest approach: %.3f -> %.3f"
          % (olds[len(olds) // 2], news[len(news) // 2]))
    print("minimum:                 %.3f -> %.3f" % (olds[0], news[0]))
    print("wrote " + args.out)


if __name__ == "__main__":
    main()
