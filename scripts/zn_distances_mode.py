import argparse
import csv
import glob
import gzip
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def zinc_xyz(path, index):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if not out:
        raise SystemExit("no ZN found in " + path)
    if len(out) > 1:
        print("NOTE: %d zinc ions in receptor; using index %d" % (len(out), index))
    return out[index]


def read_mols(path):
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt") as h:
            text = h.read()
    except OSError:
        return []
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def scan(mols, zn, mode, donors):
    best = None
    pool = mols[:1] if mode == "first" else mols
    for k, mol in enumerate(pool):
        conf = mol.GetConformer()
        for a in mol.GetAtoms():
            sym = a.GetSymbol()
            if sym == "H":
                continue
            if donors and sym not in ("N", "O", "S"):
                continue
            p = conf.GetAtomPosition(a.GetIdx())
            d = ((p.x - zn[0]) ** 2 + (p.y - zn[1]) ** 2 + (p.z - zn[2]) ** 2) ** 0.5
            if best is None or d < best[0]:
                best = (d, sym, k + 1)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--poses", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=["first", "all"], default="first")
    ap.add_argument("--map")
    ap.add_argument("--zinc-index", type=int, default=0)
    ap.add_argument("--donors-only", action="store_true")
    args = ap.parse_args()

    zn = zinc_xyz(args.receptor, args.zinc_index)

    titles = {}
    if args.map and os.path.exists(args.map):
        for r in csv.DictReader(open(args.map)):
            titles[r["title"].strip()] = r["compound"].strip()

    files = sorted(glob.glob(os.path.join(args.poses, "*.sdf"))
                   + glob.glob(os.path.join(args.poses, "*.sdf.gz")))
    if not files:
        raise SystemExit("no .sdf or .sdf.gz files under " + args.poses)

    rows = []
    empty = 0
    nmodes = []
    for path in files:
        pid = os.path.basename(path).split(".sdf")[0]
        mols = read_mols(path)
        if not mols:
            empty += 1
            continue
        nmodes.append(len(mols))
        hit = scan(mols, zn, args.mode, args.donors_only)
        if hit is None:
            empty += 1
            continue
        d, sym, k = hit
        title = pid.split("_", 1)[1] if "_" in pid else pid
        rows.append({"pose_id": pid,
                     "compound": titles.get(title, ""),
                     "dist": "%.3f" % d,
                     "element": sym,
                     "mode": k,
                     "n_modes": len(mols)})

    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=["pose_id", "compound", "dist",
                                          "element", "mode", "n_modes"],
                           lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    ds = sorted(float(r["dist"]) for r in rows)
    print("mode=%s  donors_only=%s" % (args.mode, bool(args.donors_only)))
    print("pose files %d   usable %d   empty/unreadable %d" % (len(files), len(rows), empty))
    if nmodes:
        print("modes per file: min %d  max %d" % (min(nmodes), max(nmodes)))
    if ds:
        print("closest approach: min %.2f  median %.2f  max %.2f"
              % (ds[0], ds[len(ds) // 2], ds[-1]))
    print("wrote " + args.out)


if __name__ == "__main__":
    main()
