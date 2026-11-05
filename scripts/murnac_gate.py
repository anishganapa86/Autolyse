import argparse
import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUBSTRATE = "results/substrate_on_amiE.pdb"
RING_ATOMS = {"C1", "C2", "C3", "C4", "C5", "O5"}


def element_of(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def murnac_ring_centroid():
    ring = []
    for line in open(SUBSTRATE):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() != "AH0":
            continue
        if element_of(line) == "H":
            continue
        if line[12:16].strip() in RING_ATOMS:
            ring.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.array(ring).mean(axis=0) if ring else None


def read_poses(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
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


def ring_dists(mol, ref):
    try:
        rings = mol.GetRingInfo().AtomRings()
    except Exception:
        return []
    if not rings:
        return []
    conf = mol.GetConformer()
    out = []
    for r in rings:
        pts = np.array([list(conf.GetAtomPosition(i)) for i in r])
        out.append(float(np.linalg.norm(pts.mean(axis=0) - ref)))
    return out


def strip_num(name):
    p = name.split("_", 1)
    return p[1] if len(p) == 2 and p[0].isdigit() else name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="r2prot")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--root", default="")
    ap.add_argument("--gate", type=float, default=2.5)
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    ref = murnac_ring_centroid()
    if ref is None:
        print("could not read MurNAc ring from %s" % SUBSTRATE)
        return

    roots = ([(str(s), "results/%s_s%d" % (args.tag, s)) for s in args.seeds]
             if not args.root else [("na", args.root)])

    rows = {}
    for seed, root in roots:
        d = os.path.join(root, "amiE", "poses")
        files = sorted(glob.glob(os.path.join(d, "*.sdf.gz"))) or \
            sorted(glob.glob(os.path.join(d, "*.sdf")))
        if not files:
            print("no poses: %s" % d)
            continue
        for f in files:
            mols = read_poses(f)
            if not mols:
                continue
            lig = strip_num(os.path.basename(f).replace(".sdf.gz", "").replace(".sdf", ""))
            top, allp = [], []
            for i, m in enumerate(mols):
                ds = ring_dists(m, ref)
                if not ds:
                    continue
                if i == 0:
                    top.append(min(ds))
                allp.append(min(ds))
            rows.setdefault(lig, {"top": [], "all": [], "n": 0})
            rows[lig]["n"] += 1
            if top:
                rows[lig]["top"].append(min(top))
            if allp:
                rows[lig]["all"].append(min(allp))

    if not rows:
        print("nothing scored")
        return

    print("ring-centroid distance to the transferred MurNAc ring centroid, AmiE poses")
    print("gate = %.2f A; all-poses takes the best of the nine poses per seed" % args.gate)
    print()
    print("%-40s %6s %10s %10s %10s %6s" %
          ("ligand", "seeds", "top_mean", "all_mean", "all_best", "pass"))
    npass = 0
    nring = 0
    for lig in sorted(rows):
        r = rows[lig]
        if not r["all"]:
            print("%-40s %6d %10s %10s %10s %6s" % (lig[:40], r["n"], "-", "-", "-", "no ring"))
            continue
        nring += 1
        tm = sum(r["top"]) / float(len(r["top"])) if r["top"] else float("nan")
        am = sum(r["all"]) / float(len(r["all"]))
        ab = min(r["all"])
        ok = ab <= args.gate
        if ok:
            npass += 1
        print("%-40s %6d %10.2f %10.2f %10.2f %6s" %
              (lig[:40], r["n"], tm, am, ab, "YES" if ok else "no"))

    print()
    print("ring-bearing ligands: %d" % nring)
    print("reaching the MurNAc position within %.2f A on any pose, any seed: %d" % (args.gate, npass))
    best = sorted(((min(r["all"]), l) for l, r in rows.items() if r["all"]))[:5]
    print()
    print("closest five:")
    for d, l in best:
        print("  %-40s %.2f A" % (l[:40], d))

    if args.out:
        with open(args.out, "w") as h:
            h.write("ligand,seeds,top_mean,all_mean,all_best\n")
            for lig in sorted(rows):
                r = rows[lig]
                if not r["all"]:
                    h.write("%s,%d,,,\n" % (lig, r["n"]))
                    continue
                tm = sum(r["top"]) / float(len(r["top"])) if r["top"] else float("nan")
                h.write("%s,%d,%.3f,%.3f,%.3f\n" %
                        (lig, r["n"], tm, sum(r["all"]) / float(len(r["all"])), min(r["all"])))
        print()
        print("wrote %s" % args.out)


main()
