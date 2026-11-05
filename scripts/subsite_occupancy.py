import argparse
import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger
from scipy.spatial import cKDTree

RDLogger.DisableLog("rdApp.*")

ORDER = ["amiE", "ace_dekois", "ace2_dekois", "adam17_dekois",
         "hdac8", "hdac8_dekois", "qpct_dekois"]

POCKET_PDB = "results/pockets/%s.pdb"
POCKET_PQR = "results/pockets/%s_out/%s_pockets.pqr"
DOCK_RECEPTOR = {
    "amiE": "structures/rec_primary_nowat_h.pdb",
    "ace_dekois": "benchmark/ace_dekois/receptor_clean.pdb",
    "ace2_dekois": "benchmark/ace2_dekois/receptor_clean.pdb",
    "adam17_dekois": "benchmark/adam17_dekois/receptor_clean.pdb",
    "hdac8": "benchmark/hdac8/receptor_clean.pdb",
    "hdac8_dekois": "benchmark/hdac8_dekois/receptor_clean.pdb",
    "qpct_dekois": "benchmark/qpct_dekois/receptor_clean.pdb",
}
SUBSTRATE = "results/substrate_on_amiE.pdb"
RING_ATOMS = {"C1", "C2", "C3", "C4", "C5", "O5"}


def element_of(line):
    e = line[76:78].strip().upper()
    if e:
        return e
    return line[12:16].strip()[:1].upper()


def zinc_of(path):
    if not os.path.exists(path):
        return None
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and element_of(line) == "ZN":
            return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return None


def load_spheres(path):
    cen, rad = [], []
    if not os.path.exists(path):
        return np.zeros((0, 3)), np.zeros(0)
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        try:
            cen.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            rad.append(float(line[66:76]))
        except ValueError:
            continue
    return np.array(cen), np.array(rad)


def murnac_reference():
    if not os.path.exists(SUBSTRATE):
        return None, None
    allp, ring = [], []
    for line in open(SUBSTRATE):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() != "AH0":
            continue
        e = element_of(line)
        if e == "H":
            continue
        p = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        allp.append(p)
        if line[12:16].strip() in RING_ATOMS:
            ring.append(p)
    if not ring:
        return None, None
    return np.array(ring).mean(axis=0), np.array(allp)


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


def heavy_coords(mol):
    conf = mol.GetConformer()
    idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() != "H"]
    if not idx:
        return np.zeros((0, 3))
    return np.array([list(conf.GetAtomPosition(i)) for i in idx])


def ring_centroids(mol):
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
        out.append(pts.mean(axis=0))
    return out


def occupancy(xyz, zn, stree, rad, rmax, lo, hi):
    if len(xyz) == 0:
        return 0, 0.0
    d = np.linalg.norm(xyz - zn, axis=1)
    band = np.where((d >= lo) & (d <= hi))[0]
    if len(band) == 0:
        return 0, 0.0
    hit = 0
    for i in band:
        nb = stree.query_ball_point(xyz[i], rmax)
        if not nb:
            continue
        if (np.linalg.norm(stree.data[nb] - xyz[i], axis=1) - rad[nb]).min() <= 0:
            hit += 1
    return hit, hit / float(len(xyz))


def strip_num(name):
    parts = name.split("_", 1)
    if len(parts) == 2 and parts[0].isdigit():
        return parts[1]
    return name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="")
    ap.add_argument("--seeds", nargs="*", type=int, default=[])
    ap.add_argument("--root", default="")
    ap.add_argument("--lo", type=float, default=5.0)
    ap.add_argument("--hi", type=float, default=9.0)
    ap.add_argument("--gate-dist", type=float, default=2.5)
    ap.add_argument("--min-margin", type=float, default=0.05)
    ap.add_argument("--min-seeds", type=int, default=3)
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    roots = []
    if args.tag and args.seeds:
        for s in args.seeds:
            roots.append((str(s), "results/%s_s%d" % (args.tag, s)))
    elif args.root:
        roots.append(("na", args.root))
    else:
        print("give --tag with --seeds, or --root")
        return

    geom = {}
    for t in ORDER:
        pp = POCKET_PDB % t
        zn = zinc_of(pp)
        if zn is None:
            print("skip %s: no zinc in %s" % (t, pp))
            continue
        dz = zinc_of(DOCK_RECEPTOR.get(t, ""))
        if dz is not None:
            off = float(np.linalg.norm(dz - zn))
            if off > 0.10:
                print("WARNING %s: pocket-file zinc and docking-receptor zinc differ by %.3f A"
                      % (t, off))
        cen, rad = load_spheres(POCKET_PQR % (t, t))
        if len(cen) == 0:
            print("skip %s: no alpha spheres" % t)
            continue
        geom[t] = (zn, cKDTree(cen), rad, float(rad.max()))

    mref, mall = murnac_reference()
    if mref is None:
        print("note: %s unreadable, AmiE gate disabled" % SUBSTRATE)

    rows = []
    for seed, root in roots:
        for t in ORDER:
            if t not in geom:
                continue
            zn, stree, rad, rmax = geom[t]
            pat = os.path.join(root, t, "poses", "*.sdf.gz")
            files = sorted(glob.glob(pat))
            if not files:
                pat = os.path.join(root, t, "poses", "*.sdf")
                files = sorted(glob.glob(pat))
            if not files:
                print("no poses: %s" % os.path.join(root, t, "poses"))
                continue
            for f in files:
                mols = read_poses(f)
                if not mols:
                    continue
                name = os.path.basename(f).replace(".sdf.gz", "").replace(".sdf", "")
                lig = strip_num(name)
                top = heavy_coords(mols[0])
                n_top, occ_top = occupancy(top, zn, stree, rad, rmax, args.lo, args.hi)
                best_all = 0.0
                for m in mols:
                    _, o = occupancy(heavy_coords(m), zn, stree, rad, rmax, args.lo, args.hi)
                    if o > best_all:
                        best_all = o
                gate_d = float("nan")
                overlap = float("nan")
                if t == "amiE" and mref is not None:
                    cs = ring_centroids(mols[0])
                    if cs:
                        gate_d = min(float(np.linalg.norm(c - mref)) for c in cs)
                    if len(top):
                        dd = np.linalg.norm(top[:, None, :] - mall[None, :, :], axis=2).min(axis=1)
                        overlap = float((dd <= 4.5).sum()) / len(top)
                rows.append({"seed": seed, "target": t, "ligand": lig,
                             "n_heavy": len(top), "shell_atoms": n_top,
                             "occ_top": occ_top, "occ_all": best_all,
                             "ring_to_murnac": gate_d, "murnac_overlap": overlap})

    if not rows:
        print("nothing scored")
        return

    print()
    print("shell band %.1f-%.1f A from the catalytic zinc; occ = fraction of ligand heavy atoms"
          % (args.lo, args.hi))
    print("inside that target's own fpocket cavity space within the band")
    print()

    by = {}
    for r in rows:
        by.setdefault((r["ligand"], r["seed"]), {})[r["target"]] = r

    ranks = {}
    margins = []
    for (lig, seed), d in sorted(by.items()):
        if "amiE" not in d:
            continue
        vals = sorted(((v["occ_top"], t) for t, v in d.items()), reverse=True)
        rank = [t for _, t in vals].index("amiE") + 1
        a = d["amiE"]["occ_top"]
        others = [v for v, t in vals if t != "amiE"]
        margin = a - max(others) if others else float("nan")
        ranks.setdefault(lig, []).append((seed, rank, margin, a))
        if rank == 1:
            margins.append(margin)

    print("%-40s %6s %6s %8s %9s %8s %8s"
          % ("ligand", "seeds", "rank1", "mean_rk", "mean_occ", "gate_A", "overlap"))
    passing = []
    for lig, rs in sorted(ranks.items()):
        n = len(rs)
        n1 = sum(1 for _, rk, _, _ in rs if rk == 1)
        mrk = sum(rk for _, rk, _, _ in rs) / float(n)
        mocc = sum(o for _, _, _, o in rs) / float(n)
        gs = [by[(lig, s)]["amiE"].get("ring_to_murnac", float("nan"))
              for s, _, _, _ in rs if (lig, s) in by and "amiE" in by[(lig, s)]]
        gs = [g for g in gs if g == g]
        ov = [by[(lig, s)]["amiE"].get("murnac_overlap", float("nan"))
              for s, _, _, _ in rs if (lig, s) in by and "amiE" in by[(lig, s)]]
        ov = [o for o in ov if o == o]
        g_mean = sum(gs) / float(len(gs)) if gs else float("nan")
        o_mean = sum(ov) / float(len(ov)) if ov else float("nan")
        print("%-40s %6d %6d %8.2f %9.3f %8s %8s"
              % (lig[:40], n, n1, mrk, mocc,
                 ("%.2f" % g_mean) if gs else "-",
                 ("%.2f" % o_mean) if ov else "-"))
        good = [m for _, rk, m, _ in rs if rk == 1 and m >= args.min_margin]
        if n1 >= args.min_seeds and len(good) >= args.min_seeds:
            passing.append((lig, g_mean))

    print()
    if margins:
        q = np.percentile(margins, [25, 50, 75])
        print("margin distribution among rank-1 cases (n=%d):" % len(margins))
        print("  median %.3f   q1 %.3f   q3 %.3f   max %.3f"
              % (q[1], q[0], q[2], max(margins)))
    else:
        print("AmiE never ranked first on occupancy")

    print()
    print("pre-registered read, fixed before this run:")
    print("  occupancy resolves the panel if the median rank-1 margin >= %.3f" % args.min_margin)
    print("  and at least one design ranks first with that margin in >= %d seeds" % args.min_seeds)
    if margins:
        med = float(np.median(margins))
        print()
        print("  median margin %.3f  -> %s" % (med, "PASS" if med >= args.min_margin else "FAIL"))
    print("  designs meeting the seed criterion: %d" % len(passing))
    for lig, g in passing:
        print("    %-40s gate %.2f A %s" % (lig[:40], g,
              "(in MurNAc position)" if g <= args.gate_dist else "(ring NOT in MurNAc position)"))

    if args.out:
        keys = ["seed", "target", "ligand", "n_heavy", "shell_atoms",
                "occ_top", "occ_all", "ring_to_murnac", "murnac_overlap"]
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
        with open(args.out, "w") as h:
            h.write(",".join(keys) + "\n")
            for r in rows:
                h.write(",".join(
                    ("%.4f" % r[k]) if isinstance(r[k], float) else str(r[k])
                    for k in keys) + "\n")
        print()
        print("wrote %s" % args.out)


main()
