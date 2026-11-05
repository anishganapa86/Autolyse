import argparse
import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger
from scipy.spatial import cKDTree

RDLogger.DisableLog("rdApp.*")

RECEPTOR = "structures/rec_primary_nowat_h.pdb"
BOX = "configs/amiE_primary_box.txt"
SUBSTRATE = "results/substrate_on_amiE.pdb"
GROUPS = ["AH0", "ALA", "FGA", "LYS"]
LABEL = {"AH0": "MurNAc sugar (P9)", "ALA": "L-Ala (scissile)",
         "FGA": "D-iGln position (P8)", "LYS": "L-Lys stem-3 (P8 distal)"}


def element_of(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def read_box(path):
    v = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if "=" in line:
            k, val = line.split("=", 1)
            try:
                v[k.strip()] = float(val.strip())
            except ValueError:
                pass
    return (np.array([v["center_x"], v["center_y"], v["center_z"]]),
            np.array([v["size_x"], v["size_y"], v["size_z"]]))


def read_receptor(path):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() in ("HOH", "WAT", "DOD"):
            continue
        if element_of(line) == "H":
            continue
        try:
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
    return np.array(out)


def substrate_atoms():
    pts, lab = [], []
    for line in open(SUBSTRATE):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rn = line[17:20].strip()
        if rn not in GROUPS or element_of(line) == "H":
            continue
        pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        lab.append(GROUPS.index(rn))
    return np.array(pts), np.array(lab)


def read_poses(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def heavy(mol):
    conf = mol.GetConformer()
    idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() != "H"]
    if not idx:
        return np.zeros((0, 3))
    return np.array([list(conf.GetAtomPosition(i)) for i in idx])


def rand_rotations(n, rng):
    u1, u2, u3 = rng.random(n), rng.random(n), rng.random(n)
    s1, s2 = np.sqrt(1 - u1), np.sqrt(u1)
    t1, t2 = 2 * np.pi * u2, 2 * np.pi * u3
    w, x, y, z = s1 * np.sin(t1), s1 * np.cos(t1), s2 * np.sin(t2), s2 * np.cos(t2)
    R = np.empty((n, 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w); R[:, 2, 1] = 2 * (y * z + x * w); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def fractions(coords, stree, slab, cutoff, min_assigned, nsub):
    d, i = stree.query(coords, k=1, distance_upper_bound=cutoff)
    ok = np.isfinite(d)
    n = int(ok.sum())
    if n < min_assigned:
        return None, n
    counts = np.bincount(slab[i[ok]], minlength=nsub).astype(float)
    return counts / n, n


def strip_num(name):
    p = name.split("_", 1)
    return p[1] if len(p) == 2 and p[0].isdigit() else name


def load_sdf_heavy(path):
    out = {}
    sup = Chem.SDMolSupplier(path, removeHs=False, sanitize=False)
    for m in sup:
        if m is None or not m.HasProp("_Name"):
            continue
        p = heavy(m)
        if len(p):
            out[m.GetProp("_Name")] = p - p.mean(axis=0)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--designs", required=True)
    ap.add_argument("--cutoff", type=float, default=6.0)
    ap.add_argument("--min-assigned", type=int, default=3)
    ap.add_argument("--replicates", type=int, default=200)
    ap.add_argument("--clash", type=float, default=2.2)
    ap.add_argument("--seed", type=int, default=20261103)
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    spts, slab = substrate_atoms()
    if not len(spts):
        print("could not read %s" % SUBSTRATE)
        return
    stree = cKDTree(spts)
    nsub = len(GROUPS)
    rec = read_receptor(RECEPTOR)
    rtree = cKDTree(rec)
    cen, size = read_box(BOX)
    lo, hi = cen - size / 2.0, cen + size / 2.0
    rng = np.random.default_rng(args.seed)

    obs, cover = {}, {}
    for s in args.seeds:
        d = "results/%s_s%d/amiE/poses" % (args.tag, s)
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
            for m in mols:
                p = heavy(m)
                if not len(p):
                    continue
                fr, n = fractions(p, stree, slab, args.cutoff, args.min_assigned, nsub)
                if fr is None:
                    continue
                obs.setdefault(lig, []).append(fr)
                cover.setdefault(lig, []).append(n / float(len(p)))
    if not obs:
        print("nothing scored")
        return

    tmpl = load_sdf_heavy(args.designs)
    nulls = {}
    for lig in obs:
        pts = tmpl.get(lig)
        if pts is None:
            continue
        acc = []
        tries = 0
        while len(acc) < args.replicates and tries < 60:
            tries += 1
            n = 4000
            R = rand_rotations(n, rng)
            t = rng.uniform(lo, hi, size=(n, 3))
            coords = np.einsum("nij,aj->nai", R, pts) + t[:, None, :]
            flat = coords.reshape(-1, 3)
            dmin, _ = rtree.query(flat, k=1)
            good = dmin.reshape(n, -1).min(axis=1) >= args.clash
            for i in np.where(good)[0]:
                fr, _ = fractions(coords[i], stree, slab, args.cutoff,
                                  args.min_assigned, nsub)
                if fr is not None:
                    acc.append(fr)
                    if len(acc) >= args.replicates:
                        break
        if len(acc) >= max(30, args.replicates // 4):
            nulls[lig] = np.array(acc)

    print("subsite occupancy profile, AmiE poses, tag %s" % args.tag)
    print("each ligand heavy atom within %.1f A of the transferred substrate is assigned" % args.cutoff)
    print("to its nearest substrate residue; values are the fraction of assigned atoms, mean over poses")
    print("fractions sum to 1, so they cannot all saturate")
    print("p = fraction of random in-pocket placements with an equal or larger fraction")
    print()
    for g in GROUPS:
        print("  %-5s %s" % (g, LABEL[g]))
    print()
    head = "%-40s %6s" % ("ligand", "cover")
    for g in GROUPS:
        head += " %7s %6s" % (g, "p")
    print(head)
    rows = []
    for lig in sorted(obs):
        mean = np.mean(np.array(obs[lig]), axis=0)
        cv = float(np.mean(cover[lig]))
        nl = nulls.get(lig)
        line = "%-40s %6.2f" % (lig[:40], cv)
        r = {"ligand": lig, "coverage": cv, "n_poses": len(obs[lig])}
        for k, g in enumerate(GROUPS):
            p = float((nl[:, k] >= mean[k]).mean()) if nl is not None else float("nan")
            line += " %7.2f %6s" % (mean[k], ("%.3f" % p) if p == p else "-")
            r[g] = float(mean[k])
            r[g + "_p"] = p
        print(line)
        rows.append(r)

    print()
    print("strongest subsite preference relative to random in-pocket placement:")
    for g in GROUPS:
        sc = [(r[g + "_p"], r["ligand"], r[g]) for r in rows if r[g + "_p"] == r[g + "_p"]]
        if not sc:
            continue
        sc.sort()
        print("  %-5s %s" % (g, ", ".join("%s p=%.3f f=%.2f" % (l[:26], p, f)
                                          for p, l, f in sc[:3])))
    miss = [l for l in sorted(obs) if l not in nulls]
    if miss:
        print()
        print("no usable null (%d): %s" % (len(miss), ", ".join(m[:30] for m in miss[:5])))

    if args.out and rows:
        keys = ["ligand", "coverage", "n_poses"] + [k for g in GROUPS for k in (g, g + "_p")]
        with open(args.out, "w") as h:
            h.write(",".join(keys) + "\n")
            for r in rows:
                h.write(",".join(str(r[k]) if k == "ligand"
                                 else ("%.4f" % r[k] if r[k] == r[k] else "")
                                 for k in keys) + "\n")
        print()
        print("wrote %s" % args.out)


main()
