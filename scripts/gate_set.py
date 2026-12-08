import argparse
import csv
import glob
import gzip
import json
import os
import re
import sys
import zlib
from collections import Counter

import numpy as np
from rdkit import Chem, RDLogger
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs

RDLogger.DisableLog("rdApp.*")

METALS = ("ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD")
SOLVENT = ("HOH", "WAT", "DOD")
GATE_REF = refs.GATE_RING
FIELDS = ["series", "ligand", "n_heavy", "n_rings", "seeds_found", "pose_files",
          "top_mean", "all_mean", "all_best", "null_median", "null_p05", "null_min",
          "null_accept", "p_value", "source"]


def element_of(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def read_receptor(path, drop_metals):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resn = line[17:20].strip()
        if resn in SOLVENT:
            continue
        e = element_of(line)
        if e == "H":
            continue
        if drop_metals and (e in METALS or resn in METALS):
            continue
        out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.array(out)


def read_zn(path):
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if element_of(line) == "ZN" or line[12:16].strip().upper() == "ZN":
            return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return None


def read_box_file(path):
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


def run_info(pattern, seeds):
    found = []
    for s in seeds:
        for f in sorted(glob.glob(os.path.join(pattern.format(seed=s), "amiE", "run_info*.json"))):
            found.append((s, f, json.load(open(f))))
    return found


def settings_from_run_info(found):
    recs = Counter(j.get("receptor") for _, _, j in found)
    boxes = Counter(tuple(float(j["box"][k]) for k in
                          ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"))
                    for _, _, j in found if j.get("box"))
    scoring = Counter(str(j.get("cnn_scoring")) for _, _, j in found)
    print("run_info files read: %d" % len(found))
    print("  receptors: %s" % dict(recs))
    print("  boxes (cx cy cz sx sy sz): %s" % dict(boxes))
    print("  cnn_scoring: %s" % dict(scoring))
    if len(recs) != 1 or len(boxes) != 1:
        sys.exit("run_info files disagree on receptor or box, refusing to pick one")
    box = list(boxes)[0]
    return list(recs)[0], np.array(box[:3]), np.array(box[3:])


def rand_rotations(n, rng):
    u1, u2, u3 = rng.random(n), rng.random(n), rng.random(n)
    s1, s2 = np.sqrt(1 - u1), np.sqrt(u1)
    t1, t2 = 2 * np.pi * u2, 2 * np.pi * u3
    w, x, y, z = s1 * np.sin(t1), s1 * np.cos(t1), s2 * np.sin(t2), s2 * np.cos(t2)
    R = np.empty((n, 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z)
    R[:, 0, 1] = 2 * (x * y - z * w)
    R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w)
    R[:, 1, 1] = 1 - 2 * (x * x + z * z)
    R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w)
    R[:, 2, 1] = 2 * (y * z + x * w)
    R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def ring_lists(mol):
    try:
        Chem.FastFindRings(mol)
    except Exception:
        pass
    try:
        return [list(r) for r in mol.GetRingInfo().AtomRings()]
    except Exception:
        return []


def load_geometry(path):
    sup = Chem.SDMolSupplier(path, removeHs=False, sanitize=False)
    out = {}
    counts = Counter()
    unnamed = 0
    total = 0
    for m in sup:
        if m is None:
            continue
        total += 1
        name = m.GetProp("_Name") if m.HasProp("_Name") else ""
        if not name:
            unnamed += 1
            continue
        counts[name] += 1
        conf = m.GetConformer()
        heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() != "H"]
        if not heavy:
            continue
        pos = np.array([list(conf.GetAtomPosition(i)) for i in heavy])
        remap = {old: new for new, old in enumerate(heavy)}
        rings = [[remap[i] for i in r if i in remap] for r in ring_lists(m)]
        rings = [r for r in rings if r]
        out[name] = (pos - pos.mean(axis=0), rings)
    multi = sum(1 for c in counts.values() if c > 1)
    print("geometry %s: %d records, %d unnamed, %d distinct names, %d names with more than one "
          "record (the last record of each name is used)" % (path, total, unnamed, len(out), multi))
    return out


def read_pose_file(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def ring_gate(mol):
    rings = ring_lists(mol)
    if not rings:
        return None
    conf = mol.GetConformer()
    best = None
    for r in rings:
        pts = np.array([list(conf.GetAtomPosition(i)) for i in r])
        d = float(np.linalg.norm(pts.mean(axis=0) - GATE_REF))
        if best is None or d < best:
            best = d
    return best


def pose_dir(root):
    for sub in ("poses", "ligands"):
        d = os.path.join(root, "amiE", sub)
        if os.path.isdir(d):
            return d
    return None


def observed_from_poses(pattern, seeds):
    per = {}
    heavy = {}
    print("pose roots (read before any filtering):")
    for s in seeds:
        root = pattern.format(seed=s)
        csv_path = os.path.join(root, "amiE", "results.csv")
        names = {}
        n_rows = 0
        if os.path.exists(csv_path):
            for r in csv.DictReader(open(csv_path)):
                n_rows += 1
                names[r["id"]] = r["name"]
        d = pose_dir(root)
        files = []
        if d:
            files = sorted(glob.glob(os.path.join(d, "*.sdf.gz"))) or sorted(glob.glob(os.path.join(d, "*.sdf")))
        print("  %-34s results.csv rows %5d  pose dir %-5s  pose files %5d" %
              (root, n_rows, "yes" if d else "no", len(files)))
        for f in files:
            base = re.sub(r"\.sdf(\.gz)?$", "", os.path.basename(f))
            name = names.get(base) or re.sub(r"^\d+_", "", base, count=1)
            mols = read_pose_file(f)
            if not mols:
                continue
            ds = [ring_gate(m) for m in mols]
            rec = per.setdefault(name, {"top": [], "best": [], "files": 0})
            rec["files"] += 1
            heavy[name] = sum(1 for a in mols[0].GetAtoms() if a.GetSymbol() != "H")
            if any(x is not None for x in ds):
                if ds[0] is not None:
                    rec["top"].append(ds[0])
                rec["best"].append(min(x for x in ds if x is not None))
    return per, heavy


def observed_from_csv(path):
    out = {}
    for r in csv.DictReader(open(path)):
        v = (r.get("all_best") or r.get("obs_best") or "").strip()
        if not v:
            continue
        rec = {"top": [], "best": [float(v)], "files": 0,
               "top_mean": r.get("top_mean", ""), "all_mean": r.get("all_mean", "")}
        out[r["ligand"]] = rec
    print("observed gate read from %s: %d ligands with a value" % (path, len(out)))
    return out


def null_replicates(name, pts, rings, tree, znpos, lo, hi, args):
    need = args.draws * args.replicates
    rng = np.random.default_rng([args.seed, zlib.crc32(name.encode("utf-8"))])
    acc = []
    have = 0
    tried = 0
    rounds = 0
    while have < need and rounds < 40:
        rounds += 1
        n = int((need - have) * 2.5) + 1000
        R = rand_rotations(n, rng)
        t = rng.uniform(lo, hi, size=(n, 3))
        coords = np.einsum("nij,aj->nai", R, pts) + t[:, None, :]
        d, _ = tree.query(coords.reshape(-1, 3), k=1)
        ok = d.reshape(n, -1).min(axis=1) >= args.clash
        if znpos is not None and args.zn_clash > 0:
            zmin = np.linalg.norm(coords - znpos, axis=2).min(axis=1)
            ok &= zmin >= args.zn_clash
        tried += n
        keep = coords[np.where(ok)[0][: need - have]]
        if len(keep):
            acc.append(keep)
            have += len(keep)
    if have < need:
        return None, have / float(max(tried, 1))
    arr = np.concatenate(acc)[:need]
    best = np.full(need, np.inf)
    for r in rings:
        c = arr[:, r, :].mean(axis=1)
        best = np.minimum(best, np.linalg.norm(c - GATE_REF, axis=1))
    reps = best.reshape(args.replicates, args.draws).min(axis=1)
    return reps, need / float(max(tried, 1))


def build_tree(receptor_path, drop_metals):
    rec = read_receptor(receptor_path, drop_metals)
    return cKDTree(rec), read_zn(receptor_path)


def mean(v):
    return sum(v) / float(len(v)) if v else None


def run(args):
    seeds = args.seeds
    pattern = args.pose_root
    found = run_info(pattern, seeds) if pattern else []
    receptor, cen, size = args.receptor, None, None
    if found:
        rec_ri, cen, size = settings_from_run_info(found)
        receptor = receptor or rec_ri
    if args.box:
        cen, size = read_box_file(args.box)
    if receptor is None or cen is None:
        sys.exit("need run_info under --pose-root, or --receptor and --box")
    lo, hi = cen - size / 2.0, cen + size / 2.0
    print("series %s" % args.name)
    print("receptor %s" % receptor)
    print("box centre %s size %s" % (np.round(cen, 3), np.round(size, 1)))
    print("gate reference: refs.GATE_RING %s (3D2Y transfer, ring atoms %s)" %
          (np.round(GATE_REF, 3), ",".join(refs.RING_ATOMS)))
    print("null: %d draws x %d replicates, protein clash %.2f A, zinc clash %.2f A, "
          "metals %s the KD-tree, seed %d" %
          (args.draws, args.replicates, args.clash, args.zn_clash,
           "kept in" if args.keep_metals else "dropped from", args.seed))

    obs, heavy_obs = {}, {}
    if args.observed_csv:
        obs = observed_from_csv(args.observed_csv)
        source = "observed_csv"
    elif pattern:
        obs, heavy_obs = observed_from_poses(pattern, seeds)
        source = "poses"
    else:
        source = "none"
    print("observed gate: %d ligands from %s" % (len(obs), source))

    geom = load_geometry(args.geometry) if args.geometry else {}
    names = sorted(set(geom) | set(obs))
    print("ligands: %d with geometry, %d with an observed gate, %d in either" %
          (len(geom), len(obs), len(names)))
    print("geometry but no observed gate: %d" % len(set(geom) - set(obs)))
    print("observed gate but no geometry: %d" % len(set(obs) - set(geom)))
    if args.limit:
        names = names[: args.limit]
        print("limited to the first %d names" % len(names))

    tree, znpos = build_tree(receptor, not args.keep_metals)
    if znpos is None:
        print("no zinc found in %s, no zinc clash applied" % receptor)

    rows = []
    n_noring = 0
    n_short = 0
    for i, name in enumerate(names, 1):
        row = {"series": args.name, "ligand": name, "source": source}
        g = geom.get(name)
        o = obs.get(name)
        row["n_heavy"] = len(g[0]) if g else heavy_obs.get(name, "")
        row["n_rings"] = len(g[1]) if g else ""
        row["seeds_found"] = len(o["best"]) if o and o["files"] else ""
        row["pose_files"] = o["files"] if o else 0
        all_best = None
        if o and o["best"]:
            all_best = min(o["best"])
            row["all_best"] = "%.3f" % all_best
            row["all_mean"] = ("%.3f" % mean(o["best"])) if o["files"] else o.get("all_mean", "")
            row["top_mean"] = ("%.3f" % mean(o["top"])) if o["top"] else o.get("top_mean", "")
        if g is None or not g[1]:
            if g is not None:
                n_noring += 1
            rows.append(row)
            continue
        reps, acc = null_replicates(name, g[0], g[1], tree, znpos, lo, hi, args)
        row["null_accept"] = "%.3f" % acc
        if reps is None:
            n_short += 1
            print("  %-40s insufficient non-clashing placements" % name[:40])
            rows.append(row)
            continue
        row["null_median"] = "%.3f" % float(np.median(reps))
        row["null_p05"] = "%.3f" % float(np.percentile(reps, 5))
        row["null_min"] = "%.3f" % float(reps.min())
        if all_best is not None:
            row["p_value"] = "%.4f" % float((reps <= all_best).mean())
        rows.append(row)
        if i % 100 == 0:
            print("  %d / %d" % (i, len(names)))

    d = os.path.dirname(args.out)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=FIELDS, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    scored = [r for r in rows if r.get("all_best")]
    nulled = [r for r in rows if r.get("null_median")]
    print()
    print("rows written %d, ring-less in geometry %d, null failed %d, with a null %d, "
          "with an observed gate %d" % (len(rows), n_noring, n_short, len(nulled), len(scored)))
    near = [r for r in scored if float(r["all_best"]) <= args.gate]
    print("observed raw gate <= %.2f A: %d" % (args.gate, len(near)))
    for r in sorted(scored, key=lambda r: float(r["all_best"]))[:8]:
        print("  %-40s HA %-3s raw %s  null median %s  p %s" %
              (r["ligand"][:40], r.get("n_heavy", ""), r["all_best"],
               r.get("null_median", "-"), r.get("p_value", "-")))
    print("wrote %s" % args.out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--pose-root", default="")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--geometry", default="")
    ap.add_argument("--observed-csv", default="")
    ap.add_argument("--receptor", default="")
    ap.add_argument("--box", default="")
    ap.add_argument("--draws", type=int, default=45)
    ap.add_argument("--replicates", type=int, default=400)
    ap.add_argument("--clash", type=float, default=2.2)
    ap.add_argument("--zn-clash", type=float, default=1.9)
    ap.add_argument("--keep-metals", action="store_true")
    ap.add_argument("--gate", type=float, default=2.5)
    ap.add_argument("--seed", type=int, default=20261102)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    args.receptor = args.receptor or None
    run(args)


if __name__ == "__main__":
    main()
