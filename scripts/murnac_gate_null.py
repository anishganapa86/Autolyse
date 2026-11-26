import argparse
import csv
import os

import numpy as np
from rdkit import Chem, RDLogger
from scipy.spatial import cKDTree

RDLogger.DisableLog("rdApp.*")

RECEPTOR = "structures/rec_primary_nowat_h.pdb"
BOX = "configs/amiE_primary_box.txt"
SUBSTRATE = "results/substrate_on_amiE.pdb"
DESIGNS = "MUST_PASS_--designs"
RING_ATOMS = {"C1", "C2", "C3", "C4", "C5", "O5"}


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


METALS = ("ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD")
ZN_CLASH = 1.9


def read_receptor(path, drop_metals=True):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resn = line[17:20].strip()
        if resn in ("HOH", "WAT", "DOD"):
            continue
        e = element_of(line)
        if e == "H":
            continue
        if drop_metals and (e in METALS or resn in METALS):
            continue
        try:
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
    return np.array(out)


def read_zn(path):
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if element_of(line) == "ZN" or line[12:16].strip().upper() == "ZN":
            return np.array([float(line[30:38]), float(line[38:46]),
                             float(line[46:54])])
    return None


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


def load_designs(path):
    sup = Chem.SDMolSupplier(path, removeHs=False, sanitize=False)
    out = {}
    for m in sup:
        if m is None:
            continue
        try:
            Chem.FastFindRings(m)
        except Exception:
            pass
        name = m.GetProp("_Name") if m.HasProp("_Name") else None
        if not name:
            continue
        conf = m.GetConformer()
        heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() != "H"]
        if not heavy:
            continue
        pos = np.array([list(conf.GetAtomPosition(i)) for i in heavy])
        remap = {old: new for new, old in enumerate(heavy)}
        try:
            rings = [[remap[i] for i in r if i in remap] for r in m.GetRingInfo().AtomRings()]
        except Exception:
            rings = []
        rings = [r for r in rings if r]
        out[name] = (pos - pos.mean(axis=0), rings)
    return out


def observed_table(path):
    if not path or not os.path.exists(path):
        return {}
    out = {}
    for r in csv.DictReader(open(path)):
        v = r.get("all_best", "").strip()
        if not v:
            continue
        try:
            out[r["ligand"]] = float(v)
        except ValueError:
            continue
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=45)
    ap.add_argument("--replicates", type=int, default=400)
    ap.add_argument("--clash", type=float, default=2.2)
    ap.add_argument("--zn-clash", type=float, default=ZN_CLASH)
    ap.add_argument("--gate", type=float, default=2.5)
    ap.add_argument("--seed", type=int, default=20261102)
    ap.add_argument("--designs", default=DESIGNS)
    ap.add_argument("--observed", default="results/murnac_gate_r2prot.csv")
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    ref = murnac_ring_centroid()
    if ref is None:
        print("could not read MurNAc ring centroid")
        return
    rec = read_receptor(RECEPTOR)
    tree = cKDTree(rec)
    znpos = read_zn(RECEPTOR)
    cen, size = read_box(BOX)
    lo, hi = cen - size / 2.0, cen + size / 2.0
    designs = load_designs(args.designs)
    obs = observed_table(args.observed)
    rng = np.random.default_rng(args.seed)

    print("random-placement null for the MurNAc gate")
    print("box %s, receptor %s" % (BOX, RECEPTOR))
    print("%d accepted placements per replicate (matches 9 poses x 5 seeds), %d replicates"
          % (args.draws, args.replicates))
    print("clash cutoff %.1f A (protein heavy atoms), metal clash cutoff %.2f A, gate %.2f A"
          % (args.clash, args.zn_clash, args.gate))
    print("designs %s" % args.designs)
    hit = len(set(obs) & set(designs))
    print("observed names matching designs: %d of %d observed, %d designs"
          % (hit, len(obs), len(designs)))
    if obs and hit < len(obs) / 2:
        print("WARNING: fewer than half the observed ligands are in the designs file")
    print()
    print("%-40s %9s %9s %9s %9s %8s"
          % ("ligand", "obs_best", "null_med", "null_p05", "null_min", "p"))

    rows = []
    need = args.draws * args.replicates
    for name in sorted(designs):
        pts, rings = designs[name]
        if not rings:
            continue
        acc = []
        tries = 0
        while len(acc) < need and tries < 40:
            tries += 1
            n = int((need - len(acc)) * 2.5) + 1000
            R = rand_rotations(n, rng)
            t = rng.uniform(lo, hi, size=(n, 3))
            coords = np.einsum("nij,aj->nai", R, pts) + t[:, None, :]
            flat = coords.reshape(-1, 3)
            d, _ = tree.query(flat, k=1)
            mind = d.reshape(n, -1).min(axis=1)
            if znpos is None:
                ok = np.where(mind >= args.clash)[0]
            else:
                zmin = np.linalg.norm(coords - znpos, axis=2).min(axis=1)
                ok = np.where((mind >= args.clash) & (zmin >= args.zn_clash))[0]
            if len(ok) == 0:
                continue
            for i in ok:
                acc.append(coords[i])
                if len(acc) >= need:
                    break
        if len(acc) < need:
            print("%-40s insufficient non-clashing placements (%d/%d)"
                  % (name[:40], len(acc), need))
            continue
        arr = np.array(acc[:need])
        best_per_draw = np.full(need, np.inf)
        for r in rings:
            c = arr[:, r, :].mean(axis=1)
            dd = np.linalg.norm(c - ref, axis=1)
            best_per_draw = np.minimum(best_per_draw, dd)
        reps = best_per_draw.reshape(args.replicates, args.draws).min(axis=1)
        o = obs.get(name, float("nan"))
        p = float((reps <= o).mean()) if o == o else float("nan")
        print("%-40s %9s %9.2f %9.2f %9.2f %8s"
              % (name[:40], ("%.2f" % o) if o == o else "-",
                 float(np.median(reps)), float(np.percentile(reps, 5)),
                 float(reps.min()),
                 ("%.3f" % p) if p == p else "-"))
        rows.append((name, o, float(np.median(reps)), float(np.percentile(reps, 5)),
                     float(reps.min()), p))

    scored = [r for r in rows if r[5] == r[5]]
    if scored:
        sig = [r for r in scored if r[5] < 0.05]
        reach = [r for r in scored if r[1] <= args.gate]
        print()
        print("molecules with an observed gate <= %.2f A: %d" % (args.gate, len(reach)))
        print("molecules beating the null at p < 0.05: %d of %d" % (len(sig), len(scored)))
        both = [r for r in reach if r[5] < 0.05]
        print("both (reached the subsite AND beat chance): %d" % len(both))
        for r in sorted(both, key=lambda x: x[1]):
            print("  %-40s obs %.2f  p %.3f" % (r[0][:40], r[1], r[5]))
        if reach and not both:
            print()
            print("every molecule that reached the gate is explained by chance at this draw count")

    if args.out:
        with open(args.out, "w") as h:
            h.write("ligand,obs_best,null_median,null_p05,null_min,p_value\n")
            for r in rows:
                h.write("%s,%s,%.3f,%.3f,%.3f,%s\n"
                        % (r[0], ("%.3f" % r[1]) if r[1] == r[1] else "",
                           r[2], r[3], r[4], ("%.4f" % r[5]) if r[5] == r[5] else ""))
        print()
        print("wrote %s" % args.out)


main()
