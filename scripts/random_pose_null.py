import argparse
import csv
import math
import os
import random
import re

DONOR = ("O", "N", "S")
TARGETS = [("AmiE (3LAT)", "structures/amiE_receptor_chainA.pdb",
            "configs/amiE_receptor_chainA_box.txt", "results/zn_distances.csv"),
           ("AmiB (8C0J)", "structures/rec_amiB_clean.pdb",
            "configs/amiB_activated_box.txt", "results/zn_distances_amiB.csv")]
SDF = "library/ligands_3d.sdf"
MAP = "library/ligand_map.csv"


def poisson_ci(k, conf=0.95):
    if k == 0:
        return 0.0, -math.log(1 - conf)
    lo, hi = 0.0, max(10.0, k * 4.0)
    a = (1 - conf) / 2.0

    def cdf(lam, kk):
        term = math.exp(-lam)
        tot = term
        for i in range(1, kk + 1):
            term *= lam / i
            tot += term
        return tot

    x0, x1 = 0.0, float(k) * 2 + 10
    for _ in range(200):
        mid = (x0 + x1) / 2.0
        if cdf(mid, k - 1) > 1 - a:
            x0 = mid
        else:
            x1 = mid
    lo = (x0 + x1) / 2.0
    y0, y1 = 0.0, float(k) * 4 + 20
    for _ in range(200):
        mid = (y0 + y1) / 2.0
        if cdf(mid, k) > a:
            y0 = mid
        else:
            y1 = mid
    hi = (y0 + y1) / 2.0
    return lo, hi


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
    return ((v["center_x"], v["center_y"], v["center_z"]),
            (v["size_x"], v["size_y"], v["size_z"]))


def read_receptor(path):
    heavy = []
    zincs = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        el = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        if el == "H":
            continue
        resn = line[17:20].strip()
        if el == "ZN" or resn == "ZN":
            zincs.append(xyz)
            continue
        if resn in ("HOH", "WAT", "DOD"):
            continue
        heavy.append(xyz)
    return heavy, zincs


def pick_zinc(zincs, center):
    return min(zincs, key=lambda z: math.dist(z, center))


def read_sdf(path, wanted):
    mols = {}
    name = None
    lines = []
    with open(path) as handle:
        block = []
        for line in handle:
            if line.startswith("$$$$"):
                if block:
                    parsed = parse_block(block)
                    if parsed and (wanted is None or parsed[0] in wanted):
                        mols[parsed[0]] = parsed[1]
                block = []
                continue
            block.append(line.rstrip("\n"))
        if block:
            parsed = parse_block(block)
            if parsed and (wanted is None or parsed[0] in wanted):
                mols[parsed[0]] = parsed[1]
    return mols


def parse_block(block):
    if len(block) < 4:
        return None
    title = block[0].strip()
    counts = block[3]
    try:
        natoms = int(counts[0:3])
    except ValueError:
        try:
            natoms = int(counts.split()[0])
        except (ValueError, IndexError):
            return None
    atoms = []
    for line in block[4:4 + natoms]:
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            xyz = (float(parts[0]), float(parts[1]), float(parts[2]))
        except ValueError:
            continue
        el = parts[3].strip().upper()
        if el == "H":
            continue
        atoms.append((el, xyz))
    if not atoms:
        return None
    return title, atoms


def centre(atoms):
    n = float(len(atoms))
    cx = sum(a[1][0] for a in atoms) / n
    cy = sum(a[1][1] for a in atoms) / n
    cz = sum(a[1][2] for a in atoms) / n
    return [(el, (x - cx, y - cy, z - cz)) for el, (x, y, z) in atoms]


def rand_rot(rng):
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    s1, s2 = math.sqrt(1 - u1), math.sqrt(u1)
    t1, t2 = 2 * math.pi * u2, 2 * math.pi * u3
    w, x, y, z = s1 * math.sin(t1), s1 * math.cos(t1), s2 * math.sin(t2), s2 * math.cos(t2)
    return (
        (1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)),
        (2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)),
        (2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)),
    )


class Grid:
    def __init__(self, points, cell):
        self.cell = cell
        self.inv = 1.0 / cell
        self.map = {}
        for p in points:
            k = (int(p[0] * self.inv), int(p[1] * self.inv), int(p[2] * self.inv))
            self.map.setdefault(k, []).append(p)

    def any_within(self, p, r):
        kx, ky, kz = int(p[0] * self.inv), int(p[1] * self.inv), int(p[2] * self.inv)
        span = int(r * self.inv) + 1
        for dx in range(-span, span + 1):
            for dy in range(-span, span + 1):
                for dz in range(-span, span + 1):
                    for q in self.map.get((kx + dx, ky + dy, kz + dz), ()):
                        if math.dist(q, p) < r:
                            return True
        return False


def title_of(pose_id):
    m = re.match(r"^\d+_(.+)$", pose_id.strip())
    return m.group(1) if m else pose_id.strip()


def observed(path, cutoff):
    rows = list(csv.DictReader(open(path)))
    if not rows:
        return {}, None
    dcol = next((c for c in ("dist", "zn_dist", "min_dist", "distance") if c in rows[0]), None)
    best = {}
    for r in rows:
        if "pose_id" not in r:
            continue
        t = title_of(r["pose_id"])
        try:
            d = float(r[dcol])
        except (TypeError, ValueError):
            continue
        if t not in best or d < best[t]:
            best[t] = d
    return best, dcol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", type=int, default=200)
    ap.add_argument("--cutoff", type=float, default=2.5)
    ap.add_argument("--clear", type=float, default=2.7)
    ap.add_argument("--modes", type=int, default=9)
    ap.add_argument("--max-ligands", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20270304)
    ap.add_argument("--tries", type=int, default=40)
    ap.add_argument("--grid", type=float, default=0.8)
    ap.add_argument("--out", default="results/random_pose_null.csv")
    ap.add_argument("--target", action="append", default=[],
                    help="label:receptor.pdb:box.txt[:observed.csv], repeatable; "
                         "overrides the built-in amidase pair")
    ap.add_argument("--sdf", default=SDF)
    args = ap.parse_args()

    targets = TARGETS
    if args.target:
        targets = []
        for spec in args.target:
            parts = spec.split(":")
            if len(parts) == 3:
                parts = parts + [""]
            if len(parts) != 4:
                raise SystemExit("--target wants label:receptor:box[:observed], got " + spec)
            targets.append(tuple(parts))

    if not os.path.exists(args.sdf):
        raise SystemExit("missing " + args.sdf)
    mols = read_sdf(args.sdf, None)
    print("%s: %d molecules with 3D coordinates" % (args.sdf, len(mols)))
    names = sorted(mols)
    if args.max_ligands:
        rng0 = random.Random(args.seed)
        rng0.shuffle(names)
        names = sorted(names[: args.max_ligands])
    print("using %d ligands, %d random placements each, clearance %.1f A"
          % (len(names), args.samples, args.clear))
    print()

    rows = []
    for label, rec, box, obs_path in targets:
        if not os.path.exists(rec) or not os.path.exists(box):
            print("%s: missing receptor or box, skipped" % label)
            print()
            continue
        center, size = read_box(box)
        heavy, zincs = read_receptor(rec)
        if not zincs:
            print("%s: no zinc in %s" % (label, rec))
            continue
        zn = pick_zinc(zincs, center)
        grid = Grid(heavy, max(args.clear, 3.0))
        half = [s / 2.0 for s in size]
        rng = random.Random(args.seed)

        open_pts = []
        near_open = 0
        step = args.grid
        nx = int(size[0] / step) + 1
        ny = int(size[1] / step) + 1
        nz = int(size[2] / step) + 1
        for i in range(nx):
            x = center[0] - half[0] + i * step
            for j in range(ny):
                y = center[1] - half[1] + j * step
                for k in range(nz):
                    z = center[2] - half[2] + k * step
                    q = (x, y, z)
                    if grid.any_within(q, args.clear):
                        continue
                    open_pts.append(q)
                    if math.dist(q, zn) <= args.cutoff:
                        near_open += 1
        if not open_pts:
            print("%s: no open grid point at %.1f A clearance" % (label, args.clear))
            print()
            continue
        f_atom = near_open / float(len(open_pts))
        print("%s" % label)
        print("  open grid points: %d at %.1f A spacing; %d within %.1f A of the zinc"
              % (len(open_pts), step, near_open, args.cutoff))
        print("  analytic null, one donor atom placed uniformly in open space: %.4f%%"
              % (100 * f_atom))
        k_med = sorted(sum(1 for el, _ in centre(mols[n]) if el in DONOR) for n in names)
        k_med = k_med[len(k_med) // 2] if k_med else 0
        p_any = 1.0 - (1.0 - f_atom) ** max(1, k_med * args.modes)
        print("  median donor atoms per ligand: %d; over %d modes that is %.3f%%"
              % (k_med, args.modes, 100 * p_any))

        hit_place = 0
        tot_place = 0
        per_lig_hit = 0
        per_lig = 0
        rejected = 0
        for name in names:
            atoms = centre(mols[name])
            got = 0
            lig_hit = False
            for _ in range(args.samples * args.tries):
                if got >= args.samples:
                    break
                R = rand_rot(rng)
                t = open_pts[rng.randrange(len(open_pts))]
                placed = []
                bad = False
                for el, (x, y, z) in atoms:
                    p = (R[0][0] * x + R[0][1] * y + R[0][2] * z + t[0],
                         R[1][0] * x + R[1][1] * y + R[1][2] * z + t[1],
                         R[2][0] * x + R[2][1] * y + R[2][2] * z + t[2])
                    if any(abs(p[i] - center[i]) > half[i] for i in range(3)):
                        bad = True
                        break
                    if grid.any_within(p, args.clear):
                        bad = True
                        break
                    placed.append((el, p))
                if bad:
                    rejected += 1
                    continue
                got += 1
                tot_place += 1
                dmin = min((math.dist(p, zn) for el, p in placed if el in DONOR),
                           default=None)
                if dmin is not None and dmin <= args.cutoff:
                    hit_place += 1
                    lig_hit = True
            if got:
                per_lig += 1
                if lig_hit:
                    per_lig_hit += 1

        if not tot_place:
            print("  no clash-free rigid placement found; use the analytic null above")
            print()
            rows.append({"target": label, "p_single": "", "p_best_of_modes": "",
                         "modes": args.modes, "observed": "", "enrichment": "",
                         "placements_kept": 0, "placements_rejected": rejected,
                         "ligands": 0, "cutoff": args.cutoff, "clearance": args.clear,
                         "samples_requested": args.samples,
                         "analytic_f_atom": f_atom, "analytic_p_any": p_any,
                         "median_donors": k_med})
            continue

        p_place = hit_place / float(tot_place)
        p_best = 1.0 - (1.0 - p_place) ** args.modes

        obs, _ = (observed(obs_path, args.cutoff)
                  if obs_path and os.path.exists(obs_path) else ({}, None))
        obs_rate = None
        if obs:
            obs_rate = sum(1 for d in obs.values() if d <= args.cutoff) / float(len(obs))

        print("  clash-free placements: %d kept, %d rejected" % (tot_place, rejected))
        klo, khi = poisson_ci(hit_place)
        plo, phi = klo / float(tot_place), khi / float(tot_place)
        blo = 1.0 - (1.0 - plo) ** args.modes
        bhi = 1.0 - (1.0 - phi) ** args.modes
        print("  random single placement reaches %.1f A: %.4f%% (%d of %d)"
              % (args.cutoff, 100 * p_place, hit_place, tot_place))
        print("  best of %d random placements:        %.3f%%  95%% CI %.3f-%.3f%%"
              % (args.modes, 100 * p_best, 100 * blo, 100 * bhi))
        if obs_rate is not None:
            print("  docking, best pose per compound:     %.1f%% (%d of %d)"
                  % (100 * obs_rate, int(round(obs_rate * len(obs))), len(obs)))
            if p_best > 0:
                lo_e = obs_rate / bhi if bhi else float("inf")
                hi_e = obs_rate / blo if blo else float("inf")
                print("  enrichment over random: %.0fx   95%% CI %.0f-%s"
                      % (obs_rate / p_best, lo_e,
                         ("%.0fx" % hi_e) if hi_e != float("inf") else "unbounded"))
                if hit_place < 10:
                    print("  WARNING: only %d random hit%s, so this interval is very wide."
                          % (hit_place, "" if hit_place == 1 else "s"))
                    print("           raise --samples until there are at least 20 before")
                    print("           quoting a point estimate anywhere.")
            else:
                print("  enrichment over random: no random placement reached the cutoff")
        print()
        rows.append({"target": label, "p_single": p_place, "p_best_of_modes": p_best,
                     "modes": args.modes, "observed": obs_rate,
                     "enrichment": (obs_rate / p_best) if (obs_rate and p_best) else "",
                     "placements_kept": tot_place, "placements_rejected": rejected,
                     "ligands": per_lig, "cutoff": args.cutoff, "clearance": args.clear,
                     "samples_requested": args.samples,
                     "analytic_f_atom": f_atom, "analytic_p_any": p_any,
                     "median_donors": k_med, "random_hits": hit_place,
                     "p_best_lo": blo, "p_best_hi": bhi})

    if rows:
        d = os.path.dirname(args.out)
        if d:
            os.makedirs(d, exist_ok=True)
        with open(args.out, "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow(r)
        print("wrote %s" % args.out)
        print()
        print("the null is random rigid placement of the same conformers in the same box,")
        print("keeping only clash-free poses. it is a floor, not a model of docking: a real")
        print("docking run optimises, so beating this null is expected. the number that")
        print("matters is whether the two receptors beat it by similar factors.")


if __name__ == "__main__":
    main()
