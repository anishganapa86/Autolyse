import argparse
import glob
import math
import os

DONOR = ("O", "N", "S")
PATTERNS = {
    "AmiE (3LAT)": ["*amiE*.pdb", "*3LAT*.pdb", "*3lat*.pdb"],
    "AmiB (8C0J)": ["*amiB*.pdb", "*8C0J*.pdb", "*8c0j*.pdb"],
    "HDAC8": ["benchmark/hdac8/receptor_clean.pdb", "benchmark/hdac8/receptor.pdb"],
}
BOXES = {
    "AmiE (3LAT)": "configs/amiE_receptor_chainA_box.txt",
    "AmiB (8C0J)": "configs/amiB_activated_box.txt",
    "HDAC8": "benchmark/hdac8/box.txt",
}


def read_box(path):
    vals = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if "=" not in line:
            continue
        k, v = line.split("=", 1)
        try:
            vals[k.strip()] = float(v.strip())
        except ValueError:
            continue
    need = ["center_x", "center_y", "center_z", "size_x", "size_y", "size_z"]
    if any(k not in vals for k in need):
        raise SystemExit("%s is missing one of %s" % (path, ", ".join(need)))
    return ((vals["center_x"], vals["center_y"], vals["center_z"]),
            (vals["size_x"], vals["size_y"], vals["size_z"]))


def read_atoms(path):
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
            zincs.append({"xyz": xyz, "resi": line[22:26].strip(), "chain": line[21]})
            continue
        if resn in ("HOH", "WAT", "DOD"):
            continue
        heavy.append(xyz)
    return heavy, zincs


def pick_zinc(zincs, heavy, center):
    best = None
    for z in zincs:
        n = sum(1 for a in heavy if math.dist(a, z["xyz"]) <= 2.6)
        d = math.dist(z["xyz"], center)
        key = (-n, d)
        if best is None or key < best[0]:
            best = (key, z, n)
    return best[1], best[2]


def analyse(label, rec, boxpath, step, clear, shells):
    center, size = read_box(boxpath)
    heavy, zincs = read_atoms(rec)
    if not zincs:
        print("%s: no zinc found in %s" % (label, rec))
        return None
    zn, ncon = pick_zinc(zincs, heavy, center)
    off = math.dist(zn["xyz"], center)

    half = [s / 2.0 for s in size]
    near = [a for a in heavy
            if all(abs(a[i] - center[i]) <= half[i] + clear + step for i in range(3))]
    cell = {}
    inv = 1.0 / (clear + step)
    for a in near:
        key = (int(a[0] * inv), int(a[1] * inv), int(a[2] * inv))
        cell.setdefault(key, []).append(a)

    def occupied(p):
        kx, ky, kz = int(p[0] * inv), int(p[1] * inv), int(p[2] * inv)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for a in cell.get((kx + dx, ky + dy, kz + dz), ()):
                        if math.dist(a, p) < clear:
                            return True
        return False

    counts = {s: 0 for s in shells}
    open_total = 0
    grid_total = 0
    n = [int(s / step) + 1 for s in size]
    for i in range(n[0]):
        x = center[0] - half[0] + i * step
        for j in range(n[1]):
            y = center[1] - half[1] + j * step
            for k in range(n[2]):
                z = center[2] - half[2] + k * step
                grid_total += 1
                p = (x, y, z)
                if occupied(p):
                    continue
                open_total += 1
                d = math.dist(p, zn["xyz"])
                for s in shells:
                    if d <= s:
                        counts[s] += 1

    vox = step ** 3
    print("%s" % label)
    print("  receptor %s" % rec)
    print("  box %s, edge %.1f x %.1f x %.1f A" % (os.path.basename(boxpath), size[0], size[1], size[2]))
    print("  %d zinc sites; catalytic pick resi %s chain %s with %d protein donors within 2.6 A"
          % (len(zincs), zn["resi"], zn["chain"] or "-", ncon))
    print("  box centre to that zinc: %.2f A%s"
          % (off, "   <-- NOT centred on the metal" if off > 2.0 else ""))
    print("  open volume in box: %.0f A^3 of %.0f (%.1f%% not clashing at %.1f A)"
          % (open_total * vox, grid_total * vox, 100.0 * open_total / grid_total, clear))
    for s in shells:
        frac = 100.0 * counts[s] / open_total if open_total else float("nan")
        print("    open volume within %.1f A of the zinc: %7.1f A^3  (%.3f%% of open volume)"
              % (s, counts[s] * vox, frac))
    return {"label": label, "offset": off, "open": open_total * vox,
            "shells": {s: (counts[s] * vox, 100.0 * counts[s] / open_total if open_total else 0.0)
                       for s in shells}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", type=float, default=0.6)
    ap.add_argument("--clear", type=float, default=2.7)
    ap.add_argument("--shell", type=float, action="append", default=None)
    ap.add_argument("--pair", action="append", default=[],
                    help="label:receptor.pdb:box.txt, repeatable; overrides auto-discovery")
    args = ap.parse_args()
    shells = args.shell or [2.5, 3.0, 4.0]

    jobs = []
    if args.pair:
        for spec in args.pair:
            parts = spec.split(":")
            if len(parts) != 3:
                raise SystemExit("--pair wants label:receptor:box, got " + spec)
            jobs.append(tuple(parts))
    else:
        for label, pats in PATTERNS.items():
            found = None
            for pat in pats:
                hits = [p for p in glob.glob(pat) + glob.glob(os.path.join("receptors", pat))
                        + glob.glob(os.path.join("structures", pat))
                        + glob.glob(os.path.join("data", pat)) if os.path.isfile(p)]
                if hits:
                    found = sorted(hits, key=len)[0]
                    break
            box = BOXES.get(label)
            if found and box and os.path.exists(box):
                jobs.append((label, found, box))
            else:
                print("%s: could not auto-find %s, pass it with --pair"
                      % (label, "receptor" if not found else "box " + str(box)))
    if not jobs:
        raise SystemExit("nothing to analyse; use --pair label:receptor:box")

    print("grid %.1f A, clearance %.1f A from protein heavy atoms" % (args.step, args.clear))
    print()
    out = []
    for label, rec, box in jobs:
        if not os.path.exists(rec):
            print("%s: missing %s" % (label, rec))
            continue
        r = analyse(label, rec, box, args.step, args.clear, shells)
        print()
        if r:
            out.append(r)

    if len(out) > 1:
        print("accessibility of the zinc, as a share of open volume in an identical box")
        print("  %-14s %10s %12s" % ("", "offset", "within 2.5 A"))
        for r in out:
            print("  %-14s %9.2f A %11.3f%%" % (r["label"], r["offset"], r["shells"][shells[0]][1]))
        print()
        print("if this column tracks the observed proximity rates (AmiE 9.2%, AmiB 38.5%,")
        print("HDAC8 decoys 7.6%), the differences are pocket geometry and the cutoff")
        print("cannot be transferred between receptors.")


if __name__ == "__main__":
    main()
