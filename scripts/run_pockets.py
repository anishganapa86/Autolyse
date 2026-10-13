import argparse
import glob
import math
import os
import re
import shutil
import subprocess
import sys

SUBSITE = {
    "amiE": ["63", "72", "75", "76", "83", "88", "105", "106", "107"],
}
CATALYTIC = {
    "amiE": ["60", "165", "179", "119", "177"],
    "amiB": ["200", "215", "269"],
}
KEYS = [
    ("Volume", "volume (A^3)"),
    ("Druggability Score", "druggability"),
    ("Score", "fpocket score"),
    ("Hydrophobicity score", "hydrophobicity"),
    ("Polarity score", "polarity"),
    ("Apolar SASA", "apolar SASA"),
    ("Polar SASA", "polar SASA"),
    ("Total SASA", "total SASA"),
    ("Proportion of polar atoms", "% polar atoms"),
    ("Number of Alpha Spheres", "alpha spheres"),
    ("Mean local hydrophobic density", "hydrophobic density"),
]


def pocket_file(out_dir, n, kind, offset=0):
    path = os.path.join(out_dir, "pockets", "pocket%d_%s" % (n + offset, kind))
    return path if os.path.exists(path) else None


def detect_offset(out_dir, pockets):
    scores = {}
    for offset in (0, -1):
        agree = total = 0
        for n in sorted(pockets):
            expected = pockets[n].get("Number of Alpha Spheres")
            vert = pocket_file(out_dir, n, "vert.pqr", offset)
            if expected is None or vert is None:
                continue
            total += 1
            if len(alpha_centres(vert)) == int(expected):
                agree += 1
        scores[offset] = (agree, total)
    best = max(scores, key=lambda o: scores[o][0])
    agree, total = scores[best]
    if total and agree < total:
        print("  WARNING: alpha sphere counts in %d of %d pocket files disagree with the info file"
              % (total - agree, total))
    if best != 0:
        print("  note: pocket files are offset by %d relative to the info file numbering" % best)
    return best


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return None


def run_fpocket(receptor, force, extra):
    stem = os.path.splitext(receptor)[0]
    out_dir = stem + "_out"
    if os.path.isdir(out_dir):
        if not force:
            print("  reusing existing %s (pass --force to recompute)" % out_dir)
            return out_dir
        shutil.rmtree(out_dir)
    cmd = ["fpocket", "-f", receptor] + extra
    if extra:
        print("  running: %s" % " ".join(cmd))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout[-800:])
        print(proc.stderr[-800:])
        raise SystemExit("fpocket failed on " + receptor)
    if not os.path.isdir(out_dir):
        raise SystemExit("fpocket produced no %s" % out_dir)
    return out_dir


def parse_info(path):
    pockets = {}
    current = None
    for line in open(path):
        head = re.match(r"^Pocket\s+(\d+)\s*:", line.strip())
        if head:
            current = int(head.group(1))
            pockets[current] = {}
            continue
        if current is None or ":" not in line:
            continue
        key, _, value = line.partition(":")
        key = key.strip()
        try:
            pockets[current][key] = float(value.strip())
        except ValueError:
            pass
    return pockets


def alpha_centres(path):
    pts = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            try:
                pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            except ValueError:
                continue
    return pts


def lining_residues(path):
    seen = {}
    for line in open(path):
        if line.startswith("ATOM"):
            resi = line[22:26].strip()
            seen.setdefault(resi, line[17:20].strip())
    return seen


def describe(out_dir, receptor, label, zn, top):
    info_files = glob.glob(os.path.join(out_dir, "*_info.txt"))
    if not info_files:
        raise SystemExit("no info file in " + out_dir)
    pockets = parse_info(info_files[0])
    print("  fpocket found %d pockets" % len(pockets))
    offset = detect_offset(out_dir, pockets)

    cat = CATALYTIC.get(label, [])
    ranked = []
    all_lining = {}
    for n in sorted(pockets):
        vert = pocket_file(out_dir, n, "vert.pqr", offset)
        if vert is None:
            continue
        pts = alpha_centres(vert)
        if not pts or zn is None:
            continue
        atm = pocket_file(out_dir, n, "atm.pdb", offset)
        lining = lining_residues(atm) if atm else {}
        for resi in lining:
            all_lining.setdefault(resi, []).append(n)
        d = min(math.dist(p, zn) for p in pts)
        ranked.append((d, n, vert, lining, len([r for r in cat if r in lining])))
    ranked.sort(key=lambda row: row[0])

    if not ranked:
        print("  could not locate pockets relative to the zinc")
        return None

    holders = [row for row in ranked if row[4] > 0]
    if cat and holders:
        best_count = max(row[4] for row in holders)
        chosen = [row for row in holders if row[4] == best_count][0]
        if len(holders) > 1:
            print("  catalytic residues are split across %d pockets: %s" % (
                len(holders),
                ", ".join("pocket %d (%d of %d, %.1f A)" % (row[1], row[4], len(cat), row[0])
                          for row in holders)))
            print("  WARNING: the catalytic site is fragmented; descriptors for any single pocket")
            print("           describe only part of it and are not comparable across receptors")
    else:
        chosen = ranked[0]
    d, n, vert, residues, n_cat = chosen

    if chosen is not ranked[0]:
        print("  pocket nearest the zinc is pocket %d at %.2f A, but pocket %d holds more catalytic"
              " residues and is used below" % (ranked[0][1], ranked[0][0], n))
    print("  pocket characterised: pocket %d, closest alpha sphere %.2f A from the zinc" % (n, d))
    if d > 6.0:
        print("  WARNING: that is far from the zinc; fpocket may not have detected the catalytic site")
    others = ", ".join("pocket %d at %.1f A" % (row[1], row[0]) for row in ranked[1:4])
    if others:
        print("  next nearest: %s" % others)

    data = pockets.get(n, {})
    print("  descriptors")
    for key, pretty in KEYS:
        if key in data:
            print("    %-22s %10.2f" % (pretty, data[key]))
    if residues:
        ordered = sorted(residues, key=lambda r: int(r))
        print("  lining residues (%d): %s" % (
            len(ordered), ", ".join("%s%s" % (residues[r], r) for r in ordered)))

        cat = CATALYTIC.get(label, [])
        hit_cat = [r for r in cat if r in residues]
        print("  catalytic residues in this pocket: %d of %d%s" % (
            len(hit_cat), len(cat), ("  (" + ", ".join(hit_cat) + ")") if hit_cat else ""))

        sub = SUBSITE.get(label, [])
        if sub:
            hit_sub = [r for r in sub if r in residues]
            print("  claimed hydrophobic subsite residues in this pocket: %d of %d%s" % (
                len(hit_sub), len(sub), ("  (" + ", ".join(hit_sub) + ")") if hit_sub else ""))
            missing = [r for r in sub if r not in residues]
            if missing:
                print("    not in the pocket: %s" % ", ".join(missing))

    watch = CATALYTIC.get(label, []) + SUBSITE.get(label, [])
    if watch and all_lining:
        print("  which pocket does each residue of interest belong to?")
        spread = {}
        for resi in watch:
            where = all_lining.get(resi)
            tag = ", ".join("pocket %d" % p for p in where) if where else "no pocket"
            role = "catalytic" if resi in CATALYTIC.get(label, []) else "subsite"
            print("    %-9s %-10s %s" % (resi, role, tag))
            for p in (where or []):
                spread[p] = spread.get(p, 0) + 1
        if spread:
            print("    these residues are spread over %d pocket(s): %s" % (
                len(spread), ", ".join("pocket %d (%d residues)" % (p, c)
                                       for p, c in sorted(spread.items(), key=lambda kv: -kv[1]))))
    return {"pocket": n, "distance": d, "data": data, "residues": residues,
            "fragmented": bool(cat) and len(holders) > 1}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", action="append", required=True,
                    help="path:label, repeatable (e.g. structures/rec_primary_nowat_h.pdb:amiE)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--min-sphere", type=float, default=0.0,
                    help="fpocket -m, minimum alpha sphere radius (default 3.4)")
    ap.add_argument("--max-sphere", type=float, default=0.0,
                    help="fpocket -M, maximum alpha sphere radius (default 6.2)")
    ap.add_argument("--min-spheres", type=int, default=0,
                    help="fpocket -i, minimum alpha spheres per pocket")
    args = ap.parse_args()

    extra = []
    if args.min_sphere:
        extra += ["-m", str(args.min_sphere)]
    if args.max_sphere:
        extra += ["-M", str(args.max_sphere)]
    if args.min_spheres:
        extra += ["-i", str(args.min_spheres)]
    if extra:
        args.force = True

    if shutil.which("fpocket") is None:
        sys.exit("fpocket not on PATH; conda install -c bioconda fpocket")

    results = {}
    for entry in args.receptor:
        path, _, label = entry.partition(":")
        label = label or os.path.basename(path)
        if not os.path.exists(path):
            print("%s: file not found" % path)
            continue
        print("%s (%s)" % (label, path))
        zn = zinc_xyz(path)
        if zn is None:
            print("  no zinc in this file; pocket will not be located by metal proximity")
        else:
            print("  catalytic zinc at %.2f %.2f %.2f" % zn)
        out_dir = run_fpocket(path, args.force, extra)
        results[label] = describe(out_dir, path, label, zn, args.top)
        print()

    usable = {k: v for k, v in results.items() if v}
    if len(usable) >= 2:
        split = [k for k, v in usable.items() if v.get("fragmented")]
        if split:
            print("WARNING: the catalytic site is fragmented in %s, so the comparison below is"
                  " between objects of different kinds" % ", ".join(split))
        print("comparison of the catalytic pocket across receptors")
        labels = list(usable)
        print("  %-24s %s" % ("descriptor", "".join("%14s" % l for l in labels)))
        for key, pretty in KEYS:
            vals = [usable[l]["data"].get(key) for l in labels]
            if any(v is None for v in vals):
                continue
            print("  %-24s %s" % (pretty, "".join("%14.2f" % v for v in vals)))
        sizes = [len(usable[l]["residues"]) for l in labels]
        print("  %-24s %s" % ("lining residues", "".join("%14d" % s for s in sizes)))


if __name__ == "__main__":
    main()
