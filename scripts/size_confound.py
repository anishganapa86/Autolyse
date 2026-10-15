import argparse
import csv
import math
import os
import re

MAP = "library/ligand_map.csv"
LIB = "library/library_all.csv"
TARGETS = [("AmiE (3LAT)", "results/zn_distances.csv"),
           ("AmiB (8C0J)", "results/zn_distances_amiB.csv")]
PROPS = ["mw", "logp", "rotatable_bonds", "hbd", "hba"]


def heavy_atoms(smiles):
    n = 0
    i = 0
    while i < len(smiles):
        ch = smiles[i]
        if ch == "[":
            j = smiles.find("]", i)
            if j < 0:
                break
            n += 1
            i = j + 1
            continue
        if ch.isalpha():
            two = smiles[i:i + 2]
            if two in ("Cl", "Br", "Si", "Se", "As"):
                i += 2
            else:
                i += 1
            if ch.upper() != "H":
                n += 1
            continue
        i += 1
    return n


def to_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def ranks(vals):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    out = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def spearman(xs, ys):
    n = len(xs)
    if n < 3:
        return None, None
    rx, ry = ranks(xs), ranks(ys)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0 or dy == 0:
        return None, None
    rho = num / (dx * dy)
    if abs(rho) >= 1.0:
        return rho, 0.0
    t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    z = abs(t) / math.sqrt(2.0)
    p = math.erfc(z)
    return rho, p


def load_tables():
    titles = {}
    for r in csv.DictReader(open(MAP)):
        titles[r["title"].strip()] = {"compound": r["compound"].strip(),
                                      "smiles": r.get("smiles", "").strip()}
    lib = {}
    for r in csv.DictReader(open(LIB)):
        rec = {}
        for p in PROPS:
            rec[p] = to_float(r.get(p))
        rec["smiles"] = r.get("smiles", "").strip()
        lib[r["compound"].strip()] = rec
    return titles, lib


def title_of(pose_id):
    s = pose_id.strip()
    m = re.match(r"^\d+_(.+)$", s)
    return m.group(1) if m else s


def per_compound(path, titles):
    rows = list(csv.DictReader(open(path)))
    if not rows:
        raise SystemExit(path + " is empty")
    fields = list(rows[0].keys())
    dcol = next((c for c in ("dist", "zn_dist", "min_dist", "distance") if c in fields), None)
    if dcol is None:
        raise SystemExit("%s has no distance column: %s" % (path, ", ".join(fields)))
    key = "pose_id" if "pose_id" in fields else None
    if key is None:
        raise SystemExit("%s has no pose_id column: %s" % (path, ", ".join(fields)))
    best = {}
    miss = 0
    for r in rows:
        t = title_of(r[key])
        info = titles.get(t)
        if info is None:
            miss += 1
            continue
        d = to_float(r[dcol])
        if d is None:
            continue
        c = info["compound"]
        if c not in best or d < best[c][0]:
            best[c] = (d, t, info["smiles"])
    return best, miss, len(rows)


def quartiles(pairs, nbins=4):
    pairs = sorted(pairs, key=lambda t: t[0])
    n = len(pairs)
    out = []
    for b in range(nbins):
        lo = b * n // nbins
        hi = (b + 1) * n // nbins
        chunk = pairs[lo:hi]
        if not chunk:
            continue
        ds = sorted(p[1] for p in chunk)
        out.append({"n": len(chunk), "size_lo": chunk[0][0], "size_hi": chunk[-1][0],
                    "med": ds[len(ds) // 2],
                    "within25": sum(1 for d in ds if d <= 2.5)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metric", default="mw", choices=PROPS + ["heavy"])
    ap.add_argument("--cutoff", type=float, default=2.5)
    args = ap.parse_args()

    for p in (MAP, LIB):
        if not os.path.exists(p):
            raise SystemExit("missing " + p)
    titles, lib = load_tables()
    print("ligand_map: %d titles   library_all: %d compounds" % (len(titles), len(lib)))
    print("size metric: %s" % args.metric)
    print()

    for label, path in TARGETS:
        if not os.path.exists(path):
            print("%s: missing %s, skipped" % (label, path))
            print()
            continue
        best, miss, nrows = per_compound(path, titles)
        print("%s  -  %d compounds from %d rows%s"
              % (label, len(best), nrows,
                 ", %d rows had no ligand_map entry" % miss if miss else ""))

        pairs = []
        nosize = 0
        for comp, (d, t, smi) in best.items():
            if args.metric == "heavy":
                src = smi or lib.get(comp, {}).get("smiles", "")
                size = heavy_atoms(src) if src else None
            else:
                size = lib.get(comp, {}).get(args.metric)
            if size is None:
                nosize += 1
                continue
            pairs.append((size, d))
        if nosize:
            print("  %d compounds had no %s value" % (nosize, args.metric))
        if len(pairs) < 3:
            print("  too few compounds with both values")
            print()
            continue

        rho, p = spearman([a for a, _ in pairs], [b for _, b in pairs])
        print("  Spearman %s vs closest approach: rho %+.3f%s   n=%d"
              % (args.metric, rho,
                 "  p %.2g" % p if p is not None else "", len(pairs)))
        print("  positive rho means bigger molecules sit further from the zinc")
        print()
        print("  %-22s %6s %10s %14s" % ("size quartile", "n", "median A", "within %.1f A" % args.cutoff))
        for q in quartiles(pairs):
            print("  %-22s %6d %10.2f %9d (%4.1f%%)"
                  % ("%.0f - %.0f" % (q["size_lo"], q["size_hi"]), q["n"], q["med"],
                     q["within25"], 100.0 * q["within25"] / q["n"]))
        print()

        hits = [(s, d) for s, d in pairs if d <= args.cutoff]
        rest = [(s, d) for s, d in pairs if d > args.cutoff]
        if hits and rest:
            hs = sorted(s for s, _ in hits)
            rs = sorted(s for s, _ in rest)
            print("  %s of compounds within %.1f A: median %.1f (n=%d)"
                  % (args.metric, args.cutoff, hs[len(hs) // 2], len(hs)))
            print("  %s of the rest:                 median %.1f (n=%d)"
                  % (args.metric, rs[len(rs) // 2], len(rs)))
            shift = hs[len(hs) // 2] - rs[len(rs) // 2]
            print("  shift %+.1f" % shift)
            if abs(shift) > 0.1 * max(1.0, rs[len(rs) // 2]):
                print("  the near-zinc set is size-skewed, so the hit list is partly a size list")
            else:
                print("  no appreciable size skew in the near-zinc set")
        print()


if __name__ == "__main__":
    main()
