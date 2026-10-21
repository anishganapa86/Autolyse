import argparse
import collections
import csv
import os
import random


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--ligands", default="library/ligands_3d.sdf")
    ap.add_argument("--out", default="library/screen_subset_3d.sdf")
    ap.add_argument("--n-controls", type=int, default=300)
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()

    strong = set()
    for r in csv.DictReader(open(args.census)):
        if r.get("n_strong") not in ("", "0", None):
            strong.add(r["compound"].strip().upper())

    by_compound = collections.defaultdict(list)
    for r in csv.DictReader(open(args.map)):
        by_compound[r["compound"].strip().upper()].append(r["title"])

    chel = sorted(c for c in by_compound if c in strong)
    rest = sorted(c for c in by_compound if c not in strong)
    rng = random.Random(args.seed)
    picked = rng.sample(rest, min(args.n_controls, len(rest)))

    keep = set()
    for c in chel + picked:
        keep.update(by_compound[c])

    text = open(args.ligands).read()
    blocks = text.split("$$$$")
    written = 0
    seen = set()
    with open(args.out, "w") as h:
        for block in blocks:
            if not block.strip():
                continue
            body = block[2:] if block.startswith("\r\n") else (
                block[1:] if block.startswith("\n") else block)
            title = body.split("\n", 1)[0].strip()
            if title in keep:
                seen.add(title)
                h.write(body.rstrip() + "\n$$$$\n")
                written += 1

    print("chelator compounds: %d" % len(chel))
    print("control compounds:  %d" % len(picked))
    print("variants requested: %d" % len(keep))
    print("variants written:   %d" % written)
    missing = len(keep) - len(seen)
    if missing:
        print("variants not found in %s: %d" % (args.ligands, missing))
    print("wrote %s" % args.out)
    print()
    print("estimated runtime at 5 s/ligand: %.1f h per seed, %.1f h for 5 seeds" %
          (written * 5 / 3600.0, written * 5 * 5 / 3600.0))


main()
