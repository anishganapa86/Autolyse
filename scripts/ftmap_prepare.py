import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter

import numpy as np


def element(line):
    e = line[76:78].strip().upper()
    if e:
        return e
    name = line[12:16].strip()
    return name[:1].upper() if name else ""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def git_head():
    try:
        out = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=10)
        return out.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def xyz(line):
    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])


def read_structure(path, chain, keep_altlocs):
    kept = []
    zincs = []
    removed = Counter()
    for line in open(path):
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        ch = line[21]
        resn = line[17:20].strip()
        if rec == "HETATM":
            if ch == chain and resn == "ZN":
                zincs.append(line.rstrip("\n"))
            else:
                removed["HETATM %s chain %s" % (resn, ch)] += 1
            continue
        if ch != chain:
            removed["ATOM other chain %s" % ch] += 1
            continue
        if element(line) == "H":
            removed["hydrogen"] += 1
            continue
        alt = line[16]
        if alt not in keep_altlocs:
            removed["altloc %s" % alt] += 1
            continue
        kept.append(line[:16] + " " + line[17:].rstrip("\n"))
    return kept, zincs, removed


def zinc_row(line):
    return {
        "serial": int(line[6:11]),
        "resseq": int(line[22:26]),
        "occupancy": float(line[54:60]),
        "xyz": [round(float(v), 3) for v in xyz(line)],
    }


def write_pdb(path, atoms, zinc_line):
    with open(path, "w") as f:
        for a in atoms:
            f.write(a + "\n")
        f.write("TER\n")
        if zinc_line:
            f.write(zinc_line + "\n")
        f.write("END\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rec", default="structures/rec_9dgx_nowat_h.pdb")
    ap.add_argument("--lat", default="structures/3LAT.pdb")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--outdir", default="results/ftmap/upload")
    args = ap.parse_args()

    for p in (args.rec, args.lat):
        if not os.path.exists(p):
            sys.exit("missing " + p)
    os.makedirs(args.outdir, exist_ok=True)

    record = {
        "script": os.path.basename(__file__),
        "argv": sys.argv[1:],
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_head": git_head(),
        "outputs": {},
    }

    sources = [
        ("rec_9dgx", args.rec, {" "}, None),
        ("3LAT_A", args.lat, {" ", "A"}, 1.0),
    ]
    zinc_xyz = {}
    for tag, path, alts, zocc in sources:
        atoms, zincs, removed = read_structure(path, args.chain, alts)
        if not atoms:
            sys.exit("no protein atoms read from %s chain %s" % (path, args.chain))
        rows = [zinc_row(z) for z in zincs]
        print("%s: %d protein heavy atoms kept from %s chain %s" % (tag, len(atoms), path, args.chain))
        print("  zinc records in chain %s: %d" % (args.chain, len(rows)))
        for r in rows:
            print("    serial %d resseq %d occupancy %.2f xyz %s" % (r["serial"], r["resseq"], r["occupancy"], r["xyz"]))
        print("  removed:")
        for k, n in sorted(removed.items()):
            print("    %-28s %d" % (k, n))

        if zocc is None:
            pick = zincs
        else:
            pick = [z for z, r in zip(zincs, rows) if abs(r["occupancy"] - zocc) < 1e-6]
        if len(pick) != 1:
            sys.exit("%s: expected exactly one zinc to keep, found %d" % (tag, len(pick)))
        zrow = zinc_row(pick[0])
        zinc_xyz[tag] = np.array(zrow["xyz"])

        plain = os.path.join(args.outdir, "%s_protein.pdb" % tag)
        withzn = os.path.join(args.outdir, "%s_protein_zn.pdb" % tag)
        write_pdb(plain, atoms, None)
        write_pdb(withzn, atoms, pick[0])
        for out, has_zn in ((plain, False), (withzn, True)):
            n_atom = sum(1 for l in open(out) if l.startswith("ATOM"))
            n_het = sum(1 for l in open(out) if l.startswith("HETATM"))
            record["outputs"][os.path.basename(out)] = {
                "source": path,
                "chain": args.chain,
                "altlocs_kept": sorted(alts),
                "atom_records": n_atom,
                "hetatm_records": n_het,
                "zinc_kept": zrow if has_zn else None,
                "zinc_records_in_source_chain": rows,
                "removed": dict(removed),
                "sha256": sha256(out),
            }
            print("  wrote %s  (%d ATOM, %d HETATM)" % (out, n_atom, n_het))

    gap = float(np.linalg.norm(zinc_xyz["rec_9dgx"] - zinc_xyz["3LAT_A"]))
    record["catalytic_zinc_separation_between_structures_A"] = round(gap, 3)
    print("catalytic zinc, rec_9dgx against 3LAT chain A: %.3f A apart" % gap)

    jpath = os.path.join(args.outdir, "PREPARATION.json")
    with open(jpath, "w") as f:
        json.dump(record, f, indent=2)
    print("wrote %s" % jpath)


if __name__ == "__main__":
    main()
