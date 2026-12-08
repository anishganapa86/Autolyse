import argparse
import collections
import hashlib
import json
import os
import shutil
import sys

import numpy as np

SRC_9DGX = "structures/rec_9dgx_nowat_h.pdb"
SRC_3LAT = "structures/3LAT.pdb"
OUT_DIR = "results/ftmap/upload"
CAT_ZN_3LAT = "ZN A 215"
SECOND_ZN_3LAT = "ZN A 216"


def atoms_of(path):
    rows = []
    for ln, line in enumerate(open(path)):
        if line.startswith(("ATOM", "HETATM")):
            rows.append((ln, line.rstrip("\n")))
    return rows


def element(line):
    e = line[76:78].strip().upper()
    if e:
        return e
    nm = line[12:16].strip()
    for ch in nm:
        if ch.isalpha():
            return ch.upper()
    return ""


def xyz(line):
    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def inventory(path, label):
    rows = atoms_of(path)
    c = collections.Counter()
    for _, l in rows:
        c[(l[:6].strip(), l[21], l[17:20].strip())] += 1
    print("")
    print("%s: %s" % (label, path))
    print("  ATOM/HETATM lines found before any filtering: %d" % len(rows))
    for (rec, ch, rn), n in sorted(c.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
        if rec == "HETATM" or rn in ("HOH",):
            print("    %-6s chain %s %-4s %5d" % (rec, ch or "-", rn, n))
    prot = collections.Counter(l[21] for _, l in rows if l.startswith("ATOM"))
    for ch, n in sorted(prot.items()):
        print("    ATOM   chain %s protein atoms %5d" % (ch or "-", n))
    nh = sum(1 for _, l in rows if element(l) == "H")
    print("  hydrogens: %d" % nh)
    return rows


def write_pdb(path, lines):
    with open(path, "w") as fh:
        for l in lines:
            fh.write(l + "\n")
        fh.write("TER\nEND\n")


def prep_9dgx(out):
    rows = inventory(SRC_9DGX, "9DGX receptor")
    asis = os.path.join(out, "9dgx_as_is.pdb")
    shutil.copyfile(SRC_9DGX, asis)
    keep, dropped_h, dropped_het = [], 0, collections.Counter()
    for _, l in rows:
        if l.startswith("HETATM"):
            dropped_het[l[17:20].strip()] += 1
            continue
        if element(l) == "H":
            dropped_h += 1
            continue
        keep.append(l)
    fb = os.path.join(out, "9dgx_fallback_noH_noZn.pdb")
    write_pdb(fb, keep)
    print("  wrote %s (byte copy, sha256 %s)" % (asis, sha(asis)[:16]))
    print("  wrote %s: kept %d heavy-atom ATOM lines, removed %d hydrogens, HETATM %s"
          % (fb, len(keep), dropped_h, dict(dropped_het)))
    return {
        "as_is": {"path": asis, "sha256": sha(asis), "removed": "nothing"},
        "fallback": {"path": fb, "sha256": sha(fb), "kept_atom_lines": len(keep),
                     "removed_hydrogens": dropped_h, "removed_hetatm": dict(dropped_het)},
    }


def prep_3lat(out):
    rows = inventory(SRC_3LAT, "3LAT")
    zn = {}
    for _, l in rows:
        if l.startswith("HETATM") and l[17:20].strip() == "ZN":
            zn["%s %s %s" % (l[17:20].strip(), l[21], l[22:26].strip())] = (xyz(l), float(l[54:60]))
    print("  zinc atoms found (all chains):")
    for k, (p, occ) in sorted(zn.items()):
        print("    %-10s occ %.2f  %8.3f %8.3f %8.3f" % (k, occ, p[0], p[1], p[2]))
    cat, sec = zn.get(CAT_ZN_3LAT), zn.get(SECOND_ZN_3LAT)
    d_sec = None
    if cat and sec:
        d_sec = float(np.linalg.norm(cat[0] - sec[0]))
        print("  chain A ZN 216 (occ %.2f) to catalytic ZN 215: %.2f A" % (sec[1], d_sec))
    keep = []
    removed = collections.Counter()
    altloc_b = 0
    alt_res = set()
    for _, l in rows:
        if l[21] != "A":
            removed["chain %s %s" % (l[21], l[17:20].strip())] += 1
            continue
        if l.startswith("HETATM"):
            removed["chain A HETATM %s" % l[17:20].strip()] += 1
            continue
        alt = l[16]
        if alt not in (" ", "A"):
            altloc_b += 1
            alt_res.add((l[22:26].strip(), l[17:20].strip()))
            continue
        if alt == "A":
            alt_res.add((l[22:26].strip(), l[17:20].strip()))
            l = l[:16] + " " + l[17:]
        keep.append(l)
    path = os.path.join(out, "3lat_chainA.pdb")
    write_pdb(path, keep)
    chain_other = sum(v for k, v in removed.items() if k.startswith("chain B"))
    print("  wrote %s: kept %d chain A ATOM lines (alternate location A, label blanked)" % (path, len(keep)))
    print("  removed: chain B %d lines; chain A HETATM %s; alternate-location B %d lines over %d residues"
          % (chain_other,
             {k.replace("chain A HETATM ", ""): v for k, v in removed.items() if k.startswith("chain A HETATM")},
             altloc_b, len(alt_res)))
    return {
        "path": path, "sha256": sha(path), "kept_atom_lines": len(keep),
        "removed": dict(removed), "altloc_B_lines_removed": altloc_b,
        "residues_with_altlocs": len(alt_res),
        "chainA_second_zinc_to_catalytic_A": d_sec,
        "chainA_zinc_atoms": {k: {"occupancy": v[1], "xyz": [round(float(x), 3) for x in v[0]]}
                              for k, v in zn.items() if k.startswith("ZN A")},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT_DIR)
    args = ap.parse_args()
    for p in (SRC_9DGX, SRC_3LAT):
        if not os.path.exists(p):
            sys.exit("missing %s; run from the repository root" % p)
    os.makedirs(args.out, exist_ok=True)
    ledger = {"9dgx": prep_9dgx(args.out), "3lat_chainA": prep_3lat(args.out),
              "sources": {SRC_9DGX: sha(SRC_9DGX), SRC_3LAT: sha(SRC_3LAT)}}
    lp = os.path.join(args.out, "ledger.json")
    with open(lp, "w") as fh:
        json.dump(ledger, fh, indent=2, sort_keys=True)
    print("")
    print("wrote %s" % lp)


if __name__ == "__main__":
    main()
