import glob
import gzip

import numpy as np
from rdkit import Chem, RDLogger

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs
RDLogger.DisableLog("rdApp.*")

SUB = refs.SUBSTRATE_PDB
REC = refs.REC
RING = set(refs.RING_ATOMS)
CUT = refs.CUT_MODE
SOURCES = {"r6": "results/subsite_r6_s%d/amiE/poses/*.sdf*",
           "r5": "results/subsite_r5_s%d/amiE/poses/*.sdf*",
           "r4": "results/r4prot_s%d/amiE/poses/*.sdf*",
           "lib": "results/subsite_s%d/amiE/poses/*.sdf*",
           "gal": "results/subsite_gal_s%d/amiE/poses/*.sdf*"}
SEEDS = [0, 1, 2, 3, 4]

ref_ring, ref_c8 = [], None
for l in open(SUB):
    if l.startswith("HETATM") and l[17:20].strip() == "MUB":
        nm = l[12:16].strip()
        p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if nm in RING:
            ref_ring.append(p)
        if nm == "C8":
            ref_c8 = p
if len(ref_ring) != 6 or ref_c8 is None:
    raise SystemExit("reference MUB ring (%d/6) or C8 not found" % len(ref_ring))
ref_ring = np.array(ref_ring).mean(axis=0)

zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "ZN":
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
if zn is None:
    raise SystemExit("no ZN in %s" % REC)

print("MUB ring centroid %.2f %.2f %.2f" % tuple(ref_ring))
print("MUB C8            %.2f %.2f %.2f   (%.2f A from ring)"
      % (*ref_c8, np.linalg.norm(ref_ring - ref_c8)))
print("Zn                %.2f %.2f %.2f   (%.2f A from ring, %.2f from C8)"
      % (*zn, np.linalg.norm(ref_ring - zn), np.linalg.norm(ref_c8 - zn)))
print("verdict threshold %.1f A on ring-centroid distance" % CUT)

data = {}
for src, pat in SOURCES.items():
    for s in SEEDS:
        for path in sorted(glob.glob(pat % s)):
            opener = gzip.open if path.endswith(".gz") else open
            with opener(path, "rt") as fh:
                text = fh.read()
            sup = Chem.SDMolSupplier()
            sup.SetData(text, removeHs=False, sanitize=False)
            m = next((x for x in sup if x is not None), None)
            if m is None:
                continue
            Chem.FastFindRings(m)
            rings = m.GetRingInfo().AtomRings()
            if not rings:
                continue
            c = m.GetConformer()
            cents = [np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0)
                     for r in rings]
            e = data.setdefault((src, os.path.basename(path).split(".")[0]),
                                {"dr": [], "dc": [], "dz": [], "nr": len(rings)})
            e["dr"].append(min(float(np.linalg.norm(x - ref_ring)) for x in cents))
            e["dc"].append(min(float(np.linalg.norm(x - ref_c8)) for x in cents))
            e["dz"].append(min(float(np.linalg.norm(x - zn)) for x in cents))

if not data:
    raise SystemExit("no poses with rings found")


def verdict(dr, dc):
    if dr < CUT and dr <= dc:
        return "subsite"
    if dc < CUT and dc < dr:
        return "C8pocket"
    return "elsewhere"


print("")
print("%-5s %-34s %4s %8s %8s %8s %10s" %
      ("src", "ligand", "nRng", "d_subsit", "d_C8pkt", "d_Zn", "verdict"))
rows = []
for (src, name), v in data.items():
    dr, dc, dz = (float(np.mean(v["dr"])), float(np.mean(v["dc"])),
                  float(np.mean(v["dz"])))
    rows.append((src, name, v["nr"], dr, dc, dz, verdict(dr, dc)))
for r in sorted(rows, key=lambda x: (x[0], x[3])):
    print("%-5s %-34s %4d %8.2f %8.2f %8.2f %10s" % r)

print("")
for src in SOURCES:
    rs = [r for r in rows if r[0] == src]
    if not rs:
        continue
    print("%-5s n=%-4d median d_subsite %5.2f  d_C8 %5.2f  d_Zn %5.2f   "
          "subsite %d  C8pocket %d  elsewhere %d"
          % (src, len(rs), float(np.median([r[3] for r in rs])),
             float(np.median([r[4] for r in rs])),
             float(np.median([r[5] for r in rs])),
             sum(1 for r in rs if r[6] == "subsite"),
             sum(1 for r in rs if r[6] == "C8pocket"),
             sum(1 for r in rs if r[6] == "elsewhere")))
