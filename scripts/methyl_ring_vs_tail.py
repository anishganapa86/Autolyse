import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUB = "results/substrate_4knl_on_amiE.pdb"
SOURCES = {"lib": "results/subsite_s%d/amiE/poses/*.sdf*",
           "gal": "results/subsite_gal_s%d/amiE/poses/*.sdf*",
           "r6": "results/subsite_r6_s%d/amiE/poses/*.sdf*"}
SEEDS = [0, 1, 2, 3, 4]

anchor = None
for l in open(SUB):
    if l.startswith("HETATM") and l[17:20].strip() == "MUB" and l[12:16].strip() == "C8":
        anchor = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
if anchor is None:
    raise SystemExit("MUB C8 not found in %s" % SUB)

data = {}
for src, pat in SOURCES.items():
    for s in SEEDS:
        for p in sorted(glob.glob(pat % s)):
            opener = gzip.open if p.endswith(".gz") else open
            with opener(p, "rt") as fh:
                text = fh.read()
            sup = Chem.SDMolSupplier()
            sup.SetData(text, removeHs=False, sanitize=False)
            m = next((x for x in sup if x is not None), None)
            if m is None:
                continue
            Chem.FastFindRings(m)
            ri = m.GetRingInfo()
            c = m.GetConformer()
            ring, tail, hv = [], [], 0
            for i in range(m.GetNumAtoms()):
                a = m.GetAtomWithIdx(i)
                if a.GetAtomicNum() <= 1:
                    continue
                hv += 1
                if a.GetAtomicNum() not in (6, 16):
                    continue
                (ring if ri.NumAtomRings(i) else tail).append(list(c.GetAtomPosition(i)))
            e = data.setdefault((src, os.path.basename(p).split(".")[0]),
                                {"r": [], "t": [], "ha": hv, "nt": len(tail)})
            if ring:
                e["r"].append(float(np.linalg.norm(np.array(ring) - anchor, axis=1).min()))
            if tail:
                e["t"].append(float(np.linalg.norm(np.array(tail) - anchor, axis=1).min()))

if not data:
    raise SystemExit("no poses found")


def avg(v):
    return float(np.mean(v)) if v else float("nan")


print("anchor MUB C8 at %.3f %.3f %.3f" % tuple(anchor))
print("")
print("%-5s %-30s %5s %5s %9s %9s %8s" %
      ("src", "ligand", "HA", "nTail", "d_ring", "d_tail", "d_r-d_t"))
rows = [(s, n, v["ha"], v["nt"], avg(v["r"]), avg(v["t"])) for (s, n), v in data.items()]
for s, n, ha, nt, dr, dt in sorted(rows, key=lambda r: (r[0], r[1])):
    print("%-5s %-30s %5d %5d %9.2f %9.2f %8.2f" % (s, n, ha, nt, dr, dt, dr - dt))
