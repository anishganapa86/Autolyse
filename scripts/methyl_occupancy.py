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
CUT = 5.0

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
            c = m.GetConformer()
            car, hv = [], 0
            for i in range(m.GetNumAtoms()):
                z = m.GetAtomWithIdx(i).GetAtomicNum()
                if z <= 1:
                    continue
                hv += 1
                if z in (6, 16):
                    car.append(list(c.GetAtomPosition(i)))
            if not car:
                continue
            car = np.array(car)
            d = np.linalg.norm(car - anchor, axis=1)
            k = (src, os.path.basename(p).split(".")[0])
            e = data.setdefault(k, {"dmin": [], "n": [], "ha": hv})
            e["dmin"].append(float(d.min()))
            e["n"].append(int((d < CUT).sum()))

if not data:
    raise SystemExit("no poses found")

print("anchor MUB C8 at %.3f %.3f %.3f   cutoff %.1f A" % (*anchor, CUT))
print("")
print("%-5s %-30s %5s %8s %8s %4s" % ("src", "ligand", "HA", "dmin", "nC<cut", "k"))
rows = [(s, n, v["ha"], float(np.mean(v["dmin"])), float(np.mean(v["n"])), len(v["n"]))
        for (s, n), v in data.items()]
for s, n, ha, dm, nc, k in sorted(rows, key=lambda r: r[3]):
    print("%-5s %-30s %5d %8.2f %8.1f %4d" % (s, n, ha, dm, nc, k))
