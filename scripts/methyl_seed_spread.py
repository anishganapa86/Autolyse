import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUB = "results/substrate_4knl_on_amiE.pdb"
SOURCES = {"lib": "results/subsite_s%d/amiE/poses/*.sdf*",
           "gal": "results/subsite_gal_s%d/amiE/poses/*.sdf*"}
SEEDS = [0, 1, 2, 3, 4]
MATCH = "gal"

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
            name = os.path.basename(p).split(".")[0]
            if MATCH not in name.lower():
                continue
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
            ring, tail = [], []
            for i in range(m.GetNumAtoms()):
                a = m.GetAtomWithIdx(i)
                if a.GetAtomicNum() not in (6, 16):
                    continue
                (ring if ri.NumAtomRings(i) else tail).append(list(c.GetAtomPosition(i)))
            e = data.setdefault((src, name), {})
            e[s] = (float(np.linalg.norm(np.array(ring) - anchor, axis=1).min()) if ring else float("nan"),
                    float(np.linalg.norm(np.array(tail) - anchor, axis=1).min()) if tail else float("nan"))

if not data:
    raise SystemExit("no gallate poses found")

print("anchor MUB C8 at %.3f %.3f %.3f" % tuple(anchor))
for (src, name), e in sorted(data.items()):
    rs = [e[s][0] for s in SEEDS if s in e]
    ts = [e[s][1] for s in SEEDS if s in e]
    print("")
    print("%s  %s" % (src, name))
    print("   seed      %s" % " ".join("%8d" % s for s in SEEDS if s in e))
    print("   d_ring    %s   sd %.2f" % (" ".join("%8.2f" % v for v in rs), np.nanstd(rs)))
    print("   d_tail    %s   sd %.2f" % (" ".join("%8.2f" % v for v in ts), np.nanstd(ts)))
