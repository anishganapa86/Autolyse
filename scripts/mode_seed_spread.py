import glob
import gzip
import os
import sys

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUB = "results/substrate_4knl_on_amiE.pdb"
REC = "structures/rec_9dgx_nowat_h.pdb"
RING = {"C1", "C2", "C3", "C4", "C5", "O5"}
SOURCES = {"aring": "results/aring_s%d/amiE/poses/*.sdf*",
           "rep3": "results/flav_rep3_s%d/amiE/poses/*.sdf*",
           "rep2": "results/flav_rep2_s%d/amiE/poses/*.sdf*",
           "rep": "results/flav_rep_s%d/amiE/poses/*.sdf*",
           "lib": "results/subsite_s%d/amiE/poses/*.sdf*",
           "gal": "results/subsite_gal_s%d/amiE/poses/*.sdf*",
           "r6": "results/subsite_r6_s%d/amiE/poses/*.sdf*"}
SEEDS = [0, 1, 2, 3, 4]
FOCUS = [s.lower() for s in sys.argv[1:]] or [
    "baicalein", "ellagic", "luteolin", "quercetin", "murnac", "propyl_gallate"]

ref_ring, ref_c8 = [], None
for l in open(SUB):
    if l.startswith("HETATM") and l[17:20].strip() == "MUB":
        nm = l[12:16].strip()
        p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if nm in RING:
            ref_ring.append(p)
        if nm == "C8":
            ref_c8 = p
ref_ring = np.array(ref_ring).mean(axis=0)

zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "ZN":
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])

data = {}
for src, pat in SOURCES.items():
    for s in SEEDS:
        for path in sorted(glob.glob(pat % s)):
            name = os.path.basename(path).split(".")[0]
            if not any(k in name.lower() for k in FOCUS):
                continue
            opener = gzip.open if path.endswith(".gz") else open
            with opener(path, "rt") as fh:
                text = fh.read()
            sup = Chem.SDMolSupplier()
            sup.SetData(text, removeHs=False, sanitize=False)
            mols = [m for m in sup if m is not None]
            if not mols:
                continue
            m = mols[0]
            Chem.FastFindRings(m)
            rings = m.GetRingInfo().AtomRings()
            if not rings:
                continue
            c = m.GetConformer()
            cents = [np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0)
                     for r in rings]
            don = [np.array(list(c.GetAtomPosition(a.GetIdx())))
                   for a in m.GetAtoms() if a.GetSymbol() in ("N", "O", "S")]
            e = data.setdefault((src, name), {})
            e[s] = (min(float(np.linalg.norm(x - ref_ring)) for x in cents),
                    min(float(np.linalg.norm(x - ref_c8)) for x in cents),
                    min(float(np.linalg.norm(x - zn)) for x in cents),
                    min((float(np.linalg.norm(x - zn)) for x in don), default=float("nan")),
                    len(mols))

if not data:
    raise SystemExit("no matching poses; filters were: %s" % ", ".join(FOCUS))

print("ref: MUB ring %.2f %.2f %.2f   C8 %.2f %.2f %.2f   Zn %.2f %.2f %.2f"
      % (*ref_ring, *ref_c8, *zn))
print("d_ring/d_C8/d_Zn are ring-centroid distances; dZnO is nearest N/O/S to Zn")

for (src, name), e in sorted(data.items()):
    ks = [s for s in SEEDS if s in e]
    print("")
    print("%s  %s   (%d modes written)" % (src, name, e[ks[0]][4]))
    print("   seed    %s" % " ".join("%8d" % s for s in ks))
    for i, lab in enumerate(("d_subsite", "d_C8", "d_Zn", "dZnO")):
        v = [e[s][i] for s in ks]
        print("   %-8s %s   mean %6.2f  sd %5.2f"
              % (lab, " ".join("%8.2f" % x for x in v), np.nanmean(v), np.nanstd(v)))
