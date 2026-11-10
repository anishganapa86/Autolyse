import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUB = {"62", "63", "64", "68", "72", "75", "76", "88"}
REC = "structures/rec_9dgx_nowat_h.pdb"
SOURCES = [("lib", "results/subsite_s*/amiE/poses/*.sdf*"),
           ("gal", "results/subsite_gal_s*/amiE/poses/*.sdf*"),
           ("r6", "results/subsite_r6_s*/amiE/poses/*.sdf*")]

ids, xyz = [], []
for l in open(REC):
    if (l.startswith(("ATOM", "HETATM")) and l[22:27].strip() in SUB
            and l[12:16].strip()[0] != "H"):
        ids.append(l[22:27].strip())
        xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
ids, xyz = np.array(ids), np.array(xyz)


def read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def measure(m):
    c = m.GetConformer()
    pos = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())
                    if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
    d = np.linalg.norm(pos[:, None, :] - xyz[None, :, :], axis=2)
    return len(set(ids[d.min(axis=0) < 4.5])), pos.shape[0]


data = {}
for tag, pat in SOURCES:
    files = sorted(glob.glob(pat))
    rec = 0
    for p in files:
        first = {}
        for m in read(p):
            n = m.GetProp("_Name").strip() if m.HasProp("_Name") else ""
            if not n:
                n = os.path.basename(p).split(".")[0]
            first.setdefault(n, m)
        for n, m in first.items():
            ns, ha = measure(m)
            e = data.setdefault("%s|%s" % (tag, n),
                                {"nsub": [], "ha": ha, "tag": tag, "name": n})
            e["nsub"].append(ns)
            rec += 1
    print("%-4s %3d files  %4d records" % (tag, len(files), rec))

rows = [(v["tag"], v["name"], v["ha"], float(np.mean(v["nsub"])), len(v["nsub"]))
        for v in data.values()]
if not rows:
    raise SystemExit("no molecules read")
ha = np.array([r[2] for r in rows], float)
ns = np.array([r[3] for r in rows], float)
sl, ic = np.polyfit(ha, ns, 1)
print("")
print("n=%d  slope=%.4f  r=%.3f" % (len(rows), sl, float(np.corrcoef(ha, ns)[0, 1])))
print("")
print("%-5s %-30s %5s %6s %8s %4s" % ("src", "molecule", "HA", "nsub", "resid", "k"))
for tag, n, h, m, k in sorted(rows, key=lambda r: -(r[3] - (sl * r[2] + ic))):
    print("%-5s %-30s %5d %6.1f %8.2f %4d" % (tag, n[:30], h, m, m - (sl * h + ic), k))
