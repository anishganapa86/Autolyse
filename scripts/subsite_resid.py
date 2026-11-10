import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUB = {"62", "63", "64", "68", "72", "75", "76", "88"}
SEEDS = [0, 1, 2, 3, 4]
REC = "structures/rec_9dgx_nowat_h.pdb"

ids, xyz = [], []
for l in open(REC):
    if (l.startswith(("ATOM", "HETATM")) and l[22:27].strip() in SUB
            and l[12:16].strip()[0] != "H"):
        ids.append(l[22:27].strip())
        xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
ids, xyz = np.array(ids), np.array(xyz)

data = {}
for s in SEEDS:
    for p in sorted(glob.glob("results/subsite_s%d/amiE/poses/*.sdf*" % s)):
        opener = gzip.open if p.endswith(".gz") else open
        with opener(p, "rt") as fh:
            text = fh.read()
        sup = Chem.SDMolSupplier()
        sup.SetData(text, removeHs=False, sanitize=False)
        m = next((x for x in sup if x is not None), None)
        if m is None:
            continue
        c = m.GetConformer()
        pos = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())
                        if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
        d = np.linalg.norm(pos[:, None, :] - xyz[None, :, :], axis=2)
        name = os.path.basename(p).split(".")[0]
        e = data.setdefault(name, {"nsub": [], "ha": pos.shape[0]})
        e["nsub"].append(len(set(ids[d.min(axis=0) < 4.5])))

rows = [(k, v["ha"], float(np.mean(v["nsub"])), len(v["nsub"]))
        for k, v in data.items()]
if not rows:
    raise SystemExit("no poses found under results/subsite_s*/amiE/poses/")
ha = np.array([r[1] for r in rows], float)
ns = np.array([r[2] for r in rows], float)
sl, ic = np.polyfit(ha, ns, 1)
print("n=%d  slope=%.4f nsub/HA  r=%.3f"
      % (len(rows), sl, float(np.corrcoef(ha, ns)[0, 1])))
print("")
print("%-30s %5s %6s %8s %4s" % ("ligand", "HA", "nsub", "resid", "k"))
for name, h, n, k in sorted(rows, key=lambda r: -(r[2] - (sl * r[1] + ic))):
    print("%-30s %5d %6.1f %8.2f %4d" % (name, h, n, n - (sl * h + ic), k))
