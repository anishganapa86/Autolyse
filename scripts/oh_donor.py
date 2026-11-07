import glob, gzip, os
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[NX3][OX2H1]")
ACID = {("61", "OD1"), ("61", "OD2"), ("119", "OE1"), ("119", "OE2"),
        ("72", "OE1"), ("72", "OE2"), ("179", "OD1"), ("179", "OD2")}

acc, zn = {}, None
for l in open(REC):
    if not l.startswith(("ATOM", "HETATM")):
        continue
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN":
        zn = p
        continue
    if (l[22:27].strip(), l[12:16].strip()) in ACID:
        acc[(l[17:20].strip(), l[22:27].strip(), l[12:16].strip())] = p

rows = []
for path in sorted(glob.glob("results/zn_term/mid18_w050_e32_s*.sdf.gz")):
    with gzip.open(path, "rb") as fh:
        for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False):
            if m is None:
                continue
            try:
                m.UpdatePropertyCache(strict=False)
                Chem.FastFindRings(m)
            except Exception:
                continue
            nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
            hits = m.GetSubstructMatches(PAT)
            if not hits:
                continue
            c = m.GetConformer()
            oc, oh = hits[0][1], hits[0][3]
            if max(float(np.linalg.norm(np.array(list(c.GetAtomPosition(x))) - zn))
                   for x in (oc, oh)) > 3.0:
                continue
            p = np.array(list(c.GetAtomPosition(oh)))
            best = min(((float(np.linalg.norm(p - v)), k) for k, v in acc.items()),
                       default=(99.0, None))
            rows.append((nm, best[0], best[1]))

print("%-32s %5s %9s   %s" % ("ligand", "n", "OH..acid", "nearest carboxylate oxygen"))
for lig in sorted(set(r[0] for r in rows)):
    v = [r for r in rows if r[0] == lig]
    d = np.array([x[1] for x in v])
    close = [x for x in v if x[1] < 3.4]
    tally = {}
    for x in close:
        tally[x[2]] = tally.get(x[2], 0) + 1
    top = sorted(tally.items(), key=lambda kv: -kv[1])[:3]
    print("%-32s %5d %9.2f   %s" % (
        lig[:32], len(v), float(np.median(d)),
        "  ".join("%s%s %s x%d" % (k[0], k[1], k[2], n) for k, n in top) or "none under 3.4 A"))
    print("%-32s %5s %9s   %d of %d poses donate within 3.4 A" % (
        "", "", "", len(close), len(v)))
