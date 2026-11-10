import glob, gzip, os, re
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
PROD = "results/product_2y2b_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
OH = Chem.MolFromSmarts("[CX3](=[OX1])[NX3][OX2H1]")
ASP = {("179", "OD1"), ("179", "OD2"), ("61", "OD1"), ("61", "OD2"),
       ("119", "OE1"), ("119", "OE2"), ("72", "OE1"), ("72", "OE2")}

zn, acid = None, []
for l in open(REC):
    if not l.startswith(("ATOM", "HETATM")):
        continue
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN":
        zn = p
    elif (l[22:27].strip(), l[12:16].strip()) in ASP:
        acid.append(p)
pts = {}
for l in open(PROD):
    if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "AH0" \
            and l[12:16].strip() in RING:
        pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
prod = np.array([pts[n] for n in RING]).mean(axis=0)


def pyranose(m):
    pick = None
    for r in m.GetRingInfo().AtomRings():
        if len(r) != 6:
            continue
        nums = [m.GetAtomWithIdx(i).GetAtomicNum() for i in r]
        if nums.count(6) == 5 and (nums.count(8) + nums.count(16)) == 1:
            return r
        if pick is None:
            pick = r
    return pick


def heavy(m):
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx()))
                     for a in m.GetAtoms() if a.GetAtomicNum() > 1])


def rms(a, b):
    if a.shape != b.shape:
        return float("nan")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


pool, order = {}, []
for path in sorted(glob.glob("results/r6_s*.sdf.gz")):
    seed = int(re.search(r"_s(\d+)\.sdf", os.path.basename(path)).group(1))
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
            if nm not in order:
                order.append(nm)
            hits, ring = m.GetSubstructMatches(PAT), pyranose(m)
            if not hits or ring is None:
                continue
            c = m.GetConformer()
            o1, o2 = hits[0][1], hits[0][3]
            d1 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o1))) - zn))
            d2 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o2))) - zn))
            if min(d1, d2) > 3.0:
                continue
            cen = np.array([list(c.GetAtomPosition(i)) for i in ring]).mean(axis=0)
            don = 99.0
            oh = m.GetSubstructMatches(OH)
            if oh and acid:
                q = np.array(list(c.GetAtomPosition(oh[0][3])))
                don = min(float(np.linalg.norm(q - a)) for a in acid)
            pool.setdefault(nm, []).append({
                "seed": seed, "znO": min(d1, d2), "bident": max(d1, d2) < 3.0,
                "don": don, "d": float(np.linalg.norm(cen - prod)), "xyz": heavy(m)})

print("%-32s %4s %5s %7s %7s %8s %7s %7s %6s" % (
    "molecule", "n", "seeds", "bident%", "ZnO_med", "acidH%", "best", "median", "clust"))
for nm in order:
    rs = pool.get(nm)
    if not rs:
        print("%-32s %4s" % (nm[:32], "-"))
        continue
    d = np.array([r["d"] for r in rs])
    best = 0
    for a in rs:
        best = max(best, sum(1 for b in rs if rms(a["xyz"], b["xyz"]) < 2.0))
    print("%-32s %4d %5d %7.1f %7.2f %8.1f %7.3f %7.3f %6d" % (
        nm[:32], len(rs), len(set(r["seed"] for r in rs)),
        100.0 * sum(1 for r in rs if r["bident"]) / len(rs),
        float(np.median([r["znO"] for r in rs])),
        100.0 * sum(1 for r in rs if r["don"] < 3.4) / len(rs),
        d.min(), float(np.median(d)), best))
