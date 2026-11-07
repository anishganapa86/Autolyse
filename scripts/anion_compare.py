import glob, gzip, os, re
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
PROD = "results/product_2y2b_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
CORES = ["glcnac_o4_hydroxamate", "glcnbutanoyl_o3_hydroxamate", "thio_glc_o3_hydroxamate"]

zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and (
            l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        break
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


def harvest(paths, seedre):
    out = {}
    for path in sorted(paths):
        mt = re.search(seedre, os.path.basename(path))
        seed = int(mt.group(1)) if mt else -1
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
                core = nm.replace("__neutral", "").replace("__anion_gen", "").replace("__anion", "")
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
                out.setdefault(core, []).append({
                    "seed": seed, "znO": min(d1, d2), "bident": max(d1, d2) < 3.0,
                    "d": float(np.linalg.norm(cen - prod)), "xyz": heavy(m)})
    return out


neu = harvest(glob.glob("results/zn_term/mid18_w050_e32_s*.sdf.gz"), r"_s(\d+)\.sdf")
ani = harvest(glob.glob("results/anion_s*.sdf.gz"), r"_s(\d+)\.sdf")

print("%-30s %8s %5s %5s %7s %8s %8s %8s %7s %6s" % (
    "ligand", "state", "n", "seeds", "bident%", "ZnO_med", "best", "median", "clust", "<2.0"))
for core in CORES:
    for state, pool in (("neutral", neu), ("anion", ani)):
        rs = pool.get(core)
        if not rs:
            print("%-30s %8s %5s" % (core[:30], state, "-"))
            continue
        d = np.array([r["d"] for r in rs])
        best = 0
        for i, a in enumerate(rs):
            n = sum(1 for b in rs if rms(a["xyz"], b["xyz"]) < 2.0)
            best = max(best, n)
        print("%-30s %8s %5d %5d %7.1f %8.2f %8.3f %8.3f %7d %6d" % (
            core[:30], state, len(rs), len(set(r["seed"] for r in rs)),
            100.0 * sum(1 for r in rs if r["bident"]) / len(rs),
            float(np.median([r["znO"] for r in rs])),
            d.min(), float(np.median(d)), best, int((d < 2.0).sum())))
