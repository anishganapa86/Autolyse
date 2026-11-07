import glob, gzip, os, re
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
REFS = [("product_2y2b", "results/product_2y2b_on_amiE.pdb", "AH0"),
        ("substrate_4knl", "results/substrate_4knl_on_amiE.pdb", "MUB"),
        ("handbuilt", "results/substrate_on_amiE.pdb", "AH0")]
LIGS = ["glcnac_o4_hydroxamate__neutral", "glcnbutanoyl_o3_hydroxamate__neutral",
        "thio_glc_o3_hydroxamate__neutral", "mannac_o3_hydroxamate__anion"]

zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and (
            l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        break

cens = {}
for label, path, resn in REFS:
    pts = {}
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == resn \
                and l[12:16].strip() in RING:
            pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if len(pts) == 6:
        cens[label] = np.array([pts[n] for n in RING]).mean(axis=0)
        print("%-15s r = %.2f A from Zn" % (label, np.linalg.norm(cens[label] - zn)))
order = [k for k, _, _ in REFS if k in cens]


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


pool = {}
for path in sorted(glob.glob("results/zn_term/mid18_*.sdf.gz")):
    mt = re.match(r"mid18_(w\d+)_e(\d+)_s(\d+)\.sdf\.gz", os.path.basename(path))
    if not mt:
        continue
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
            ring, hits = pyranose(m), m.GetSubstructMatches(PAT)
            if ring is None or not hits:
                continue
            c = m.GetConformer()
            o1, o2 = hits[0][1], hits[0][3]
            d1 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o1))) - zn))
            d2 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o2))) - zn))
            if max(d1, d2) > 3.0:
                continue
            cen = np.array([list(c.GetAtomPosition(i)) for i in ring]).mean(axis=0)
            pool.setdefault((nm, mt.group(1)), []).append(
                [float(np.linalg.norm(cen - cens[k])) for k in order])

print("")
hdr = "%-30s %5s %5s" % ("ligand", "w", "n")
for k in order:
    hdr += " | %10s %7s %5s" % (k[:10], "p05", "<1.5")
print(hdr)
for nm in LIGS:
    for wt in ("w000", "w025", "w050", "w100"):
        rs = pool.get((nm, wt))
        if not rs:
            continue
        a = np.array(rs)
        line = "%-30s %5s %5d" % (nm, wt, len(rs))
        for i in range(len(order)):
            line += " | %10.3f %7.3f %5d" % (
                a[:, i].min(), np.percentile(a[:, i], 5), int((a[:, i] < 1.5).sum()))
        print(line)
