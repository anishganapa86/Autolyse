import glob, gzip, os, re, sys
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
NEW = "results/substrate_4knl_on_amiE.pdb"
OLD = "results/substrate_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
LIGS = ["glcnac_o4_hydroxamate__neutral", "glcnbutanoyl_o3_hydroxamate__neutral",
        "thio_glc_o3_hydroxamate__neutral", "mannac_o3_hydroxamate__anion"]


def ring_ref(path, resn):
    pts = {}
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        if l[17:20].strip() != resn:
            continue
        nm = l[12:16].strip()
        if nm in RING:
            pts[nm] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if len(pts) != 6:
        raise SystemExit("%s/%s ring incomplete: %s" % (path, resn, sorted(pts)))
    return np.array([pts[n] for n in RING]).mean(axis=0)


zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and (
            l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        break

new = ring_ref(NEW, "MUB")
old = ring_ref(OLD, "AH0")
print("experimental MUB ring  %.3f %.3f %.3f   %.2f A from Zn" % (new[0], new[1], new[2], np.linalg.norm(new - zn)))
print("hand-built AH0 ring    %.3f %.3f %.3f   %.2f A from Zn" % (old[0], old[1], old[2], np.linalg.norm(old - zn)))
print("ring-to-ring offset    %.2f A" % np.linalg.norm(new - old))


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
            ring = pyranose(m)
            hits = m.GetSubstructMatches(PAT)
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
                (float(np.linalg.norm(cen - new)), float(np.linalg.norm(cen - old))))

print("")
print("bidentate-anchored poses in mid18, measured against both references")
print("%-30s %5s %5s | %8s %8s %6s | %8s %8s %6s" % (
    "ligand", "w", "n", "NEWbest", "NEWp05", "N<1.5", "OLDbest", "OLDp05", "O<1.5"))
for nm in LIGS:
    for wt in ("w000", "w025", "w050", "w100"):
        rs = pool.get((nm, wt))
        if not rs:
            continue
        a = np.array(rs)
        print("%-30s %5s %5d | %8.3f %8.3f %6d | %8.3f %8.3f %6d" % (
            nm, wt, len(rs),
            a[:, 0].min(), np.percentile(a[:, 0], 5), int((a[:, 0] < 1.5).sum()),
            a[:, 1].min(), np.percentile(a[:, 1], 5), int((a[:, 1] < 1.5).sum())))
