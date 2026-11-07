import glob, gzip, os, re, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
LIGS = ["mannac_o3_hydroxamate__anion", "glcnac_o4_hydroxamate__neutral",
        "glcnbutanoyl_o3_hydroxamate__neutral", "thio_glc_o3_hydroxamate__neutral"]

zn = None
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[76:78].strip().upper() == "ZN" or line[12:16].strip().upper() == "ZN":
        zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        break
gate = ref_centroid()


def classify(m, idx):
    hyd = set()
    for h in m.GetSubstructMatches(PAT):
        hyd.add(h[1])
        hyd.add(h[3])
    if idx in hyd:
        return "hydrox"
    if m.GetRingInfo().NumAtomRings(idx) > 0:
        return "ring"
    a = m.GetAtomWithIdx(idx)
    for b in a.GetBonds():
        if b.GetBondTypeAsDouble() == 2.0:
            return "acyl"
    heavy = sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() > 1)
    return "ether" if heavy > 1 else "hydroxyl"


rows = {}
for path in sorted(glob.glob("results/zn_term/*.sdf.gz")):
    b = os.path.basename(path)
    mt = re.match(r"(zn13|mid18)_(w\d+)_e(\d+)_s(\d+)\.sdf\.gz", b)
    if not mt:
        continue
    box, wt = mt.group(1), mt.group(2)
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
            cen = ring_centroid(m)
            if cen is None:
                continue
            c = m.GetConformer()
            near = None
            for a in m.GetAtoms():
                if a.GetAtomicNum() != 8:
                    continue
                p = np.array(list(c.GetAtomPosition(a.GetIdx())))
                d = float(np.linalg.norm(p - zn))
                if near is None or d < near[0]:
                    near = (d, a.GetIdx())
            if near is None or near[0] > 3.0:
                continue
            rows.setdefault((nm, box, wt), []).append({
                "role": classify(m, near[1]),
                "gate": float(np.linalg.norm(cen - gate))})

print("%-30s %6s %5s %6s %8s %7s %7s %7s %10s" % (
    "ligand", "box", "w", "n", "hydrox%", "ring%", "acyl%", "OH%", "gate_hydrox"))
for nm in LIGS:
    for box in ("zn13", "mid18"):
        for wt in ("w000", "w025", "w050", "w100"):
            rs = rows.get((nm, box, wt))
            if not rs:
                continue
            n = len(rs)
            def pct(k):
                return 100.0 * sum(1 for r in rs if r["role"] == k) / n
            hr = [r["gate"] for r in rs if r["role"] == "hydrox"]
            print("%-30s %6s %5s %6d %8.1f %7.1f %7.1f %7.1f %10s" % (
                nm, box, wt, n, pct("hydrox"), pct("ring"), pct("acyl"),
                pct("hydroxyl") + pct("ether"),
                ("%.2f" % min(hr)) if hr else "-"))
