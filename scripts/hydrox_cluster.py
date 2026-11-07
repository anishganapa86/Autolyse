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
WTS = ["w000", "w025", "w050", "w100"]

zn = None
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[76:78].strip().upper() == "ZN" or line[12:16].strip().upper() == "ZN":
        zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        break
gate = ref_centroid()


def heavy(m):
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx()))
                     for a in m.GetAtoms() if a.GetAtomicNum() > 1])


def rms(a, b):
    if a.shape != b.shape:
        return float("nan")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


pool = {}
for path in sorted(glob.glob("results/zn_term/mid18_*.sdf.gz")):
    mt = re.match(r"mid18_(w\d+)_e(\d+)_s(\d+)\.sdf\.gz", os.path.basename(path))
    if not mt:
        continue
    wt, exh, seed = mt.group(1), int(mt.group(2)), int(mt.group(3))
    seen = {}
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
            seen[nm] = seen.get(nm, 0) + 1
            cen = ring_centroid(m)
            if cen is None:
                continue
            hits = m.GetSubstructMatches(PAT)
            if not hits:
                continue
            o1, o2 = hits[0][1], hits[0][3]
            c = m.GetConformer()
            d1 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o1))) - zn))
            d2 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o2))) - zn))
            if min(d1, d2) > 3.0:
                continue
            pool.setdefault((nm, wt), []).append({
                "gate": float(np.linalg.norm(cen - gate)), "seed": seed,
                "exh": exh, "mode": seen[nm], "d1": d1, "d2": d2,
                "bident": max(d1, d2) < 3.0, "xyz": heavy(m)})

print("hydroxamate-coordinated poses in the mid18 box only")
print("%-30s %5s %5s %6s %7s %8s %9s %9s %8s" % (
    "ligand", "w", "n", "seeds", "cluster", "bident%", "gate_best", "gate_clus", "ZnO_med"))
reps = {}
for nm in LIGS:
    for wt in WTS:
        rs = pool.get((nm, wt))
        if not rs:
            continue
        best, bi = 0, 0
        for i, a in enumerate(rs):
            grp = [b for j, b in enumerate(rs) if rms(a["xyz"], b["xyz"]) < 2.0]
            if len(grp) > best:
                best, bi = len(grp), i
        grp = [b for b in rs if rms(rs[bi]["xyz"], b["xyz"]) < 2.0]
        reps[(nm, wt)] = rs[bi]
        print("%-30s %5s %6d %6d %7d %8.1f %9.3f %9.3f %8.2f" % (
            nm, wt, len(rs), len(set(r["seed"] for r in rs)), best,
            100.0 * sum(1 for r in rs if r["bident"]) / len(rs),
            min(r["gate"] for r in rs), np.median([r["gate"] for r in grp]),
            np.median([min(r["d1"], r["d2"]) for r in rs])))

print("")
print("do the top clusters agree across weights (RMSD of representatives)")
for nm in LIGS:
    av = [w for w in WTS if (nm, w) in reps]
    if len(av) < 2:
        continue
    print("")
    print(nm)
    print("      " + "".join("%8s" % w for w in av))
    for a in av:
        row = "  %4s" % a
        for b in av:
            row += "%8s" % ("-" if a == b
                            else "%.2f" % rms(reps[(nm, a)]["xyz"], reps[(nm, b)]["xyz"]))
        print(row)
