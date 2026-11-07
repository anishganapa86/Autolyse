import os, subprocess, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
LIG = "results/box_sweep/ligands.sdf"
OUT = "results/recenter_sweep"
LIGS = ["mannac_o3_hydroxamate__anion", "glcnac_o4_hydroxamate__neutral",
        "glcnbutanoyl_o3_hydroxamate__neutral", "thio_glc_o3_hydroxamate__neutral"]
EDGES = [16, 18, 20, 22]
EXHS = [8, 32]
SEEDS = [0, 1, 2, 3, 4]

zn = None
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[76:78].strip().upper() == "ZN" or line[12:16].strip().upper() == "ZN":
        zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        break
if zn is None:
    sys.exit("no zinc in %s" % REC)

gate = ref_centroid()
center = (zn + gate) / 2.0
print("Zn      %.3f %.3f %.3f" % tuple(zn))
print("gate    %.3f %.3f %.3f" % tuple(gate))
print("span    %.2f A" % np.linalg.norm(zn - gate))
print("center  %.3f %.3f %.3f  (each anchor %.2f A from center)"
      % (center[0], center[1], center[2], np.linalg.norm(zn - center)))

os.makedirs(OUT, exist_ok=True)
for e in EDGES:
    with open(os.path.join(OUT, "box_%d.txt" % e), "w") as fh:
        fh.write("center_x = %.3f\ncenter_y = %.3f\ncenter_z = %.3f\n"
                 "size_x = %d\nsize_y = %d\nsize_z = %d\n" % (tuple(center) + (e, e, e)))

for e in EDGES:
    for x in EXHS:
        for s in SEEDS:
            dst = os.path.join(OUT, "b%d_e%d_s%d.sdf.gz" % (e, x, s))
            if os.path.exists(dst):
                continue
            print("running box %d exh %d seed %d ..." % (e, x, s))
            r = subprocess.run(
                ["gnina", "-r", REC, "-l", LIG,
                 "--config", os.path.join(OUT, "box_%d.txt" % e),
                 "--exhaustiveness", str(x), "--num_modes", "9", "--seed", str(s),
                 "-o", dst, "--cpu", "1"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if r.returncode != 0 and os.path.exists(dst):
                os.remove(dst)


def heavy(m):
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx()))
                     for a in m.GetAtoms() if a.GetAtomicNum() > 1])


def rms(a, b):
    if a.shape != b.shape:
        return float("nan")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


import gzip
pool = {}
for e in EDGES:
    for x in EXHS:
        for s in SEEDS:
            dst = os.path.join(OUT, "b%d_e%d_s%d.sdf.gz" % (e, x, s))
            if not os.path.exists(dst):
                continue
            seen = {}
            with gzip.open(dst, "rb") as fh:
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
                    c = m.GetConformer()
                    dmin = 99.0
                    for a in m.GetAtoms():
                        if a.GetAtomicNum() != 8:
                            continue
                        p = np.array(list(c.GetAtomPosition(a.GetIdx())))
                        dmin = min(dmin, float(np.linalg.norm(p - zn)))
                    pool.setdefault((nm, e, x), []).append({
                        "gate": float(np.linalg.norm(cen - gate)), "seed": s,
                        "mode": seen[nm], "zn": dmin, "xyz": heavy(m)})

print("")
print("=" * 100)
print("%-38s %4s %4s %7s %7s %6s %7s %7s %7s" % (
    "ligand", "box", "exh", "best", "p05", "n<1.5", "znO", "seeds", "cluster"))
for nm in LIGS:
    for e in EDGES:
        for x in EXHS:
            rs = pool.get((nm, e, x))
            if not rs:
                continue
            g = np.array([r["gate"] for r in rs])
            rs.sort(key=lambda r: r["gate"])
            hits = [r for r in rs if r["gate"] < 1.5 and r["mode"] <= 3]
            nseed = len(set(r["seed"] for r in hits))
            clust = 0
            for i, a in enumerate(hits):
                n = 1 + sum(1 for j, b in enumerate(hits)
                            if j != i and rms(a["xyz"], b["xyz"]) < 2.0)
                clust = max(clust, n)
            print("%-38s %4d %4d %7.3f %7.3f %6d %7.2f %7d %7d" % (
                nm, e, x, g.min(), np.percentile(g, 5), int((g < 1.5).sum()),
                rs[0]["zn"], nseed, clust))
print("")
print("seeds = distinct seeds giving a mode<=3 pose inside 1.5 A")
print("cluster = largest group of those agreeing within 2.0 A RMSD")
