import gzip, os, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid
RDLogger.DisableLog("rdApp.*")

OUT = "results/box_sweep"
LIGS = ["mannac_o3_hydroxamate__anion", "glcnac_o4_hydroxamate__neutral",
        "glcnbutanoyl_o3_hydroxamate__neutral", "thio_glc_o3_hydroxamate__neutral"]
PROPS = ["minimizedAffinity", "CNNscore", "CNNaffinity"]
TOPK = 8
EDGE = int(sys.argv[1]) if len(sys.argv) > 1 else 13
EXH = int(sys.argv[2]) if len(sys.argv) > 2 else 8


def heavy(m):
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx()))
                     for a in m.GetAtoms() if a.GetAtomicNum() > 1])


def rms(a, b):
    if a.shape != b.shape:
        return float("nan")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


ref = ref_centroid()
pool = {}
for s in [0, 1, 2, 3, 4]:
    path = os.path.join(OUT, "b%d_e%d_s%d.sdf.gz" % (EDGE, EXH, s))
    if not os.path.exists(path):
        continue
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
            rec = {"gate": float(np.linalg.norm(cen - ref)), "seed": s,
                   "mode": seen[nm], "xyz": heavy(m)}
            for p in PROPS:
                rec[p] = m.GetProp(p).strip() if m.HasProp(p) else "-"
            pool.setdefault(nm, []).append(rec)

print("box %d A, exhaustiveness %d" % (EDGE, EXH))
for nm in LIGS:
    rs = pool.get(nm)
    if not rs:
        continue
    rs.sort(key=lambda r: r["gate"])
    top = rs[:TOPK]
    n = len(top)
    print("")
    print("=" * 84)
    print(nm)
    print("  %4s %7s %5s %5s %12s %10s %12s" % (
        "i", "gate", "seed", "mode", "affinity", "CNNscore", "CNNaff"))
    for i, r in enumerate(top):
        print("  %4d %7.3f %5d %5d %12s %10s %12s" % (
            i, r["gate"], r["seed"], r["mode"],
            r["minimizedAffinity"], r["CNNscore"], r["CNNaffinity"]))
    print("")
    print("  pairwise heavy-atom RMSD")
    print("      " + "".join("%7d" % j for j in range(n)))
    tight = 0
    for i in range(n):
        row = "  %4d" % i
        for j in range(n):
            if i == j:
                row += "%7s" % "-"
            else:
                v = rms(top[i]["xyz"], top[j]["xyz"])
                row += "%7.2f" % v
                if j > i and v < 2.0:
                    tight += 1
        print(row)
    near0 = sum(1 for j in range(1, n) if rms(top[0]["xyz"], top[j]["xyz"]) < 2.0)
    print("")
    print("  tight pairs (<2.0 A): %d/%d    within 2.0 A of best-gate pose: %d/%d" % (
        tight, n * (n - 1) // 2, near0, n - 1))
