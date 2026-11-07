import gzip, os, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
OUT = "results/box_sweep"
LIGS = ["mannac_o3_hydroxamate__anion", "glcnac_o4_hydroxamate__neutral",
        "glcnbutanoyl_o3_hydroxamate__neutral", "thio_glc_o3_hydroxamate__neutral"]
EDGE = int(sys.argv[1]) if len(sys.argv) > 1 else 13
EXH = int(sys.argv[2]) if len(sys.argv) > 2 else 8

zn = []
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[76:78].strip().upper() == "ZN" or line[12:16].strip().upper() == "ZN":
        zn.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])

if not zn:
    print("*** NO ZINC IN %s ***" % REC)
    print("every docking run so far used a receptor with no metal")
    het = {}
    for line in open(REC):
        if line.startswith("HETATM"):
            het[line[17:20].strip()] = het.get(line[17:20].strip(), 0) + 1
    print("HETATM residues present: %s" % (het if het else "none"))
    sys.exit(0)

zn = np.array(zn)
print("zinc atoms found: %d" % len(zn))
for i, z in enumerate(zn):
    print("  Zn %d  %.3f %.3f %.3f" % (i + 1, z[0], z[1], z[2]))

ref = ref_centroid()
print("")
print("gate centroid %.3f %.3f %.3f   nearest Zn %.2f A away" % (
    ref[0], ref[1], ref[2], min(np.linalg.norm(z - ref) for z in zn)))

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
            c = m.GetConformer()
            contacts = []
            for a in m.GetAtoms():
                if a.GetAtomicNum() not in (7, 8, 16):
                    continue
                p = np.array(list(c.GetAtomPosition(a.GetIdx())))
                d = min(float(np.linalg.norm(p - z)) for z in zn)
                contacts.append((d, a.GetSymbol(), a.GetIdx()))
            contacts.sort()
            pool.setdefault(nm, []).append({
                "gate": float(np.linalg.norm(cen - ref)), "seed": s,
                "mode": seen[nm], "contacts": contacts[:4]})

print("")
print("box %d A, exhaustiveness %d" % (EDGE, EXH))
for nm in LIGS:
    rs = pool.get(nm)
    if not rs:
        continue
    rs.sort(key=lambda r: r["gate"])
    print("")
    print("=" * 76)
    print(nm)
    print("  %7s %5s %5s   %s" % ("gate", "seed", "mode", "closest heteroatoms to Zn"))
    for r in rs[:6]:
        cs = "  ".join("%s%d %.2f" % (s, i, d) for d, s, i in r["contacts"])
        print("  %7.3f %5d %5d   %s" % (r["gate"], r["seed"], r["mode"], cs))
