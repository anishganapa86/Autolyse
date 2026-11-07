import glob, gzip, os, re, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
OUT = "results/consensus"
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
LIGS = ["glcnac_o4_hydroxamate__neutral", "glcnbutanoyl_o3_hydroxamate__neutral",
        "thio_glc_o3_hydroxamate__neutral", "mannac_o3_hydroxamate__anion"]
CUT = 4.5

res = {}
zn = None
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    nm = line[12:16].strip()
    el = line[76:78].strip().upper()
    p = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if el == "ZN" or nm.upper() == "ZN":
        zn = p
        continue
    if el == "H":
        continue
    key = (line[21], line[22:27].strip(), line[17:20].strip())
    res.setdefault(key, []).append((nm, p))
print("receptor residues: %d" % len(res))

print("")
print("zinc coordination shell in the receptor (within 2.6 A)")
for key, atoms in res.items():
    for nm, p in atoms:
        d = float(np.linalg.norm(p - zn))
        if d < 2.6:
            print("  %s %s%s  %-4s  %.2f A" % (key[2], key[0], key[1], nm, d))


def ringatoms(m):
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


gate = ref_centroid()
os.makedirs(OUT, exist_ok=True)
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
            hits = m.GetSubstructMatches(PAT)
            ring = ringatoms(m)
            if not hits or ring is None:
                continue
            o1, o2 = hits[0][1], hits[0][3]
            c = m.GetConformer()
            d1 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o1))) - zn))
            d2 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o2))) - zn))
            if max(d1, d2) > 3.0:
                continue
            pool.setdefault(nm, []).append(
                {"mol": m, "ring": ring, "hx": (o1, o2), "w": mt.group(1),
                 "seed": int(mt.group(3)), "xyz": heavy(m),
                 "d1": d1, "d2": d2})

for nm in LIGS:
    rs = pool.get(nm)
    if not rs:
        print("")
        print("%s: no bidentate poses" % nm)
        continue
    best, bi = 0, 0
    for i, a in enumerate(rs):
        n = sum(1 for b in rs if rms(a["xyz"], b["xyz"]) < 2.0)
        if n > best:
            best, bi = n, i
    rep = rs[bi]
    grp = [b for b in rs if rms(rep["xyz"], b["xyz"]) < 2.0]
    print("")
    print("=" * 74)
    print("%s" % nm)
    print("  pooled bidentate poses %d   top cluster %d   weights %s   seeds %s" % (
        len(rs), len(grp), sorted(set(g["w"] for g in grp)),
        sorted(set(g["seed"] for g in grp))))
    print("  representative Zn-O  %.2f / %.2f A" % (rep["d1"], rep["d2"]))
    w = Chem.SDWriter(os.path.join(OUT, "%s.sdf" % nm))
    w.write(rep["mol"])
    w.close()
    c = rep["mol"].GetConformer()
    sugar = [np.array(list(c.GetAtomPosition(i))) for i in rep["ring"]]
    warhead = [np.array(list(c.GetAtomPosition(i))) for i in rep["hx"]]
    rows = []
    for key, atoms in res.items():
        ds = min(float(np.linalg.norm(p - q)) for _, p in atoms for q in sugar)
        dw = min(float(np.linalg.norm(p - q)) for _, p in atoms for q in warhead)
        if min(ds, dw) < CUT:
            rows.append((min(ds, dw), key, ds, dw))
    rows.sort()
    print("  %-14s %9s %9s %s" % ("residue", "to_sugar", "to_warhd", "nearer"))
    for _, key, ds, dw in rows:
        print("  %-14s %9.2f %9.2f %s" % (
            "%s %s%s" % (key[2], key[0], key[1]), ds, dw,
            "sugar" if ds < dw else "warhead"))
print("")
print("wrote representative poses to %s/" % OUT)
