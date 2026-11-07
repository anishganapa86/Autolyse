import glob, gzip, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
LIG = "results/box_sweep/ligands.sdf"
POSES = "results/zn_term/*_w100_*.sdf.gz"
NCONF = 500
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
span = float(np.linalg.norm(zn - gate))
need = span - 2.0
print("Zn to gate %.2f A    required internal span %.2f A" % (span, need))


def hx(m):
    hits = m.GetSubstructMatches(PAT)
    return [(h[1], h[3]) for h in hits]


obs = {}
for path in sorted(glob.glob(POSES)):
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
            pairs = hx(m)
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
            hset = set()
            for o1, o2 in pairs:
                hset.add(o1)
                hset.add(o2)
            role = "hydroxamate" if near[1] in hset else "other"
            sp = float("nan")
            if pairs:
                o1, o2 = pairs[0]
                mp = (np.array(list(c.GetAtomPosition(o1)))
                      + np.array(list(c.GetAtomPosition(o2)))) / 2.0
                sp = float(np.linalg.norm(mp - cen))
            obs.setdefault(nm, []).append({
                "role": role, "coord": near[0], "span": sp,
                "gate": float(np.linalg.norm(cen - gate))})

print("")
print("what coordinates the zinc in the w=-1.00 poses")
print("%-38s %6s %8s %9s %9s %9s" % ("ligand", "n", "hydrox%", "span_med", "span_max", "gate_min"))
for nm in LIGS:
    rs = obs.get(nm)
    if not rs:
        print("%-38s %6s" % (nm, "none"))
        continue
    hpct = 100.0 * sum(1 for r in rs if r["role"] == "hydroxamate") / len(rs)
    sp = [r["span"] for r in rs if r["span"] == r["span"]]
    print("%-38s %6d %8.1f %9.2f %9.2f %9.2f" % (
        nm, len(rs), hpct,
        np.median(sp) if sp else float("nan"),
        max(sp) if sp else float("nan"),
        min(r["gate"] for r in rs)))
    hr = [r for r in rs if r["role"] == "hydroxamate"]
    if hr:
        hs = [r["span"] for r in hr if r["span"] == r["span"]]
        print("%-38s %6d %8s %9.2f %9.2f %9.2f   hydroxamate-only" % (
            "", len(hr), "", np.median(hs) if hs else float("nan"),
            max(hs) if hs else float("nan"), min(r["gate"] for r in hr)))

print("")
print("conformational strain cost of reaching the required span")
print("%-38s %7s %8s %8s %7s %12s" % (
    "ligand", "nconf", "span_min", "span_max", "n>=req", "dE_at_req"))
for m in Chem.SDMolSupplier(LIG, removeHs=False, sanitize=True):
    if m is None:
        continue
    nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
    if nm not in LIGS:
        continue
    pairs = hx(m)
    if not pairs:
        print("%-38s %7s" % (nm, "no hydroxamate matched"))
        continue
    o1, o2 = pairs[0]
    mh = Chem.AddHs(m, addCoords=True)
    cids = list(AllChem.EmbedMultipleConfs(
        mh, numConfs=NCONF, randomSeed=0xf00d, useRandomCoords=True))
    if not cids:
        print("%-38s %7s" % (nm, "embed failed"))
        continue
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
    except Exception:
        print("%-38s %7s" % (nm, "mmff failed"))
        continue
    Chem.FastFindRings(mh)
    rings = [r for r in mh.GetRingInfo().AtomRings() if len(r) == 6]
    pick = None
    for r in rings:
        nums = [mh.GetAtomWithIdx(i).GetAtomicNum() for i in r]
        if nums.count(6) == 5 and (nums.count(8) + nums.count(16)) == 1:
            pick = r
            break
        if pick is None:
            pick = r
    rows = []
    for k, cid in enumerate(cids):
        conv, e = res[k]
        conf = mh.GetConformer(cid)
        cen = np.array([list(conf.GetAtomPosition(i)) for i in pick]).mean(axis=0)
        mp = (np.array(list(conf.GetAtomPosition(o1)))
              + np.array(list(conf.GetAtomPosition(o2)))) / 2.0
        rows.append((float(np.linalg.norm(mp - cen)), float(e)))
    emin = min(r[1] for r in rows)
    ok = [r for r in rows if r[0] >= need]
    de = (min(r[1] for r in ok) - emin) if ok else float("nan")
    print("%-38s %7d %8.2f %8.2f %7d %12.2f" % (
        nm, len(rows), min(r[0] for r in rows), max(r[0] for r in rows), len(ok), de))
print("")
print("dE_at_req = MMFF kcal/mol above that molecule's own minimum, for the")
print("cheapest conformer that reaches the required span. nan = never reached.")
