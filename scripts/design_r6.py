import os
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
PROD = "results/product_2y2b_on_amiE.pdb"
EXIST = "results/box_sweep/ligands.sdf"
OUT = "results/designs_r6.sdf"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
CHEL = ["OXT", "O"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
NCONF = 400
CORE = "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](O)[C@@H]1NC(C)=O"

DESIGNS = [
    ("mur_lactyl_hxm", "C[C@@H](%s)C(=O)NO" % CORE),
    ("mur_lactyl_hxm_homolog", "C[C@@H](%s)CC(=O)NO" % CORE),
    ("mur_glycolyl_hxm", "C(%s)C(=O)NO" % CORE),
    ("mur_lactyl_retrohxm", "C[C@@H](%s)N(O)C=O" % CORE),
    ("mur_lactyl_Nhydroxy_ala", "C[C@@H](%s)C(=O)N(O)[C@@H](C)C(N)=O" % CORE),
    ("mur_lactyl_Nhydroxy_alaiGln",
     "C[C@@H](%s)C(=O)N(O)[C@@H](C)C(=O)N[C@@H](CCC(N)=O)C(O)=O" % CORE),
    ("mur_lactyl_hxm_bishomolog", "C[C@@H](%s)CCC(=O)NO" % CORE),
    ("mur_lactyl_hxm_trishomolog", "C[C@@H](%s)CCCC(=O)NO" % CORE),
    ("mur_lactyl_hxm_tetrahomolog", "C[C@@H](%s)CCCCC(=O)NO" % CORE),
]


def target():
    zn = None
    for l in open(REC):
        if l.startswith(("ATOM", "HETATM")) and (
                l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
            zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            break
    pts = {}
    for l in open(PROD):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "AH0":
            pts[l[12:16].strip()] = np.array(
                [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    cen = np.array([pts[n] for n in RING]).mean(axis=0)
    mid = np.array([pts[n] for n in CHEL]).mean(axis=0)
    return float(np.linalg.norm(mid - cen)), float(np.linalg.norm(cen - zn)), \
        float(np.linalg.norm(mid - zn))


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


def spans(m, need):
    hits = m.GetSubstructMatches(PAT)
    ring = pyranose(m)
    if not hits or ring is None:
        return None
    o1, o2 = hits[0][1], hits[0][3]
    mh = Chem.AddHs(m)
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=NCONF, randomSeed=0xbeef,
                                           useRandomCoords=True))
    if not cids:
        return None
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
    except Exception:
        return None
    Chem.FastFindRings(mh)
    rows = []
    for k, cid in enumerate(cids):
        cf = mh.GetConformer(cid)
        cen = np.array([list(cf.GetAtomPosition(i)) for i in ring]).mean(axis=0)
        mid = (np.array(list(cf.GetAtomPosition(o1)))
               + np.array(list(cf.GetAtomPosition(o2)))) / 2.0
        rows.append((float(np.linalg.norm(mid - cen)), float(res[k][1]), cid))
    emin = min(r[1] for r in rows)
    near = sorted(rows, key=lambda r: abs(r[0] - need))
    return {"mol": mh, "rows": rows, "emin": emin, "best": near[0]}


NEED, R_RING, R_CHEL = target()
print("target from 2Y2B: chelator-to-ring span %.2f A  (ring %.2f A, chelator %.2f A from Zn)"
      % (NEED, R_RING, R_CHEL))
print("")
print("%-30s %7s %6s %7s %7s %8s %9s" % (
    "molecule", "MW", "rotB", "min", "max", "best_dev", "dE_best"))

w = Chem.SDWriter(OUT)
keep = 0
for name, smi in DESIGNS:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print("%-30s %s" % (name, "SMILES failed"))
        continue
    r = spans(m, NEED)
    if r is None:
        print("%-30s %s" % (name, "no hydroxamate or embed failed"))
        continue
    v = np.array([x[0] for x in r["rows"]])
    bs, be, bcid = r["best"]
    print("%-30s %7.1f %6d %7.2f %7.2f %8.2f %9.2f" % (
        name, Descriptors.MolWt(m), Descriptors.NumRotatableBonds(m),
        v.min(), v.max(), bs - NEED, be - r["emin"]))
    out = Chem.Mol(r["mol"], confId=bcid)
    out.SetProp("_Name", name)
    out.SetProp("span", "%.3f" % bs)
    out.SetProp("span_dev", "%.3f" % (bs - NEED))
    out.SetProp("strain", "%.3f" % (be - r["emin"]))
    w.write(out, confId=bcid)
    keep += 1

print("")
print("%-30s %7s %6s %7s %7s %8s" % ("existing library", "MW", "rotB", "min", "max", "best_dev"))
for m in Chem.SDMolSupplier(EXIST, removeHs=False, sanitize=True):
    if m is None:
        continue
    name = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
    r = spans(Chem.MolFromSmiles(Chem.MolToSmiles(m)), NEED)
    if r is None:
        print("%-30s %s" % (name[:30], "skipped"))
        continue
    v = np.array([x[0] for x in r["rows"]])
    print("%-30s %7.1f %6d %7.2f %7.2f %8.2f" % (
        name[:30], Descriptors.MolWt(m), Descriptors.NumRotatableBonds(m),
        v.min(), v.max(), r["best"][0] - NEED))
w.close()
print("")
print("wrote %s (%d molecules, best-span conformer each)" % (OUT, keep))
