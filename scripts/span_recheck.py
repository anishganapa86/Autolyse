import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
NEW = "results/substrate_4knl_on_amiE.pdb"
LIG = "results/box_sweep/ligands.sdf"
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
NCONF = 500
COORD = 2.0

zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and (
            l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        break
pts = {}
for l in open(NEW):
    if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "MUB" \
            and l[12:16].strip() in RING:
        pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
mub = np.array([pts[n] for n in RING]).mean(axis=0)
span = float(np.linalg.norm(mub - zn))
need = span - COORD
print("experimental Zn-to-MurNAc span  %.2f A" % span)
print("required internal span          %.2f A  (collinear, Zn-O at %.1f A)" % (need, COORD))
print("")
print("%-38s %8s %8s %8s %7s %10s" % ("ligand", "spanmin", "spanmax", "deficit", "n>=req", "dE_at_req"))
for m in Chem.SDMolSupplier(LIG, removeHs=False, sanitize=True):
    if m is None:
        continue
    nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
    hits = m.GetSubstructMatches(PAT)
    if not hits:
        print("%-38s %8s" % (nm, "no hydroxamate"))
        continue
    o1, o2 = hits[0][1], hits[0][3]
    mh = Chem.AddHs(m, addCoords=True)
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=NCONF, randomSeed=0xf00d,
                                           useRandomCoords=True))
    if not cids:
        print("%-38s %8s" % (nm, "embed failed"))
        continue
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
    except Exception:
        print("%-38s %8s" % (nm, "mmff failed"))
        continue
    Chem.FastFindRings(mh)
    pick = None
    for r in mh.GetRingInfo().AtomRings():
        if len(r) != 6:
            continue
        nums = [mh.GetAtomWithIdx(i).GetAtomicNum() for i in r]
        if nums.count(6) == 5 and (nums.count(8) + nums.count(16)) == 1:
            pick = r
            break
        if pick is None:
            pick = r
    rows = []
    for k, cid in enumerate(cids):
        conf = mh.GetConformer(cid)
        cen = np.array([list(conf.GetAtomPosition(i)) for i in pick]).mean(axis=0)
        mp = (np.array(list(conf.GetAtomPosition(o1)))
              + np.array(list(conf.GetAtomPosition(o2)))) / 2.0
        rows.append((float(np.linalg.norm(mp - cen)), float(res[k][1])))
    emin = min(r[1] for r in rows)
    ok = [r for r in rows if r[0] >= need]
    smax = max(r[0] for r in rows)
    de = ("%10.2f" % (min(r[1] for r in ok) - emin)) if ok else "%10s" % "unreachable"
    print("%-38s %8.2f %8.2f %8.2f %7d %s" % (
        nm, min(r[0] for r in rows), smax, smax - need, len(ok), de))
