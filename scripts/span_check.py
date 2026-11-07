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
NCONF = 300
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
print("Zn to gate span: %.2f A" % span)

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
            c = m.GetConformer()
            best = None
            for a in m.GetAtoms():
                if a.GetAtomicNum() != 8:
                    continue
                p = np.array(list(c.GetAtomPosition(a.GetIdx())))
                d = float(np.linalg.norm(p - zn))
                if best is None or d < best[0]:
                    best = (d, a.GetIdx(), p)
            if best is None or best[0] > 3.0:
                continue
            obs.setdefault(nm, []).append({
                "coord": best[0], "idx": best[1],
                "internal": float(np.linalg.norm(best[2] - cen)),
                "gate": float(np.linalg.norm(cen - gate))})

print("")
print("observed in the w=-1.00 poses (coordinating, Zn-O < 3.0 A)")
print("%-38s %6s %8s %9s %9s %8s" % ("ligand", "n", "ZnO_med", "span_med", "span_max", "gate_min"))
modal = {}
for nm in LIGS:
    rs = obs.get(nm)
    if not rs:
        print("%-38s %6s" % (nm, "none"))
        continue
    idxs = {}
    for r in rs:
        idxs[r["idx"]] = idxs.get(r["idx"], 0) + 1
    modal[nm] = max(idxs, key=idxs.get)
    print("%-38s %6d %8.2f %9.2f %9.2f %8.2f" % (
        nm, len(rs), np.median([r["coord"] for r in rs]),
        np.median([r["internal"] for r in rs]), max(r["internal"] for r in rs),
        min(r["gate"] for r in rs)))

print("")
print("achievable internal span over %d generated conformers" % NCONF)
print("%-38s %10s %10s %10s %10s" % ("ligand", "span_max", "required", "deficit", "feasible"))
for m in Chem.SDMolSupplier(LIG, removeHs=False, sanitize=True):
    if m is None:
        continue
    nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
    if nm not in LIGS:
        continue
    idx = modal.get(nm)
    if idx is None:
        print("%-38s %10s" % (nm, "no modal O"))
        continue
    mh = Chem.AddHs(m, addCoords=True)
    cids = AllChem.EmbedMultipleConfs(mh, numConfs=NCONF, randomSeed=0xf00d,
                                      useRandomCoords=True)
    if not len(cids):
        print("%-38s %10s" % (nm, "embed failed"))
        continue
    try:
        AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=500)
    except Exception:
        try:
            AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=500)
        except Exception:
            pass
    Chem.FastFindRings(mh)
    best = 0.0
    for cid in cids:
        conf = mh.GetConformer(cid)
        rings = [r for r in mh.GetRingInfo().AtomRings() if len(r) == 6]
        pick = None
        for r in rings:
            nums = [mh.GetAtomWithIdx(i).GetAtomicNum() for i in r]
            if nums.count(6) == 5 and (nums.count(8) + nums.count(16)) == 1:
                pick = r
                break
            if pick is None:
                pick = r
        if pick is None:
            continue
        cen = np.array([list(conf.GetAtomPosition(i)) for i in pick]).mean(axis=0)
        p = np.array(list(conf.GetAtomPosition(idx)))
        best = max(best, float(np.linalg.norm(p - cen)))
    req = span - 2.1
    print("%-38s %10.2f %10.2f %10.2f %10s" % (
        nm, best, req, best - req, "yes" if best >= req else "NO"))
