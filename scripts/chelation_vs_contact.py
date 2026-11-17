import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = "results/panel_corr_s%d"
SEEDS = [0, 1, 2, 3, 4]
CUT = 4.0
METALS = {"ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD"}
SKIP_RES = {"HOH", "WAT", "DOD"}
RECEPTORS = {
    "amiE": "structures/rec_9dgx_nowat_h.pdb",
    "ace_dekois": "benchmark/ace_dekois/receptor_clean.pdb",
    "ace2_dekois": "benchmark/ace2_dekois/receptor_clean.pdb",
    "adam17_dekois": "benchmark/adam17_dekois/receptor_clean.pdb",
    "hdac8": "benchmark/hdac8/receptor_clean.pdb",
    "hdac8_dekois": "benchmark/hdac8_dekois/receptor_clean.pdb",
    "qpct_dekois": "benchmark/qpct_dekois/receptor_clean.pdb",
}
ORDER = ["amiE", "ace_dekois", "ace2_dekois", "adam17_dekois",
         "hdac8", "hdac8_dekois", "qpct_dekois"]
SUB = "results/substrate_4knl_on_amiE.pdb"


def receptor(path):
    prot, met = [], []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
        if el == "H":
            continue
        resn = l[17:20].strip().upper()
        if resn in SKIP_RES:
            continue
        xyz = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
        (met if (el in METALS or resn in METALS) else prot).append(xyz)
    return np.array(prot), np.array(met)


def ligand_coords(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    m = next((x for x in sup if x is not None), None)
    if m is None:
        return None
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())
                     if m.GetAtomWithIdx(i).GetAtomicNum() > 1])


def stats(lig, prot, met):
    dp = np.linalg.norm(lig[:, None, :] - prot[None, :, :], axis=2)
    nlig_touch = int((dp < CUT).any(axis=1).sum())
    npair = int((dp < CUT).sum())
    if met.size:
        dm = np.linalg.norm(lig[:, None, :] - met[None, :, :], axis=2)
        nzn = int((dm < CUT).any(axis=1).sum())
        dmin = float(dm.min())
    else:
        nzn, dmin = 0, float("nan")
    return len(lig), nlig_touch, npair, nzn, dmin


ref = None
prot_a, met_a = receptor(RECEPTORS["amiE"])
mub = []
for l in open(SUB):
    if l.startswith("HETATM") and l[17:20].strip() == "MUB":
        if (l[76:78].strip() or "C").upper() != "H":
            mub.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
if mub:
    ref = stats(np.array(mub), prot_a, met_a)

HDR = "%-15s %-26s %5s %7s %7s %6s %7s %7s"
print(HDR % ("target", "ligand", "nHA", "nTouch", "fracT", "nPair", "nZn<4", "dZn"))
if ref:
    print(HDR % ("amiE", "MUB (crystal ref)", ref[0], ref[1],
                 "%.2f" % (ref[1] / ref[0]), ref[2], ref[3], "%.2f" % ref[4]))
    print("")

rows = {}
for t in ORDER:
    rec = RECEPTORS.get(t)
    if not rec or not os.path.exists(rec):
        print("%-15s missing receptor" % t)
        continue
    prot, met = receptor(rec)
    for s in SEEDS:
        for p in sorted(glob.glob(os.path.join(ROOT % s, t, "poses", "*.sdf*"))):
            lig = ligand_coords(p)
            if lig is None or not len(lig):
                continue
            name = os.path.basename(p).split(".")[0]
            rows.setdefault((t, name), []).append(stats(lig, prot, met))

for (t, name), v in sorted(rows.items(), key=lambda kv: (ORDER.index(kv[0][0]), kv[0][1])):
    a = np.array(v, dtype=float)
    m = a.mean(axis=0)
    print(HDR % (t, name[:26], int(m[0]), "%.1f" % m[1], "%.2f" % (m[1] / m[0]),
                 "%.1f" % m[2], "%.1f" % m[3], "%.2f" % m[4]))

print("")
print("fracT = fraction of ligand heavy atoms within %.1f A of PROTEIN (metal excluded)" % CUT)
print("nPair = protein-ligand heavy-atom pairs under cutoff; nZn<4 = ligand atoms near metal")
