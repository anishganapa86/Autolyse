import csv
import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SUB = {"62", "63", "64", "68", "72", "75", "76", "88"}
TARGETS = ["amiE", "ace_dekois", "ace2_dekois", "adam17_dekois",
           "hdac8", "hdac8_dekois", "qpct_dekois"]
SEEDS = [0, 1, 2, 3, 4]
REC = "structures/rec_9dgx_nowat_h.pdb"


def subsite_atoms(path):
    ids, out = [], []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        if l[22:27].strip() in SUB and l[12:16].strip()[0] != "H":
            ids.append(l[22:27].strip())
            out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(ids), np.array(out)


def scores(seed, target):
    p = "results/panel_corr_s%d/%s/results.csv" % (seed, target)
    if not os.path.exists(p):
        return {}
    out = {}
    with open(p, newline="") as fh:
        for row in csv.DictReader(fh):
            v = row.get("top_vina") or row.get("best_vina") or ""
            if v not in ("", None):
                out[row["name"]] = float(v)
    return out


def top_pose(seed, name):
    hits = []
    for ext in ("sdf.gz", "sdf"):
        for d in ("poses/", ""):
            hits += glob.glob("results/panel_corr_s%d/amiE/%s*%s*.%s" % (seed, d, name, ext))
    if not hits:
        return None
    path = sorted(hits)[0]
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    for m in sup:
        if m is not None:
            return m
    return None


sub_ids, sub = subsite_atoms(REC)
table = {t: {} for t in TARGETS}
for t in TARGETS:
    for s in SEEDS:
        for n, v in scores(s, t).items():
            table[t].setdefault(n, []).append(v)

names = sorted(table["amiE"])
if not names:
    raise SystemExit("no amiE scores found, check results.csv name column")

print("subsite: %d heavy atoms across %d residues" % (len(sub), len(set(sub_ids))))
print("")
print("%-24s %8s %8s %8s %6s %7s" % ("ligand", "amiE", "best_off", "delta", "nsub", "seeds"))
rows = []
for n in names:
    a = table["amiE"][n]
    offs = [np.mean(table[t][n]) for t in TARGETS[1:] if n in table[t] and table[t][n]]
    if not offs:
        continue
    am, bo = float(np.mean(a)), float(min(offs))
    nsub = []
    for s in SEEDS:
        m = top_pose(s, n)
        if m is None:
            continue
        c = m.GetConformer()
        pos = np.array([list(c.GetAtomPosition(i))
                        for i in range(m.GetNumAtoms())
                        if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
        d = np.linalg.norm(pos[:, None, :] - sub[None, :, :], axis=2)
        nsub.append(len(set(sub_ids[d.min(axis=0) < 4.5])))
    rows.append((am - bo, n, am, bo, float(np.mean(nsub)) if nsub else -1.0, len(a)))

for delta, n, am, bo, nsub, k in sorted(rows):
    print("%-24s %8.2f %8.2f %8.2f %6.1f %7d" % (n, am, bo, delta, nsub, k))
print("")
print("delta < 0 means amiE scores better than every off-target")
