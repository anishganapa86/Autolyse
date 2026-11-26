import csv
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


def read_top(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    for m in sup:
        if m is not None:
            return m
    return None


def collect(seed, target):
    p = "results/panel_corr_s%d/%s/results.csv" % (seed, target)
    out = {}
    stat = {"rows": 0, "no_pose": 0, "no_vina": 0, "best_differs": 0, "dup_name": 0}
    if not os.path.exists(p):
        return out, stat
    with open(p, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("status") != "ok":
                continue
            stat["rows"] += 1
            base = "results/panel_corr_s%d/%s/poses/%s" % (seed, target, row["id"])
            path = next((base + e for e in (".sdf.gz", ".sdf") if os.path.exists(base + e)), None)
            mol = read_top(path) if path else None
            if mol is None:
                stat["no_pose"] += 1
                continue
            if not mol.HasProp("minimizedAffinity"):
                stat["no_vina"] += 1
                continue
            v = float(mol.GetProp("minimizedAffinity"))
            best = row.get("best_vina")
            if best not in ("", None) and abs(float(best) - v) > 1e-4:
                stat["best_differs"] += 1
            if row["name"] in out:
                stat["dup_name"] += 1
                continue
            out[row["name"]] = (v, mol)
    return out, stat


sub_ids, sub = subsite_atoms(REC)
table = {t: {} for t in TARGETS}
amie_mols = {}
print("score = Vina of pose 1, read from the same pose file that supplies the geometry")
print("results.csv supplies only id and name, and its best_vina is compared against pose 1")
print("%-14s %5s %6s %8s %8s %12s %9s" % ("target", "seed", "rows", "no_pose", "no_vina", "best!=pose1", "dup_name"))
for t in TARGETS:
    for s in SEEDS:
        got, stat = collect(s, t)
        print("%-14s %5d %6d %8d %8d %12d %9d" % (t, s, stat["rows"], stat["no_pose"], stat["no_vina"], stat["best_differs"], stat["dup_name"]))
        for n, (v, m) in got.items():
            table[t].setdefault(n, []).append(v)
            if t == "amiE":
                amie_mols[(s, n)] = m
print("")

names = sorted(table["amiE"])
if not names:
    raise SystemExit("no amiE pose-1 scores found, check results.csv id column and the poses directory")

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
        m = amie_mols.get((s, n))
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
