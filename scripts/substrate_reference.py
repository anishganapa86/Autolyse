import glob
import gzip
import os

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
SUB = "results/substrate_4knl_on_amiE.pdb"
PROD = "results/product_2y2b_on_amiE.pdb"
POSES = "results/panel_corr_s%d/amiE/poses/*.sdf*"
SEEDS = [0, 1, 2, 3, 4]
CUT = 4.0
SUBSITE = {62, 63, 64, 68, 72, 75, 76, 88}
METALS = {"ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD"}
SKIP = {"HOH", "WAT", "DOD"}


def read_pdb(path):
    out = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
        if el == "H":
            continue
        resn = l[17:20].strip().upper()
        if resn in SKIP:
            continue
        try:
            resi = int(l[22:26])
        except ValueError:
            resi = -1
        out.append(dict(name=l[12:16].strip(), resn=resn, chain=l[21], resi=resi,
                        el=el, het=l.startswith("HETATM"),
                        xyz=np.array([float(l[30:38]), float(l[38:46]),
                                      float(l[46:54])])))
    return out


rec = read_pdb(REC)
zn = np.array([a["xyz"] for a in rec if a["el"] in METALS or a["resn"] in METALS])
prot = [a for a in rec if not (a["el"] in METALS or a["resn"] in METALS)]
P = np.array([a["xyz"] for a in prot])
in_sub = np.array([a["resi"] in SUBSITE for a in prot])


def contacts(lig):
    d = np.linalg.norm(lig[:, None, :] - P[None, :, :], axis=2)
    close = d < CUT
    npair = int(close.sum())
    nsub = int(close[:, in_sub].sum())
    touch = int(close.any(axis=1).sum())
    dz = float(np.linalg.norm(lig[:, None, :] - zn[None, :, :], axis=2).min()) \
        if zn.size else float("nan")
    return len(lig), touch, npair, nsub, npair - nsub, dz


FMT = "%-26s %5s %7s %7s %7s %8s %8s %8s %7s"
print(FMT % ("ligand", "nHA", "fracT", "nPair", "pr/HA", "nSubsit", "nOther",
             "sub/HA", "dZn"))


def row(label, lig):
    n, touch, npair, nsub, noth, dz = contacts(lig)
    print(FMT % (label[:26], n, "%.2f" % (touch / n), "%.1f" % npair,
                 "%.2f" % (npair / n), "%.1f" % nsub, "%.1f" % noth,
                 "%.2f" % (nsub / n), "%.2f" % dz))


sub = [a for a in read_pdb(SUB) if a["het"]]
if not sub:
    raise SystemExit("no HETATM in %s" % SUB)

print("--- substrate ligand anatomy (4KNL chain F, superposed) ---")
byres = {}
for a in sub:
    byres.setdefault((a["resi"], a["resn"]), []).append(a["xyz"])
for (resi, resn), xs in sorted(byres.items()):
    X = np.array(xs)
    dz = float(np.linalg.norm(X[:, None, :] - zn[None, :, :], axis=2).min())
    print("    res %-4s %-4s  %2d heavy atoms   nearest Zn %.2f A"
          % (resi, resn, len(xs), dz))
print("")

print("--- references ---")
row("FULL muropeptide", np.array([a["xyz"] for a in sub]))
row("MUB residue only", np.array([a["xyz"] for a in sub if a["resn"] == "MUB"]))
row("peptide only (no MUB)", np.array([a["xyz"] for a in sub if a["resn"] != "MUB"]))
prod = [a for a in read_pdb(PROD) if a["het"]]
if prod:
    row("2Y2B product state", np.array([a["xyz"] for a in prod]))
print("")

print("--- docked, amiE, canonical panel (mean over seeds) ---")
acc = {}
for s in SEEDS:
    for p in sorted(glob.glob(POSES % s)):
        opener = gzip.open if p.endswith(".gz") else open
        with opener(p, "rt") as fh:
            text = fh.read()
        sup = Chem.SDMolSupplier()
        sup.SetData(text, removeHs=False, sanitize=False)
        m = next((x for x in sup if x is not None), None)
        if m is None:
            continue
        c = m.GetConformer()
        lig = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())
                        if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
        acc.setdefault(os.path.basename(p).split(".")[0], []).append(contacts(lig))

for name, v in sorted(acc.items(), key=lambda kv: -np.mean([x[2] / x[0] for x in kv[1]])):
    a = np.array(v, dtype=float).mean(axis=0)
    print(FMT % (name[:26], int(a[0]), "%.2f" % (a[1] / a[0]), "%.1f" % a[2],
                 "%.2f" % (a[2] / a[0]), "%.1f" % a[3], "%.1f" % a[4],
                 "%.2f" % (a[3] / a[0]), "%.2f" % a[5]))

print("")
print("subsite residues used: %s" % sorted(SUBSITE))
print("nSubsit/nOther = protein-ligand heavy-atom pairs under %.1f A, split by subsite" % CUT)
