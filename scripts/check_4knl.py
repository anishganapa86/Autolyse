import csv, glob, os
import numpy as np

SRC = "structures/4knl.pdb"
NEW = "results/substrate_4knl_on_amiE.pdb"
REC = "structures/rec_9dgx_nowat_h.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
POCKET = {"267", "268", "269", "273", "277", "280", "281", "293"}
CATAL = {"265", "266", "324", "370", "382", "384"}

ref = {}
for l in open(SRC):
    if l.startswith(("ATOM", "HETATM")) and l[21] == "F" \
            and l[17:20].strip() == "MUB" and l[12:16].strip() in RING:
        ref[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
own = np.array([ref[n] for n in RING]).mean(axis=0)
print("4knl chain F MUB ring, own frame: %.3f %.3f %.3f" % tuple(own))

for d in ("results/p2rank_4knl",):
    hits = sorted(glob.glob(os.path.join(d, "*_predictions.csv")))
    with open(hits[0]) as fh:
        print("")
        print("4knl pockets vs its OWN ligand (AmiA numbering)")
        for row in csv.DictReader(fh, skipinitialspace=True):
            row = {k.strip(): (v or "").strip() for k, v in row.items()}
            c = np.array([float(row["center_x"]), float(row["center_y"]), float(row["center_z"])])
            ids = {x.split("_")[-1] for x in row.get("residue_ids", "").split()}
            dd = float(np.linalg.norm(c - own))
            if dd < 25.0 or len(ids & POCKET) or len(ids & CATAL):
                print("  rank %2s  score %6s  d_MUB %6.2f  pocket %d/8  catalytic %d/6"
                      % (row["rank"], row["score"], dd, len(ids & POCKET), len(ids & CATAL)))

zn = None
for l in open(REC):
    if l.startswith(("ATOM", "HETATM")) and (
            l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
        zn = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        break
print("")
print("superposed 4knl ligand atoms nearest the 9DGX zinc")
rows = []
for l in open(NEW):
    if not l.startswith(("ATOM", "HETATM")) or l[76:78].strip().upper() == "H":
        continue
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    rows.append((float(np.linalg.norm(p - zn)), l[17:20].strip(), l[12:16].strip()))
for d, rn, nm in sorted(rows)[:8]:
    print("  %-4s %-4s  %.2f A" % (rn, nm, d))
