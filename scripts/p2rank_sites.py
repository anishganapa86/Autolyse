import csv, glob, os, sys
import numpy as np

REC = "structures/rec_9dgx_nowat_h.pdb"
NEW = "results/substrate_4knl_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
POCKET = {"62", "63", "64", "68", "72", "75", "76", "88"}
CATAL = {"60", "61", "119", "165", "177", "179"}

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
print("Zn   %.3f %.3f %.3f" % tuple(zn))
print("MUB  %.3f %.3f %.3f   %.2f A apart" % (mub[0], mub[1], mub[2], np.linalg.norm(mub - zn)))

for d in sys.argv[1:]:
    hits = sorted(glob.glob(os.path.join(d, "*_predictions.csv")))
    print("")
    print("=" * 76)
    print(d)
    if not hits:
        print("  no predictions csv")
        continue
    with open(hits[0]) as fh:
        for row in csv.DictReader(fh, skipinitialspace=True):
            row = {k.strip(): (v or "").strip() for k, v in row.items()}
            c = np.array([float(row["center_x"]), float(row["center_y"]), float(row["center_z"])])
            ids = {x.split("_")[-1] for x in row.get("residue_ids", "").split()}
            print("  rank %2s  score %6s  atoms %3s  d_Zn %6.2f  d_MUB %6.2f  pocket-res %d/8  catalytic %d/6"
                  % (row["rank"], row["score"], row.get("surf_atoms", "?"),
                     np.linalg.norm(c - zn), np.linalg.norm(c - mub),
                     len(ids & POCKET), len(ids & CATAL)))
