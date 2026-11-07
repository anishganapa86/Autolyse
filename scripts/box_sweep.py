import os, subprocess, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid, poses
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
SRC = "results/designs_r4_protstates.sdf"
OUT = "results/box_sweep"
LIGS = ["mannac_o3_hydroxamate__anion", "glcnac_o4_hydroxamate__neutral",
        "glcnbutanoyl_o3_hydroxamate__neutral", "thio_glc_o3_hydroxamate__neutral"]
CENTER = (9.082, 62.821, 95.887)
EDGES = [13, 16, 20, 26]
EXHS = [8, 32]
SEEDS = [0, 1, 2, 3, 4]

os.makedirs(OUT, exist_ok=True)
sdf = os.path.join(OUT, "ligands.sdf")
if not os.path.exists(sdf):
    w = Chem.SDWriter(sdf)
    n = 0
    for m in Chem.SDMolSupplier(SRC, removeHs=False, sanitize=False):
        if m is not None and m.HasProp("_Name") and m.GetProp("_Name") in LIGS:
            w.write(m)
            n += 1
    w.close()
    print("ligands written: %d" % n)

for e in EDGES:
    with open(os.path.join(OUT, "box_%d.txt" % e), "w") as fh:
        fh.write("center_x = %.3f\ncenter_y = %.3f\ncenter_z = %.3f\n"
                 "size_x = %d\nsize_y = %d\nsize_z = %d\n" % (CENTER + (e, e, e)))

todo = [(e, x, s) for e in EDGES for x in EXHS for s in SEEDS]
failed = []
for e, x, s in todo:
    dst = os.path.join(OUT, "b%d_e%d_s%d.sdf.gz" % (e, x, s))
    if os.path.exists(dst):
        continue
    print("running box %d exh %d seed %d ..." % (e, x, s))
    r = subprocess.run(
        ["gnina", "-r", REC, "-l", sdf, "--config", os.path.join(OUT, "box_%d.txt" % e),
         "--exhaustiveness", str(x), "--num_modes", "9", "--seed", str(s),
         "-o", dst, "--cpu", "1"],
        stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if r.returncode != 0:
        failed.append((e, x, s, r.stderr.decode()[-200:]))
        if os.path.exists(dst):
            os.remove(dst)

ref = ref_centroid()
rows = {}
for e, x, s in todo:
    dst = os.path.join(OUT, "b%d_e%d_s%d.sdf.gz" % (e, x, s))
    if not os.path.exists(dst):
        continue
    for m in poses(dst):
        cen = ring_centroid(m)
        if cen is None:
            continue
        nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
        rows.setdefault((nm, e, x), []).append(float(np.linalg.norm(cen - ref)))

print("")
print("=" * 88)
print("%-38s %5s %5s %6s %7s %7s %7s %6s" % (
    "ligand", "box", "exh", "n", "best", "p05", "median", "n<1.5"))
for nm in LIGS:
    for e in EDGES:
        for x in EXHS:
            a = rows.get((nm, e, x))
            if not a:
                continue
            a = np.array(a)
            print("%-38s %5d %5d %6d %7.3f %7.3f %7.3f %6d" % (
                nm, e, x, a.size, a.min(), np.percentile(a, 5), np.median(a),
                int((a < 1.5).sum())))

with open(os.path.join(OUT, "gates.csv"), "w") as fh:
    fh.write("ligand,box,exh,n,best,p05,median,n_under_1p5\n")
    for (nm, e, x), a in sorted(rows.items()):
        a = np.array(a)
        fh.write("%s,%d,%d,%d,%.4f,%.4f,%.4f,%d\n" % (
            nm, e, x, a.size, a.min(), np.percentile(a, 5), np.median(a),
            int((a < 1.5).sum())))

if failed:
    print("")
    print("failed runs: %d" % len(failed))
    for e, x, s, msg in failed[:6]:
        print("  box %d exh %d seed %d: %s" % (e, x, s, msg.strip().replace("\n", " ")[:120]))
print("")
print("wrote %s/gates.csv" % OUT)
