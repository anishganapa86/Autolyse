import gzip, os, subprocess, sys
import numpy as np
from rdkit import Chem, RDLogger
sys.path.insert(0, "scripts")
from gate_on_sdf import ref_centroid, ring_centroid
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
LIG = "results/box_sweep/ligands.sdf"
PROBE = "results/box_sweep/b13_e8_s0.sdf.gz"
OUT = "results/zn_term"
CFG = "configs"
LIGS = ["mannac_o3_hydroxamate__anion", "glcnac_o4_hydroxamate__neutral",
        "glcnbutanoyl_o3_hydroxamate__neutral", "thio_glc_o3_hydroxamate__neutral"]
WEIGHTS = [0.0, -0.25, -0.5, -1.0]
EXHS = [8, 32]
SEEDS = [0, 1, 2, 3, 4]
O_OFF = -0.9
O_W = 0.3

BASE = """-0.035579 gauss(o=0,_w=0.5,_c=8)
-0.005156 gauss(o=3,_w=2,_c=8)
0.840245 repulsion(o=0,_c=8)
-0.035069 hydrophobic(g=0.5,_b=1.5,_c=8)
-0.587439 non_dir_h_bond(g=-0.7,_b=0,_c=8)
1.923 num_tors_div
"""

os.makedirs(OUT, exist_ok=True)
os.makedirs(CFG, exist_ok=True)

zn = None
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[76:78].strip().upper() == "ZN" or line[12:16].strip().upper() == "ZN":
        zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        break
if zn is None:
    sys.exit("no zinc in %s" % REC)
gate = ref_centroid()
mid = (zn + gate) / 2.0

BOXES = [("zn13", zn, 13), ("mid18", mid, 18)]
for tag, c, e in BOXES:
    with open(os.path.join(OUT, "box_%s.txt" % tag), "w") as fh:
        fh.write("center_x = %.3f\ncenter_y = %.3f\ncenter_z = %.3f\n"
                 "size_x = %d\nsize_y = %d\nsize_z = %d\n" % (tuple(c) + (e, e, e)))


def tag_of(w):
    return "w%03d" % int(round(abs(w) * 100))


for w in WEIGHTS:
    path = os.path.join(CFG, "score_zn_%s.txt" % tag_of(w))
    with open(path, "w") as fh:
        fh.write(BASE)
        if w != 0.0:
            fh.write("%.6f atom_type_gaussian(t1=Zinc,t2=OxygenXSAcceptor,o=%.2f,_w=%.2f,_c=8)\n"
                     % (w, O_OFF, O_W))
            fh.write("%.6f atom_type_gaussian(t1=Zinc,t2=OxygenXSDonorAcceptor,o=%.2f,_w=%.2f,_c=8)\n"
                     % (w, O_OFF, O_W))


def affinities(scorefile):
    r = subprocess.run(
        ["gnina", "-r", REC, "-l", PROBE, "--score_only", "--cnn_scoring", "none",
         "--custom_scoring", scorefile],
        capture_output=True, text=True)
    return [l.split()[1] for l in r.stdout.splitlines() if l.startswith("Affinity:")]


a0 = affinities(os.path.join(CFG, "score_zn_w000.txt"))
a5 = affinities(os.path.join(CFG, "score_zn_w050.txt"))
print("validation: %d scored at w=0, %d at w=-0.5" % (len(a0), len(a5)))
if not a0 or not a5:
    sys.exit("score_only produced nothing, check the scoring file syntax")
if a0 == a5:
    sys.exit("*** term is inert, affinities identical, atom types or syntax wrong ***")
print("term fires, first three: w0 %s -> w-0.5 %s" % (a0[:3], a5[:3]))

for btag, _, _ in BOXES:
    for w in WEIGHTS:
        for x in EXHS:
            for s in SEEDS:
                dst = os.path.join(OUT, "%s_%s_e%d_s%d.sdf.gz" % (btag, tag_of(w), x, s))
                if os.path.exists(dst):
                    continue
                print("running %s %s exh %d seed %d ..." % (btag, tag_of(w), x, s))
                r = subprocess.run(
                    ["gnina", "-r", REC, "-l", LIG,
                     "--config", os.path.join(OUT, "box_%s.txt" % btag),
                     "--custom_scoring", os.path.join(CFG, "score_zn_%s.txt" % tag_of(w)),
                     "--cnn_scoring", "none", "--exhaustiveness", str(x),
                     "--num_modes", "9", "--seed", str(s), "-o", dst, "--cpu", "1"],
                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                if r.returncode != 0 and os.path.exists(dst):
                    os.remove(dst)


def heavy(m):
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx()))
                     for a in m.GetAtoms() if a.GetAtomicNum() > 1])


def rms(a, b):
    if a.shape != b.shape:
        return float("nan")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


pool = {}
for btag, _, _ in BOXES:
    for w in WEIGHTS:
        for x in EXHS:
            for s in SEEDS:
                dst = os.path.join(OUT, "%s_%s_e%d_s%d.sdf.gz" % (btag, tag_of(w), x, s))
                if not os.path.exists(dst):
                    continue
                seen = {}
                with gzip.open(dst, "rb") as fh:
                    for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False):
                        if m is None:
                            continue
                        try:
                            m.UpdatePropertyCache(strict=False)
                            Chem.FastFindRings(m)
                        except Exception:
                            continue
                        nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
                        seen[nm] = seen.get(nm, 0) + 1
                        cen = ring_centroid(m)
                        if cen is None:
                            continue
                        c = m.GetConformer()
                        dmin = 99.0
                        for a in m.GetAtoms():
                            if a.GetAtomicNum() != 8:
                                continue
                            p = np.array(list(c.GetAtomPosition(a.GetIdx())))
                            dmin = min(dmin, float(np.linalg.norm(p - zn)))
                        pool.setdefault((nm, btag, w, x), []).append({
                            "gate": float(np.linalg.norm(cen - gate)), "seed": s,
                            "mode": seen[nm], "zn": dmin, "xyz": heavy(m)})

print("")
print("=" * 104)
print("%-30s %6s %7s %4s %7s %7s %6s %7s %6s %7s" % (
    "ligand", "box", "w", "exh", "best", "p05", "n<1.5", "znO_med", "seeds", "cluster"))
for nm in LIGS:
    for btag, _, _ in BOXES:
        for w in WEIGHTS:
            for x in EXHS:
                rs = pool.get((nm, btag, w, x))
                if not rs:
                    continue
                g = np.array([r["gate"] for r in rs])
                coord = [r["zn"] for r in rs if r["zn"] < 3.5]
                znmed = np.median(coord) if coord else float("nan")
                hits = [r for r in rs if r["gate"] < 1.5 and r["mode"] <= 3]
                nseed = len(set(r["seed"] for r in hits))
                clust = 0
                for i, a in enumerate(hits):
                    n = 1 + sum(1 for j, b in enumerate(hits)
                                if j != i and rms(a["xyz"], b["xyz"]) < 2.0)
                    clust = max(clust, n)
                print("%-30s %6s %7.2f %4d %7.3f %7.3f %6d %7.2f %6d %7d" % (
                    nm, btag, w, x, g.min(), np.percentile(g, 5),
                    int((g < 1.5).sum()), znmed, nseed, clust))
print("")
print("znO_med = median nearest-oxygen-to-Zn over coordinating poses (<3.5 A)")
