import numpy as np

TGT = "structures/rec_9dgx_nowat_h.pdb"
OUT = "results/substrate_corrected.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
TARGET_R = 7.48
SRCS = [("hand-built", "results/substrate_on_amiE.pdb", "AH0"),
        ("4knl", "results/substrate_4knl_on_amiE.pdb", "MUB"),
        ("ampd", "results/substrate_2y2b_on_amiE.pdb", "AH0")]


def load(path, resn):
    pts, allat = {}, []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[76:78].strip().upper() == "H":
            continue
        p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        allat.append((l, p))
        if l[17:20].strip() == resn and l[12:16].strip() in RING:
            pts[l[12:16].strip()] = p
    return pts, allat


tgt = []
zn = None
for l in open(TGT):
    if not l.startswith(("ATOM", "HETATM")):
        continue
    el = l[76:78].strip().upper()
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if el == "ZN" or l[12:16].strip().upper() == "ZN":
        zn = p
        continue
    if el == "H":
        continue
    tgt.append(((l[21], l[22:27].strip(), l[17:20].strip()), p))

cens = {}
for label, path, resn in SRCS:
    try:
        pts, _ = load(path, resn)
    except OSError:
        print("%-12s missing" % label)
        continue
    if len(pts) != 6:
        print("%-12s ring incomplete" % label)
        continue
    c = np.array([pts[n] for n in RING]).mean(axis=0)
    cens[label] = c
    print("%-12s ring centroid %.3f %.3f %.3f   r = %.2f A" % (label, c[0], c[1], c[2],
                                                               np.linalg.norm(c - zn)))

print("")
print("angles between ring directions as seen from the Zn")
keys = list(cens)
for i in range(len(keys)):
    for j in range(i + 1, len(keys)):
        u = cens[keys[i]] - zn
        v = cens[keys[j]] - zn
        ang = np.degrees(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)))
        print("  %-12s vs %-12s  %5.1f deg   %.2f A apart"
              % (keys[i], keys[j], ang, np.linalg.norm(u - v)))

if "4knl" not in cens:
    raise SystemExit("need the 4knl reference")
u = cens["4knl"] - zn
newc = zn + u / np.linalg.norm(u) * TARGET_R
shift = newc - cens["4knl"]
print("")
print("radial correction of the 4knl ring to r = %.2f A" % TARGET_R)
print("  moves the ring %.2f A   new centroid %.3f %.3f %.3f"
      % (np.linalg.norm(shift), newc[0], newc[1], newc[2]))

_, allat = load("results/substrate_4knl_on_amiE.pdb", "MUB")
with open(OUT, "w") as fh:
    fh.write("REMARK  4knl ligand translated %.2f A so the MurNAc ring sits at r=%.2f A\n"
             % (np.linalg.norm(shift), TARGET_R))
    fh.write("REMARK  radius from 2y2b zinc-bound AH0; direction from the 4knl superposition\n")
    for l, p in allat:
        q = p + shift
        fh.write(l[:30] + "%8.3f%8.3f%8.3f" % (q[0], q[1], q[2]) + l[54:])
    fh.write("END\n")
print("  wrote %s" % OUT)

res = {}
for k, p in tgt:
    res.setdefault(k, []).append(p)
pts = [cens["4knl"] + shift + (np.array([0.0, 0.0, 0.0]))]
ringpts = [load("results/substrate_4knl_on_amiE.pdb", "MUB")[0][n] + shift for n in RING]
print("")
print("residues within 4.5 A of the corrected MurNAc ring:")
rows = sorted((min(float(np.linalg.norm(a - q)) for a in v for q in ringpts), k)
              for k, v in res.items())
for d, k in rows:
    if d < 4.5:
        flag = "  <-- TIGHT" if d < 3.0 else ""
        print("  %-14s %.2f%s" % ("%s %s%s" % (k[2], k[0], k[1]), d, flag))
