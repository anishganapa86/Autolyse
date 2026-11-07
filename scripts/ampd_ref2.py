import itertools
import numpy as np

SRC = "structures/2y2b.pdb"
TGT = "structures/rec_9dgx_nowat_h.pdb"
OUT = "results/product_2y2b_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
CHEL = ["OXT", "O"]
HIS = ["CB", "CG", "ND1", "CD2", "CE1", "NE2"]
ASP = ["CB", "CG", "OD1", "OD2"]
MAP = [("34", "60", HIS), ("154", "165", HIS), ("164", "179", ASP)]


def rows(path):
    out = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[16] not in (" ", "A"):
            continue
        out.append({"line": l, "name": l[12:16].strip(), "resn": l[17:20].strip(),
                    "ch": l[21], "resi": l[22:27].strip(), "el": l[76:78].strip().upper(),
                    "xyz": np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])})
    return out


def kabsch(P, Q):
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def pick(rs, ch, resi, name):
    hit = [r for r in rs if r["ch"] == ch and r["resi"] == resi and r["name"] == name]
    return hit[0]["xyz"] if hit else None


src, tgt = rows(SRC), rows(TGT)
tzn = next(r["xyz"] for r in tgt if r["el"] == "ZN" or r["name"].upper() == "ZN")
szn = next(r["xyz"] for r in src if (r["el"] == "ZN" or r["name"].upper() == "ZN")
           and r["resi"] == "203")

best = None
for swap in (False, True):
    P, Q, used = [szn], [tzn], ["ZN"]
    for sresi, tresi, names in MAP:
        for n in names:
            tn = n
            if swap and names is ASP and n in ("OD1", "OD2"):
                tn = "OD2" if n == "OD1" else "OD1"
            a, b = pick(src, "A", sresi, n), pick(tgt, "A", tresi, tn)
            if a is None or b is None:
                continue
            P.append(a)
            Q.append(b)
            used.append("%s%s.%s->%s" % (names is ASP and "D" or "H", sresi, n, tn))
    P, Q = np.array(P), np.array(Q)
    R, t = kabsch(P, Q)
    rms = float(np.sqrt((((P @ R.T) + t - Q) ** 2).sum(axis=1).mean()))
    print("%-18s %2d atoms   RMSD %.3f A" % ("OD swapped" if swap else "direct", len(P), rms))
    if best is None or rms < best[0]:
        best = (rms, R, t, len(P))

rms, R, t, n = best
print("")
print("using the better fit: %d atoms, RMSD %.3f A" % (n, rms))
for sresi, tresi, names in MAP:
    a = pick(src, "A", sresi, names[2])
    print("  2y2b %-5s %-4s -> 9dgx %-5s   %.2f A after fit"
          % (sresi, names[2], tresi, np.linalg.norm(R @ a + t - pick(tgt, "A", tresi, names[2]))))

ah0 = [r for r in src if r["resn"] == "AH0" and r["resi"] == "201" and r["el"] != "H"]
nm = {r["name"]: r["xyz"] for r in ah0}
cen = R @ np.array([nm[x] for x in RING]).mean(axis=0) + t
mid = R @ np.array([nm[x] for x in CHEL]).mean(axis=0) + t
print("")
print("placed AH0: ring %.3f %.3f %.3f   r = %.2f A   chelator midpoint %.2f A from Zn"
      % (cen[0], cen[1], cen[2], np.linalg.norm(cen - tzn), np.linalg.norm(mid - tzn)))

old = "results/substrate_2y2b_on_amiE.pdb"
try:
    pts = {}
    for l in open(old):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "AH0" \
                and l[12:16].strip() in RING:
            pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if len(pts) == 6:
        oc = np.array([pts[x] for x in RING]).mean(axis=0)
        print("  old scrambled placement was %.2f A away" % np.linalg.norm(cen - oc))
except OSError:
    pass
for label, path, resn in (("4knl MUB", "results/substrate_4knl_on_amiE.pdb", "MUB"),
                          ("hand-built", "results/substrate_on_amiE.pdb", "AH0")):
    pts = {}
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == resn \
                and l[12:16].strip() in RING:
            pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if len(pts) == 6:
        c = np.array([pts[x] for x in RING]).mean(axis=0)
        print("  vs %-11s %.2f A" % (label, np.linalg.norm(cen - c)))

with open(OUT, "w") as fh:
    fh.write("REMARK  2y2b AH0 on %s by explicit side-chain superposition, %d atoms, RMSD %.3f A\n"
             % (TGT, n, rms))
    for r in ah0:
        p = R @ r["xyz"] + t
        fh.write(r["line"][:30] + "%8.3f%8.3f%8.3f" % (p[0], p[1], p[2]) + r["line"][54:])
    fh.write("END\n")
print("wrote %s" % OUT)

res = {}
for r in tgt:
    if r["el"] in ("H", "ZN"):
        continue
    res.setdefault((r["ch"], r["resi"], r["resn"]), []).append(r["xyz"])
pts = [R @ nm[x] + t for x in RING]
print("")
print("residues within 4.5 A of the placed AH0 ring:")
for d, k in sorted((min(float(np.linalg.norm(a - q)) for a in v for q in pts), k)
                   for k, v in res.items()):
    if d < 4.5:
        print("  %-14s %.2f%s" % ("%s %s%s" % (k[2], k[0], k[1]), d,
                                  "   <-- TIGHT" if d < 2.9 else ""))
