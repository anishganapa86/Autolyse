import numpy as np

SRC = "structures/2y2b.pdb"
TGT = "structures/rec_9dgx_nowat_h.pdb"
OUT = "results/substrate_2y2b_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
CHEL = ["OXT", "O"]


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


src, tgt = rows(SRC), rows(TGT)
zs = next(r for r in src if (r["el"] == "ZN" or r["name"].upper() == "ZN")
          and r["resi"] == "203")
ah0 = [r for r in src if r["resn"] == "AH0" and r["resi"] == "201" and r["el"] != "H"]
nm = {r["name"]: r["xyz"] for r in ah0}

cen = np.array([nm[x] for x in RING]).mean(axis=0)
mid = np.array([nm[x] for x in CHEL]).mean(axis=0)
print("2y2b internal geometry, zinc BOUND")
print("  chelating O midpoint to Zn      %.2f A" % np.linalg.norm(mid - zs["xyz"]))
print("  ring centroid to Zn             %.2f A" % np.linalg.norm(cen - zs["xyz"]))
print("  REQUIRED INTERNAL SPAN          %.2f A   (chelator midpoint to ring centroid)"
      % np.linalg.norm(mid - cen))

coord = sorted((float(np.linalg.norm(r["xyz"] - zs["xyz"])), r)
               for r in src if r["el"] in ("N", "O") and r["resn"] not in ("AH0", "HOH")
               and float(np.linalg.norm(r["xyz"] - zs["xyz"])) < 2.6)
print("")
print("2y2b zinc shell:")
for d, r in coord:
    print("  %-4s %s%-5s %-4s  %.2f A" % (r["resn"], r["ch"], r["resi"], r["name"], d))

tzn = next(r for r in tgt if r["el"] == "ZN" or r["name"].upper() == "ZN")
TRI = [("60", "ND1"), ("165", "ND1"), ("179", "OD2")]
tpts = [tzn["xyz"]]
for resi, an in TRI:
    tpts.append(next(r["xyz"] for r in tgt if r["resi"] == resi and r["name"] == an))
spts = [zs["xyz"]] + [r["xyz"] for d, r in coord[:3]]
if len(coord) < 3:
    raise SystemExit("only %d zinc ligands found in 2y2b" % len(coord))
P, Q = np.array(spts), np.array(tpts)
R, t = kabsch(P, Q)
fit = float(np.sqrt((((P @ R.T) + t - Q) ** 2).sum(axis=1).mean()))
print("")
print("local active-site superposition on Zn + 3 ligands: RMSD %.2f A" % fit)

with open(OUT, "w") as fh:
    fh.write("REMARK  2y2b AH0 placed in %s frame by Zn-shell superposition, fit %.2f A\n"
             % (TGT, fit))
    for r in ah0:
        p = R @ r["xyz"] + t
        fh.write(r["line"][:30] + "%8.3f%8.3f%8.3f" % (p[0], p[1], p[2]) + r["line"][54:])
    fh.write("END\n")
newcen = R @ cen + t
print("placed AH0 ring centroid %.3f %.3f %.3f   %.2f A from 9DGX Zn"
      % (newcen[0], newcen[1], newcen[2], np.linalg.norm(newcen - tzn["xyz"])))

for label, path, resn in (("hand-built", "results/substrate_on_amiE.pdb", "AH0"),
                          ("4knl MUB", "results/substrate_4knl_on_amiE.pdb", "MUB")):
    pts = {}
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == resn \
                and l[12:16].strip() in RING:
            pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if len(pts) == 6:
        c = np.array([pts[n] for n in RING]).mean(axis=0)
        print("  vs %-11s ring: %.2f A apart" % (label, np.linalg.norm(newcen - c)))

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
        print("  %-14s %.2f" % ("%s %s%s" % (k[2], k[0], k[1]), d))
