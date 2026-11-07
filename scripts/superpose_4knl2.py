import numpy as np

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())
SKIP = {"HOH", "DOD", "WAT"}
TGT = "structures/rec_9dgx_nowat_h.pdb"
SRC = "structures/4knl.pdb"
OUT = "results/substrate_4knl_on_amiE.pdb"
OLD = "results/substrate_on_amiE.pdb"
OFFSET = 205


def parse(path):
    rows = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[16] not in (" ", "A"):
            continue
        rows.append({"line": l, "name": l[12:16].strip(), "resn": l[17:20].strip(),
                     "ch": l[21], "resi": l[22:27].strip(), "el": l[76:78].strip().upper(),
                     "xyz": np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])})
    return rows


def kabsch(P, Q):
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


tgt, src = parse(TGT), parse(SRC)
zn = next(r["xyz"] for r in tgt if r["el"] == "ZN" or r["name"].upper() == "ZN")
tca = {}
for r in tgt:
    if r["name"] == "CA" and r["resn"] in AA:
        try:
            tca[int(r["resi"])] = r["xyz"]
        except ValueError:
            pass

nres = {}
for r in src:
    if r["resn"] in AA:
        nres.setdefault(r["ch"], set()).add(r["resi"])
prot = {c for c, s in nres.items() if len(s) >= 50}
ligch = sorted(set(r["ch"] for r in src) - prot)

best = None
for pc in sorted(prot):
    P, Q = [], []
    for r in src:
        if r["ch"] != pc or r["name"] != "CA" or r["resn"] not in AA:
            continue
        try:
            k = int(r["resi"]) - OFFSET
        except ValueError:
            continue
        if k in tca:
            P.append(r["xyz"])
            Q.append(tca[k])
    if len(P) < 50:
        continue
    P, Q = np.array(P), np.array(Q)
    R, t = kabsch(P, Q)
    rms = float(np.sqrt((((P @ R.T) + t - Q) ** 2).sum(axis=1).mean()))
    for lc in ligch:
        pts = [R @ r["xyz"] + t for r in src
               if r["ch"] == lc and r["resn"] not in SKIP and r["el"] != "H"]
        if not pts:
            continue
        d = min(float(np.linalg.norm(p - zn)) for p in pts)
        print("prot %s (CA %d, RMSD %.2f) + lig %s -> nearest atom %.2f A from Zn"
              % (pc, len(P), rms, lc, d))
        if best is None or d < best[0]:
            best = (d, pc, lc, R, t, rms, len(P))

d0, pc, lc, R, t, rms, n = best
print("")
print("chose protein %s + ligand %s   CA %d   RMSD %.2f A   closest ligand atom %.2f A from Zn"
      % (pc, lc, n, rms, d0))

lig = [r for r in src if r["ch"] == lc and r["resn"] not in SKIP and r["el"] != "H"]
with open(OUT, "w") as fh:
    fh.write("REMARK  %s chain %s superposed on %s via chain %s, +%d offset\n"
             % (SRC, lc, TGT, pc, OFFSET))
    fh.write("REMARK  %d CA pairs, RMSD %.2f A\n" % (n, rms))
    for r in lig:
        p = R @ r["xyz"] + t
        fh.write(r["line"][:30] + "%8.3f%8.3f%8.3f" % (p[0], p[1], p[2]) + r["line"][54:])
    fh.write("END\n")
print("wrote %s  (%d atoms)" % (OUT, len(lig)))

mub = [r for r in lig if r["resn"] == "MUB"]
print("")
print("MUB atom names: %s" % " ".join(r["name"] for r in mub))
pts = [R @ r["xyz"] + t for r in mub]
cen = np.array(pts).mean(axis=0)
print("MUB all-atom centroid %.3f %.3f %.3f   %.2f A from Zn"
      % (cen[0], cen[1], cen[2], np.linalg.norm(cen - zn)))

old = [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(OLD)
       if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "AH0"
       and l[12:16].strip() in ("C1", "C2", "C3", "C4", "C5", "O5")]
if len(old) == 6:
    oc = np.array(old).mean(axis=0)
    print("old AH0 ring centroid %.3f %.3f %.3f   %.2f A from Zn   offset from MUB %.2f A"
          % (oc[0], oc[1], oc[2], np.linalg.norm(oc - zn), np.linalg.norm(cen - oc)))

res = {}
for r in tgt:
    if r["el"] in ("H", "ZN"):
        continue
    res.setdefault((r["ch"], r["resi"], r["resn"]), []).append(r["xyz"])
rows = sorted((min(float(np.linalg.norm(a - q)) for a in v for q in pts), k)
              for k, v in res.items())
print("")
print("residues within 4.5 A of MUB only:")
for dd, k in rows:
    if dd < 4.5:
        print("  %-14s %.2f" % ("%s %s%s" % (k[2], k[0], k[1]), dd))
