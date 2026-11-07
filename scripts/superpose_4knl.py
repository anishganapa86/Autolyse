import numpy as np

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())
SKIP = {"HOH", "DOD", "WAT"}
TGT = "structures/rec_9dgx_nowat_h.pdb"
SRC = "structures/4knl.pdb"
OUT = "results/substrate_4knl_on_amiE.pdb"
OLD = "results/substrate_on_amiE.pdb"
OFFSET = 205
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]


def parse(path):
    rows = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        if l[16] not in (" ", "A"):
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

tca = {}
for r in tgt:
    if r["name"] == "CA" and r["resn"] in AA:
        try:
            tca[int(r["resi"])] = r["xyz"]
        except ValueError:
            pass
print("target CA: %d" % len(tca))

nres = {}
for r in src:
    if r["resn"] in AA:
        nres.setdefault(r["ch"], set()).add(r["resi"])
prot = {c for c, s in nres.items() if len(s) >= 50}
print("4knl protein chains: %s" % sorted(prot))
print("4knl other chains:   %s" % sorted(set(r["ch"] for r in src) - prot))

best = None
for c in sorted(prot):
    P, Q = [], []
    for r in src:
        if r["ch"] != c or r["name"] != "CA" or r["resn"] not in AA:
            continue
        try:
            k = int(r["resi"]) - OFFSET
        except ValueError:
            continue
        if k in tca:
            P.append(r["xyz"])
            Q.append(tca[k])
    if len(P) < 50:
        print("  chain %s: only %d matches" % (c, len(P)))
        continue
    P, Q = np.array(P), np.array(Q)
    R, t = kabsch(P, Q)
    rms = float(np.sqrt((((P @ R.T) + t - Q) ** 2).sum(axis=1).mean()))
    print("  chain %s: %d CA matched, RMSD %.2f A" % (c, len(P), rms))
    if best is None or rms < best[0]:
        best = (rms, c, R, t, len(P))

if best is None:
    raise SystemExit("no chain matched -- check the +%d offset" % OFFSET)
rms, ch, R, t, n = best
print("")
print("using chain %s, %d CA pairs, RMSD %.2f A" % (ch, n, rms))

lig = [r for r in src if (r["ch"] not in prot or r["resn"] not in AA)
       and r["resn"] not in SKIP and r["el"] != "H"]
ents = {}
for r in lig:
    ents.setdefault((r["ch"], r["resn"]), 0)
    ents[(r["ch"], r["resn"])] += 1
print("ligand entities: %s" % sorted("%s/%s x%d" % (k[0], k[1], v) for k, v in ents.items()))

with open(OUT, "w") as fh:
    fh.write("REMARK   built by superposing %s chain %s onto %s\n" % (SRC, ch, TGT))
    fh.write("REMARK   %d CA pairs, offset +%d, superposition RMSD %.2f A\n" % (n, OFFSET, rms))
    for r in lig:
        p = R @ r["xyz"] + t
        fh.write(r["line"][:30] + "%8.3f%8.3f%8.3f" % (p[0], p[1], p[2]) + r["line"][54:])
    fh.write("END\n")
print("wrote %s" % OUT)

zn = next(r["xyz"] for r in tgt if r["el"] == "ZN" or r["name"].upper() == "ZN")
mub = [r for r in lig if r["resn"] == "MUB"]
if not mub:
    print("")
    print("no MUB residue -- check the entity list above for the sugar's resname")
else:
    ring = [R @ r["xyz"] + t for r in mub if r["name"] in RING]
    pts = ring if len(ring) == 6 else [R @ r["xyz"] + t for r in mub if r["el"] != "H"]
    cen = np.array(pts).mean(axis=0)
    print("")
    print("MUB centroid (%s) %.3f %.3f %.3f   %.2f A from Zn"
          % ("ring" if len(ring) == 6 else "all atoms", cen[0], cen[1], cen[2],
             np.linalg.norm(cen - zn)))
    old = []
    for l in open(OLD):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "AH0" \
                and l[12:16].strip() in RING:
            old.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if len(old) == 6:
        oc = np.array(old).mean(axis=0)
        print("old hand-built AH0 centroid is %.2f A away" % np.linalg.norm(cen - oc))
    res = {}
    for r in tgt:
        if r["el"] in ("H", "ZN"):
            continue
        res.setdefault((r["ch"], r["resi"], r["resn"]), []).append(r["xyz"])
    rows = []
    for k, atoms in res.items():
        d = min(float(np.linalg.norm(a - q)) for a in atoms for q in pts)
        if d < 4.5:
            rows.append((d, k))
    rows.sort()
    print("")
    print("residues within 4.5 A of the superposed MurNAc (%d):" % len(rows))
    for d, k in rows:
        print("  %-14s %.2f" % ("%s %s%s" % (k[2], k[0], k[1]), d))
