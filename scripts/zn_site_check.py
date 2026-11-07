import numpy as np
import itertools

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())
TGT = "structures/rec_9dgx_nowat_h.pdb"
SRC = "structures/4knl.pdb"
OFFSET = 205
TRI = [("60", "ND1", "HIS"), ("165", "ND1", "HIS"), ("179", "OD2", "ASP")]


def rows(path):
    out = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[16] not in (" ", "A"):
            continue
        out.append({"name": l[12:16].strip(), "resn": l[17:20].strip(), "ch": l[21],
                    "resi": l[22:27].strip(), "el": l[76:78].strip().upper(),
                    "xyz": np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])})
    return out


def kabsch(P, Q):
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


tgt, src = rows(TGT), rows(SRC)
zn = next(r["xyz"] for r in tgt if r["el"] == "ZN" or r["name"].upper() == "ZN")
tca = {}
for r in tgt:
    if r["name"] == "CA" and r["resn"] in AA:
        try:
            tca[int(r["resi"])] = r["xyz"]
        except ValueError:
            pass

print("9DGX own triad, distance to its zinc:")
tpts = []
for resi, an, rn in TRI:
    p = next(r["xyz"] for r in tgt if r["resi"] == resi and r["name"] == an)
    tpts.append(p)
    print("  %s %-5s %-4s  %.2f A" % (rn, resi, an, np.linalg.norm(p - zn)))
print("  triad edge lengths: %s" % "  ".join(
    "%.2f" % np.linalg.norm(a - b) for a, b in itertools.combinations(tpts, 2)))

for ch in ("A", "B", "C", "D"):
    P, Q = [], []
    for r in src:
        if r["ch"] != ch or r["name"] != "CA" or r["resn"] not in AA:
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
    spts, ok = [], True
    for resi, an, rn in TRI:
        want = str(int(resi) + OFFSET)
        hit = [r for r in src if r["ch"] == ch and r["resi"] == want and r["name"] == an]
        if not hit:
            ok = False
            break
        spts.append(R @ hit[0]["xyz"] + t)
    print("")
    print("4knl chain %s (CA RMSD %.2f A), triad mapped into the 9DGX frame:" % (ch, rms))
    if not ok:
        print("  triad atoms not found")
        continue
    for (resi, an, rn), p in zip(TRI, spts):
        print("  %s %-5s %-4s  %.2f A from the 9DGX zinc   %.2f A from the 9DGX atom"
              % (rn, str(int(resi) + OFFSET), an, np.linalg.norm(p - zn),
                 np.linalg.norm(p - tpts[TRI.index((resi, an, rn))])))
    print("  triad edge lengths: %s" % "  ".join(
        "%.2f" % np.linalg.norm(a - b) for a, b in itertools.combinations(spts, 2)))
    c = np.array(spts).mean(axis=0)
    print("  triad centroid is %.2f A from the 9DGX zinc" % np.linalg.norm(c - zn))
