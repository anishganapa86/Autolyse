import numpy as np

RING = {"C1", "C2", "C3", "C4", "C5", "O5"}


def load(path, want=None):
    xyz, el, res = [], [], []
    zn = None
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        rn = l[17:20].strip()
        if rn in ("HOH", "WAT"):
            continue
        e = (l[76:78].strip() or l[12:16].strip()[:1]).upper()
        if e == "H":
            continue
        p = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if e == "ZN":
            zn = p
            continue
        if want and rn != want:
            continue
        xyz.append(p)
        el.append(e)
        res.append((l[22:27].strip(), rn, l[12:16].strip()))
    return np.array(xyz), el, res, zn


ah0, _, ares, _ = load("results/substrate_on_amiE.pdb", "AH0")
rx, rel, rres, zn = load("results/pockets/amiE.pdb")
zn = np.array(zn)

ring = np.array([p for p, r in zip(ah0, ares) if r[2] in RING])
print("AH0 whole-residue centroid -> zinc: %.2f A" % np.linalg.norm(ah0.mean(axis=0) - zn))
print("pyranose ring centroid    -> zinc: %.2f A  (n=%d)" % (np.linalg.norm(ring.mean(axis=0) - zn), len(ring)))
print("AH0 atom-to-zinc: min %.2f  max %.2f" % (np.linalg.norm(ah0 - zn, axis=1).min(),
                                                np.linalg.norm(ah0 - zn, axis=1).max()))

d = np.linalg.norm(rx[:, None, :] - ah0[None, :, :], axis=2).min(axis=1)
lin = np.where(d <= 4.5)[0]
ap = sum(1 for i in lin if rel[i] in ("C", "S"))
print()
print("MurNAc lining atoms within 4.5 A: %d, apolar fraction %.3f" % (len(lin), ap / float(len(lin))))
seen = {}
for i in lin:
    seen[(rres[i][0], rres[i][1])] = 1
print("lining residues: %s" % ", ".join("%s%s" % (k[1], k[0])
                                        for k in sorted(seen, key=lambda k: int(k[0]))))
