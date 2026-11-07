import numpy as np

TGT = "structures/rec_9dgx_nowat_h.pdb"
SRC = "results/substrate_4knl_on_amiE.pdb"
OUT = "results/substrate_corrected.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
ANCHOR = "O10"
TARGET_D = 2.10

zn, tgt = None, []
for l in open(TGT):
    if not l.startswith(("ATOM", "HETATM")):
        continue
    el = l[76:78].strip().upper()
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if el == "ZN" or l[12:16].strip().upper() == "ZN":
        zn = p
        continue
    if el != "H":
        tgt.append(((l[21], l[22:27].strip(), l[17:20].strip()), p))

allat, ring, anchor = [], {}, None
for l in open(SRC):
    if not l.startswith(("ATOM", "HETATM")) or l[76:78].strip().upper() == "H":
        continue
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    allat.append((l, p))
    nm, rn = l[12:16].strip(), l[17:20].strip()
    if rn == "MUB" and nm in RING:
        ring[nm] = p
    if rn == "MUB" and nm == ANCHOR:
        anchor = p

cen = np.array([ring[n] for n in RING]).mean(axis=0)
print("as superposed:  %s at %.2f A from Zn, ring at %.2f A, internal %.2f A"
      % (ANCHOR, np.linalg.norm(anchor - zn), np.linalg.norm(cen - zn),
         np.linalg.norm(cen - anchor)))

u = anchor - zn
shift = u / np.linalg.norm(u) * (TARGET_D - np.linalg.norm(u))
newa, newc = anchor + shift, cen + shift
print("translate %.2f A along Zn->%s" % (np.linalg.norm(shift), ANCHOR))
print("corrected:      %s at %.2f A from Zn, ring at %.2f A"
      % (ANCHOR, np.linalg.norm(newa - zn), np.linalg.norm(newc - zn)))
print("                2y2b zinc-bound ring radius was 7.48 A")

with open(OUT, "w") as fh:
    fh.write("REMARK  4knl ligand (chain F) superposed on %s, then translated %.2f A\n"
             % (TGT, np.linalg.norm(shift)))
    fh.write("REMARK  along Zn->%s to put the scissile carbonyl O at %.2f A from the Zn\n"
             % (ANCHOR, TARGET_D))
    fh.write("REMARK  zinc-free 4knl relaxation corrected using 2y2b zinc-bound geometry\n")
    for l, p in allat:
        q = p + shift
        fh.write(l[:30] + "%8.3f%8.3f%8.3f" % (q[0], q[1], q[2]) + l[54:])
    fh.write("END\n")
print("wrote %s" % OUT)

res = {}
for k, p in tgt:
    res.setdefault(k, []).append(p)
for label, pts in (("ring", [ring[n] + shift for n in RING]),
                   ("whole ligand", [p + shift for _, p in allat])):
    rows = sorted((min(float(np.linalg.norm(a - q)) for a in v for q in pts), k)
                  for k, v in res.items())
    print("")
    print("residues within 4.5 A of the corrected %s:" % label)
    for d, k in rows:
        if d < 4.5:
            print("  %-14s %.2f%s" % ("%s %s%s" % (k[2], k[0], k[1]), d,
                                      "   <-- TIGHT" if d < 2.9 else ""))
