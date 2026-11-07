import sys
import numpy as np

REC = "structures/rec_9dgx_nowat_h.pdb"
REF = "results/substrate_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
CUT = 4.5

res = {}
zn = None
for line in open(REC):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    nm = line[12:16].strip()
    el = line[76:78].strip().upper()
    p = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if el == "ZN" or nm.upper() == "ZN":
        zn = p
        continue
    if el == "H":
        continue
    res.setdefault((line[21], line[22:27].strip(), line[17:20].strip()), []).append((nm, p))

sub = {}
for line in open(REF):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[76:78].strip().upper() == "H":
        continue
    key = (line[22:27].strip(), line[17:20].strip())
    sub.setdefault(key, []).append(
        (line[12:16].strip(),
         np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))

print("reference residues: %s" % [("%s%s" % (k[1], k[0])) for k in sorted(sub)])

ring = [p for k in sub for nm, p in sub[k] if k[1] == "AH0" and nm in RING]
if len(ring) != 6:
    sys.exit("could not find the AH0 ring, got %d atoms" % len(ring))
cen = np.array(ring).mean(axis=0)
print("")
print("AH0 ring centroid %.3f %.3f %.3f   %.2f A from Zn" % (
    cen[0], cen[1], cen[2], np.linalg.norm(cen - zn)))

for label, pts in (("AH0 ring", ring),
                   ("whole reference", [p for k in sub for _, p in sub[k]])):
    rows = []
    for key, atoms in res.items():
        d = min(float(np.linalg.norm(p - q)) for _, p in atoms for q in pts)
        if d < CUT:
            rows.append((d, key))
    rows.sort()
    print("")
    print("%s: %d residues within %.1f A" % (label, len(rows), CUT))
    for d, key in rows:
        print("  %-14s %.2f" % ("%s %s%s" % (key[2], key[0], key[1]), d))

print("")
print("distance from AH0 ring centroid to the Trp-loop pocket residues")
for want in ("TRP", "ALA", "GLY", "ASN", "VAL", "PHE", "THR"):
    for key, atoms in sorted(res.items(), key=lambda kv: kv[0][1]):
        if key[2] != want:
            continue
        if key[1] not in ("82", "83", "85", "105", "106", "107", "108", "75", "62"):
            continue
        d = min(float(np.linalg.norm(p - cen)) for _, p in atoms)
        print("  %-14s %.2f" % ("%s %s%s" % (key[2], key[0], key[1]), d))
