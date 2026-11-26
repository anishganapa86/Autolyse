import numpy as np

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs
REC = refs.REC
SUB = refs.SUBSTRATE_PDB
PROBES = ["C8", "C11", "C10", "C6"]
LABEL = {"C8": "N-acetyl methyl", "C11": "lactyl methyl",
         "C10": "lactyl carboxyl C", "C6": "sugar C6"}


def parse(path, resn=None):
    out = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0])
        if el == "H":
            continue
        r = l[17:20].strip()
        if resn is not None and r != resn:
            continue
        out.append((l[12:16].strip(), r, l[22:26].strip(), el,
                    np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return out


rec = [a for a in parse(REC) if a[1] not in ("HOH",)]
prot = [a for a in rec if a[1] != "ZN"]
zn = next((a[4] for a in rec if a[1] == "ZN"), None)
mub = {a[0]: a[4] for a in parse(SUB, "MUB")}
R = np.array([a[4] for a in prot])
apolar = np.array([a[3] == "S" or (a[3] == "C" and a[0] != "C") for a in prot])
tag = np.array([a[1] + a[2] for a in prot])

print("%-22s %7s %7s %9s  %s" % ("probe", "d(Zn)", "n<6A", "apolar", "6A shell"))
for nm in PROBES:
    if nm not in mub:
        continue
    p = mub[nm]
    d = np.linalg.norm(R - p, axis=1)
    s6 = d < 6.0
    f = apolar[s6].sum() / max(s6.sum(), 1)
    print("%-22s %7.2f %7d %9.2f  %s"
          % ("%s (%s)" % (nm, LABEL[nm]), np.linalg.norm(p - zn), s6.sum(), f,
             " ".join(sorted(set(tag[s6])))))

print("")
for nm in ("C8", "C11"):
    p = mub[nm]
    best = {}
    for a in prot:
        k = a[1] + a[2]
        dd = float(np.linalg.norm(a[4] - p))
        if k not in best or dd < best[k][0]:
            best[k] = (dd, a[0])
    print("-- %s closest approach" % nm)
    for k, (dd, an) in sorted(best.items(), key=lambda kv: kv[1][0])[:10]:
        print("   %-10s %5.2f A  via %s" % (k, dd, an))
    print("")
