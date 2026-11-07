import sys
import numpy as np

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())
SKIP = {"HOH", "DOD", "WAT", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "K", "MG", "CA",
        "ACT", "MPD", "PEG", "FMT", "IMD", "TRS", "DMS", "NO3"}
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]


def rows(path):
    out = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[16] not in (" ", "A"):
            continue
        out.append({"name": l[12:16].strip(), "resn": l[17:20].strip(), "ch": l[21],
                    "resi": l[22:27].strip(), "el": l[76:78].strip().upper(),
                    "xyz": np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])})
    return out


for path in sys.argv[1:]:
    print("=" * 74)
    print(path)
    try:
        rs = rows(path)
    except OSError as e:
        print("  %s" % e)
        continue
    zns = [r for r in rs if r["el"] == "ZN" or r["name"].upper() == "ZN"]
    print("  zinc atoms: %d" % len(zns))
    if not zns:
        print("  no zinc, skipping")
        continue
    het = {}
    for r in rs:
        if r["resn"] in AA or r["resn"] in SKIP or r["el"] in ("H", "ZN"):
            continue
        het.setdefault((r["ch"], r["resi"], r["resn"]), []).append(r)
    for zi, z in enumerate(zns):
        near = []
        for k, atoms in het.items():
            d = min(float(np.linalg.norm(a["xyz"] - z["xyz"])) for a in atoms)
            if d < 8.0:
                near.append((d, k, atoms))
        if not near:
            continue
        print("")
        print("  Zn %d (%s %s%s) -- het groups within 8 A:" % (
            zi + 1, z["resn"], z["ch"], z["resi"]))
        for d, k, atoms in sorted(near):
            nm = {a["name"]: a["xyz"] for a in atoms}
            ring = [nm[x] for x in RING if x in nm]
            tag = ""
            if len(ring) == 6:
                cen = np.array(ring).mean(axis=0)
                tag = "   RING CENTROID %.2f A from Zn" % np.linalg.norm(cen - z["xyz"])
            print("    %-4s %s%-5s  %2d atoms  nearest %.2f A%s"
                  % (k[2], k[0], k[1], len(atoms), d, tag))
            if len(ring) != 6:
                print("         atoms: %s" % " ".join(sorted(nm)))
            o = sorted((float(np.linalg.norm(a["xyz"] - z["xyz"])), a["name"])
                       for a in atoms if a["el"] in ("O", "N"))
            print("         nearest O/N: %s" % "  ".join("%s %.2f" % (n, dd) for dd, n in o[:4]))
