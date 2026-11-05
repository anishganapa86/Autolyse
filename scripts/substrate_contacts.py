import argparse
import os

import numpy as np

POLAR = {"N", "O"}
APOLAR = {"C", "S"}
SKIP = {"HOH", "WAT", "DOD"}
CANON = {"AH0": "SUGAR", "AMU": "SUGAR", "FGA": "IGLN", "GMA": "IGLN",
         "ALA": "ALA", "LYS": "LYS", "DAL": "DALA", "NH2": "CAP"}
ORDER = ["SUGAR", "ALA", "IGLN", "LYS", "DALA", "CAP"]
CLASH = 2.2


def element_of(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def read(path, keep_metal=True):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rn = line[17:20].strip()
        if rn in SKIP:
            continue
        e = element_of(line)
        if e == "H":
            continue
        if e == "ZN" and not keep_metal:
            continue
        out.append({"res": CANON.get(rn, rn), "raw": rn,
                    "resi": line[22:27].strip(), "chain": line[21],
                    "name": line[12:16].strip(), "el": e,
                    "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                     float(line[46:54])])})
    return out


def kind(a, b, d):
    if a == "ZN" or b == "ZN":
        return "metal"
    if a in POLAR and b in POLAR and d <= 3.5:
        return "polar"
    if a in APOLAR and b in APOLAR and d <= 4.5:
        return "apolar"
    return "other"


def contacts(lig, rec, cutoff):
    rx = np.array([r["xyz"] for r in rec])
    out = []
    for l in lig:
        d = np.linalg.norm(rx - l["xyz"], axis=1)
        for j in np.where(d <= cutoff)[0]:
            k = kind(l["el"], rec[j]["el"], float(d[j]))
            if k == "other":
                continue
            out.append({"lig_res": l["res"], "lig_atom": l["name"],
                        "lig_xyz": l["xyz"],
                        "rec": "%s%s" % (rec[j]["res"], rec[j]["resi"]),
                        "kind": k, "dist": float(d[j])})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--pose", action="append", required=True)
    ap.add_argument("--cutoff", type=float, default=4.0)
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    rec = read(args.receptor)
    if not rec:
        print("could not read %s" % args.receptor)
        return

    per_pose = {}
    for p in args.pose:
        if not os.path.exists(p):
            print("missing %s" % p)
            continue
        lig = read(p, keep_metal=False)
        per_pose[p] = contacts(lig, rec, args.cutoff)
        print("%-44s %d ligand atoms, %d contacts"
              % (os.path.basename(p), len(lig), len(per_pose[p])))
    if not per_pose:
        return
    n_pose = len(per_pose)

    print()
    print("steric clashes, ligand heavy atom within %.1f A of a receptor heavy atom" % CLASH)
    rx = np.array([r["xyz"] for r in rec if r["el"] != "ZN"])
    for p in sorted(per_pose):
        lig = read(p, keep_metal=False)
        byres = {}
        for l in lig:
            d = float(np.linalg.norm(rx - l["xyz"], axis=1).min())
            if d < CLASH:
                byres.setdefault(l["res"], []).append(d)
        tot = sum(len(v) for v in byres.values())
        detail = ("  " + ", ".join("%s x%d min %.2f" % (k, len(v), min(v))
                                   for k, v in sorted(byres.items()))) if byres else ""
        print("  %-42s %2d clashing atoms%s" % (os.path.basename(p), tot, detail))

    print()
    print("contacts within %.1f A, grouped by substrate position" % args.cutoff)
    print("consensus = present in all %d poses" % n_pose)
    print()

    keyed = {}
    for p, cs in per_pose.items():
        for c in cs:
            keyed.setdefault((c["lig_res"], c["rec"], c["kind"]), {}).setdefault(p, []).append(c)

    seen = [r for r in ORDER if any(k[0] == r for k in keyed)]
    seen += sorted(set(k[0] for k in keyed) - set(seen))

    consensus = []
    for rn in seen:
        rows = [(k, v) for k, v in keyed.items() if k[0] == rn]
        if not rows:
            continue
        print("  %s" % rn)
        for (lr, rr, kd), byp in sorted(rows, key=lambda x: (-len(x[1]), x[0][1])):
            n = len(byp)
            dists = [c["dist"] for cs in byp.values() for c in cs]
            atoms = sorted(set(c["lig_atom"] for cs in byp.values() for c in cs))
            tag = "CONSENSUS" if n == n_pose else "%d/%d" % (n, n_pose)
            print("    %-10s %-7s %-10s min %.2f A  via %s"
                  % (rr, kd, tag, min(dists), ",".join(atoms[:4])))
            if n == n_pose:
                xyz = np.mean([c["lig_xyz"] for cs in byp.values() for c in cs], axis=0)
                consensus.append({"lig_res": lr, "rec": rr, "kind": kd, "atoms": atoms,
                                  "dist": min(dists), "xyz": xyz})
        print()

    pol = [c for c in consensus if c["kind"] == "polar"]
    print("consensus contacts: %d  (polar %d, apolar %d, metal %d)"
          % (len(consensus), len(pol),
             len([c for c in consensus if c["kind"] == "apolar"]),
             len([c for c in consensus if c["kind"] == "metal"])))
    print()
    print("candidate pharmacophore features, consensus polar contacts by distance")
    print("%-6s %-10s %-16s %7s   %s" % ("pos", "receptor", "atoms", "dist", "xyz"))
    for c in sorted(pol, key=lambda x: x["dist"]):
        print("%-6s %-10s %-16s %7.2f   %7.2f %7.2f %7.2f"
              % (c["lig_res"], c["rec"], ",".join(c["atoms"][:3]), c["dist"],
                 c["xyz"][0], c["xyz"][1], c["xyz"][2]))

    if args.out and consensus:
        with open(args.out, "w") as h:
            h.write("position,receptor,kind,atoms,min_dist,x,y,z\n")
            for c in consensus:
                h.write("%s,%s,%s,%s,%.3f,%.3f,%.3f,%.3f\n"
                        % (c["lig_res"], c["rec"], c["kind"], "|".join(c["atoms"]),
                           c["dist"], c["xyz"][0], c["xyz"][1], c["xyz"][2]))
        print()
        print("wrote %s" % args.out)


main()
