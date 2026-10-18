import argparse
import math
import os
import subprocess
import sys

CANDIDATES = ["cah2", "hdac2", "mmp13", "lkha4", "ace", "ada17", "ada", "pde5a", "hdac8"]
BASE = "https://dude.docking.org/targets/%s/%s"
FILES = ["receptor.pdb", "crystal_ligand.mol2"]
DONOR = ("O", "N", "S")
METALS = ("ZN", "MG", "MN", "FE", "CA", "NI", "CO", "CU", "CD")


def fetch(code, outdir, timeout):
    os.makedirs(outdir, exist_ok=True)
    got = {}
    for name in FILES:
        dest = os.path.join(outdir, name)
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            got[name] = dest
            continue
        url = BASE % (code, name)
        for cmd in (["curl", "-fsSL", "--max-time", str(timeout), "-o", dest, url],
                    ["wget", "-q", "-T", str(timeout), "-O", dest, url]):
            try:
                r = subprocess.run(cmd, capture_output=True)
            except OSError:
                continue
            if r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 0:
                got[name] = dest
                break
            if os.path.exists(dest) and os.path.getsize(dest) == 0:
                os.remove(dest)
    return got


def read_pdb(path):
    heavy = []
    metals = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        el = line[76:78].strip().upper()
        name = line[12:16].strip()
        resn = line[17:20].strip()
        if not el:
            el = name[:2].upper() if name[:2].upper() in METALS else name[:1].upper()
        if el == "H":
            continue
        if el in METALS or resn in METALS:
            metals.append({"el": el if el in METALS else resn, "xyz": xyz,
                           "resi": line[22:26].strip(), "chain": line[21]})
            continue
        if resn in ("HOH", "WAT", "DOD"):
            continue
        heavy.append({"el": el, "xyz": xyz, "resn": resn,
                      "resi": line[22:26].strip(), "chain": line[21]})
    return heavy, metals


def read_mol2(path):
    pts = []
    on = False
    for line in open(path):
        s = line.strip()
        if s.startswith("@<TRIPOS>ATOM"):
            on = True
            continue
        if s.startswith("@<TRIPOS>"):
            on = False
            continue
        if not on:
            continue
        parts = s.split()
        if len(parts) < 6:
            continue
        try:
            xyz = (float(parts[2]), float(parts[3]), float(parts[4]))
        except ValueError:
            continue
        el = parts[5].split(".")[0].upper()
        if el == "H":
            continue
        pts.append((el, xyz))
    return pts


def centroid(pts):
    n = float(len(pts))
    return (sum(p[1][0] for p in pts) / n,
            sum(p[1][1] for p in pts) / n,
            sum(p[1][2] for p in pts) / n)


def describe(code, outdir, edge, timeout, write_box):
    got = fetch(code, outdir, timeout)
    missing = [f for f in FILES if f not in got]
    if "receptor.pdb" not in got:
        print("%-7s could not download receptor.pdb" % code)
        return None
    heavy, metals = read_pdb(got["receptor.pdb"])
    lig = read_mol2(got["crystal_ligand.mol2"]) if "crystal_ligand.mol2" in got else []
    lc = centroid(lig) if lig else None

    zincs = [m for m in metals if m["el"] == "ZN"]
    others = [m for m in metals if m["el"] != "ZN"]
    print("%-7s %d protein heavy atoms, %d Zn, %d other metal%s%s"
          % (code, len(heavy), len(zincs), len(others),
             " (" + ", ".join(sorted({m["el"] for m in others})) + ")" if others else "",
             "   [no crystal_ligand.mol2]" if not lig else ""))
    if not zincs:
        print("        no zinc: not usable for this benchmark")
        print()
        return None

    scored = []
    for z in zincs:
        contacts = [a for a in heavy
                    if a["el"] in DONOR and math.dist(a["xyz"], z["xyz"]) <= 2.6]
        resset = sorted({"%s%s" % (a["resn"], a["resi"]) for a in contacts})
        dlig = min((math.dist(p[1], z["xyz"]) for p in lig), default=None)
        dcent = math.dist(lc, z["xyz"]) if lc else None
        scored.append({"z": z, "n": len(contacts), "res": resset,
                       "dlig": dlig, "dcent": dcent})

    scored.sort(key=lambda s: (-(s["n"]), s["dlig"] if s["dlig"] is not None else 1e9))
    for s in scored:
        z = s["z"]
        print("        Zn resi %-5s chain %-2s  %d donors (%s)%s%s"
              % (z["resi"], z["chain"] or "-", s["n"],
                 ", ".join(s["res"]) if s["res"] else "none",
                 "  nearest ligand atom %.2f A" % s["dlig"] if s["dlig"] is not None else "",
                 "  ligand centroid %.2f A" % s["dcent"] if s["dcent"] is not None else ""))

    pick = scored[0]
    if len(scored) > 1:
        second = scored[1]
        close = (pick["dlig"] is not None and second["dlig"] is not None
                 and abs(pick["dlig"] - second["dlig"]) < 2.0)
        if close or pick["n"] == second["n"]:
            print("        AMBIGUOUS: two zincs score similarly. inspect before docking.")
    if pick["dlig"] is not None and pick["dlig"] > 6.0:
        print("        WARNING: chosen zinc is %.1f A from the nearest crystal ligand atom,"
              % pick["dlig"])
        print("                 so the co-crystal ligand may not engage the metal at all.")
    if pick["n"] < 2:
        print("        WARNING: only %d protein donor(s) within 2.6 A; may be a surface ion."
              % pick["n"])

    if write_box:
        z = pick["z"]
        path = os.path.join(outdir, "box.txt")
        with open(path, "w") as h:
            h.write("center_x = %.3f\ncenter_y = %.3f\ncenter_z = %.3f\n"
                    % z["xyz"])
            h.write("size_x = %.1f\nsize_y = %.1f\nsize_z = %.1f\n" % (edge, edge, edge))
        print("        wrote %s centred on Zn resi %s chain %s"
              % (path, z["resi"], z["chain"] or "-"))
    print()
    return {"code": code, "zincs": len(zincs), "donors": pick["n"],
            "dlig": pick["dlig"], "resi": pick["z"]["resi"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", default=",".join(CANDIDATES))
    ap.add_argument("--root", default="benchmark")
    ap.add_argument("--edge", type=float, default=26.0)
    ap.add_argument("--timeout", type=int, default=120)
    ap.add_argument("--no-box", action="store_true")
    args = ap.parse_args()

    codes = [c.strip() for c in args.targets.split(",") if c.strip()]
    print("triaging %d DUD-E targets into %s/, box edge %.1f A"
          % (len(codes), args.root, args.edge))
    print("a target is usable only if it has a zinc with 2+ protein donors that the")
    print("co-crystal ligand actually reaches")
    print()
    ok = []
    for code in codes:
        r = describe(code, os.path.join(args.root, code), args.edge,
                     args.timeout, not args.no_box)
        if r and r["donors"] >= 2 and (r["dlig"] is None or r["dlig"] <= 6.0):
            ok.append(r)

    print("usable: %s" % (", ".join(r["code"] for r in ok) if ok else "none"))
    if ok:
        print()
        print("  %-8s %8s %9s %14s" % ("target", "zincs", "donors", "Zn-ligand A"))
        for r in ok:
            print("  %-8s %8d %9d %14s"
                  % (r["code"], r["zincs"], r["donors"],
                     "%.2f" % r["dlig"] if r["dlig"] is not None else "-"))


if __name__ == "__main__":
    main()
