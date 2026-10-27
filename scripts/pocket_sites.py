import argparse
import glob
import math
import os
import re

DEFAULT_SRC = "structures/rec_primary_nowat_h.pdb"
DEFAULT_OUT = "results/pockets/amiE_out"
DEFAULT_NAME = "amiE"
KEY_RESIDUES = [
    ("105", ("TRP",)), ("112", ("ASN",)), ("119", ("GLU",)),
    ("177", ("HIS", "HIE", "HID", "HIP")),
    ("60", ("HIS", "HIE", "HID", "HIP")),
    ("165", ("HIS", "HIE", "HID", "HIP")),
    ("179", ("ASP",)),
]


def atoms_of(path, skip_water=True):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        res = line[17:20].strip()
        if skip_water and res == "HOH":
            continue
        el = line[76:78].strip().upper()
        if el == "H":
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        out.append({"res": res, "seq": line[22:26].strip(), "el": el, "xyz": xyz})
    return out


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def load_pockets(out_dir, zn):
    pockets = {}
    for atm in glob.glob(os.path.join(out_dir, "pockets", "pocket*_atm.pdb")):
        m = re.search(r"pocket(\d+)_atm", atm)
        if not m:
            continue
        pid = int(m.group(1))
        aa = atoms_of(atm)
        if not aa:
            continue
        pockets[pid] = {
            "res": set((a["seq"], a["res"]) for a in aa),
            "cen": tuple(sum(a["xyz"][i] for a in aa) / len(aa) for i in range(3)),
            "zn": min(dist(a["xyz"], zn) for a in aa),
        }
    return pockets


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", default=DEFAULT_SRC)
    ap.add_argument("--out-dir", default=DEFAULT_OUT)
    ap.add_argument("--name", default=DEFAULT_NAME)
    ap.add_argument("--max-dist", type=float, default=20.0)
    args = ap.parse_args()

    prot = atoms_of(args.receptor)
    zns = [a["xyz"] for a in prot if a["el"] == "ZN"]
    if not zns:
        raise SystemExit("no ZN in " + args.receptor)
    zn = zns[0]
    heavy = [a["xyz"] for a in prot if a["el"] != "ZN"]
    centroid = tuple(sum(p[i] for p in heavy) / len(heavy) for i in range(3))

    pockets = load_pockets(args.out_dir, zn)
    if not pockets:
        raise SystemExit("no pocket files under " + args.out_dir)

    print("pockets containing key catalytic / substrate residues")
    print("%-12s %-9s %8s" % ("residue", "pocket", "zn_dist"))
    for seq, names in KEY_RESIDUES:
        hits = [pid for pid, p in pockets.items()
                if any((seq, n) in p["res"] for n in names)]
        label = names[0] + seq
        if hits:
            for pid in sorted(hits):
                print("%-12s P%-8d %8.2f" % (label, pid, pockets[pid]["zn"]))
        else:
            print("%-12s %-9s" % (label, "none"))

    print()
    print("burial check for pockets near the zinc")
    print("%6s %8s %9s %10s %10s %8s" %
          ("pocket", "zn_dist", "n_lining", "atoms<8A", "cen_depth", "8-12A"))
    for pid in sorted(pockets, key=lambda p: pockets[p]["zn"]):
        p = pockets[pid]
        if p["zn"] > args.max_dist:
            continue
        near = sum(1 for q in heavy if dist(q, p["cen"]) <= 8.0)
        far = sum(1 for q in heavy if 8.0 < dist(q, p["cen"]) <= 12.0)
        print("%6d %8.2f %9d %10d %10.2f %8d" %
              (pid, p["zn"], len(p["res"]), near, dist(p["cen"], centroid), far))

    targets = {17, 9}
    for seq, rn in [("105", "TRP"), ("112", "ASN")]:
        for pid, p in pockets.items():
            if (seq, rn) in p["res"]:
                targets.add(pid)

    print()
    print("raw fpocket info for pockets %s" % ", ".join(str(t) for t in sorted(targets)))
    path = os.path.join(args.out_dir, args.name + "_info.txt")
    if not os.path.exists(path):
        return
    emit = False
    for line in open(path):
        m = re.match(r"Pocket (\d+)", line.strip())
        if m:
            emit = int(m.group(1)) in targets
            if emit:
                print()
                print(line.rstrip())
            continue
        if emit and line.strip():
            print(line.rstrip())


main()
