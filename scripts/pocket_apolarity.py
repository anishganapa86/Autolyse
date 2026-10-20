import argparse
import glob
import math
import os
import re

TARGETS = [
    ("amiE", "structures/rec_primary_nowat_h.pdb"),
    ("ace_dekois", "benchmark/ace_dekois/receptor_clean.pdb"),
    ("ace2_dekois", "benchmark/ace2_dekois/receptor_clean.pdb"),
    ("adam17_dekois", "benchmark/adam17_dekois/receptor_clean.pdb"),
    ("hdac8", "benchmark/hdac8/receptor_clean.pdb"),
    ("hdac8_dekois", "benchmark/hdac8_dekois/receptor_clean.pdb"),
    ("qpct_dekois", "benchmark/qpct_dekois/receptor_clean.pdb"),
]
WORK = "results/pockets"
FIELDS = [
    ("Apolar alpha sphere proportion", "apolar"),
    ("Hydrophobicity score", "phobic"),
    ("Mean local hydrophobic density", "density"),
    ("Mean alp. sph. solvent access", "access"),
    ("Druggability Score", "drug"),
    ("Volume", "volume"),
]


def zinc_of(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return None


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def lining_xyz(path):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() == "HOH":
            continue
        if line[76:78].strip().upper() == "H":
            continue
        try:
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
    return out


def info(out_dir, name):
    path = os.path.join(out_dir, name + "_info.txt")
    data = {}
    cur = None
    if not os.path.exists(path):
        return data
    for line in open(path):
        m = re.match(r"Pocket (\d+)", line.strip())
        if m:
            cur = int(m.group(1))
            data[cur] = {}
            continue
        if cur is not None and ":" in line:
            k, v = line.split(":", 1)
            try:
                data[cur][k.strip()] = float(v.strip())
            except ValueError:
                pass
    return data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cutoff", type=float, default=12.0)
    ap.add_argument("--top", type=int, default=4)
    args = ap.parse_args()

    header = "%-16s %7s %8s" % ("target", "pocket", "zn_dist")
    for _, short in FIELDS:
        header += "%10s" % short
    print("pockets within %.0f A of the catalytic zinc, by distance" % args.cutoff)
    print()
    print(header)

    for name, src in TARGETS:
        zn = zinc_of(src)
        if zn is None:
            print("%-16s no ZN" % name)
            continue
        out_dir = os.path.join(WORK, name + "_out")
        meta = info(out_dir, name)
        rows = []
        for atm in glob.glob(os.path.join(out_dir, "pockets", "pocket*_atm.pdb")):
            m = re.search(r"pocket(\d+)_atm", atm)
            if not m:
                continue
            pid = int(m.group(1))
            pts = lining_xyz(atm)
            if not pts:
                continue
            d = min(dist(p, zn) for p in pts)
            if d <= args.cutoff:
                rows.append((d, pid))
        if not rows:
            print("%-16s no pockets within cutoff" % name)
            continue
        for d, pid in sorted(rows)[: args.top]:
            line = "%-16s %7d %8.2f" % (name, pid, d)
            m = meta.get(pid, {})
            for key, _ in FIELDS:
                v = m.get(key)
                line += "%10s" % ("%.3f" % v if v is not None else "-")
            print(line)
        print()


main()
