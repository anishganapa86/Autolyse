import argparse
import collections
import math
import os

TARGETS = [
    ("amiE", "structures/rec_primary_nowat_h.pdb"),
    ("ace_dekois", "benchmark/ace_dekois/receptor_clean.pdb"),
    ("ace2_dekois", "benchmark/ace2_dekois/receptor_clean.pdb"),
    ("adam17_dekois", "benchmark/adam17_dekois/receptor_clean.pdb"),
    ("hdac8", "benchmark/hdac8/receptor_clean.pdb"),
    ("hdac8_dekois", "benchmark/hdac8_dekois/receptor_clean.pdb"),
    ("qpct_dekois", "benchmark/qpct_dekois/receptor_clean.pdb"),
]

HYDROPHOBIC = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "GLY"}
POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS", "HIS"}
CHARGED_POS = {"ARG", "LYS"}
CHARGED_NEG = {"ASP", "GLU"}


def parse(path):
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        el = line[76:78].strip().upper()
        res = line[17:20].strip()
        chain = line[21].strip()
        seq = line[22:26].strip()
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        atoms.append({"el": el, "res": res, "chain": chain, "seq": seq, "xyz": xyz})
    return atoms


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def shell(atoms, zn, cutoff):
    out = {}
    for a in atoms:
        if a["el"] == "ZN" or a["res"] == "HOH":
            continue
        d = dist(a["xyz"], zn)
        if d <= cutoff:
            key = (a["chain"], a["seq"], a["res"])
            if key not in out or d < out[key]:
                out[key] = d
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cutoff", type=float, default=8.0)
    ap.add_argument("--list", default="")
    args = ap.parse_args()

    print("%-16s %6s %6s %6s %6s %6s %6s" %
          ("target", "n_res", "phobic", "polar", "pos", "neg", "net"))
    shells = {}
    for name, path in TARGETS:
        if not os.path.exists(path):
            print("%-16s missing %s" % (name, path))
            continue
        atoms = parse(path)
        zns = [a["xyz"] for a in atoms if a["el"] == "ZN"]
        if not zns:
            print("%-16s no ZN" % name)
            continue
        sh = shell(atoms, zns[0], args.cutoff)
        shells[name] = sh
        counts = collections.Counter(r for _, _, r in sh)
        nh = sum(v for k, v in counts.items() if k in HYDROPHOBIC)
        npo = sum(v for k, v in counts.items() if k in POLAR)
        npos = sum(v for k, v in counts.items() if k in CHARGED_POS)
        nneg = sum(v for k, v in counts.items() if k in CHARGED_NEG)
        print("%-16s %6d %6d %6d %6d %6d %6d" %
              (name, len(sh), nh, npo, npos, nneg, npos - nneg))

    if args.list and args.list in shells:
        print()
        print("residues within %.1f A of zinc in %s:" % (args.cutoff, args.list))
        for (ch, seq, res), d in sorted(shells[args.list].items(), key=lambda kv: kv[1]):
            print("  %-4s %-6s %-4s %.2f" % (ch, seq, res, d))


main()
