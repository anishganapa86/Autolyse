import argparse
import csv
import glob
import gzip
import os
import statistics

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

TARGETS = [
    ("ace_dekois", "benchmark/ace_dekois/receptor_clean.pdb",
     ["results/dock_ace_dekois/poses"]),
    ("ace2_dekois", "benchmark/ace2_dekois/receptor_clean.pdb",
     ["results/dock_ace2_dekois/poses"]),
    ("adam17_dekois", "benchmark/adam17_dekois/receptor_clean.pdb",
     ["results/dock_adam17_dekois/poses"]),
    ("hdac8", "benchmark/hdac8/receptor_clean.pdb",
     ["results/dock_hdac8/poses", "docking_output/hdac8_bench/poses",
      "docking_output/hdac8_stage1/poses", "docking_output/hdac8_redock/poses"]),
    ("hdac8_dekois", "benchmark/hdac8_dekois/receptor_clean.pdb",
     ["results/dock_hdac8_dekois/poses"]),
    ("qpct_dekois", "benchmark/qpct_dekois/receptor_clean.pdb",
     ["results/dock_qpct_dekois/poses"]),
]
DONORS = ("N", "O", "S")


def zincs(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out


def poses(path):
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt") as h:
            text = h.read()
    except OSError:
        return []
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def closest(mol, zn):
    conf = mol.GetConformer()
    best = None
    for atom in mol.GetAtoms():
        sym = atom.GetSymbol()
        if sym not in DONORS:
            continue
        p = conf.GetAtomPosition(atom.GetIdx())
        d = ((p.x - zn[0]) ** 2 + (p.y - zn[1]) ** 2 + (p.z - zn[2]) ** 2) ** 0.5
        if best is None or d < best[0]:
            best = (d, sym)
    return best


def strip_prefix(name):
    if len(name) > 6 and name[:5].isdigit() and name[5] == "_":
        return name[6:]
    return name


def auc_closer(pos, neg):
    if not pos or not neg:
        return None
    vals = sorted([(v, 0) for v in pos] + [(v, 1) for v in neg])
    ranks = {}
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1][0] == vals[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rp = sum(ranks[k] for k in range(len(vals)) if vals[k][1] == 0)
    n1, n2 = len(pos), len(neg)
    return 1.0 - (rp - n1 * (n1 + 1) / 2.0) / (n1 * n2)


def labels_of(target):
    path = "benchmark/%s/labels_stage1.csv" % target
    out = {}
    if not os.path.exists(path):
        return out
    for r in csv.DictReader(open(path)):
        out[r["name"].strip()] = int(r["label"])
    return out


def find_dir(candidates):
    for c in candidates:
        if os.path.isdir(c) and glob.glob(os.path.join(c, "*.sdf*")):
            return c
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    print("%-16s %7s %7s %9s %9s %9s %9s %s" %
          ("target", "n_act", "n_dec", "med_act", "med_dec", "AUC_top", "AUC_all", "poses"))
    for target, receptor, candidates in TARGETS:
        if args.only and target != args.only:
            continue
        if not os.path.exists(receptor):
            print("%-16s missing receptor" % target)
            continue
        zs = zincs(receptor)
        if not zs:
            print("%-16s no ZN" % target)
            continue
        pose_dir = find_dir(candidates)
        if pose_dir is None:
            print("%-16s no pose directory found (tried %s)" % (target, ", ".join(candidates)))
            continue
        labels = labels_of(target)
        rows = []
        top_a, top_d, all_a, all_d = [], [], [], []
        unmatched = 0
        for f in sorted(glob.glob(os.path.join(pose_dir, "*.sdf*"))):
            mols = poses(f)
            if not mols:
                continue
            pid = os.path.basename(f)
            for ext in (".sdf.gz", ".sdf"):
                if pid.endswith(ext):
                    pid = pid[: -len(ext)]
                    break
            name = strip_prefix(pid)
            tops = [c for c in (closest(mols[0], z) for z in zs) if c]
            alls = [c for c in (closest(m, z) for m in mols for z in zs) if c]
            if not tops or not alls:
                continue
            tp = min(tops)
            ap_ = min(alls)
            rows.append({"pose_id": pid, "compound": name, "dist": "%.3f" % tp[0],
                         "element": tp[1], "mode": 1, "n_modes": len(mols)})
            lab = labels.get(name)
            if lab is None:
                unmatched += 1
                continue
            (top_a if lab == 1 else top_d).append(tp[0])
            (all_a if lab == 1 else all_d).append(ap_[0])

        out = os.path.join(args.outdir, "zn_toppose_%s.csv" % target)
        with open(out, "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=["pose_id", "compound", "dist",
                                              "element", "mode", "n_modes"],
                               lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow(r)

        a_top = auc_closer(top_a, top_d)
        a_all = auc_closer(all_a, all_d)
        print("%-16s %7d %7d %9s %9s %9s %9s %s" %
              (target, len(top_a), len(top_d),
               "%.3f" % statistics.median(top_a) if top_a else "-",
               "%.3f" % statistics.median(top_d) if top_d else "-",
               "%.3f" % a_top if a_top is not None else "-",
               "%.3f" % a_all if a_all is not None else "-",
               os.path.dirname(pose_dir)))
        if unmatched:
            print("%-16s %d pose files had no label entry" % ("", unmatched))


main()
