import glob
import math
import os
import re
import shutil
import subprocess

REF_NAME = "amiE"
REF_SRC = "structures/rec_primary_nowat_h.pdb"
REF_POCKET = 9
ALTS = [
    ("amiE_primary_h", "structures/rec_primary_h.pdb"),
    ("amiE_chainA", "structures/amiE_receptor_chainA.pdb"),
    ("amiE_h177p", "structures/rec_h177p_h.pdb"),
]
WORK = "results/pockets"

HYDROPHOBIC = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "GLY"}
POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS", "HIS"}
POS = {"ARG", "LYS"}
NEG = {"ASP", "GLU"}


def zinc_of(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return None


def lining(path):
    res = {}
    if not os.path.exists(path):
        return res
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[17:20].strip()
        if name == "HOH":
            continue
        key = (line[21].strip(), line[22:26].strip(), name)
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        res.setdefault(key, []).append(xyz)
    return res


def info(dirpath, name):
    path = os.path.join(dirpath, name + "_info.txt")
    data = {}
    cur = None
    if not os.path.exists(path):
        return data
    for line in open(path):
        m = re.match(r"Pocket (\d+)", line.strip())
        if m:
            cur = int(m.group(1))
            data[cur] = {}
        elif cur is not None and ":" in line:
            k, v = line.split(":", 1)
            try:
                data[cur][k.strip()] = float(v.strip())
            except ValueError:
                pass
    return data


def run_fpocket(name, src):
    os.makedirs(WORK, exist_ok=True)
    dst = os.path.join(WORK, name + ".pdb")
    shutil.copyfile(src, dst)
    out = os.path.join(WORK, name + "_out")
    if os.path.isdir(out):
        shutil.rmtree(out)
    subprocess.run(["fpocket", "-f", dst], capture_output=True)
    return out


zn = zinc_of(REF_SRC)
ref_dir = os.path.join(WORK, REF_NAME + "_out")
ref_atm = os.path.join(ref_dir, "pockets", "pocket%d_atm.pdb" % REF_POCKET)
ref = lining(ref_atm)

if not ref:
    print("could not read %s" % ref_atm)
else:
    print("AmiE pocket %d lining residues (distance to zinc, closest atom)" % REF_POCKET)
    print("%-4s %-6s %-5s %8s" % ("ch", "seq", "res", "zn_dist"))
    rows = []
    for key, pts in ref.items():
        d = min(math.sqrt(sum((p[i] - zn[i]) ** 2 for i in range(3))) for p in pts)
        rows.append((d, key))
    for d, (ch, seq, name) in sorted(rows):
        print("%-4s %-6s %-5s %8.2f" % (ch or "-", seq, name, d))
    names = [k[2] for k in ref]
    print()
    print("composition: %d residues, %d hydrophobic, %d polar, %d pos, %d neg" % (
        len(ref),
        sum(1 for n in names if n in HYDROPHOBIC),
        sum(1 for n in names if n in POLAR),
        sum(1 for n in names if n in POS),
        sum(1 for n in names if n in NEG)))

ref_keys = set((k[1], k[2]) for k in ref)

print()
print("robustness across AmiE preparations")
print("%-18s %7s %8s %9s %10s %8s" % ("prep", "pocket", "jaccard", "zn_dist", "druggab", "volume"))
for alias, src in ALTS:
    if not os.path.exists(src):
        print("%-18s missing %s" % (alias, src))
        continue
    azn = zinc_of(src)
    if azn is None:
        print("%-18s no ZN" % alias)
        continue
    out = run_fpocket(alias, src)
    meta = info(out, alias)
    best = None
    for atm in glob.glob(os.path.join(out, "pockets", "pocket*_atm.pdb")):
        pid = int(re.search(r"pocket(\d+)_atm", atm).group(1))
        lin = lining(atm)
        keys = set((k[1], k[2]) for k in lin)
        if not keys or not ref_keys:
            continue
        j = len(keys & ref_keys) / float(len(keys | ref_keys))
        d = min(min(math.sqrt(sum((p[i] - azn[i]) ** 2 for i in range(3))) for p in pts)
                for pts in lin.values())
        if best is None or j > best[1]:
            best = (pid, j, d)
    if best is None:
        print("%-18s no pockets" % alias)
        continue
    pid, j, d = best
    m = meta.get(pid, {})
    print("%-18s %7d %8.2f %9.2f %10.3f %8.1f" % (
        alias, pid, j, d, m.get("Druggability Score", float("nan")), m.get("Volume", float("nan"))))
