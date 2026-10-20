import math
import os
import re
import shutil
import subprocess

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


def zinc_of(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return None


def run_fpocket(name, src):
    os.makedirs(WORK, exist_ok=True)
    dst = os.path.join(WORK, name + ".pdb")
    shutil.copyfile(src, dst)
    out = os.path.join(WORK, name + "_out")
    if os.path.isdir(out):
        shutil.rmtree(out)
    subprocess.run(["fpocket", "-f", dst], capture_output=True)
    return out


def pocket_atoms(out, name):
    path = os.path.join(out, name + "_pockets.pqr")
    pockets = {}
    if not os.path.exists(path):
        return pockets
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        try:
            pid = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        pockets.setdefault(pid, []).append(xyz)
    return pockets


def info(out, name):
    path = os.path.join(out, name + "_info.txt")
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


print("%-16s %6s %8s %9s %10s %8s" %
      ("target", "pocket", "zn_dist", "volume", "druggab", "score"))
for name, src in TARGETS:
    zn = zinc_of(src)
    if zn is None:
        print("%-16s no ZN" % name)
        continue
    out = run_fpocket(name, src)
    pockets = pocket_atoms(out, name)
    meta = info(out, name)
    if not pockets:
        print("%-16s fpocket produced nothing" % name)
        continue
    best, bd = None, None
    for pid, pts in pockets.items():
        d = min(math.sqrt(sum((p[i] - zn[i]) ** 2 for i in range(3))) for p in pts)
        if bd is None or d < bd:
            best, bd = pid, d
    m = meta.get(best, {})
    print("%-16s %6d %8.2f %9.1f %10.3f %8.3f" %
          (name, best, bd,
           m.get("Volume", float("nan")),
           m.get("Druggability Score", float("nan")),
           m.get("Score", float("nan"))))
