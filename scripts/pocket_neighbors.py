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
BANDS = [10.0, 15.0, 20.0]


def zinc_of(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return None


def pocket_atoms(name):
    path = os.path.join(WORK, name + "_out", name + "_pockets.pqr")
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


def info(name):
    path = os.path.join(WORK, name + "_out", name + "_info.txt")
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


rows = {}
for name, src in TARGETS:
    zn = zinc_of(src)
    if zn is None:
        continue
    pockets = pocket_atoms(name)
    meta = info(name)
    lst = []
    for pid, pts in pockets.items():
        d = min(math.sqrt(sum((p[i] - zn[i]) ** 2 for i in range(3))) for p in pts)
        m = meta.get(pid, {})
        lst.append({
            "pid": pid,
            "d": d,
            "vol": m.get("Volume", 0.0),
            "drug": m.get("Druggability Score", 0.0),
            "score": m.get("Score", 0.0),
        })
    lst.sort(key=lambda r: r["d"])
    rows[name] = lst

print("best druggability pocket within each distance band of the zinc")
print()
hdr = "%-16s" % "target"
for b in BANDS:
    hdr += "%26s" % ("<%.0f A" % b)
print(hdr)
for name, _ in TARGETS:
    if name not in rows:
        continue
    line = "%-16s" % name
    for b in BANDS:
        cand = [r for r in rows[name] if r["d"] <= b]
        if not cand:
            line += "%26s" % "-"
            continue
        best = max(cand, key=lambda r: r["drug"])
        line += "%26s" % ("P%d d=%.1f dr=%.2f v=%.0f" % (best["pid"], best["d"], best["drug"], best["vol"]))
    print(line)

print()
print("AmiE pockets within 20 A of the zinc, by distance")
print("%6s %8s %9s %10s %8s" % ("pocket", "zn_dist", "volume", "druggab", "score"))
for r in rows.get("amiE", []):
    if r["d"] <= 20.0:
        print("%6d %8.2f %9.1f %10.3f %8.3f" % (r["pid"], r["d"], r["vol"], r["drug"], r["score"]))

print()
print("top-druggability pocket per target, any distance")
print("%-16s %6s %8s %9s %10s" % ("target", "pocket", "zn_dist", "volume", "druggab"))
for name, _ in TARGETS:
    if name not in rows or not rows[name]:
        continue
    best = max(rows[name], key=lambda r: r["drug"])
    print("%-16s %6d %8.2f %9.1f %10.3f" % (name, best["pid"], best["d"], best["vol"], best["drug"]))
