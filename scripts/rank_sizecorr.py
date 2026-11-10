import subprocess
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
RDLogger.DisableLog("rdApp.*")

out = subprocess.run(["python", "scripts/screen_rank.py"],
                     capture_output=True, text=True).stdout
raw = {}
for l in out.splitlines():
    p = l.split()
    if len(p) == 9 and p[0] != "compound":
        try:
            raw[p[0]] = [float(x) for x in p[1:]]
        except ValueError:
            pass

ha, info = {}, {}
for m in Chem.SDMolSupplier("results/library_safe.sdf", removeHs=False, sanitize=True):
    if m is None:
        continue
    nm = m.GetProp("_Name")[:26]
    ha[nm] = Descriptors.HeavyAtomCount(m)
    info[nm] = (m.GetProp("cls") if m.HasProp("cls") else "",
                m.GetProp("source") if m.HasProp("source") else "")

keys = [k for k in raw if k in ha and raw[k][0] > 0]
x = np.array([ha[k] for k in keys], dtype=float)
y = np.array([raw[k][0] for k in keys])
b, a0 = np.polyfit(x, y, 1)
res = {k: y[i] - (b * x[i] + a0) for i, k in enumerate(keys)}

print("size-corrected ranking  (residual after regressing score on heavy-atom count)")
print("%-26s %8s %7s %5s %6s %7s %7s  %s" % (
    "compound", "residual", "raw", "HA", "sub/8", "bident%", "d_prod", "source"))
for k in sorted(res, key=res.get, reverse=True):
    r = raw[k]
    print("%-26s %8.3f %7.3f %5d %6.1f %7.1f %7.2f  %s" % (
        k, res[k], r[0], ha[k], r[4], r[3], r[6], info[k][1]))
print("")
print("slope %.4f per heavy atom; positive residual = scores above what its size predicts" % b)
