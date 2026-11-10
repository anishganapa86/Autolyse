import glob, gzip, os, re
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
PROD = "results/product_2y2b_on_amiE.pdb"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
SUBSITE = {"62", "63", "64", "68", "72", "75", "76", "88"}
ASP179 = {("179", "OD1"), ("179", "OD2")}

zn, sub, asp = None, {}, []
for l in open(REC):
    if not l.startswith(("ATOM", "HETATM")):
        continue
    el = l[76:78].strip().upper()
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if el == "ZN" or l[12:16].strip().upper() == "ZN":
        zn = p
        continue
    if el == "H":
        continue
    if l[22:27].strip() in SUBSITE:
        sub.setdefault(l[22:27].strip(), []).append(p)
    if (l[22:27].strip(), l[12:16].strip()) in ASP179:
        asp.append(p)
pts = {}
for l in open(PROD):
    if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "AH0" \
            and l[12:16].strip() in RING:
        pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
prod = np.array([pts[n] for n in RING]).mean(axis=0)

rows = {}
for path in sorted(glob.glob("results/safe_s*.sdf.gz")):
    seed = int(re.search(r"_s(\d+)\.sdf", os.path.basename(path)).group(1))
    with gzip.open(path, "rb") as fh:
        for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False):
            if m is None:
                continue
            try:
                m.UpdatePropertyCache(strict=False)
                Chem.FastFindRings(m)
            except Exception:
                continue
            nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
            c = m.GetConformer()
            hv = [np.array(list(c.GetAtomPosition(a.GetIdx())))
                  for a in m.GetAtoms() if a.GetAtomicNum() > 1]
            ox = [np.array(list(c.GetAtomPosition(a.GetIdx())))
                  for a in m.GetAtoms() if a.GetAtomicNum() in (8, 16)]
            if not ox:
                continue
            dzn = sorted(float(np.linalg.norm(q - zn)) for q in ox)
            touched = sum(1 for k, v in sub.items()
                          if min(float(np.linalg.norm(a - q)) for a in v for q in hv) < 4.5)
            dasp = min((float(np.linalg.norm(q - a)) for q in ox for a in asp), default=99.0)
            dprod = min(float(np.linalg.norm(q - prod)) for q in hv)
            aff = float(m.GetProp("minimizedAffinity")) if m.HasProp("minimizedAffinity") else 0.0
            rows.setdefault(nm, []).append({
                "seed": seed, "zn1": dzn[0], "zn2": dzn[1] if len(dzn) > 1 else 99.0,
                "sub": touched, "asp": dasp, "prod": dprod, "aff": aff})

out = []
for nm, rs in rows.items():
    coord = [r for r in rs if r["zn1"] < 3.0]
    if not coord:
        out.append((0.0, nm, len(rs), 0, 0.0, 99.0, 99.0, 99.0, min(r["aff"] for r in rs)))
        continue
    bid = 100.0 * sum(1 for r in coord if r["zn2"] < 3.0) / len(coord)
    subm = float(np.median([r["sub"] for r in coord]))
    aspm = float(np.median([r["asp"] for r in coord]))
    prodm = float(np.median([r["prod"] for r in coord]))
    seeds = len(set(r["seed"] for r in coord))
    score = (subm / 8.0) * 0.45 + (bid / 100.0) * 0.25 \
        + max(0.0, 1.0 - max(0.0, aspm - 2.6) / 2.0) * 0.15 \
        + (seeds / 5.0) * 0.15
    out.append((score, nm, len(rs), len(coord), bid, subm, aspm, prodm,
                min(r["aff"] for r in rs)))

out.sort(reverse=True)
print("%-26s %6s %6s %6s %7s %6s %7s %7s %8s" % (
    "compound", "score", "poses", "coord", "bident%", "sub/8", "Asp179", "d_prod", "affinity"))
for sc, nm, n, nc, bid, subm, aspm, prodm, aff in out:
    print("%-26s %6.3f %6d %6d %7.1f %6.1f %7.2f %7.2f %8.2f" % (
        nm[:26], sc, n, nc, bid, subm, aspm, prodm, aff))
print("")
print("score = 0.45*subsite contacts + 0.25*bidentate + 0.15*Asp179 donor + 0.15*seed reproducibility")
print("subsite residues scored: T62 A63 N64 T68 E72 F75 M76 F88")
