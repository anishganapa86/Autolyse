import glob
import gzip
import os
import sys

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
SUB = "results/substrate_4knl_on_amiE.pdb"
SOURCES = {"lib": "results/subsite_s%d/amiE/poses/*.sdf*",
           "gal": "results/subsite_gal_s%d/amiE/poses/*.sdf*",
           "r6": "results/subsite_r6_s%d/amiE/poses/*.sdf*"}
EXTRA = {"rand": "results/rand_s%d/amiE/poses/*.sdf*",
         "r5": "results/subsite_r5_s%d/amiE/poses/*.sdf*",
         "aring": "results/aring_s%d/amiE/poses/*.sdf*"}
SEEDS = [0, 1, 2, 3, 4]
SUBSITE = {62, 63, 64, 68, 72, 75, 76, 88}
RING = {"C1", "C2", "C3", "C4", "C5", "O5"}
CUT_PAIR = 4.0
CUT_RESID = 4.5
CUT_MODE = 3.0
SHELL = 6.0
METALS = {"ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD"}
SKIP = {"HOH", "WAT", "DOD"}

RANDOM_SRC = [k for k in sys.argv[1:] if k in EXTRA]
for k in RANDOM_SRC:
    SOURCES[k] = EXTRA[k]

prot, zn = [], None
for l in open(REC):
    if not l.startswith(("ATOM", "HETATM")):
        continue
    el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
    resn = l[17:20].strip().upper()
    xyz = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if resn == "ZN" or el == "ZN":
        zn = np.array(xyz)
        continue
    if el == "H" or resn in SKIP or el in METALS or resn in METALS:
        continue
    try:
        resi = int(l[22:26])
    except ValueError:
        resi = -1
    prot.append((resi, xyz))

if zn is None:
    raise SystemExit("no ZN in %s" % REC)

P = np.array([p[1] for p in prot])
RESI = np.array([p[0] for p in prot])
IN_SUB = np.array([r in SUBSITE for r in RESI])

ref_ring, ref_c8, mub = [], None, []
for l in open(SUB):
    if not (l.startswith("HETATM") and l[17:20].strip() == "MUB"):
        continue
    if (l[76:78].strip() or l[12:16].strip()[0]).upper() == "H":
        continue
    nm = l[12:16].strip()
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    mub.append(p)
    if nm in RING:
        ref_ring.append(p)
    if nm == "C8":
        ref_c8 = p
if len(ref_ring) != 6 or ref_c8 is None:
    raise SystemExit("MUB ring (%d/6) or C8 not found in %s" % (len(ref_ring), SUB))
ref_ring = np.array(ref_ring).mean(axis=0)

d_c8 = np.linalg.norm(P - ref_c8[None, :], axis=1)
C8_SHELL = {int(r) for r, d in zip(RESI, d_c8) if d < SHELL}
SHARED = sorted(C8_SHELL & SUBSITE)


def metrics(lig):
    d = np.linalg.norm(lig[:, None, :] - P[None, :, :], axis=2)
    close = d < CUT_PAIR
    npair = int(close.sum())
    nsub_pair = int(close[:, IN_SUB].sum())
    near = (d < CUT_RESID).any(axis=0)
    nres = len({int(r) for r, ok in zip(RESI, near) if ok and r in SUBSITE})
    return len(lig), npair, nsub_pair, nres


def pose_read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    m = next((x for x in sup if x is not None), None)
    if m is None:
        return None, None
    c = m.GetConformer()
    lig = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())
                    if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
    if not len(lig):
        return None, None
    Chem.FastFindRings(m)
    rings = m.GetRingInfo().AtomRings()
    cents = [np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0)
             for r in rings]
    return lig, cents


def verdict(dr, dc):
    if dr < CUT_MODE and dr <= dc:
        return "subsite"
    if dc < CUT_MODE and dc < dr:
        return "C8pocket"
    return "elsewhere"


ref = metrics(np.array(mub)) if mub else None

acc = {}
for src, pat in sorted(SOURCES.items()):
    for s in SEEDS:
        for path in sorted(glob.glob(pat % s)):
            lig, cents = pose_read(path)
            if lig is None:
                continue
            name = os.path.basename(path).split(".")[0]
            e = acc.setdefault((src, name), {"m": [], "dr": [], "dc": []})
            e["m"].append(metrics(lig))
            if cents:
                e["dr"].append(min(float(np.linalg.norm(x - ref_ring)) for x in cents))
                e["dc"].append(min(float(np.linalg.norm(x - ref_c8)) for x in cents))

if not acc:
    raise SystemExit("no poses found under: %s" % ", ".join(sorted(SOURCES)))

rows = []
for (src, name), e in acc.items():
    a = np.array(e["m"], dtype=float).mean(axis=0)
    nha, npair, nsub_pair, nres = a
    dr = float(np.mean(e["dr"])) if e["dr"] else float("nan")
    dc = float(np.mean(e["dc"])) if e["dc"] else float("nan")
    rows.append({"src": src, "name": name, "nha": nha, "npair": npair,
                 "nsub_pair": nsub_pair, "nres": nres, "dr": dr, "dc": dc,
                 "mode": "noring" if e["dr"] == [] else verdict(dr, dc),
                 "overlap": nsub_pair / npair if npair else float("nan")})

ranked = [r for r in rows if r["src"] not in RANDOM_SRC]
rand = [r for r in rows if r["src"] in RANDOM_SRC]

x = np.array([r["nha"] for r in ranked], dtype=float)
y = np.array([r["nres"] for r in ranked], dtype=float)
slope, icpt = np.polyfit(x, y, 1)
for r in rows:
    r["resid"] = r["nres"] - (slope * r["nha"] + icpt)


def ranks(v):
    v = np.asarray(v, dtype=float)
    o = np.argsort(v, kind="mergesort")
    out = np.empty(len(v), dtype=float)
    out[o] = np.arange(len(v), dtype=float)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        if j > i:
            out[o[i:j + 1]] = out[o[i:j + 1]].mean()
        i = j + 1
    return out


def pearson(a, b):
    a = np.asarray(a, dtype=float) - np.mean(a)
    b = np.asarray(b, dtype=float) - np.mean(b)
    den = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / den) if den else float("nan")


def spearman(a, b):
    return pearson(ranks(a), ranks(b))


ranked.sort(key=lambda r: -r["resid"])
res = [r["resid"] for r in ranked]
ov = [r["overlap"] for r in ranked]
nha_r = [r["nha"] for r in ranked]

print("ranked set n=%d   regression nres = %.4f*HA + %.3f   r=%.3f"
      % (len(ranked), slope, icpt, pearson(nha_r, [r["nres"] for r in ranked])))
if ref:
    print("MUB reference (THE DEFINITION, not validation): %d HA  %d pairs  "
          "%d on subsite  overlap %.0f%%"
          % (ref[0], ref[1], ref[2], 100.0 * ref[2] / ref[1]))
print("")

print("--- the metric's structural ceiling ---")
print("C8 pocket %.0f A shell: %s" % (SHELL, sorted(C8_SHELL)))
print("subsite residue set:    %s" % sorted(SUBSITE))
print("shared:                 %s   (%d of %d subsite residues)"
      % (SHARED, len(SHARED), len(SUBSITE)))
print("A C8-pocket binder therefore scores high on this metric by construction.")
print("It separates the sugar/C8 region from the metal; it does NOT separate the")
print("substrate's own position from the adjacent methyl pocket.")
print("")

print("--- does rank predict substrate-contact overlap? ---")
print("overlap vs subsite residual     r %6.3f   rho %6.3f"
      % (pearson(ov, res), spearman(ov, res)))
print("overlap vs heavy-atom count     r %6.3f   rho %6.3f"
      % (pearson(ov, nha_r), spearman(ov, nha_r)))
print("Both metrics read the same 8 residues, so the first row is partly definitional.")
print("")

k = max(5, len(ranked) // 10)


def summ(label, rs):
    if not rs:
        return
    v = np.array([r["overlap"] for r in rs], dtype=float)
    print("%-30s n=%-4d mean %5.1f%%  median %5.1f%%  sd %4.1f%%  range %4.1f-%4.1f%%"
          % (label, len(rs), 100 * v.mean(), 100 * np.median(v), 100 * v.std(),
             100 * v.min(), 100 * v.max()))


summ("top decile by residual", ranked[:k])
summ("all ranked", ranked)
summ("bottom decile by residual", ranked[-k:])
if rand:
    summ("random draw (%s)" % ",".join(RANDOM_SRC), rand)
print("")

print("--- overlap split by census verdict (the C8 test) ---")
for mode in ("subsite", "C8pocket", "elsewhere", "noring"):
    summ(mode, [r for r in ranked if r["mode"] == mode])
print("")
print("If C8pocket and subsite are indistinguishable here while elsewhere sits well")
print("below both, the metric is reading region, not substrate-site occupancy.")
print("")

if rand:
    tv = np.array([r["overlap"] for r in ranked[:k]], dtype=float)
    rv = np.array([r["overlap"] for r in rand], dtype=float)
    print("top decile %.1f%% vs random %.1f%%   difference %+.1f points"
          % (100 * tv.mean(), 100 * rv.mean(), 100 * (tv.mean() - rv.mean())))
    pool = np.concatenate([tv, rv])
    obs = abs(tv.mean() - rv.mean())
    rng = np.random.default_rng(0)
    nperm, cnt, n1 = 20000, 0, len(tv)
    for _ in range(nperm):
        p = rng.permutation(pool)
        if abs(p[:n1].mean() - p[n1:].mean()) >= obs:
            cnt += 1
    print("permutation p (%d shuffles, two-sided) = %.4f" % (nperm, cnt / nperm))
else:
    print("NO RANDOM ARM. Pass 'rand' once results/rand_s*/ exists, or the comparison")
    print("is drawn from within the already-ranked set and is not the GPDOCK parallel.")
print("")

HDR = "%-5s %-32s %5s %7s %8s %6s %7s %10s"
print(HDR % ("src", "ligand", "nHA", "nPair", "onSubsit", "resid", "overlap", "mode"))
for r in ranked:
    print(HDR % (r["src"], r["name"][:32], "%.0f" % r["nha"], "%.1f" % r["npair"],
                 "%.1f" % r["nsub_pair"], "%.2f" % r["resid"],
                 "%.0f%%" % (100 * r["overlap"]), r["mode"]))
if rand:
    print("")
    for r in sorted(rand, key=lambda r: -r["overlap"]):
        print(HDR % (r["src"], r["name"][:32], "%.0f" % r["nha"], "%.1f" % r["npair"],
                     "%.1f" % r["nsub_pair"], "%.2f" % r["resid"],
                     "%.0f%%" % (100 * r["overlap"]), r["mode"]))

print("")
print("overlap = fraction of a pose's protein contacts (%.1f A, metals excluded) that"
      % CUT_PAIR)
print("fall on the residue set the crystallographic substrate engages.")
print("Those residues were DEFINED as MUB's own contacts, so MUB's value is the")
print("definition restated. The metric is a pose-overlap measure against a real ligand.")
