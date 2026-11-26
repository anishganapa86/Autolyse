import csv
import glob
import gzip

import numpy as np
from rdkit import Chem, RDLogger

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs
RDLogger.DisableLog("rdApp.*")

REC = refs.REC
SUB = refs.SUBSTRATE_PDB
PROD = refs.PRODUCT_PDB
CACHE = "results/pose_metrics.csv"
OPTIONAL_CACHE_NOTE = "pass --cache=PATH to rebuild into a different file"
REFCACHE = "results/pose_metrics_refs.csv"

SOURCES = {"lib": "results/subsite_s%d/amiE",
           "gal": "results/subsite_gal_s%d/amiE",
           "r6": "results/subsite_r6_s%d/amiE"}
OPTIONAL = {"w000gal": "results/subsite_w000_gal_s%d/amiE",
            "w000aring": "results/aring_w000_s%d/amiE",
            "rand": "results/rand_s%d/amiE",
            "r5": "results/subsite_r5_s%d/amiE",
            "aring": "results/aring_s%d/amiE"}
SEEDS = [0, 1, 2, 3, 4]
SUBSITE = refs.SUBSITE
RING = set(refs.RING_ATOMS)
CUT_PAIR = refs.CUT_PAIR
CUT_RESID = refs.CUT_RESID
CUT_MODE = refs.CUT_MODE
METALS = refs.METALS
SKIP = refs.SKIP_RES

FIELDS = ["src", "name", "nha", "npair", "nsub_pair", "nres", "overlap",
          "prha", "dr", "dc", "dz", "mode", "affinity", "nseeds"]


def _receptor():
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
    return (np.array([p[1] for p in prot]),
            np.array([p[0] for p in prot]), zn)


P, RESI, ZN = _receptor()
IN_SUB = np.array([r in SUBSITE for r in RESI])


def _hetatm(path, resn=None):
    out = {}
    for l in open(path):
        if not l.startswith("HETATM"):
            continue
        if (l[76:78].strip() or l[12:16].strip()[0]).upper() == "H":
            continue
        r = l[17:20].strip()
        if resn and r != resn:
            continue
        out.setdefault(r, []).append(
            (l[12:16].strip(),
             np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return out


def _substrate_refs():
    byres = _hetatm(SUB)
    if "MUB" not in byres:
        raise SystemExit("no MUB in %s" % SUB)
    ring = [p for nm, p in byres["MUB"] if nm in RING]
    c8 = next((p for nm, p in byres["MUB"] if nm == "C8"), None)
    if len(ring) != 6 or c8 is None:
        raise SystemExit("MUB ring (%d/6) or C8 missing" % len(ring))
    return np.array(ring).mean(axis=0), c8, byres


REF_RING, REF_C8, SUB_BYRES = _substrate_refs()


def metrics(lig):
    d = np.linalg.norm(lig[:, None, :] - P[None, :, :], axis=2)
    close = d < CUT_PAIR
    npair = int(close.sum())
    nsub_pair = int(close[:, IN_SUB].sum())
    near = (d < CUT_RESID).any(axis=0)
    nres = len({int(r) for r, ok in zip(RESI, near) if ok and r in SUBSITE})
    dz = float(np.linalg.norm(lig - ZN[None, :], axis=1).min())
    return len(lig), npair, nsub_pair, nres, dz


def verdict(dr, dc):
    if not np.isfinite(dr):
        return "noring"
    if dr < CUT_MODE and dr <= dc:
        return "subsite"
    if dc < CUT_MODE and dc < dr:
        return "C8pocket"
    return "elsewhere"


def _pose(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    m = next((x for x in sup if x is not None), None)
    if m is None:
        return None
    c = m.GetConformer()
    lig = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())
                    if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
    if not len(lig):
        return None
    Chem.FastFindRings(m)
    cents = [np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0)
             for r in m.GetRingInfo().AtomRings()]
    aff = float("nan")
    for k in ("minimizedAffinity", "best_vina", "affinity"):
        if m.HasProp(k):
            try:
                aff = float(m.GetProp(k))
                break
            except ValueError:
                pass
    return lig, cents, aff


def build(extra=()):
    src = dict(SOURCES)
    for k in extra:
        if k in OPTIONAL:
            src[k] = OPTIONAL[k]
    acc = {}
    for s_name, root in sorted(src.items()):
        for s in SEEDS:
            pat = os.path.join(root % s, "poses", "*.sdf*")
            for path in sorted(glob.glob(pat)):
                got = _pose(path)
                if got is None:
                    continue
                lig, cents, aff = got
                name = os.path.basename(path).split(".")[0]
                e = acc.setdefault((s_name, name),
                                   {"m": [], "dr": [], "dc": [], "aff": []})
                e["m"].append(metrics(lig))
                if cents:
                    e["dr"].append(min(float(np.linalg.norm(x - REF_RING))
                                       for x in cents))
                    e["dc"].append(min(float(np.linalg.norm(x - REF_C8))
                                       for x in cents))
                if np.isfinite(aff):
                    e["aff"].append(aff)
    rows = []
    for (s_name, name), e in acc.items():
        a = np.array(e["m"], dtype=float).mean(axis=0)
        nha, npair, nsub_pair, nres, dz = a
        dr = float(np.mean(e["dr"])) if e["dr"] else float("nan")
        dc = float(np.mean(e["dc"])) if e["dc"] else float("nan")
        rows.append({"src": s_name, "name": name, "nha": nha, "npair": npair,
                     "nsub_pair": nsub_pair, "nres": nres,
                     "overlap": nsub_pair / npair if npair else float("nan"),
                     "prha": npair / nha if nha else float("nan"),
                     "dr": dr, "dc": dc, "dz": dz, "mode": verdict(dr, dc),
                     "affinity": float(np.mean(e["aff"])) if e["aff"] else float("nan"),
                     "nseeds": len(e["m"])})
    if not rows:
        raise SystemExit("no poses found; run from the repo root")
    rows.sort(key=lambda r: (r["src"], r["name"]))
    return rows


def build_refs():
    out = []
    full = np.array([p for ats in SUB_BYRES.values() for _, p in ats])
    out.append(("FULL muropeptide (4KNL)",) + metrics(full)[:4])
    mub = np.array([p for _, p in SUB_BYRES["MUB"]])
    out.append(("MUB residue only",) + metrics(mub)[:4])
    pep = np.array([p for r, ats in SUB_BYRES.items() if r != "MUB"
                    for _, p in ats])
    if len(pep):
        out.append(("peptide only",) + metrics(pep)[:4])
    if os.path.exists(PROD):
        prod = _hetatm(PROD)
        pl = np.array([p for ats in prod.values() for _, p in ats])
        if len(pl):
            out.append(("2Y2B product state",) + metrics(pl)[:4])
    refs = []
    for label, nha, npair, nsub, nres in out:
        refs.append({"label": label, "nha": nha, "npair": npair,
                     "nsub_pair": nsub, "nres": nres,
                     "prha": npair / nha if nha else float("nan"),
                     "overlap": nsub / npair if npair else float("nan")})
    return refs


def _write(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def _read(path, floats):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k in floats:
            if k in r:
                try:
                    r[k] = float(r[k])
                except (ValueError, TypeError):
                    r[k] = float("nan")
    return rows


FLOATS = ["nha", "npair", "nsub_pair", "nres", "overlap", "prha",
          "dr", "dc", "dz", "affinity", "nseeds"]
RFLOATS = ["nha", "npair", "nsub_pair", "nres", "prha", "overlap"]
RFIELDS = ["label", "nha", "npair", "nsub_pair", "nres", "prha", "overlap"]


def load(rebuild=False, extra=(), cache=None, refcache=None):
    global CACHE, REFCACHE
    if cache:
        CACHE = cache
    if refcache:
        REFCACHE = refcache
    if rebuild or not os.path.exists(CACHE):
        rows = build(extra)
        _write(CACHE, rows, FIELDS)
        print("built %s  (%d compounds)" % (CACHE, len(rows)))
    else:
        rows = _read(CACHE, FLOATS)
    if rebuild or not os.path.exists(REFCACHE):
        refs = build_refs()
        _write(REFCACHE, refs, RFIELDS)
        print("built %s  (%d references)" % (REFCACHE, len(refs)))
    else:
        refs = _read(REFCACHE, RFLOATS)
    return rows, refs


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


def residual(rows):
    x = np.array([r["nha"] for r in rows], dtype=float)
    y = np.array([r["nres"] for r in rows], dtype=float)
    slope, icpt = np.polyfit(x, y, 1)
    for r in rows:
        r["resid"] = r["nres"] - (slope * r["nha"] + icpt)
    return slope, icpt


def pretty(name):
    n = name.split("_", 1)[-1] if name[:5].isdigit() else name
    return n.replace("_", " ")


if __name__ == "__main__":
    import sys
    for _a in sys.argv[1:]:
        if _a.startswith("--cache="):
            CACHE = _a.split("=", 1)[1]
            REFCACHE = CACHE.replace(".csv", "_refs.csv")
    if "--rebuild" in sys.argv:
        _alt = [a for a in sys.argv[1:] if a in OPTIONAL]
        if _alt and CACHE == "results/pose_metrics.csv":
            raise SystemExit(
                "refusing to rebuild the default cache with extra sources %s.\n"
                "results/pose_metrics.csv is the committed w050 cache that the three "
                "fig_* scripts read.\npass --cache=results/pose_metrics_<tag>.csv "
                "to write elsewhere." % _alt)
    rows, refs = load(rebuild="--rebuild" in sys.argv,
                      extra=[a for a in sys.argv[1:] if a in OPTIONAL])
    residual(rows)
    print("%d compounds, %d references" % (len(rows), len(refs)))
    print("affinity present for %d of %d"
          % (sum(1 for r in rows if np.isfinite(r["affinity"])), len(rows)))
    for r in refs:
        print("  %-26s %3.0f HA  %5.2f pairs/HA  %3.0f%% overlap"
              % (r["label"], r["nha"], r["prha"], 100 * r["overlap"]))
