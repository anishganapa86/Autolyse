import argparse
import collections
import csv
import glob
import gzip
import os
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs

RDLogger.DisableLog("rdApp.*")

SOURCES = {"lib": "results/subsite_s%d/amiE/poses/*.sdf*",
           "gal": "results/subsite_gal_s%d/amiE/poses/*.sdf*",
           "r6": "results/subsite_r6_s%d/amiE/poses/*.sdf*"}
SEEDS = [0, 1, 2, 3, 4]

SETS = {
    "declared": refs.SUBSITE,
    "contact": refs.SUBSITE_CONTACT_DERIVED,
    "product": {60, 61, 62, 63, 119, 165, 177, 179},
}

REFPOINTS = {
    "substrate": (refs.SUGAR_RING, refs.SUGAR_C8),
    "product": (refs.PRODUCT_RING, refs.PRODUCT_C8),
}

P, RESI, RESN, NAME = refs.receptor()


def pose_read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    for m in sup:
        if m is None:
            continue
        try:
            Chem.FastFindRings(m)
        except Exception:
            pass
        return m
    return None


def heavy(mol):
    c = mol.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx()))
                     for a in mol.GetAtoms() if a.GetAtomicNum() > 1])


def ring_centroids(mol):
    c = mol.GetConformer()
    out = []
    for r in mol.GetRingInfo().AtomRings():
        out.append(np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0))
    return out


def per_pose(mol, subsite, refpoint):
    L = heavy(mol)
    d = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    m = d.min(axis=1)
    in_sub = np.array([r in subsite for r in RESI])
    npair = int((d < refs.CUT_PAIR).sum())
    nsub_pair = int((d[in_sub] < refs.CUT_PAIR).sum())
    hit = m < refs.CUT_RESID
    nres = len(set(int(RESI[k]) for k in np.where(hit & in_sub)[0]))
    overlap = (nsub_pair / npair) if npair else 0.0
    ring, c8 = refpoint
    cens = ring_centroids(mol)
    if cens:
        dr = min(float(np.linalg.norm(c - ring)) for c in cens)
        dc = min(float(np.linalg.norm(c - c8)) for c in cens)
        dz = min(float(np.linalg.norm(c - refs.ZN)) for c in cens)
        if dr <= refs.CUT_MODE and dr <= dc:
            mode = "subsite"
        elif dc <= refs.CUT_MODE:
            mode = "C8pocket"
        else:
            mode = "elsewhere"
    else:
        dr = dc = dz = float("nan")
        mode = "noring"
    return dict(nha=len(L), npair=npair, nsub_pair=nsub_pair, nres=nres,
                overlap=overlap, dr=dr, dc=dc, dz=dz, mode=mode)


def collect(subsite, refpoint):
    acc = collections.defaultdict(list)
    src_of = {}
    for src, pat in sorted(SOURCES.items()):
        for s in SEEDS:
            for path in sorted(glob.glob(pat % s)):
                stem = os.path.basename(path).split(".sdf")[0]
                name = stem.split("_", 1)[1] if stem[:5].isdigit() else stem
                mol = pose_read(path)
                if mol is None:
                    continue
                acc[name].append(per_pose(mol, subsite, refpoint))
                src_of[name] = src
    out = {}
    for name, rows in acc.items():
        g = {}
        for k in ("nha", "npair", "nsub_pair", "nres", "overlap", "dr", "dc", "dz"):
            vals = [r[k] for r in rows if not np.isnan(r[k])]
            g[k] = float(np.mean(vals)) if vals else float("nan")
        modes = collections.Counter(r["mode"] for r in rows)
        g["mode"] = modes.most_common(1)[0][0]
        g["src"] = src_of[name]
        g["nseeds"] = len(rows)
        out[name] = g
    return out


def residual(data):
    names = [n for n in data if data[n]["mode"] != "noring" or True]
    x = np.array([data[n]["nha"] for n in names])
    y = np.array([data[n]["nres"] for n in names])
    a, b = np.polyfit(x, y, 1)
    return {n: float(data[n]["nres"] - (a * data[n]["nha"] + b)) for n in names}, a, b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-csv", default="results/subsite_rederive.csv")
    ap.add_argument("--out-md", default="docs/subsite_rederive.md")
    a = ap.parse_args()

    runs = {}
    for sname, sset in SETS.items():
        for rname, rpt in REFPOINTS.items():
            if sname == "product" and rname == "substrate":
                continue
            if sname == "contact" and rname == "product":
                continue
            key = "%s/%s" % (sname, rname)
            print("collecting %s ..." % key)
            d = collect(sset, rpt)
            if not d:
                raise SystemExit("no poses found; run this where the pose directories live")
            res, slope, icpt = residual(d)
            runs[key] = (d, res, slope, icpt)
            print("  %d compounds, nres = %.4f*HA + %.3f" % (len(d), slope, icpt))

    base = "declared/substrate"
    names = sorted(runs[base][0], key=lambda n: -runs[base][1][n])

    cols = ["name", "src", "nha"]
    for key in runs:
        tag = key.replace("/", "_")
        cols += ["%s_nres" % tag, "%s_resid" % tag, "%s_overlap" % tag, "%s_mode" % tag]
    with open(a.out_csv, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for n in names:
            row = {"name": n, "src": runs[base][0][n]["src"],
                   "nha": "%.0f" % runs[base][0][n]["nha"]}
            for key, (d, res, _, _) in runs.items():
                tag = key.replace("/", "_")
                if n not in d:
                    continue
                row["%s_nres" % tag] = "%.2f" % d[n]["nres"]
                row["%s_resid" % tag] = "%.3f" % res[n]
                row["%s_overlap" % tag] = "%.4f" % d[n]["overlap"]
                row["%s_mode" % tag] = d[n]["mode"]
            w.writerow(row)

    out = []
    A = out.append
    A("# Subsite re-derivation: before and after")
    A("")
    A("Written by `scripts/subsite_rederive.py`. Residue sets and reference points come "
      "from `scripts/refs.py`. Read from the canonical `subsite` pose set, 5 seeds, top "
      "pose per seed, averaged.")
    A("")
    A("| residue set | reference | n | regression |")
    A("|---|---|---|---|")
    for key, (d, res, slope, icpt) in runs.items():
        A("| %s | %s | %d | nres = %.4f*HA + %.3f |"
          % (tuple(key.split("/")) + (len(d), slope, icpt)))
    A("")
    A("| compound | src | HA | " + " | ".join(
        "%s resid | %s overlap | %s mode" % (k, k, k) for k in runs) + " |")
    A("|---|---|---|" + "---|" * (3 * len(runs)))
    for n in names:
        cells = []
        for key, (d, res, _, _) in runs.items():
            if n in d:
                cells += ["%+.2f" % res[n], "%.0f%%" % (100 * d[n]["overlap"]), d[n]["mode"]]
            else:
                cells += ["-", "-", "-"]
        A("| %s | %s | %.0f | %s |"
          % (n, runs[base][0][n]["src"], runs[base][0][n]["nha"], " | ".join(cells)))
    A("")
    for key, (d, res, _, _) in runs.items():
        mv = collections.Counter(d[n]["mode"] for n in d)
        A("- **%s** mode census: %s" % (key, dict(mv)))
    A("")
    bd, br, _, _ = runs[base]
    for key, (d, res, _, _) in runs.items():
        if key == base:
            continue
        common = [n for n in bd if n in d]
        dr = [res[n] - br[n] for n in common]
        do = [d[n]["overlap"] - bd[n]["overlap"] for n in common]
        flip = sum(1 for n in common if d[n]["mode"] != bd[n]["mode"])
        A("- **%s vs %s**: mean residual change %+.3f, mean overlap change %+.1f pp, "
          "census verdict changes for %d of %d compounds."
          % (key, base, float(np.mean(dr)), 100 * float(np.mean(do)), flip, len(common)))
    A("")

    os.makedirs("docs", exist_ok=True)
    open(a.out_md, "w").write("\n".join(out).rstrip() + "\n")
    print("\n".join(out[:20]))
    print()
    print("wrote %s" % a.out_csv)
    print("wrote %s" % a.out_md)


main()
