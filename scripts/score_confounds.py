import csv
import glob
import gzip
import os
import sys

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
SOURCES = {"lib": "results/subsite_s%d/amiE",
           "gal": "results/subsite_gal_s%d/amiE",
           "r6": "results/subsite_r6_s%d/amiE"}
EXTRA = {"rand": "results/rand_s%d/amiE",
         "r5": "results/subsite_r5_s%d/amiE",
         "aring": "results/aring_s%d/amiE"}
SEEDS = [0, 1, 2, 3, 4]
CUT = 4.0
METALS = {"ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD"}
SKIP = {"HOH", "WAT", "DOD"}
NAME_KEYS = ("name", "ligand", "title", "compound", "mol")
MIN_COV = 0.8

for k in sys.argv[1:]:
    if k in EXTRA:
        SOURCES[k] = EXTRA[k]


def protein():
    out = []
    for l in open(REC):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
        resn = l[17:20].strip().upper()
        if el == "H" or resn in SKIP or el in METALS or resn in METALS:
            continue
        out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(out)


P = protein()
seen_props = set()


def pose_data(path):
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
    props = {}
    for k in m.GetPropNames():
        seen_props.add(k)
        try:
            props[k] = float(m.GetProp(k))
        except (ValueError, TypeError):
            continue
    d = np.linalg.norm(lig[:, None, :] - P[None, :, :], axis=2)
    return len(lig), int((d < CUT).sum()), props


def read_csv_scores(base):
    for cand in (os.path.join(base, "results.csv"),
                 os.path.join(os.path.dirname(base), "results.csv")):
        if not os.path.exists(cand):
            continue
        with open(cand) as fh:
            rows = list(csv.DictReader(fh))
        if not rows:
            continue
        cols = list(rows[0].keys())
        nk = next((c for c in cols if c.strip().lower() in NAME_KEYS), cols[0])
        out, keep = {}, []
        for c in cols:
            if c == nk:
                continue
            ok = [r.get(c, "") for r in rows]
            ok = [v for v in ok if v not in (None, "", "NA", "nan", "None")]
            if not ok:
                continue
            try:
                [float(v) for v in ok]
            except ValueError:
                continue
            keep.append(c)
        for r in rows:
            name = (r.get(nk) or "").strip()
            if not name:
                continue
            vals = {}
            for c in keep:
                v = r.get(c, "")
                if v in (None, "", "NA", "nan", "None"):
                    continue
                vals["csv:" + c] = float(v)
            out[name] = vals
        return out, cand, nk, keep
    return {}, None, None, []


def ranks(v):
    v = np.asarray(v, dtype=float)
    o = np.argsort(v, kind="mergesort")
    r = np.empty(len(v), dtype=float)
    r[o] = np.arange(len(v), dtype=float)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = r[o[i:j + 1]].mean()
        i = j + 1
    return r


def pearson(a, b):
    a = np.asarray(a, dtype=float) - np.mean(a)
    b = np.asarray(b, dtype=float) - np.mean(b)
    den = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / den) if den else float("nan")


def spearman(a, b):
    return pearson(ranks(a), ranks(b))


acc = {}
csv_paths, csv_cols = set(), set()
for src, root in sorted(SOURCES.items()):
    for s in SEEDS:
        base = root % s
        cs, cpath, nk, keep = read_csv_scores(base)
        if cpath:
            csv_paths.add("%s  (name col '%s', numeric: %s)"
                          % (cpath, nk, ",".join(keep) or "none"))
            csv_cols.update("csv:" + c for c in keep)
        for path in sorted(glob.glob(os.path.join(base, "poses", "*.sdf*"))):
            name = os.path.basename(path).split(".")[0]
            d = pose_data(path)
            if d is None:
                continue
            nha, npair, props = d
            row = dict(props)
            row.update(cs.get(name, {}))
            e = acc.setdefault((src, name), {"nha": [], "npair": [], "sc": {}})
            e["nha"].append(nha)
            e["npair"].append(npair)
            for c, v in row.items():
                e["sc"].setdefault(c, []).append(v)

if not acc:
    raise SystemExit("no poses found under: %s" % ", ".join(sorted(SOURCES)))

allcols = sorted({c for e in acc.values() for c in e["sc"]})
usable = [c for c in allcols
          if sum(1 for e in acc.values() if c in e["sc"]) >= MIN_COV * len(acc)]

print("sources: %s   compounds: %d   seeds: %s"
      % (", ".join(sorted(SOURCES)), len(acc), ",".join(str(s) for s in SEEDS)))
print("")
print("--- what the pose files actually carry ---")
print("SDF property names seen: %s" % (", ".join(sorted(seen_props)) or "none"))
print("results.csv files read:")
for p in sorted(csv_paths) or ["  none found"]:
    print("  %s" % p)
print("numeric series available: %s" % (", ".join(allcols) or "none"))
print("usable (>=%.0f%% coverage): %s" % (100 * MIN_COV, ", ".join(usable) or "none"))
print("")

has_cnn = any("cnn" in c.lower() for c in usable)
has_vina = any(k in c.lower() for c in usable
               for k in ("vina", "minimizedaffinity", "affinity", "score", "energy"))

if not has_cnn:
    print("NO CNN SERIES. The canonical protocol is --cnn-scoring none, so no CNN score")
    print("was ever written for these poses. Job 1 needs a rescore of the EXISTING poses")
    print("so both scores describe the same object:")
    print("  for f in results/subsite_*/amiE/poses/*.sdf*; do")
    print("    gnina --score_only --receptor %s \\" % REC)
    print("          --ligand \"$f\" --cnn_scoring rescore")
    print("  done")
    print("Capture CNNscore/CNNaffinity per pose, write them back as SDF tags or a csv")
    print("beside results.csv, then re-run. Do NOT substitute the pre-November runs:")
    print("they carry all four October defects.")
    print("")
if not has_vina:
    print("NO AFFINITY SERIES EITHER. Nothing numeric that looks like a docking score was")
    print("found in the SDF tags or results.csv. Send one pose file's tag block and one")
    print("results.csv header and this gets pointed at the right field.")
    print("")

rows = []
for (src, name), e in acc.items():
    nha = float(np.mean(e["nha"]))
    npair = float(np.mean(e["npair"]))
    r = {"src": src, "name": name, "nha": nha, "npair": npair,
         "prha": npair / nha if nha else float("nan")}
    for c in usable:
        r[c] = float(np.mean(e["sc"][c])) if c in e["sc"] else float("nan")
    rows.append(r)

if usable:
    rows = [r for r in rows if all(not np.isnan(r[c]) for c in usable)]
if not rows:
    raise SystemExit("no compound has a complete score row")

nha = [r["nha"] for r in rows]
prha = [r["prha"] for r in rows]
npair = [r["npair"] for r in rows]

print("--- geometry confounds, independent of any score, n=%d ---" % len(rows))
print("%-26s %8s %8s" % ("", "r", "rho"))
print("%-26s %8.3f %8.3f" % ("pairs/HA vs HA", pearson(prha, nha), spearman(prha, nha)))
print("%-26s %8.3f %8.3f" % ("nPair vs HA", pearson(npair, nha), spearman(npair, nha)))
print("")
print("pairs/HA falling with size is the geometric effect that forces the size-matched")
print("form of the over-burial claim. nPair rising with size is why raw contact counts")
print("are a heavy-atom count in disguise.")
print("")

if not usable:
    raise SystemExit("no score series to correlate; see the two notes above")

print("--- score confounds, n=%d ---" % len(rows))
print("%-26s %8s %8s %8s %8s %8s %8s"
      % ("score", "r_HA", "rho_HA", "r_pr/HA", "rho_pr/HA", "r_nPair", "rho_nPair"))
for c in usable:
    v = [r[c] for r in rows]
    print("%-26s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f"
          % (c[:26], pearson(v, nha), spearman(v, nha),
             pearson(v, prha), spearman(v, prha),
             pearson(v, npair), spearman(v, npair)))
print("")

cnn = [c for c in usable if "cnn" in c.lower()]
aff = [c for c in usable if c not in cnn]
if cnn and aff:
    print("--- do the two score families agree with each other? ---")
    for a in aff:
        for b in cnn:
            va, vb = [r[a] for r in rows], [r[b] for r in rows]
            print("%-20s vs %-20s  r %6.3f  rho %6.3f"
                  % (a[:20], b[:20], pearson(va, vb), spearman(va, vb)))
    print("")
    print("If both track pairs/HA about equally, CNN rescoring adds nothing beyond")
    print("contact counting on this target.")
    print("")

for c in usable:
    v = np.array([r[c] for r in rows], dtype=float)
    lower_better = "cnn" not in c.lower()
    le = v / np.array(nha, dtype=float)
    sgn = 1.0 if lower_better else -1.0
    order_raw = np.argsort(sgn * v)
    order_le = np.argsort(sgn * le)
    top = max(10, len(rows) // 10)
    a = [rows[i]["name"] for i in order_raw[:top]]
    b = [rows[i]["name"] for i in order_le[:top]]
    print("--- %s: raw vs per-heavy-atom, top %d (%s is better) ---"
          % (c, top, "lower" if lower_better else "higher"))
    print("    overlap %d/%d   Spearman(raw, per-HA) %.3f"
          % (len(set(a) & set(b)), top, spearman(v, le)))
    print("    %-34s %9s %5s %10s %9s" % ("raw top", c[:9], "HA", "per-HA", "pairs/HA"))
    for i in order_raw[:top]:
        r = rows[i]
        print("    %-34s %9.2f %5.0f %10.3f %9.2f"
              % (r["name"][:34], r[c], r["nha"], r[c] / r["nha"], r["prha"]))
    print("    %-34s %9s %5s %10s %9s" % ("per-HA top", c[:9], "HA", "per-HA", "pairs/HA"))
    for i in order_le[:top]:
        r = rows[i]
        print("    %-34s %9.2f %5.0f %10.3f %9.2f"
              % (r["name"][:34], r[c], r["nha"], r[c] / r["nha"], r["prha"]))
    print("")

print("pairs/HA = protein-ligand heavy-atom pairs under %.1f A per ligand heavy atom,"
      % CUT)
print("metals excluded. A strong correlation with HA means the ranking is substantially")
print("a size ranking, which is the failure mode ligand efficiency exists to expose.")
