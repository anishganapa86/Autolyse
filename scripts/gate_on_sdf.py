import glob, gzip, sys
import numpy as np
from rdkit import Chem, RDLogger
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs
RDLogger.DisableLog("rdApp.*")

REF = refs.GATE_PDB
RINGNAMES = list(refs.RING_ATOMS)


def ref_centroid(path=REF):
    pts = {}
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() != "AH0":
            continue
        nm = line[12:16].strip()
        if nm in RINGNAMES:
            pts[nm] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
    if len(pts) != 6:
        sys.exit("reference ring incomplete, got %s" % sorted(pts))
    return np.array([pts[n] for n in RINGNAMES]).mean(axis=0)


def ring_centroid(m):
    pick = None
    for r in m.GetRingInfo().AtomRings():
        if len(r) != 6:
            continue
        nums = [m.GetAtomWithIdx(i).GetAtomicNum() for i in r]
        if nums.count(6) == 5 and (nums.count(8) + nums.count(16)) == 1:
            pick = r
            break
        if pick is None:
            pick = r
    if pick is None:
        return None
    c = m.GetConformer()
    return np.array([list(c.GetAtomPosition(i)) for i in pick]).mean(axis=0)


def poses(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as fh:
        for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False):
            if m is None:
                continue
            try:
                m.UpdatePropertyCache(strict=False)
                Chem.FastFindRings(m)
            except Exception:
                continue
            yield m


def gates(pattern):
    ref = ref_centroid()
    out = {}
    for f in sorted(glob.glob(pattern)):
        for m in poses(f):
            cen = ring_centroid(m)
            if cen is None:
                continue
            name = m.GetProp("_Name").strip() if m.HasProp("_Name") else f
            out.setdefault(name, []).append(float(np.linalg.norm(cen - ref)))
    return out


def report(label, g):
    print("")
    print("%-40s %6s %7s %7s %7s %6s" % (label, "n", "best", "p05", "median", "n<1.5"))
    if not g:
        print("  no poses matched")
        return
    for name in sorted(g):
        a = np.array(g[name])
        print("%-40s %6d %7.3f %7.3f %7.3f %6d" % (
            name, a.size, a.min(), np.percentile(a, 5), np.median(a), int((a < 1.5).sum())))


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        sys.exit("usage: gate_on_sdf.py label=glob [label=glob ...]")
    for a in args:
        label, _, pat = a.partition("=")
        report(label, gates(pat))
