import argparse
import os

import numpy as np
from scipy.spatial import cKDTree

TARGETS = [
    ("amiE", "results/pockets/amiE.pdb", "results/pockets/amiE_out/amiE_pockets.pqr"),
    ("ace_dekois", "results/pockets/ace_dekois.pdb", "results/pockets/ace_dekois_out/ace_dekois_pockets.pqr"),
    ("ace2_dekois", "results/pockets/ace2_dekois.pdb", "results/pockets/ace2_dekois_out/ace2_dekois_pockets.pqr"),
    ("adam17_dekois", "results/pockets/adam17_dekois.pdb", "results/pockets/adam17_dekois_out/adam17_dekois_pockets.pqr"),
    ("hdac8", "results/pockets/hdac8.pdb", "results/pockets/hdac8_out/hdac8_pockets.pqr"),
    ("hdac8_dekois", "results/pockets/hdac8_dekois.pdb", "results/pockets/hdac8_dekois_out/hdac8_dekois_pockets.pqr"),
    ("qpct_dekois", "results/pockets/qpct_dekois.pdb", "results/pockets/qpct_dekois_out/qpct_dekois_pockets.pqr"),
]

APOLAR_ELEMS = {"C", "S"}
CHARGED = {"ASP", "GLU", "LYS", "ARG"}
POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS", "HIS", "HIE", "HID", "HIP", "TRP"}


def element_of(line):
    e = line[76:78].strip().upper()
    if e:
        return e
    return line[12:16].strip()[:1].upper()


def load_receptor(path):
    xyz, elems, res = [], [], []
    zn = None
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resn = line[17:20].strip()
        if resn in ("HOH", "WAT"):
            continue
        e = element_of(line)
        if e == "H":
            continue
        try:
            p = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        if e == "ZN":
            zn = p
            continue
        xyz.append(p)
        elems.append(e)
        res.append((line[21], line[22:27].strip(), resn))
    return np.array(xyz), elems, res, zn


def load_spheres(path):
    cen, rad, pid = [], [], []
    if not os.path.exists(path):
        return np.zeros((0, 3)), np.zeros(0), []
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        try:
            cen.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            rad.append(float(line[66:76]))
            pid.append(int(line[22:27]))
        except ValueError:
            continue
    return np.array(cen), np.array(rad), pid


def profile(name, rec_path, pqr_path, lo, hi, spacing, clearance, lining_cut):
    if not os.path.exists(rec_path):
        return {"name": name, "error": "missing %s" % rec_path}
    xyz, elems, res, zn = load_receptor(rec_path)
    if zn is None:
        return {"name": name, "error": "no ZN"}
    cen, rad, pid = load_spheres(pqr_path)
    if len(cen) == 0:
        return {"name": name, "error": "no alpha spheres"}

    zn = np.array(zn)
    g = np.arange(-hi, hi + spacing, spacing)
    grid = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3) + zn
    d = np.linalg.norm(grid - zn, axis=1)
    grid = grid[(d >= lo) & (d <= hi)]
    if len(grid) == 0:
        return {"name": name, "error": "empty shell"}

    stree = cKDTree(cen)
    rmax = float(rad.max())
    inside = np.zeros(len(grid), dtype=bool)
    nearest_pid = np.full(len(grid), -1)
    for i, nb in enumerate(stree.query_ball_point(grid, rmax)):
        if not nb:
            continue
        dd = np.linalg.norm(cen[nb] - grid[i], axis=1) - rad[nb]
        if dd.min() <= 0:
            inside[i] = True
            nearest_pid[i] = pid[nb[int(np.argmin(dd))]]

    rtree = cKDTree(xyz)
    clear = np.array([len(x) == 0 for x in rtree.query_ball_point(grid, clearance)])
    cav = inside & clear
    vol = float(cav.sum()) * spacing ** 3

    if cav.sum() == 0:
        return {"name": name, "vol": 0.0, "apolar": float("nan"), "nres": 0,
                "charged": 0, "polar": 0, "pockets": []}

    lin = set()
    for nb in rtree.query_ball_point(grid[cav], lining_cut):
        lin.update(nb)
    lin = sorted(lin)
    ap = sum(1 for i in lin if elems[i] in APOLAR_ELEMS)
    apolar = ap / float(len(lin)) if lin else float("nan")
    rset = {}
    for i in lin:
        rset[res[i]] = rset.get(res[i], 0) + 1
    nres = len(rset)
    nch = sum(1 for k in rset if k[2] in CHARGED)
    npol = sum(1 for k in rset if k[2] in POLAR)

    hist = {}
    for p in nearest_pid[cav]:
        if p > 0:
            hist[p] = hist.get(p, 0) + 1
    top = sorted(hist.items(), key=lambda kv: -kv[1])[:3]
    tot = float(sum(hist.values())) or 1.0
    pockets = [(p, 100.0 * c / tot) for p, c in top]

    return {"name": name, "vol": vol, "apolar": apolar, "nres": nres,
            "charged": nch, "polar": npol, "pockets": pockets}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo", type=float, default=5.0)
    ap.add_argument("--hi", type=float, default=9.0)
    ap.add_argument("--spacing", type=float, default=0.4)
    ap.add_argument("--clearance", type=float, default=2.6)
    ap.add_argument("--lining-cut", type=float, default=4.5)
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    print("catalytic-zinc shell profile, %.1f-%.1f A, grid %.2f A, clearance %.1f A"
          % (args.lo, args.hi, args.spacing, args.clearance))
    print("reference: transferred MurNAc ring centroid sits 7.5 A from the AmiE zinc")
    print()
    print("%-16s %10s %9s %7s %8s %7s   %s"
          % ("target", "cav_vol", "apolar_f", "n_res", "charged", "polar", "top_pockets(%vox)"))

    rows = []
    for name, rec, pqr in TARGETS:
        r = profile(name, rec, pqr, args.lo, args.hi, args.spacing,
                    args.clearance, args.lining_cut)
        if "error" in r:
            print("%-16s %s" % (name, r["error"]))
            continue
        pk = " ".join("P%d:%.0f%%" % (p, f) for p, f in r["pockets"]) or "-"
        print("%-16s %10.1f %9.3f %7d %8d %7d   %s"
              % (r["name"], r["vol"], r["apolar"], r["nres"], r["charged"], r["polar"], pk))
        rows.append(r)

    amie = next((r for r in rows if r["name"] == "amiE"), None)
    panel = [r for r in rows if r["name"] != "amiE"]
    if amie and panel:
        vols = [r["vol"] for r in panel]
        aps = [r["apolar"] for r in panel]
        print()
        print("panel (6 human targets):")
        print("  cav_vol   min %.1f  max %.1f  median %.1f" % (min(vols), max(vols), float(np.median(vols))))
        print("  apolar_f  min %.3f  max %.3f  median %.3f" % (min(aps), max(aps), float(np.median(aps))))
        print()
        print("amiE: cav_vol %.1f, apolar_f %.3f" % (amie["vol"], amie["apolar"]))
        out_vol = amie["vol"] < min(vols) or amie["vol"] > max(vols)
        out_ap = amie["apolar"] < min(aps) or amie["apolar"] > max(aps)
        print()
        print("pre-registered read: AmiE must fall OUTSIDE the panel range on volume or apolar fraction")
        print("  volume outside panel range:  %s" % ("YES" if out_vol else "NO"))
        print("  apolar  outside panel range: %s" % ("YES" if out_ap else "NO"))
        print()
        print("VERDICT: %s" % ("distinguishable on at least one axis"
                               if (out_vol or out_ap) else
                               "NOT distinguishable - AmiE sits inside the panel spread"))

    if args.out and rows:
        with open(args.out, "w") as h:
            h.write("target,cav_vol,apolar_frac,n_lining_res,charged_res,polar_res\n")
            for r in rows:
                h.write("%s,%.2f,%.4f,%d,%d,%d\n"
                        % (r["name"], r["vol"], r["apolar"], r["nres"], r["charged"], r["polar"]))
        print()
        print("wrote %s" % args.out)


main()
