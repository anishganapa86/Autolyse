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

SEEDS = [0, 1, 2, 3, 4]
SETS = {
    ("gallate", "w050"): "results/subsite_gal_s%d/amiE/poses/*.sdf*",
    ("gallate", "w000"): "results/subsite_w000_gal_s%d/amiE/poses/*.sdf*",
    ("flavone", "w050"): "results/aring_s%d/amiE/poses/*.sdf*",
    ("flavone", "w000"): "results/aring_w000_s%d/amiE/poses/*.sdf*",
}
RULE_MEMBERS = ["gal_C02_ethyl", "gal_C03_propyl", "gal_C04_butyl", "gal_C06_hexyl"]
DZNO_OK = 2.6
DZNO_BAD = 3.0
HOLD_DZN = 1.0
SCATTER_DZN = 2.0
REF_PAIRS_HA = 2.26

P, RESI, RESN, NAME = refs.receptor()
IN_SUB = np.array([r in refs.SUBSITE for r in RESI])


def first_pose(path):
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


def measure(mol):
    conf = mol.GetConformer()
    idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    L = np.array([list(conf.GetAtomPosition(i)) for i in idx])
    sym = [mol.GetAtomWithIdx(i).GetSymbol() for i in idx]
    d = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    npair = int((d < refs.CUT_PAIR).sum())
    nsub = int((d[IN_SUB] < refs.CUT_PAIR).sum())
    donor = [k for k, s in enumerate(sym) if s in ("N", "O", "S")]
    dzno = min(float(np.linalg.norm(L[k] - refs.ZN)) for k in donor) if donor else float("nan")
    cens = []
    for r in mol.GetRingInfo().AtomRings():
        pos = [list(conf.GetAtomPosition(i)) for i in r]
        cens.append(np.array(pos).mean(axis=0))
    if cens:
        dr = min(float(np.linalg.norm(c - refs.SUGAR_RING)) for c in cens)
        dc = min(float(np.linalg.norm(c - refs.SUGAR_C8)) for c in cens)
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
    return dict(nha=len(L), npair=npair, pairs_ha=npair / len(L),
                overlap=(nsub / npair) if npair else 0.0,
                d_subsite=dr, d_C8=dc, d_Zn=dz, dZnO=dzno, mode=mode)


def collect():
    data = collections.defaultdict(dict)
    for (series, weight), pat in SETS.items():
        per = collections.defaultdict(list)
        for s in SEEDS:
            for path in sorted(glob.glob(pat % s)):
                stem = os.path.basename(path).split(".sdf")[0]
                name = stem.split("_", 1)[1] if stem[:5].isdigit() else stem
                mol = first_pose(path)
                if mol is None:
                    continue
                per[name].append(measure(mol))
        for name, rows in per.items():
            g = {"series": series, "nseeds": len(rows)}
            for k in ("nha", "npair", "pairs_ha", "overlap", "d_subsite", "d_C8", "d_Zn", "dZnO"):
                v = [r[k] for r in rows if not np.isnan(r[k])]
                g[k] = float(np.mean(v)) if v else float("nan")
                g[k + "_sd"] = float(np.std(v)) if v else float("nan")
            g["dZnO_each"] = [r["dZnO"] for r in rows]
            g["mode"] = collections.Counter(r["mode"] for r in rows).most_common(1)[0][0]
            data[name][weight] = g
    return data


def fmt(v, nd=2):
    return "-" if v is None or (isinstance(v, float) and np.isnan(v)) else ("%." + str(nd) + "f") % v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-csv", default="results/w000_control.csv")
    ap.add_argument("--out-md", default="docs/w000_control.md")
    a = ap.parse_args()

    data = collect()
    have = {w for n in data for w in data[n]}
    if "w000" not in have:
        raise SystemExit("no w000 poses found; run scripts/run_w000_control.sh first")
    if "w050" not in have:
        raise SystemExit("no w050 poses found; run this where the pose directories live")

    both = [n for n in data if "w050" in data[n] and "w000" in data[n]]
    if not both:
        raise SystemExit("no compound has poses under both weights")

    out = []
    A = out.append
    A("# w000 control: result")
    A("")
    A("Written by `scripts/w000_control.py`. Pre-registration in `docs/w000_prereg.md`, "
      "written before this run. Geometry references from `scripts/refs.py`. Top pose per "
      "seed, %d seeds, averaged. Scores are not compared between weights because removing "
      "an attractive term shifts every affinity by construction." % len(SEEDS))
    A("")
    A("## Geometry, both weights")
    A("")
    A("| compound | series | d_sub w050 | d_sub w000 | d_C8 w050 | d_C8 w000 | d_Zn w050 | d_Zn w000 | Δ | dZnO w050 | dZnO w000 | Δ | mode w050 | mode w000 |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for n in sorted(both, key=lambda x: (data[x]["w050"]["series"], x)):
        a5, a0 = data[n]["w050"], data[n]["w000"]
        A("| %s | %s | %s | %s | %s | %s | %s | %s | %+.2f | %s | %s | %+.2f | %s | %s |"
          % (n, a5["series"], fmt(a5["d_subsite"]), fmt(a0["d_subsite"]),
             fmt(a5["d_C8"]), fmt(a0["d_C8"]), fmt(a5["d_Zn"]), fmt(a0["d_Zn"]),
             a0["d_Zn"] - a5["d_Zn"], fmt(a5["dZnO"]), fmt(a0["dZnO"]),
             a0["dZnO"] - a5["dZnO"], a5["mode"], a0["mode"]))
    A("")

    A("## Over-burial: contacts per heavy atom against the 2Y2B reference of %.2f" % REF_PAIRS_HA)
    A("")
    A("| compound | nHA | pairs/HA w050 | pairs/HA w000 | Δ | w050 / ref | w000 / ref |")
    A("|---|---|---|---|---|---|---|")
    for n in sorted(both, key=lambda x: (data[x]["w050"]["series"], x)):
        a5, a0 = data[n]["w050"], data[n]["w000"]
        A("| %s | %.0f | %.2f | %.2f | %+.2f | %.2fx | %.2fx |"
          % (n, a5["nha"], a5["pairs_ha"], a0["pairs_ha"],
             a0["pairs_ha"] - a5["pairs_ha"],
             a5["pairs_ha"] / REF_PAIRS_HA, a0["pairs_ha"] / REF_PAIRS_HA))
    A("")
    A("CONTEXT.md §5 states no size-matched crystallographic reference exists below 19 "
      "heavy atoms, so compounds under that are reported separately and must not carry "
      "the comparison. The 2Y2B reference is 19 HA.")
    A("")
    for series in sorted(set(data[n]["w050"]["series"] for n in both)):
        sel = [n for n in both if data[n]["w050"]["series"] == series]
        for lab, pick in (("size-matched, >=19 HA", [n for n in sel if data[n]["w050"]["nha"] >= 19]),
                          ("below the 19 HA floor", [n for n in sel if data[n]["w050"]["nha"] < 19])):
            if not pick:
                continue
            m5 = float(np.mean([data[n]["w050"]["pairs_ha"] for n in pick]))
            m0 = float(np.mean([data[n]["w000"]["pairs_ha"] for n in pick]))
            A("- **%s**, %s (n=%d): w050 %.2f, w000 %.2f, change %+.2f, against the %.2f "
              "reference. %s" % (series, lab, len(pick), m5, m0, m0 - m5, REF_PAIRS_HA,
                                 ", ".join(sorted(pick))))
    A("")

    A("## Overlap")
    A("")
    A("| compound | overlap w050 | overlap w000 | Δ pp |")
    A("|---|---|---|---|")
    for n in sorted(both, key=lambda x: (data[x]["w050"]["series"], x)):
        a5, a0 = data[n]["w050"], data[n]["w000"]
        A("| %s | %.0f%% | %.0f%% | %+.0f |"
          % (n, 100 * a5["overlap"], 100 * a0["overlap"],
             100 * (a0["overlap"] - a5["overlap"])))
    A("")

    A("## Pre-registered decision rule")
    A("")
    members = [n for n in RULE_MEMBERS if n in both]
    A("Judged on %s." % ", ".join("`%s`" % m for m in members))
    A("")
    dzn = [abs(data[n]["w000"]["d_Zn"] - data[n]["w050"]["d_Zn"]) for n in members]
    med = float(np.median(dzn)) if dzn else float("nan")
    modes_same = all(data[n]["w000"]["mode"] == data[n]["w050"]["mode"] for n in members)
    seeds_ok = all(sum(1 for v in data[n]["w000"]["dZnO_each"] if v < DZNO_OK) >= 4
                   for n in members)
    majority_bad = (sum(1 for n in members if data[n]["w000"]["dZnO"] > DZNO_BAD)
                    > len(members) / 2.0) if members else False
    A("- median |Δd_Zn| = **%.2f Å** (HOLD needs < %.1f, SCATTER needs > %.1f)"
      % (med, HOLD_DZN, SCATTER_DZN))
    A("- per-member |Δd_Zn|: %s"
      % ", ".join("%s %.2f" % (m, abs(data[m]["w000"]["d_Zn"] - data[m]["w050"]["d_Zn"]))
                  for m in members))
    A("- members failing the dZnO seed test: %s"
      % (", ".join("%s (%d/5 seeds under %.1f)"
                   % (m, sum(1 for v in data[m]["w000"]["dZnO_each"] if v < DZNO_OK), DZNO_OK)
                   for m in members
                   if sum(1 for v in data[m]["w000"]["dZnO_each"] if v < DZNO_OK) < 4) or "none"))
    A("- census verdict unchanged for every member: **%s**" % modes_same)
    A("- dZnO < %.1f Å in at least 4 of 5 seeds for every member: **%s**" % (DZNO_OK, seeds_ok))
    A("- dZnO > %.1f Å for a majority of members: **%s**" % (DZNO_BAD, majority_bad))
    A("")
    if med < HOLD_DZN and modes_same and seeds_ok:
        verdict = "HOLD"
    elif med > SCATTER_DZN or majority_bad:
        verdict = "SCATTER"
    else:
        verdict = "PARTIAL"
    A("### Verdict: %s" % verdict)
    A("")
    if verdict == "HOLD":
        A("The modes do not depend on the custom term. Per the pre-registration, the "
          "claim that may be written is the narrow one: the zinc-anchored mode survives "
          "removal of the added metal term. It must **not** be written as independence "
          "from the scoring function's metal bias, because `non_dir_h_bond` still fires "
          "on Zn-acceptor pairs and retains 68% of the attraction at %.2f Å."
          % refs.REF_ZN_O)
    elif verdict == "SCATTER":
        A("Per the pre-registration, the following are **withdrawn, not softened**: the "
          "zinc-anchored mechanism in §6, the C00/C01 chain-length cliff, the ring/tail "
          "split reading, and the claim that the gallates reproduce Imberty's tolcapone "
          "picture.")
    else:
        A("Per the pre-registration, each affected §6 finding is restated with its w000 "
          "number beside it rather than withdrawn or left alone.")
    A("")

    A("## The C00/C01 cliff")
    A("")
    A("| compound | d_subsite w050 | d_subsite w000 | d_Zn w050 | d_Zn w000 |")
    A("|---|---|---|---|---|")
    for n in ["gal_C00_gallic", "gal_C01_methyl", "gal_C02_ethyl", "gal_C03_propyl",
              "gal_C04_butyl", "gal_C06_hexyl", "gal_C08_octyl", "gal_C12_dodecyl"]:
        if n not in both:
            continue
        a5, a0 = data[n]["w050"], data[n]["w000"]
        A("| %s | %s | %s | %s | %s |" % (n, fmt(a5["d_subsite"]), fmt(a0["d_subsite"]),
                                          fmt(a5["d_Zn"]), fmt(a0["d_Zn"])))
    A("")

    cols = ["compound", "series", "weight", "nseeds", "nha", "npair", "pairs_ha",
            "overlap", "d_subsite", "d_C8", "d_Zn", "dZnO", "dZnO_sd", "mode"]
    with open(a.out_csv, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for n in sorted(both):
            for weight in ("w050", "w000"):
                g = data[n][weight]
                w.writerow({"compound": n, "series": g["series"], "weight": weight,
                            "nseeds": g["nseeds"], "nha": "%.0f" % g["nha"],
                            "npair": "%.1f" % g["npair"], "pairs_ha": "%.3f" % g["pairs_ha"],
                            "overlap": "%.4f" % g["overlap"],
                            "d_subsite": "%.3f" % g["d_subsite"], "d_C8": "%.3f" % g["d_C8"],
                            "d_Zn": "%.3f" % g["d_Zn"], "dZnO": "%.3f" % g["dZnO"],
                            "dZnO_sd": "%.3f" % g["dZnO_sd"], "mode": g["mode"]})

    os.makedirs("docs", exist_ok=True)
    open(a.out_md, "w").write("\n".join(out).rstrip() + "\n")
    print("\n".join(out))
    print()
    print("wrote %s" % a.out_csv)
    print("wrote %s" % a.out_md)


main()
