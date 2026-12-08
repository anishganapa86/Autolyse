import argparse
import csv
import glob
import os
import sys
from statistics import median

import numpy as np
from rdkit import Chem
from scipy.stats import binomtest, mannwhitneyu, spearmanr, wilcoxon

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gate_set as gs

PAIRS = [
    ("glcnac_o3", "glc_o3"),
    ("murnac_lactyl", "murnac_lactyl_deN"),
    ("deoxy_murnac", "deoxy_murnac_deN"),
    ("glcnac_c6", "glc_c6"),
    ("galnac_o3", "gal_o3"),
    ("mannac_o3", "man_o3"),
    ("thio_glcnac_o3", "thio_glc_o3"),
    ("glcnac_o3_c3epi", "glc_o3_c3epi"),
    ("glcnac_o4", "glc_o4"),
    ("xylnac_o3", "xyl_o3"),
]
ZBG_TOKENS = ("hydroxamate", "thiol")
RECEPTORS = [
    ("prot", "r4prot", "3LAT-derived receptor, structures/rec_primary_nowat_h.pdb"),
    ("dgx", "r4dgx", "9DGX receptor, structures/rec_9dgx_nowat_h.pdb"),
]
VERSIONS = [("committed", "committed null (zinc in the clash tree)"),
            ("oldstyle", "re-run, old rule (zinc in the clash tree, no separate cutoff)"),
            ("corrected", "re-run, corrected rule (metals out of the tree, zinc clash 1.9 A)")]


def parse_name(name):
    if "__" not in name:
        return None, None, None
    base, state = name.rsplit("__", 1)
    for tok in ZBG_TOKENS:
        if base.endswith("_" + tok):
            return base[: -(len(tok) + 1)], tok, state
    return None, None, state


def load_designs(path):
    ha, group = {}, {}
    for r in csv.DictReader(open(path)):
        if r["group"] == "control":
            continue
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        ha[(r["scaffold"], r["zbg"])] = m.GetNumHeavyAtoms()
        group[r["scaffold"]] = r["group"]
    return ha, group


def load_table(path, obs_key, states=None):
    rows, skipped = [], []
    for r in csv.DictReader(open(path)):
        scaf, zbg, state = parse_name(r["ligand"])
        if scaf is None:
            skipped.append(r["ligand"])
            continue
        if states is not None and state not in states:
            continue
        if not r.get(obs_key) or not r.get("p_value") or not r.get("null_median"):
            continue
        rows.append({"ligand": r["ligand"], "scaffold": scaf, "zbg": zbg, "state": state,
                     "obs_best": float(r[obs_key]), "null_median": float(r["null_median"]),
                     "p_value": float(r["p_value"])})
    return rows, skipped


def per_core(rows, field):
    out = {}
    for r in rows:
        out.setdefault(r["scaffold"], []).append(r[field])
    return {k: median(v) for k, v in out.items()}


def sign_test(a, b):
    d = [x - y for x, y in zip(a, b)]
    lo = sum(1 for x in d if x < 0)
    hi = sum(1 for x in d if x > 0)
    n = lo + hi
    if n == 0:
        return lo, hi, None
    return lo, hi, binomtest(lo, n, 0.5, alternative="greater").pvalue


def tests(rows, group):
    medp = per_core(rows, "p_value")
    medobs = per_core(rows, "obs_best")
    mednull = per_core(rows, "null_median")
    usable = [(a, b) for a, b in PAIRS if a in medp and b in medp]
    pa = [medp[a] for a, b in usable]
    pb = [medp[b] for a, b in usable]
    oa = [medobs[a] for a, b in usable]
    ob = [medobs[b] for a, b in usable]
    out = {"n_pairs": len(usable), "medp": medp, "medobs": medobs, "mednull": mednull,
           "usable": usable}
    out["sign_p"] = sign_test(pa, pb)
    out["sign_raw"] = sign_test(oa, ob)
    try:
        out["wil_p"] = wilcoxon(pa, pb, alternative="less").pvalue
    except ValueError:
        out["wil_p"] = None
    try:
        out["wil_raw"] = wilcoxon(oa, ob, alternative="less").pvalue
    except ValueError:
        out["wil_raw"] = None
    ac = sorted(k for k in medp if group.get(k) == "nacetyl")
    de = sorted(k for k in medp if group.get(k) == "no_nacetyl")
    out["n_acyl"], out["n_deacyl"] = len(ac), len(de)
    out["mw"] = mannwhitneyu([medp[k] for k in ac], [medp[k] for k in de],
                             alternative="less").pvalue if ac and de else None
    out["acyl_median"] = median([medp[k] for k in ac]) if ac else None
    out["deacyl_median"] = median([medp[k] for k in de]) if de else None
    out["far"] = sum(1 for a, b in usable if mednull[a] > mednull[b])
    return out


def f(x, nd=5):
    return "-" if x is None else ("%." + str(nd) + "f") % x


def make_ns(args, tag, variant, out_path, have_poses, observed_csv):
    ns = argparse.Namespace()
    ns.name = "%s_%s" % (tag, variant)
    ns.pose_root = "results/%s_s{seed}" % tag
    ns.seeds = args.seeds
    ns.geometry = args.geometry
    ns.observed_csv = "" if have_poses else observed_csv
    ns.receptor = None
    ns.box = ""
    ns.draws, ns.replicates = args.draws, args.replicates
    ns.clash = args.clash
    ns.zn_clash = 0.0 if variant == "oldstyle" else 1.9
    ns.keep_metals = variant == "oldstyle"
    ns.gate = 2.5
    ns.seed = args.seed
    ns.limit = 0
    ns.out = out_path
    return ns


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--designs", default="library/designs_r4.csv")
    ap.add_argument("--geometry", default="results/designs_r4_protstates.sdf")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--draws", type=int, default=45)
    ap.add_argument("--replicates", type=int, default=400)
    ap.add_argument("--clash", type=float, default=2.2)
    ap.add_argument("--seed", type=int, default=20261102)
    ap.add_argument("--skip-run", action="store_true")
    ap.add_argument("--out-md", default="docs/round4_null_rerun.md")
    ap.add_argument("--out-csv", default="results/round4_null_rerun_pairs.csv")
    args = ap.parse_args()

    if os.path.abspath(args.out_md) == os.path.abspath("docs/round4_capture.md"):
        sys.exit("refusing to overwrite docs/round4_capture.md")

    ha, group = load_designs(args.designs)
    data = {}
    checks = []
    for key, tag, desc in RECEPTORS:
        committed_null = "results/murnac_gate_null_%s.csv" % tag
        committed_obs = "results/murnac_gate_%s.csv" % tag
        for p in (committed_null, committed_obs):
            if not os.path.exists(p):
                sys.exit("missing " + p)
        have_poses = bool(glob.glob("results/%s_s0/amiE/poses/*" % tag))
        print()
        print("=== %s  %s" % (tag, desc))
        print("poses on this machine: %s" % ("yes, observed gate recomputed from poses" if have_poses
                                              else "no, observed gate read from " + committed_obs))
        outs = {"committed": committed_null}
        for variant in ("oldstyle", "corrected"):
            path = "results/murnac_gate_null_%s_rerun%s.csv" % (tag, "_oldstyle" if variant == "oldstyle" else "")
            outs[variant] = path
            if args.skip_run and os.path.exists(path):
                print("skip-run: using existing %s" % path)
                continue
            print("--- null variant: %s" % variant)
            gs.run(make_ns(args, tag, variant, path, have_poses, committed_obs))
        old_obs = {r["ligand"]: float(r["all_best"]) for r in csv.DictReader(open(committed_obs))
                   if r.get("all_best")}
        new_obs = {r["ligand"]: float(r["all_best"]) for r in csv.DictReader(open(outs["corrected"]))
                   if r.get("all_best")}
        common = sorted(set(old_obs) & set(new_obs))
        diff = max((abs(old_obs[k] - new_obs[k]) for k in common), default=float("nan"))
        print("raw gate check: %d ligands in both, max |difference| %.4f A, %d differ by more than 0.01 A"
              % (len(common), diff, sum(1 for k in common if abs(old_obs[k] - new_obs[k]) > 0.01)))
        checks.append((tag, len(common), diff, have_poses))
        data[key] = {"paths": outs}

    out = []
    out.append("# Round 4 null re-run under the corrected null")
    out.append("")
    out.append("Written by `scripts/round4_null_rerun.py`. `docs/round4_capture.md` is not edited and "
               "stays as the record of the original run. Every p-value in that file came from the old "
               "null. This file re-runs the null for both receptors and repeats the matched-pair tests.")
    out.append("")
    out.append("Pose set: the round-4 designs docked into the 26 A box centred on 9.082 / 62.821 / "
               "95.887 with CNN rescoring, 109 ligand states. This is not the canonical protocol, so "
               "the p-values here are not canonical-protocol quantities. The null uses the same "
               "receptor and box that `run_info` records for each docking run.")
    out.append("")
    out.append("## What was re-run")
    out.append("")
    for v, desc in VERSIONS:
        out.append("- `%s`: %s." % (v, desc))
    out.append("")
    out.append("The `oldstyle` re-run exists to separate two things. It uses the old rule with the new "
               "code and per-ligand seeds, so any difference between `committed` and `oldstyle` is Monte "
               "Carlo noise and code, and any difference between `oldstyle` and `corrected` is the rule "
               "change alone. Each p-value rests on %d replicates, so its Monte Carlo standard error is "
               "up to about %.3f." % (args.replicates, 0.5 / np.sqrt(args.replicates)))
    out.append("")
    out.append("Raw gate distances are read from the same source as before and do not depend on the null:")
    out.append("")
    for tag, n, diff, hp in checks:
        out.append("- %s: %d ligands compared with the committed table, largest difference %.4f A "
                   "(observed %s)." % (tag, n, diff, "recomputed from poses" if hp else "taken from the committed table, so the difference is zero by construction"))
    out.append("")

    allres = {}
    for key, tag, desc in RECEPTORS:
        allres[key] = {}
        for v, _ in VERSIONS:
            rows, skipped = load_table(data[key]["paths"][v],
                                       "obs_best" if v == "committed" else "all_best")
            allres[key][v] = {"rows": rows, "t": tests(rows, group)}
            neutral, _ = load_table(data[key]["paths"][v],
                                    "obs_best" if v == "committed" else "all_best", {"neutral"})
            allres[key][v]["neutral"] = tests(neutral, group)
            print("%s %s: %d design rows, %d control rows skipped" % (tag, v, len(rows), len(skipped)))

    out.append("## Tests, old and new side by side")
    out.append("")
    out.append("All tests are one-sided with H1 that the N-acyl member of a pair, or the N-acyl class, "
               "scores lower (lower p, or a shorter gate distance). Pairs and surrogates are as in "
               "`docs/round4_capture.md`.")
    for key, tag, desc in RECEPTORS:
        out.append("")
        out.append("### %s, %s" % (tag, desc))
        out.append("")
        out.append("| test | committed null | re-run, old rule | re-run, corrected |")
        out.append("|---|---|---|---|")
        cells = {}
        for v, _ in VERSIONS:
            t = allres[key][v]["t"]
            cells[v] = t
        def line(label, fn):
            out.append("| %s | %s |" % (label, " | ".join(fn(cells[v]) for v, _ in VERSIONS)))
        line("sign test, null-relative p (pairs favouring N-acyl)",
             lambda t: "%s (%d/%d)" % (f(t["sign_p"][2]), t["sign_p"][0], t["n_pairs"]))
        line("Wilcoxon, null-relative p", lambda t: f(t["wil_p"]))
        line("Mann-Whitney, class level (%d vs %d cores)" % (cells["corrected"]["n_acyl"], cells["corrected"]["n_deacyl"]),
             lambda t: f(t["mw"]))
        line("median of per-core median p, N-acyl / deacylated",
             lambda t: "%s / %s" % (f(t["acyl_median"], 4), f(t["deacyl_median"], 4)))
        line("sign test, raw gate distance (primary; does not use the null)",
             lambda t: "%s (%d/%d)" % (f(t["sign_raw"][2]), t["sign_raw"][0], t["n_pairs"]))
        line("Wilcoxon, raw gate distance", lambda t: f(t["wil_raw"]))
        line("N-acyl null median further from the gate, pairs", lambda t: "%d/%d" % (t["far"], t["n_pairs"]))
        out.append("")
        out.append("Neutral states only, sign test on null-relative p and on raw distance:")
        out.append("")
        out.append("| version | null-relative p | raw distance |")
        out.append("|---|---|---|")
        for v, _ in VERSIONS:
            t = allres[key][v]["neutral"]
            out.append("| %s | %s (%d/%d) | %s (%d/%d) |" % (v, f(t["sign_p"][2]), t["sign_p"][0], t["n_pairs"],
                                                          f(t["sign_raw"][2]), t["sign_raw"][0], t["n_pairs"]))

    out.append("")
    out.append("## Per-core median p, old and new")
    for key, tag, desc in RECEPTORS:
        a = allres[key]["committed"]["t"]
        b = allres[key]["oldstyle"]["t"]
        c = allres[key]["corrected"]["t"]
        out.append("")
        out.append("### %s" % tag)
        out.append("")
        out.append("| core | class | committed | re-run old rule | re-run corrected | change, committed to corrected |")
        out.append("|---|---|---|---|---|---|")
        for k in sorted(c["medp"], key=lambda k: (group.get(k, ""), k)):
            if k in a["medp"] and k in b["medp"]:
                out.append("| %s | %s | %.4f | %.4f | %.4f | %+.4f |" % (
                    k, group.get(k, "-"), a["medp"][k], b["medp"][k], c["medp"][k],
                    c["medp"][k] - a["medp"][k]))
        old = {r["ligand"]: r["p_value"] for r in allres[key]["committed"]["rows"]}
        new = {r["ligand"]: r["p_value"] for r in allres[key]["corrected"]["rows"]}
        com = sorted(set(old) & set(new))
        x = [old[k] for k in com]
        y = [new[k] for k in com]
        d = [abs(u - v) for u, v in zip(x, y)]
        cross = sum(1 for u, v in zip(x, y) if (u < 0.05) != (v < 0.05))
        rho = spearmanr(x, y).correlation
        out.append("")
        out.append("Per ligand state, %d states: Spearman rho between committed and corrected p %.3f, "
                   "median absolute change %.4f, largest %.4f, %d states cross p = 0.05."
                   % (len(com), rho, float(np.median(d)), max(d), cross))

    out.append("")
    out.append("## Reading")
    out.append("")
    reading = []
    for key, tag, desc in RECEPTORS:
        c = allres[key]["corrected"]["t"]
        met = c["sign_p"][2] is not None and c["sign_p"][2] <= 0.05
        reading.append("%s: sign test on null-relative p under the corrected null is %s (%d of %d pairs), "
                       "so the pre-registered criterion is %s there; the raw-distance sign test, which "
                       "does not use the null, is %s (%d of %d)." % (
                           tag, f(c["sign_p"][2]), c["sign_p"][0], c["n_pairs"],
                           "met" if met else "not met", f(c["sign_raw"][2]),
                           c["sign_raw"][0], c["n_pairs"]))
    for line in reading:
        out.append("- " + line)
    out.append("- The size confound from `docs/round4_capture.md` can only be read off the table above: "
               "if the N-acyl null median still sits further from the gate in all or most pairs, the "
               "null-relative p-values still favour the larger member by construction, and the raw "
               "distance stays primary.")
    out.append("- The census result is separate. Zero of 118 designs reproduce the substrate pose, and "
               "this file changes nothing about that.")
    out.append("")

    os.makedirs(os.path.dirname(args.out_md) or ".", exist_ok=True)
    with open(args.out_md, "w") as h:
        h.write("\n".join(out).rstrip() + "\n")

    cols = ["receptor", "core", "class", "p_committed", "p_old_rule_rerun", "p_corrected",
            "obs_best", "null_median_committed", "null_median_corrected"]
    with open(args.out_csv, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for key, tag, desc in RECEPTORS:
            a = allres[key]["committed"]["t"]
            b = allres[key]["oldstyle"]["t"]
            c = allres[key]["corrected"]["t"]
            for k in sorted(c["medp"]):
                if k in a["medp"] and k in b["medp"]:
                    w.writerow({"receptor": tag, "core": k, "class": group.get(k, ""),
                                "p_committed": "%.4f" % a["medp"][k],
                                "p_old_rule_rerun": "%.4f" % b["medp"][k],
                                "p_corrected": "%.4f" % c["medp"][k],
                                "obs_best": "%.3f" % c["medobs"][k],
                                "null_median_committed": "%.3f" % a["mednull"][k],
                                "null_median_corrected": "%.3f" % c["mednull"][k]})
    print()
    print("\n".join(out))
    print("wrote %s and %s" % (args.out_md, args.out_csv))


if __name__ == "__main__":
    main()
