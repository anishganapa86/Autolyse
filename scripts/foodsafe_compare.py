import argparse
import hashlib
import json
import os
import platform
import re
import sys
import zlib

import numpy as np
import pandas as pd
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import design_arm_power as dap

TAG = "foodarm-protocol-v1-f1-f3"
TAG_OBJECT = "1c15fcd94e265dd422241c5f9dba65972209aee3"
TAG_COMMIT = "d5bff77744c1e564334f82b1ccde32aefe0dd890"
PROTOCOL_SHA = "0856e825c55343536b8f2bcd735634a68c5994eec5166ea2c6fcbed85504397d"
REC_SHA = "04926643793c331b5ff6d47fc82b654ec94b0675f335c19018bcf1ac0fa3156a"
BOX_SHA = "b79cc2ac1905bb2fdece3c54ec8abe35d59d29fed9509e3b1a148d91778415d9"
SCORE_SHA = "39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a"
CAND_SHA = "3f50abf5de63fec6492a4966c92684106fb2fc0f53cc3a273b005df11803aa32"
DOCK_SHA = "10c72212d76600b37c726bf9edddd66dcf4039a7a4ef4b769716b1e911a11ba7"

SERIES = ["designs", "controls", "random", "parts"]
SEEDS = [0, 1, 2, 3, 4]
GATE = 2.5
ZN_CUT = 2.5
ZN_MIN = 3
MARGIN = 0.5
ALPHA = 0.05
R1_CLOSE = 1.385
R1_MED = 2.174
MIN_HEADS = 6
MIN_RANDOM = 10
HL_REL = 0.5
PS_REL = 0.70
E_REL = 0.25
BAND_LABEL = dap.BAND_NAMES

NULL_FILES = {
    "library": "results/murnac_gate_library_screen.csv",
    "purchasables": "results/murnac_gate_library_safe.csv",
    "gallates": "results/murnac_gate_gallates.csv",
}
NULL_GC_KEY = {"library": "library", "purchasables": "purchasables", "gallates": "gallate series"}
NULL_EXPECT = {"library": (1389, 882), "purchasables": (38, 30), "gallates": (8, 8)}


def die(msg):
    print("ABORT: %s" % msg)
    sys.exit(1)


def sha256_of(path):
    return dap.sha256_of(path)


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if o is pd.NA or o is None:
        return None
    return o


def parse():
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=None)
    p.add_argument("--d5-dir", default="results/foodarm_d5")
    p.add_argument("--candidates", default="library/design_candidates.csv")
    p.add_argument("--dock-list", default="library/design_candidates_dock.csv")
    p.add_argument("--series-sums", default="library/foodarm_series/series_sha256.txt")
    p.add_argument("--protocol", default="docs/design_arm_protocol.md")
    p.add_argument("--boot", type=int, default=20000)
    p.add_argument("--seed", type=int, default=20261215)
    p.add_argument("--chunk", type=int, default=2000)
    p.add_argument("--allow-incomplete", action="store_true")
    p.add_argument("--skip-pins", action="store_true")
    p.add_argument("--selftest", action="store_true")
    return p.parse_args()


def resample_chunked(rng, pools, counts, boot, chunk):
    mins, meds, limited = [], [], False
    left = boot
    while left > 0:
        n = min(chunk, left)
        a, b, lim = dap.resample_stats(rng, pools, counts, n)
        mins.append(a)
        meds.append(b)
        limited = limited or lim
        left -= n
    return np.concatenate(mins), np.concatenate(meds), limited


def compare_to_arm(label, vals, heavy, pools, boot, seed, chunk):
    vals = np.asarray(vals, float)
    heavy = np.asarray(heavy, int)
    counts = np.bincount(dap.band_index(heavy), minlength=4).tolist()
    rng = np.random.default_rng([seed, zlib.crc32(label.encode())])
    res_min, res_med, limited = resample_chunked(rng, pools, counts, boot, chunk)
    o_min, o_med = float(vals.min()), float(np.median(vals))
    p_min, w_min = dap.decide(o_min, res_min, MARGIN, ALPHA)
    p_med, w_med = dap.decide(o_med, res_med, MARGIN, ALPHA)
    return {
        "band_counts": "/".join(map(str, counts)),
        "closest_p": float(p_min),
        "closest_closer": bool(w_min),
        "resampled_closest_median": float(np.median(res_min)),
        "resampled_closest_p05": float(np.percentile(res_min, 5)),
        "resampled_closest_p95": float(np.percentile(res_min, 95)),
        "closest_shift": float(np.median(res_min) - o_min),
        "median_p": float(p_med),
        "median_closer": bool(w_med),
        "resampled_median_median": float(np.median(res_med)),
        "resampled_median_p05": float(np.percentile(res_med, 5)),
        "resampled_median_p95": float(np.percentile(res_med, 95)),
        "median_shift": float(np.median(res_med) - o_med),
        "pool_limited": bool(limited),
        "boot": int(boot),
        "rng_label": label,
    }


def load_null_arms():
    arms, tables = {}, {}
    gc = pd.read_csv("results/gate_comparison.csv")
    for name, path in NULL_FILES.items():
        t = pd.read_csv(path)
        ring = t[t.all_best.notna()].copy()
        n_all, n_ring = NULL_EXPECT[name]
        if len(t) != n_all or len(ring) != n_ring:
            die("%s has %d rows and %d with a ring, expected %d and %d" % (path, len(t), len(ring), n_all, n_ring))
        reg = gc[(gc.series == NULL_GC_KEY[name]) & gc.raw_gate.notna()]
        if len(reg) != n_ring or not np.allclose(np.sort(reg.raw_gate.values.astype(float)), np.sort(ring.all_best.values), atol=1e-3):
            die("%s disagrees with results/gate_comparison.csv" % path)
        pose_sets = sorted(gc[gc.series == NULL_GC_KEY[name]].pose_set.dropna().unique().tolist())
        arms[name] = {
            "pools": dap.pools_of(ring.all_best.values, ring.n_heavy.values),
            "vals": ring.all_best.values.astype(float),
            "heavy": ring.n_heavy.values.astype(int),
            "names": ring.ligand.values,
            "n_all": len(t),
            "pose_sets": pose_sets,
            "table": t,
        }
        tables[name] = t
    return arms, tables


def regression(arms, boot, seed, chunk):
    out = {}
    gc = pd.read_csv("results/gate_comparison.csv")
    r6 = gc[(gc.series == "round-6 designs") & gc.raw_gate.notna()]
    res = compare_to_arm("regression|round-6|library", r6.raw_gate.values, r6.n_heavy.values, arms["library"]["pools"], boot, seed, chunk)
    reg = pd.read_csv("results/design_arm_power/observed_series_resampling.csv")
    row = reg[(reg.design_set == "round-6") & (reg.null_arm == "library")].iloc[0]
    out["round6_vs_library"] = {
        "closest_p": res["closest_p"], "registered_closest_p": float(row.p_closest),
        "median_p": res["median_p"], "registered_median_p": float(row.p_median),
        "band_counts": res["band_counts"], "registered_band_counts": str(row.band_counts),
        "observed_closest": round(float(r6.raw_gate.min()), 3), "registered_closest": float(row.design_closest),
    }
    ok = (abs(res["closest_p"] - float(row.p_closest)) <= 0.02 and abs(res["median_p"] - float(row.p_median)) <= 0.02
          and res["band_counts"] == str(row.band_counts) and abs(round(float(r6.raw_gate.min()), 3) - float(row.design_closest)) < 1e-9)
    lib = arms["library"]["table"]
    rate, n, by = dap.zn_base_rate("results", lib)
    out["zinc_base_rate"] = {"rate": rate, "n": n, "registered_rate": 0.335, "registered_n": 1342,
                             "by_band": {r.band: float(r.rate) for r in by.itertuples()}}
    ok = ok and abs(rate - 0.335) < 0.0006 and n == 1342
    out["ok"] = bool(ok)
    return out, by


def read_pins_ok(a):
    if a.skip_pins:
        return
    if sha256_of(a.protocol) != PROTOCOL_SHA:
        die("%s does not hash to the registered %s" % (a.protocol, PROTOCOL_SHA))
    if sha256_of(a.candidates) != CAND_SHA:
        die("%s does not hash to the F3 value %s" % (a.candidates, CAND_SHA))
    if sha256_of(a.dock_list) != DOCK_SHA:
        die("%s does not hash to the registered dock list value %s" % (a.dock_list, DOCK_SHA))


def read_series_sums(path):
    sums = {}
    for line in open(path):
        line = line.strip()
        if line:
            h, f = line.split(None, 1)
            sums[f.strip().lstrip("*")] = h
    return sums


def check_provenance(a):
    sums = read_series_sums(a.series_sums)
    rows, problems, versions, heads = [], [], set(), set()
    for s in SERIES:
        for k in SEEDS:
            d = "results/foodarm_%s_s%d" % (s, k)
            pf = os.path.join(d, "amiE", "provenance.json")
            if not os.path.exists(pf):
                problems.append("%s missing" % pf)
                continue
            j = json.load(open(pf))
            bad = []
            exp = [("registered_tag", TAG), ("tag_object", TAG_OBJECT), ("tag_commit", TAG_COMMIT), ("series", s),
                   ("pose_set", "foodarm_%s_s%d" % (s, k)), ("seed", k), ("cnn_scoring", "none"), ("exhaustiveness", 8), ("num_modes", 9)]
            for key, val in exp:
                if j.get(key) != val:
                    bad.append("%s is %r, expected %r" % (key, j.get(key), val))
            for key, val in (("receptor", REC_SHA), ("box_file", BOX_SHA), ("scoring_file", SCORE_SHA), ("protocol", PROTOCOL_SHA)):
                if j.get(key, {}).get("sha256") != val:
                    bad.append("%s sha256 %s differs from %s" % (key, j.get(key, {}).get("sha256"), val))
            sdf = j.get("input_sdf", {})
            if sums.get(sdf.get("path")) != sdf.get("sha256"):
                bad.append("input_sdf %s does not match %s" % (sdf.get("path"), a.series_sums))
            rc = os.path.join(d, "amiE", "results.csv")
            if not os.path.exists(rc) or sha256_of(rc) != j.get("results_csv", {}).get("sha256"):
                bad.append("results.csv changed after the sidecar was written")
            st = j.get("result_status", {})
            if st.get("ok", 0) != j.get("n_ligands") or sum(st.values()) != j.get("n_ligands"):
                bad.append("not every ligand finished ok: %s of %s" % (st, j.get("n_ligands")))
            if "1.3.3" not in str(j.get("gnina_version", "")):
                bad.append("gnina version %r" % j.get("gnina_version"))
            versions.add(j.get("gnina_version"))
            heads.add(j.get("head_commit"))
            for b in bad:
                problems.append("%s: %s" % (pf, b))
            rows.append({"pose_set": j.get("pose_set"), "series": s, "seed": k, "n_ligands": j.get("n_ligands"),
                         "ok": st.get("ok", 0), "gnina_version": j.get("gnina_version"), "head_commit": j.get("head_commit"),
                         "tracked_files_modified": j.get("tracked_files_modified"), "tag_signature_ok": j.get("tag_verify_returncode") == 0,
                         "results_csv_sha256": j.get("results_csv", {}).get("sha256"), "input_sdf_sha256": sdf.get("sha256"),
                         "written_utc": j.get("written_utc")})
    if len(versions) > 1:
        problems.append("more than one gnina version across trees: %s" % sorted(map(str, versions)))
    return pd.DataFrame(rows), problems, sorted(map(str, versions)), sorted(map(str, heads))


def read_gate(d5):
    frames = []
    for s in SERIES:
        f = os.path.join(d5, "gate_%s.csv" % s)
        if not os.path.exists(f):
            die("%s is missing; run scripts/gate_set.py for the %s series first" % (f, s))
        g = pd.read_csv(f)
        g["tree"] = s
        frames.append(g)
    g = pd.concat(frames, ignore_index=True)
    dup = g.ligand[g.ligand.duplicated()].tolist()
    if dup:
        die("molecules in more than one gate table: %s" % dup[:5])
    return g.set_index("ligand")


def read_zinc():
    frames = []
    for s in SERIES:
        for k in SEEDS:
            f = "results/foodarm_%s_s%d/distances.csv" % (s, k)
            if not os.path.exists(f):
                die("%s is missing" % f)
            d = pd.read_csv(f)
            d = d[d.target == "amiE"].copy()
            d["name"] = d.ligand.astype(str).str.replace(r"^\d+_", "", n=1, regex=True)
            d["seed"] = k
            d["tree"] = s
            frames.append(d[["name", "seed", "tree", "top_pose_dist"]])
    dz = pd.concat(frames, ignore_index=True)
    if dz.duplicated(["name", "seed"]).any():
        die("a molecule appears twice for one seed in the distances files")
    dz["hit"] = dz.top_pose_dist <= ZN_CUT
    g = dz.groupby("name").agg(zn_seeds=("seed", "nunique"), zn_hits=("hit", "sum"))
    g["z"] = g.zn_hits >= ZN_MIN
    return g


def build_molecules(a, gate, zn):
    cand = pd.read_csv(a.candidates)
    dock = pd.read_csv(a.dock_list)
    name_of, roles_of = {}, {}
    for n, r in zip(dock.name, dock.roles):
        rs = set()
        for it in r.split(";"):
            role, mid = it.split(":", 1)
            name_of[mid] = n
            rs.add(role)
        roles_of[n] = rs
    ok = cand[cand.dock_status == "dock"].copy()
    miss = [m for m in ok.mol_id if m not in name_of]
    if miss:
        die("%d dockable molecules have no dock-list name, e.g. %s" % (len(miss), miss[:3]))
    ok["dock_name"] = ok.mol_id.map(name_of)
    mol = dock.set_index("name")[["heavy_atoms"]].copy()
    mol["roles"] = [";".join(sorted(roles_of[n])) for n in mol.index]
    first = ok.drop_duplicates("dock_name").set_index("dock_name")
    mol["ring_less_d4"] = first.ring_less.reindex(mol.index).astype(bool)
    absent = [n for n in mol.index if n not in gate.index]
    if absent:
        die("%d dock-list molecules are missing from the gate tables, e.g. %s" % (len(absent), absent[:5]))
    extra = [n for n in gate.index if n not in mol.index]
    if extra:
        die("%d molecules in the gate tables are not on the dock list, e.g. %s" % (len(extra), extra[:5]))
    mol = mol.join(gate[["tree", "n_heavy", "n_rings", "seeds_found", "top_mean", "all_mean", "all_best"]])
    bad_ha = mol[mol.n_heavy != mol.heavy_atoms]
    if len(bad_ha):
        die("heavy-atom counts differ between the dock list and the gate tables, e.g. %s" % bad_ha.index[:5].tolist())
    mol["ring_bearing"] = mol.n_rings > 0
    clash = mol[mol.ring_bearing == mol.ring_less_d4]
    if len(clash):
        die("ring-less flags differ between D4 and the gate tables, e.g. %s" % clash.index[:5].tolist())
    mol["gate_ok"] = mol.ring_bearing & mol.all_best.notna() & (mol.seeds_found == len(SEEDS))
    incomplete = mol[mol.ring_bearing & ~mol.gate_ok]
    if len(incomplete) and not a.allow_incomplete:
        die("%d ring-bearing molecules lack a complete gate distance (5 seeds), e.g. %s; rerun, or pass --allow-incomplete" %
            (len(incomplete), incomplete.index[:5].tolist()))
    mol.loc[mol.ring_bearing & mol.all_best.isna(), "gate_ok"] = False
    mol = mol.join(zn, how="left")
    mol["zn_seeds"] = mol.zn_seeds.fillna(0).astype(int)
    mol["zn_hits"] = mol.zn_hits.fillna(0).astype(int)
    mol["z"] = mol.z.fillna(False).astype(bool)
    short = mol[mol.zn_seeds < len(SEEDS)]
    if len(short) and not a.allow_incomplete:
        die("%d molecules lack a distances row in some seed, e.g. %s" % (len(short), short.index[:5].tolist()))
    mol["band"] = [BAND_LABEL[i] for i in dap.band_index(mol.n_heavy)]
    return cand, ok, mol, name_of, incomplete


def design_table(ok, mol):
    des = ok[ok.role == "design"].copy()
    ctl = ok[ok.role == "head_swap_control"].copy()
    rnd = ok[ok.role == "random_pair"].copy()
    for t in (des, ctl, rnd):
        t["all_best"] = t.dock_name.map(mol.all_best)
        t["gate_ok"] = t.dock_name.map(mol.gate_ok)
        t["z"] = t.dock_name.map(mol.z)
    ctl_ok = ctl[ctl.gate_ok]
    rnd_ok = rnd[rnd.gate_ok]
    cg = ctl_ok.groupby("pair_id")
    ctl_med = cg.all_best.median()
    ctl_n = cg.size()
    ctl_z = cg.z.mean()
    ctl_names = cg.dock_name.apply(lambda s: ";".join(s))
    rg = {k: v.all_best.values for k, v in rnd_ok.groupby("pair_id")}
    rows = []
    for r in des.itertuples():
        d_best = mol.all_best.get(r.dock_name)
        usable = bool(mol.gate_ok.get(r.dock_name))
        n_c = int(ctl_n.get(r.mol_id, 0))
        c_med = float(ctl_med.get(r.mol_id, np.nan))
        d_i = c_med - d_best if (usable and n_c > 0) else np.nan
        e_i = (float(mol.z.get(r.dock_name)) - float(ctl_z.get(r.mol_id, np.nan))) if n_c > 0 else np.nan
        rr = rg.get(r.mol_id, np.array([]))
        k = len(rr)
        ps = (np.sum(rr > d_best) + 0.5 * np.sum(rr == d_best)) / k if (usable and k > 0) else np.nan
        parts = r.parts.split(";")
        pr = [(p, mol.all_best.get(p)) for p in parts if p in mol.index and bool(mol.gate_ok.get(p))]
        if pr:
            pn, pb = min(pr, key=lambda t: t[1])
        else:
            pn, pb = "", np.nan
        rows.append({
            "mol_id": r.mol_id, "dock_name": r.dock_name, "link_set": r.link_set, "topology": r.topology,
            "head_id": r.head_id, "linker_id": r.linker_id if isinstance(r.linker_id, str) else "", "tail_id": r.tail_id,
            "parts": r.parts, "n_heavy": int(mol.n_heavy.get(r.dock_name)), "seeds_found": int(mol.seeds_found.get(r.dock_name)),
            "all_best": d_best if usable else np.nan, "top_mean": mol.top_mean.get(r.dock_name), "all_mean": mol.all_mean.get(r.dock_name),
            "zn_hits": int(mol.zn_hits.get(r.dock_name)), "z": bool(mol.z.get(r.dock_name)),
            "n_controls": n_c, "controls_all_best_median": c_med if n_c else np.nan, "control_names": ctl_names.get(r.mol_id, ""),
            "d_i": d_i, "e_i": e_i, "k_random": k, "random_all_best_median": float(np.median(rr)) if k else np.nan, "ps_i": ps, "ps_eligible": bool(usable and k >= MIN_RANDOM),
            "own_ring_parts": ";".join(p for p, _ in pr), "parts_best": pb, "parts_best_name": pn,
            "delta_vs_parts": (pb - d_best) if (usable and pr) else np.nan,
        })
    t = pd.DataFrame(rows)
    t["G1"] = t.all_best <= GATE
    t["G2"] = t.z
    t["G3"] = t.d_i >= HL_REL
    t["G4"] = t.all_best < t.parts_best
    t["G5"] = t.ps_eligible & (t.ps_i >= PS_REL)
    t["beats_both"] = t.G4 & t.G5
    t["ps_above_half"] = t.ps_eligible & (t.ps_i > 0.5)
    t["all_gates"] = t.G1 & t.G2 & t.G3 & t.G4 & t.G5
    return t, ctl, rnd


def sign_test(x):
    x = np.asarray(x, float)
    return float(dap.signflip_p(x[None, :])[0])


def hl_est(x):
    return float(dap.hl(np.asarray(x, float)[None, :])[0])


def unit_tests(dt, unit):
    out = {}
    d1 = dt.dropna(subset=["d_i"])
    D = d1.groupby(unit).d_i.median()
    out["p1"] = {"units": int(len(D)), "values": D.round(4).to_dict(), "mean": float(D.mean()) if len(D) else np.nan,
                 "hl": hl_est(D.values) if len(D) else np.nan, "p": sign_test(D.values) if len(D) else np.nan,
                 "min_p": float(2.0 ** -len(D)) if len(D) else np.nan, "relevant": bool(len(D) and hl_est(D.values) >= HL_REL),
                 "designs_used": int(len(d1)), "designs_left_out": int(len(dt) - len(d1))}
    d2 = dt[dt.ps_eligible]
    P = d2.groupby(unit).ps_i.mean()
    out["p2"] = {"units": int(len(P)), "values": P.round(4).to_dict(), "mean": float(P.mean()) if len(P) else np.nan,
                 "median": float(P.median()) if len(P) else np.nan, "p": sign_test(P.values - 0.5) if len(P) else np.nan,
                 "min_p": float(2.0 ** -len(P)) if len(P) else np.nan, "relevant": bool(len(P) and P.median() >= PS_REL),
                 "designs_used": int(len(d2)), "designs_left_out": int(len(dt) - len(d2))}
    d3 = dt.dropna(subset=["e_i"])
    E = d3.groupby(unit).e_i.mean()
    out["p3"] = {"units": int(len(E)), "values": E.round(4).to_dict(), "mean": float(E.mean()) if len(E) else np.nan,
                 "p": sign_test(E.values) if len(E) else np.nan, "relevant": bool(len(E) and E.mean() >= E_REL),
                 "designs_used": int(len(d3)), "designs_left_out": int(len(dt) - len(d3))}
    out["p3"]["met"] = bool(len(E) and out["p3"]["p"] <= ALPHA and out["p3"]["relevant"])
    return out


def holm(p1, p2):
    ps = {"P1": p1, "P2": p2}
    order = sorted(ps, key=lambda k: (np.inf if not np.isfinite(ps[k]) else ps[k]))
    res = {}
    first_ok = np.isfinite(ps[order[0]]) and ps[order[0]] <= 0.025
    res[order[0]] = {"step": 1, "threshold": 0.025, "pass": bool(first_ok)}
    second_ok = bool(first_ok and np.isfinite(ps[order[1]]) and ps[order[1]] <= 0.05)
    res[order[1]] = {"step": 2, "threshold": 0.05, "pass": second_ok}
    return res


def set_verdict(dt, mol, ctl, rnd, label):
    heads = unit_tests(dt, "head_id")
    h1, h2 = heads["p1"]["units"], heads["p2"]["units"]
    hm = holm(heads["p1"]["p"], heads["p2"]["p"])
    p1_met = bool(hm["P1"]["pass"] and heads["p1"]["relevant"])
    p2_met = bool(hm["P2"]["pass"] and heads["p2"]["relevant"])
    p3_met = heads["p3"]["met"]
    if h1 < MIN_HEADS or h2 < MIN_HEADS:
        code = "V0"
    elif p1_met and p2_met:
        code = "V3" if p3_met else "V2"
    else:
        code = "V1"
    tails = {}
    nt = int(dt.tail_id.nunique())
    tails["distinct_tails"] = nt
    tails["designs_per_tail"] = dt.groupby("tail_id").size().to_dict()
    tails["run"] = bool(nt >= 6)
    if nt >= 6:
        tt = unit_tests(dt, "tail_id")
        tails["p1"], tails["p2"] = tt["p1"], tt["p2"]
        tails["holm"] = holm(tt["p1"]["p"], tt["p2"]["p"])
    n_des = int(len(dt))
    with_ctl = dt[dt.n_controls > 0]
    ctl_names = sorted(set(sum([s.split(";") for s in with_ctl.control_names if s], [])))
    rnd_names = rnd[rnd.pair_id.isin(dt.mol_id) & rnd.gate_ok].dock_name.unique()
    rnd_rows = int((rnd.pair_id.isin(dt.mol_id) & rnd.gate_ok).sum())
    ctl_rows = int(ctl[ctl.pair_id.isin(dt.mol_id) & ctl.gate_ok].shape[0])
    used_parts = sorted(set(sum([s.split(";") for s in dt.parts], [])))
    zinc = {
        "designs_n": int(len(with_ctl)), "designs_z": int(with_ctl.z.sum()),
        "controls_n": len(ctl_names), "controls_z": int(sum(bool(mol.z.get(n)) for n in ctl_names)),
        "designs_all_n": n_des, "designs_all_z": int(dt.z.sum()),
        "design_z_rate": float(dt.z.mean()) if n_des else np.nan,
    }
    counts = {
        "H1": h1, "H2": h2, "designs": n_des, "designs_with_control": int(len(with_ctl)),
        "designs_with_10_random": int(dt.ps_eligible.sum()), "controls_distinct": len(ctl_names), "control_rows": ctl_rows,
        "random_distinct": int(len(rnd_names)), "random_rows": rnd_rows, "parts_used": used_parts,
        "parts_used_ring_bearing": [p for p in used_parts if p in mol.index and bool(mol.ring_bearing.get(p))],
    }
    gates = {g: int(dt[g].sum()) for g in ["G1", "G2", "G3", "G4", "G5", "beats_both", "all_gates", "ps_above_half"]}
    gates["n"] = n_des
    return {"set": label, "verdict": code, "heads": heads, "holm": hm, "P1_met": p1_met, "P2_met": p2_met, "P3_met": p3_met,
            "tails": tails, "counts": counts, "zinc": zinc, "gates": gates}


def detectable(h, path, scenario_col, scenario, eff_col):
    t = pd.read_csv(path)
    if scenario_col:
        t = t[np.isclose(t[scenario_col], scenario)] if not isinstance(scenario, str) else t[t[scenario_col] == scenario]
    grid = sorted(t.heads.unique())
    use = [g for g in grid if g <= h]
    if not use:
        return {"heads_used": None, "effect": None}
    g = use[-1]
    s = t[t.heads == g].sort_values(eff_col)
    hit = s[s["test_and_margin_0.025"] >= 0.80]
    return {"heads_used": int(g), "effect": float(hit[eff_col].iloc[0]) if len(hit) else None}


def series_row(name, names, mol, pose_label, base_rate, base_by_band, alias=None):
    sub = mol.loc[sorted(set(names))]
    ring = sub[sub.gate_ok]
    row = {"series": name, "pose_sets": pose_label, "n_molecules": int(len(sub)), "n_ring_bearing": int(len(sub[sub.ring_bearing])),
           "n_with_gate_distance": int(len(ring)), "n_ring_less": int((~sub.ring_bearing).sum())}
    if len(ring):
        i = ring.all_best.idxmin()
        row.update({"closest": float(ring.all_best.min()), "closest_ha": int(ring.n_heavy[i]), "closest_name": (alias or {}).get(i, i),
                    "median": float(ring.all_best.median()), "median_ha": float(ring.n_heavy.median()),
                    "n_within_2_5": int((ring.all_best <= GATE).sum())})
        row["r1_closest_diff"] = row["closest"] - R1_CLOSE
        row["r1_closest_within_0_5"] = bool(abs(row["closest"] - R1_CLOSE) <= MARGIN)
        row["r1_median_diff"] = row["median"] - R1_MED
        row["r1_median_within_0_5"] = bool(abs(row["median"] - R1_MED) <= MARGIN)
    row["ring_less_names"] = ";".join(sub.index[~sub.ring_bearing])
    row["zn_n"] = int(len(sub))
    row["zn_met"] = int(sub.z.sum())
    row["zn_rate"] = float(sub.z.mean()) if len(sub) else np.nan
    band_rate = np.array([base_by_band.get(b, np.nan) for b in sub.band])
    row["zn_band_matched_expected"] = float(np.nanmean(band_rate)) if len(sub) else np.nan
    row["zn_library_base_rate"] = base_rate
    return row


def pose_label(names, mol, extra=""):
    t = mol.loc[sorted(set(names))].tree.value_counts()
    parts = ["foodarm_%s_s0 to s4 (%d)" % (k, v) for k, v in t.items()]
    return "; ".join(parts) + extra


def main():
    a = parse()
    root = a.root or os.path.dirname(HERE)
    os.chdir(root)
    arms, tables = load_null_arms()
    reg, zn_by = regression(arms, a.boot, a.seed, a.chunk)
    print("regression: round-6 vs library closest p %.4f (registered %.4f), median p %.4f (registered %.4f); zinc base rate %.4f over %d" %
          (reg["round6_vs_library"]["closest_p"], reg["round6_vs_library"]["registered_closest_p"],
           reg["round6_vs_library"]["median_p"], reg["round6_vs_library"]["registered_median_p"],
           reg["zinc_base_rate"]["rate"], reg["zinc_base_rate"]["n"]))
    if not reg["ok"]:
        die("the registered round-6 and zinc base-rate numbers are not reproduced; the statistics are not trusted")
    if a.selftest:
        print("selftest passed")
        return
    read_pins_ok(a)
    prov, problems, versions, heads = check_provenance(a)
    if problems:
        print("provenance problems:")
        for p in problems:
            print("  " + p)
        die("%d provenance problems" % len(problems))
    gate = read_gate(a.d5_dir)
    zn = read_zinc()
    cand, ok, mol, name_of, incomplete = build_molecules(a, gate, zn)
    dt, ctl, rnd = design_table(ok, mol)
    base_rate = reg["zinc_base_rate"]["rate"]
    base_by_band = reg["zinc_base_rate"]["by_band"]

    verdicts = {}
    for label in ("ester", "amide"):
        verdicts[label] = set_verdict(dt[dt.link_set == label], mol, ctl, rnd, label)

    dsets = {"ester": dt[dt.link_set == "ester"], "amide": dt[dt.link_set == "amide"]}
    ds_names = {"designs, all": dt.dock_name.tolist(), "designs, ester set": dsets["ester"].dock_name.tolist(),
                "designs, amide set": dsets["amide"].dock_name.tolist()}
    role_names = lambda role: [n for n, r in mol.roles.items() if role in r.split(";")]
    s_defs = dict(ds_names)
    s_defs["head-swap controls"] = role_names("head_swap_control")
    s_defs["random pairings"] = role_names("random_pair")
    s_defs["parts docked alone"] = role_names("part")

    alias = dict(zip(dt.dock_name, dt.mol_id))
    rows, comp_rows = [], []
    for nm, names in s_defs.items():
        r = series_row(nm, names, mol, pose_label(names, mol), base_rate, base_by_band, alias if nm.startswith("designs") else None)
        rows.append(r)
        sub = mol.loc[sorted(set(names))]
        ring = sub[sub.gate_ok]
        if not len(ring):
            continue
        for arm in ("library", "purchasables", "gallates"):
            c = compare_to_arm("%s|%s" % (nm, arm), ring.all_best.values, ring.n_heavy.values, arms[arm]["pools"], a.boot, a.seed, a.chunk)
            c.update({"series": nm, "null_arm": arm, "decides": arm == "library", "closest": r["closest"], "closest_ha": r["closest_ha"],
                      "median": r["median"], "median_ha": r["median_ha"],
                      "arm_closest": float(arms[arm]["vals"].min()), "arm_median": float(np.median(arms[arm]["vals"])),
                      "arm_n_ring_bearing": int(len(arms[arm]["vals"]))})
            comp_rows.append(c)
    for arm in ("library", "purchasables", "gallates"):
        A = arms[arm]
        v, h = A["vals"], A["heavy"]
        i = int(np.argmin(v))
        zr = {}
        if arm == "library":
            zr = {"zn_n": reg["zinc_base_rate"]["n"], "zn_rate": base_rate, "zn_library_base_rate": base_rate}
        rows.append({"series": "null arm: %s" % arm, "pose_sets": ", ".join(A["pose_sets"]), "n_molecules": A["n_all"],
                     "n_ring_bearing": len(v), "n_with_gate_distance": len(v), "n_ring_less": A["n_all"] - len(v),
                     "closest": float(v.min()), "closest_ha": int(h[i]), "closest_name": str(A["names"][i]),
                     "median": float(np.median(v)), "median_ha": float(np.median(h)), "n_within_2_5": int((v <= GATE).sum()),
                     "ring_less_names": ";".join(A["table"][A["table"].all_best.isna()].ligand), **zr})
    series = pd.DataFrame(rows)
    comps = pd.DataFrame(comp_rows)

    ringless = mol[~mol.ring_bearing][["tree", "n_heavy", "roles"]].rename(columns={"tree": "pose_tree"}).reset_index()
    ringless = ringless.rename(columns={ringless.columns[0]: "name"})

    power = {}
    for lab, v in verdicts.items():
        power[lab] = {
            "P1_main": detectable(v["heads"]["p1"]["units"], "results/design_arm_power/p1_matched_pair_power.csv", "scenario", "main", "true_effect_A"),
            "P1_tail": detectable(v["heads"]["p1"]["units"], "results/design_arm_power/p1_matched_pair_power.csv", "scenario", "tail", "true_effect_A"),
            "P2": detectable(v["heads"]["p2"]["units"], "results/design_arm_power/p2_parts_vs_joined_power.csv", "within_band_sd", 0.814, "true_advantage_A"),
        }

    cand_ok = cand[cand.dock_status == "dock"]
    offs = {}
    for role, key in (("head_swap_control", "controls"), ("random_pair", "random")):
        d = cand_ok[(cand_ok.role == role) & cand_ok.d_heavy_vs_design.notna()].d_heavy_vs_design.astype(float)
        offs[key] = {"rows": int(len(d)), "mean": float(d.mean()), "exact": float((d == 0).mean())}

    heads_rows = []
    for lab in ("ester", "amide"):
        dd = dsets[lab]
        for h, g in dd.groupby("head_id"):
            gp = g.dropna(subset=["d_i"])
            ge = g[g.ps_eligible]
            gz = g.dropna(subset=["e_i"])
            heads_rows.append({"link_set": lab, "head_id": h, "designs": len(g), "designs_with_control": len(gp),
                               "D_h": float(gp.d_i.median()) if len(gp) else np.nan, "designs_with_10_random": len(ge),
                               "PS_h": float(ge.ps_i.mean()) if len(ge) else np.nan, "E_h": float(gz.e_i.mean()) if len(gz) else np.nan,
                               "design_closest": float(g.all_best.min()) if g.all_best.notna().any() else np.nan,
                               "design_median": float(g.all_best.median()) if g.all_best.notna().any() else np.nan,
                               "G3_met": int(g.G3.sum()), "G4_met": int(g.G4.sum()), "G5_met": int(g.G5.sum()), "both_G4_G5": int(g.beats_both.sum())})
    heads_t = pd.DataFrame(heads_rows)

    pj = []
    for lab in ("ester", "amide", "all"):
        dd = dt if lab == "all" else dsets[lab]
        n = len(dd)
        pj.append({"design_set": lab, "designs": n,
                   "median_delta_vs_best_own_part": float(dd.delta_vs_parts.median()),
                   "n_beat_own_parts_G4": int(dd.G4.sum()), "frac_beat_own_parts_G4": float(dd.G4.mean()),
                   "designs_with_10_random": int(dd.ps_eligible.sum()),
                   "n_PS_ge_0_70_G5": int(dd.G5.sum()), "frac_G5_of_evaluable": float(dd.G5.sum() / max(1, dd.ps_eligible.sum())),
                   "n_PS_above_half": int(dd.ps_above_half.sum()),
                   "n_beat_both": int(dd.beats_both.sum()), "frac_beat_both": float(dd.beats_both.mean()),
                   "frac_beat_both_of_evaluable": float(dd.beats_both.sum() / max(1, dd.ps_eligible.sum())),
                   "median_PS_i": float(dd.ps_i[dd.ps_eligible].median()) if dd.ps_eligible.any() else np.nan})
    pj = pd.DataFrame(pj)

    os.makedirs(a.d5_dir, exist_ok=True)
    out = lambda n: os.path.join(a.d5_dir, n)
    dt.to_csv(out("foodarm_d5_designs.csv"), index=False)
    heads_t.to_csv(out("foodarm_d5_heads.csv"), index=False)
    series.to_csv(out("foodarm_d5_series.csv"), index=False)
    comps.to_csv(out("foodarm_d5_series_vs_nulls.csv"), index=False)
    pj.to_csv(out("foodarm_d5_parts_vs_joined.csv"), index=False)
    ringless.to_csv(out("foodarm_d5_ring_less.csv"), index=False)
    prov.to_csv(out("foodarm_d5_provenance_summary.csv"), index=False)
    mol.reset_index().rename(columns={"index": "name"}).to_csv(out("foodarm_d5_molecules.csv"), index=False)
    test_rows = []
    for lab, v in verdicts.items():
        for t in ("p1", "p2", "p3"):
            x = v["heads"][t]
            test_rows.append({"link_set": lab, "unit": "head", "test": t.upper(), "units": x["units"], "p": x["p"],
                              "estimate": x.get("hl", x.get("median", x.get("mean"))), "mean": x["mean"], "relevant": x["relevant"],
                              "min_possible_p": x.get("min_p"), "designs_used": x["designs_used"], "designs_left_out": x["designs_left_out"],
                              "holm_step": v["holm"].get(t.upper(), {}).get("step"), "holm_threshold": v["holm"].get(t.upper(), {}).get("threshold"),
                              "holm_pass": v["holm"].get(t.upper(), {}).get("pass"),
                              "met": v["P1_met"] if t == "p1" else v["P2_met"] if t == "p2" else v["P3_met"]})
        if v["tails"]["run"]:
            for t in ("p1", "p2"):
                x = v["tails"][t]
                test_rows.append({"link_set": lab, "unit": "tail", "test": t.upper(), "units": x["units"], "p": x["p"],
                                  "estimate": x.get("hl", x.get("median")), "mean": x["mean"], "relevant": x["relevant"],
                                  "min_possible_p": x.get("min_p"), "designs_used": x["designs_used"], "designs_left_out": x["designs_left_out"],
                                  "holm_step": v["tails"]["holm"][t.upper()]["step"], "holm_threshold": v["tails"]["holm"][t.upper()]["threshold"],
                                  "holm_pass": v["tails"]["holm"][t.upper()]["pass"], "met": None})
    tests = pd.DataFrame(test_rows)
    tests.to_csv(out("foodarm_d5_tests.csv"), index=False)

    summary = {
        "protocol": {"tag": TAG, "tag_object": TAG_OBJECT, "tag_commit": TAG_COMMIT, "sha256": PROTOCOL_SHA},
        "settings": {"boot": a.boot, "seed": a.seed, "chunk": a.chunk, "margin": MARGIN, "alpha": ALPHA, "allow_incomplete": a.allow_incomplete,
                     "stream": "numpy default_rng([seed, crc32(label)]) per comparison, chunked draws"},
        "regression": reg, "verdicts": verdicts, "power": power, "offsets": offs,
        "gnina_versions": versions, "head_commits": heads,
        "tracked_files_modified": sorted(set(int(x) for x in prov.tracked_files_modified.dropna())),
        "tag_signature_verified_in_all_sidecars": bool(prov.tag_signature_ok.all()),
        "incomplete": incomplete.index.tolist(),
        "no_control_designs": dt[dt.n_controls == 0].mol_id.tolist(),
        "few_random_designs": dt[dt.k_random < MIN_RANDOM].mol_id.tolist(),
        "ring_less": ringless.to_dict("records"),
        "series": series.to_dict("records"), "series_vs_nulls": comps.to_dict("records"), "parts_vs_joined": pj.to_dict("records"),
        "zinc_base_rate": reg["zinc_base_rate"],
        "design_counts": {"designs": int(len(dt)), "ester": int(len(dsets["ester"])), "amide": int(len(dsets["amide"])),
                          "molecules": int(len(mol)), "by_tree": mol.tree.value_counts().to_dict()},
        "library_pool_band_counts": [int(len(p)) for p in arms["library"]["pools"]],
        "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__, "python": platform.python_version(),
    }
    json.dump(jsonable(summary), open(out("foodarm_d5_summary.json"), "w"), indent=1)

    inputs = [a.protocol, a.candidates, a.dock_list, a.series_sums, "results/gate_comparison.csv"] + list(NULL_FILES.values()) + \
        [os.path.join(a.d5_dir, "gate_%s.csv" % s) for s in SERIES] + \
        ["results/foodarm_%s_s%d/%s" % (s, k, f) for s in SERIES for k in SEEDS for f in ("distances.csv", "amiE/provenance.json", "amiE/results.csv")]
    sidecar = {"script": os.path.basename(__file__), "script_sha256": sha256_of(os.path.abspath(__file__)),
               "registered_functions_from": "scripts/design_arm_power.py", "design_arm_power_sha256": sha256_of(os.path.join(HERE, "design_arm_power.py")),
               "argv": sys.argv, "inputs_sha256": {p: sha256_of(p) for p in inputs if os.path.exists(p)},
               "outputs": sorted(os.listdir(a.d5_dir))}
    json.dump(sidecar, open(out("foodarm_d5_compare_run.json"), "w"), indent=1)

    print()
    for lab in ("ester", "amide"):
        v = verdicts[lab]
        s = series[series.series == "designs, %s set" % lab].iloc[0]
        print("%s set: verdict %s" % (lab, v["verdict"]))
        print("  heads H1 %d H2 %d; P1 HL %.3f A p %.4g (met %s); P2 median PS_h %.3f p %.4g (met %s); P3 mean E_h %.3f p %.4g (met %s)" % (
            v["heads"]["p1"]["units"], v["heads"]["p2"]["units"], v["heads"]["p1"]["hl"], v["heads"]["p1"]["p"], v["P1_met"],
            v["heads"]["p2"]["median"], v["heads"]["p2"]["p"], v["P2_met"], v["heads"]["p3"]["mean"], v["heads"]["p3"]["p"], v["P3_met"]))
        print("  closest design %.3f A (HA %d), median %.3f A (median HA %.1f), %d of %d within 2.5 A" % (
            s.closest, s.closest_ha, s["median"], s.median_ha, s.n_within_2_5, s.n_with_gate_distance))
    print("wrote tables to %s" % a.d5_dir)


if __name__ == "__main__":
    main()
