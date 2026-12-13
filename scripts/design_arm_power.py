import argparse
import glob
import hashlib
import json
import os
import platform
import sys

import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm

EDGES = [12, 18, 25]
BAND_NAMES = ["<=12", "13-18", "19-25", ">=26"]
E_MAX5 = 1.163
SD_DIFF_MIN5 = 0.946
ALPHAS = [0.025, 0.05]
SIGN_CACHE = {}


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def band_index(h):
    return np.searchsorted(EDGES, np.asarray(h), side="left")


def round6_like(n):
    n19 = int(round(n * 7.0 / 9.0))
    return [0, 0, n19, n - n19]


def signs(h):
    if h not in SIGN_CACHE:
        grid = (np.arange(2 ** h)[:, None] >> np.arange(h)[None, :]) & 1
        SIGN_CACHE[h] = (2 * grid - 1).astype(float)
    return SIGN_CACHE[h]


def signflip_p(x):
    reps, h = x.shape
    s = signs(h)
    obs = x.sum(axis=1)
    out = np.empty(reps)
    step = max(1, 3000000 // s.shape[0])
    for i in range(0, reps, step):
        null = x[i:i + step] @ s.T
        out[i:i + step] = (null >= obs[i:i + step, None] - 1e-12).mean(axis=1)
    return out


def hl(x):
    i, j = np.triu_indices(x.shape[1])
    return np.median((x[:, i] + x[:, j]) / 2.0, axis=1)


def sim_p1(rng, h, g, delta, s_pair, rho, reps, margin):
    u = rng.normal(0.0, np.sqrt(rho) * s_pair, (reps, h, 1))
    e = rng.normal(0.0, np.sqrt(1.0 - rho) * s_pair, (reps, h, g))
    head = np.median(delta + u + e, axis=2)
    p = signflip_p(head)
    rel = hl(head) >= margin
    row = {}
    for a in ALPHAS:
        row["test_only_%g" % a] = float((p <= a).mean())
        row["test_and_margin_%g" % a] = float(((p <= a) & rel).mean())
    return row


def sim_p2(rng, h, g, k, delta, s, rho, reps, ps_rel):
    u = rng.normal(0.0, np.sqrt(rho) * s, (reps, h, 1))
    e = rng.normal(0.0, np.sqrt(1.0 - rho) * s, (reps, h, g))
    x = -delta + u + e
    y = rng.normal(0.0, s, (reps, h, g, k))
    head = (y > x[..., None]).mean(axis=3).mean(axis=2)
    p = signflip_p(head - 0.5)
    rel = np.median(head, axis=1) >= ps_rel
    row = {}
    for a in ALPHAS:
        row["test_only_%g" % a] = float((p <= a).mean())
        row["test_and_margin_%g" % a] = float(((p <= a) & rel).mean())
    return row


def sim_p3(rng, h, g, qc, d3, reps, rel_min):
    qd = min(qc + d3, 1.0)
    des = rng.random((reps, h, g)) < qd
    con = rng.random((reps, h, g)) < qc
    head = des.mean(axis=2) - con.mean(axis=2)
    p = signflip_p(head)
    rel = head.mean(axis=1) >= rel_min
    return {"test_only_0.05": float((p <= 0.05).mean()),
            "test_and_margin_0.05": float(((p <= 0.05) & rel).mean())}


def nearest_pool(pools, b):
    for off in range(4):
        for cand in (b, b - off, b + off):
            if 0 <= cand < 4 and len(pools[cand]):
                return pools[cand], cand != b
    raise ValueError("empty pools")


def resample_stats(rng, pools, counts, boot):
    cols = []
    limited = False
    for b, c in enumerate(counts):
        if c == 0:
            continue
        pool, borrowed = nearest_pool(pools, b)
        limited = limited or borrowed or c > len(pool)
        if c <= len(pool):
            idx = np.argpartition(rng.random((boot, len(pool))), c - 1, axis=1)[:, :c]
        else:
            idx = rng.integers(0, len(pool), (boot, c))
        cols.append(pool[idx])
    allv = np.concatenate(cols, axis=1)
    return allv.min(axis=1), np.median(allv, axis=1), limited


def decide(obs, res, margin, alpha):
    r = np.sort(res)
    p = (np.searchsorted(r, obs, side="right") + 1.0) / (len(r) + 1.0)
    win = (p <= alpha) & (np.asarray(obs) <= np.median(r) - margin)
    return p, win


def raw_clauses(d_min, d_med, y_min, y_med, margin):
    return (y_min > d_min + margin), (y_med > d_med + margin)


def sim_designs(rng, lib_pools, counts, delta, reps):
    cols = [rng.choice(lib_pools[b], size=(reps, c), replace=True) for b, c in enumerate(counts) if c]
    allv = np.maximum(np.concatenate(cols, axis=1) - delta, 0.0)
    return allv.min(axis=1), np.median(allv, axis=1)


def pools_of(values, heavy):
    b = band_index(heavy)
    return [np.sort(np.asarray(values)[b == i]) for i in range(4)]


def size_only(rng, lib_pools, n_d, n_y_list, reps, boot, margin, alpha):
    pool = lib_pools[2]
    rows = []
    for n_y in n_y_list:
        w_raw_min = w_raw_med = w_res_min = w_res_med = 0
        for _ in range(reps):
            y = rng.choice(pool, size=n_y, replace=False)
            d = rng.choice(pool, size=n_d, replace=True)
            r_min, r_med = raw_clauses(d.min(), np.median(d), y.min(), np.median(y), margin)
            w_raw_min += int(r_min)
            w_raw_med += int(r_med)
            draws = y[rng.integers(0, n_y, (boot, n_d))]
            _, a = decide(d.min(), draws.min(axis=1), margin, alpha)
            _, b = decide(np.median(d), np.median(draws, axis=1), margin, alpha)
            w_res_min += int(a)
            w_res_med += int(b)
        rows.append({"n_designs": n_d, "n_null_arm": n_y, "reps": reps,
                     "raw_closest_clause_designs_win": w_raw_min / reps,
                     "raw_median_clause_designs_win": w_raw_med / reps,
                     "resample_closest_designs_win": w_res_min / reps,
                     "resample_median_designs_win": w_res_med / reps})
    return pd.DataFrame(rows)


def series_power(rng, lib_pools, arms, n_list, deltas, reps, boot, margin, alpha):
    rows = []
    for arm, (pools, y_min, y_med) in arms.items():
        for n in n_list:
            counts = round6_like(n)
            res_min, res_med, limited = resample_stats(rng, pools, counts, boot)
            for delta in deltas:
                d_min, d_med = sim_designs(rng, lib_pools, counts, delta, reps)
                _, w_min = decide(d_min, res_min, margin, alpha)
                _, w_med = decide(d_med, res_med, margin, alpha)
                r_min, r_med = raw_clauses(d_min, d_med, y_min, y_med, margin)
                rows.append({"null_arm": arm, "n_designs": n, "true_shift_A": delta,
                             "resample_closest": float(w_min.mean()), "resample_median": float(w_med.mean()),
                             "raw_closest_clause": float(r_min.mean()), "raw_median_clause": float(r_med.mean()),
                             "raw_both_clauses": float((r_min & r_med).mean()), "pool_limited": limited})
    return pd.DataFrame(rows)


def observed_tests(rng, arms, design_sets, boot, margin, alpha):
    rows = []
    for dname, (vals, heavy) in design_sets.items():
        counts = np.bincount(band_index(heavy), minlength=4).tolist()
        d_min, d_med = float(np.min(vals)), float(np.median(vals))
        for arm, (pools, y_min, y_med) in arms.items():
            res_min, res_med, limited = resample_stats(rng, pools, counts, boot)
            p_min, w_min = decide(d_min, res_min, margin, alpha)
            p_med, w_med = decide(d_med, res_med, margin, alpha)
            r_min, r_med = raw_clauses(d_min, d_med, y_min, y_med, margin)
            rows.append({"design_set": dname, "n_designs": len(vals), "band_counts": "/".join(map(str, counts)),
                         "null_arm": arm, "design_closest": round(d_min, 3), "design_median": round(d_med, 3),
                         "arm_closest": round(float(y_min), 3), "arm_median": round(float(y_med), 3),
                         "resampled_min_p05": round(float(np.percentile(res_min, 5)), 3),
                         "resampled_min_median": round(float(np.median(res_min)), 3),
                         "p_closest": round(float(p_min), 4), "resample_closest_designs_closer": bool(w_min),
                         "resampled_median_median": round(float(np.median(res_med)), 3),
                         "p_median": round(float(p_med), 4), "resample_median_designs_closer": bool(w_med),
                         "raw_closest_clause_designs_closer": bool(r_min), "raw_median_clause_designs_closer": bool(r_med),
                         "pool_limited": limited})
    return pd.DataFrame(rows)


def sim_d2(rng, n, p_c, p_a, pb_ok, reps, sd=0.7, need=2):
    z = rng.normal(0.0, 1.0, (reps, n))
    sc = norm.ppf(p_c) * np.sqrt(1.0 + sd ** 2)
    sa = norm.ppf(p_a) * np.sqrt(1.0 + sd ** 2)
    succ_c = (z + rng.normal(0.0, sd, (reps, n))) < sc
    succ_a = (z + rng.normal(0.0, sd, (reps, n))) < sa
    cnt = (succ_a.sum(axis=1) - succ_c.sum(axis=1)) >= need
    return float(cnt.mean()), float(cnt.mean() * pb_ok)


def sim_d7(rng, pi, tau, n_frames, reps, thresh):
    off = tau * (1.0 - pi) / pi
    p_leave, p_return = 1.0 / tau, min(1.0, 1.0 / off)
    state = rng.random(reps) < pi
    hits = np.zeros(reps)
    for _ in range(n_frames):
        hits += state
        u = rng.random(reps)
        state = np.where(state, u >= p_leave, u < p_return)
    return float(((hits / n_frames) >= thresh).mean())


def zn_base_rate(results, lib):
    frames = []
    for s in range(5):
        d = pd.read_csv(os.path.join(results, "screen_canon_s%d" % s, "distances.csv"))
        d["name"] = d.ligand.str.replace(r"^\d+_", "", n=1, regex=True)
        d["seed"] = s
        frames.append(d)
    dz = pd.concat(frames)
    g = dz.groupby("name").agg(n_seeds=("seed", "nunique"),
                               hits=("top_pose_dist", lambda v: int((v <= 2.5).sum()))).reset_index()
    g = g.merge(lib[["ligand", "n_heavy"]], left_on="name", right_on="ligand", how="inner")
    g["pass"] = g.hits >= 3
    g["band"] = [BAND_NAMES[i] for i in band_index(g.n_heavy)]
    by = g.groupby("band").agg(n=("pass", "size"), rate=("pass", "mean")).reindex(BAND_NAMES).reset_index()
    return float(g["pass"].mean()), len(g), by


def first_reaching(df, col, group_cols, x_col, level):
    out = []
    for key, sub in df.groupby(group_cols):
        sub = sub.sort_values(x_col)
        hit = sub[sub[col] >= level]
        out.append((key, float(hit[x_col].iloc[0]) if len(hit) else None))
    return out


def fmt(v):
    return ">grid" if v is None else "%g" % v


def parse():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results")
    p.add_argument("--out-dir", default="results/design_arm_power")
    p.add_argument("--per-seed", default=None)
    p.add_argument("--reps", type=int, default=2000)
    p.add_argument("--boot", type=int, default=20000)
    p.add_argument("--seed", type=int, default=20261215)
    p.add_argument("--margin", type=float, default=0.5)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--ps-rel", type=float, default=0.70)
    p.add_argument("--zn-rel", type=float, default=0.25)
    p.add_argument("--k-random", type=int, default=20)
    return p.parse_args()


def main():
    a = parse()
    os.makedirs(a.out_dir, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    res = a.results
    gc = pd.read_csv(os.path.join(res, "gate_comparison.csv"))
    lib = pd.read_csv(os.path.join(res, "murnac_gate_library_screen.csv"))
    pairs = pd.read_csv(os.path.join(res, "round4_matched_pairs.csv"))
    ring = lib[lib.all_best.notna()].copy()
    ring["band"] = band_index(ring.n_heavy)
    ring["sig"] = (ring.all_mean - ring.all_best) / E_MAX5
    lib_pools = pools_of(ring.all_best.values, ring.n_heavy.values)
    proxy = ring.groupby("band").sig.mean().reindex(range(4)).tolist()
    within_sd = ring.groupby("band").all_best.std().reindex(range(4)).tolist()
    sigma_design = proxy[2]
    sigma_src = "library proxy, band 19-25"
    sigma_tail = proxy[3]
    n_tail = int((ring.band == 3).sum())
    spread = None
    if a.per_seed:
        ps = pd.read_csv(a.per_seed)
        cols = [c for c in ps.columns if c.startswith("best_s")]
        ps = ps[ps.n_rings > 0]
        sd = ps[cols].astype(float).std(axis=1, ddof=1)
        big = ps.n_heavy >= 19
        sigma_design = float(sd[big].mean())
        sigma_src = "direct per-seed SD, %d ligands with 19 or more heavy atoms" % int(big.sum())
        huge = ps.n_heavy >= 26
        sigma_tail = float(sd[huge].mean())
        n_tail = int(huge.sum())
        bi = band_index(ps.n_heavy)
        sdv = sd.values
        spread = {"bands": []}
        for k in range(4):
            v = sdv[bi == k]
            spread["bands"].append({"band": BAND_NAMES[k], "n": int(len(v)),
                                    "mean_sd": round(float(v.mean()), 3) if len(v) else None,
                                    "median_sd": round(float(np.median(v)), 3) if len(v) else None,
                                    "max_sd": round(float(v.max()), 3) if len(v) else None})
        spread["ha19_pooled_rms_sd"] = round(float(np.sqrt((sdv[big.values] ** 2).mean())), 3)
        spread["ha19_share_sd_over_1"] = round(float((sdv[big.values] > 1).mean()), 3)
        print("seed SD of all_best by band (ring ligands): %s" % spread["bands"])
        print("HA>=19: pooled RMS seed SD %.3f, share with SD above 1 A %.3f" % (spread["ha19_pooled_rms_sd"], spread["ha19_share_sd_over_1"]))
        print("per-seed file %s: %d ligands with a ring; mean seed SD all %.3f, HA>=19 %.3f; library proxy band 19-25 %.3f" %
              (a.per_seed, len(ps), float(sd.mean()), sigma_design, proxy[2]))
    sd_pair = SD_DIFF_MIN5 * sigma_design
    sd_pair_tail = SD_DIFF_MIN5 * sigma_tail
    print("tail scenario: seed noise %.3f over %d ligands with 26 or more heavy atoms; SD of a paired difference %.3f" % (sigma_tail, n_tail, sd_pair_tail))
    print("seed noise sigma_b %.3f (%s); SD of a paired difference of two all_best values %.3f" % (sigma_design, sigma_src, sd_pair))
    print("library sigma_b proxy by band %s; SD of all_best within band %s" %
          (dict(zip(BAND_NAMES, np.round(proxy, 3))), dict(zip(BAND_NAMES, np.round(within_sd, 3)))))
    if "d_median_obs" in pairs:
        print("round-4 matched pairs: n %d, mean d %.3f, SD %.3f (acyl minus deacyl median gate, A)" %
              (len(pairs), pairs.d_median_obs.mean(), pairs.d_median_obs.std()))
    q_base, n_zn, zn_by = zn_base_rate(res, lib)
    zn_by.to_csv(os.path.join(a.out_dir, "zinc_criterion_base_rate_by_band.csv"), index=False)
    print("zinc criterion base rate in the canonical library screen: %.3f over %d compounds; by band %s" %
          (q_base, n_zn, dict(zip(zn_by.band, np.round(zn_by.rate, 3)))))

    series = {}
    for name, key in (("library", "library"), ("purchasables", "purchasables"), ("gallates", "gallate series"),
                      ("round-6", "round-6 designs"), ("round-4", "round-4 designs")):
        sub = gc[(gc.series == key) & gc.raw_gate.notna()]
        series[name] = (sub.raw_gate.values.astype(float), sub.n_heavy.values.astype(int))
    arms = {}
    for name in ("library", "purchasables", "gallates"):
        v, h = series[name]
        arms[name] = (pools_of(v, h), v.min(), float(np.median(v)))
    print("ring-bearing counts %s" % {k: len(v[0]) for k, v in series.items()})

    n_list = [9, 15, 25, 40]
    deltas = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5]

    so = size_only(rng, lib_pools, 9, [8, 16, 32, 64, len(lib_pools[2])], max(200, a.reps // 2), 2000, a.margin, a.alpha)
    so.to_csv(os.path.join(a.out_dir, "margin_bias_size_only.csv"), index=False)
    print("size-only test, no true difference, 9 designs and a null arm drawn from the 19-25 band (rate at which designs are called closer):")
    print(so.round(3).to_string(index=False))

    ob = observed_tests(rng, arms, {k: series[k] for k in ("round-6", "round-4")}, a.boot, a.margin, a.alpha)
    ob["comparable_protocol"] = ob.design_set.map({"round-6": "yes", "round-4": "no, non-canonical protocol, 109 states"})
    ob.to_csv(os.path.join(a.out_dir, "observed_series_resampling.csv"), index=False)
    print("observed design sets against each null arm, size-matched by heavy-atom band:")
    print(ob[["design_set", "band_counts", "null_arm", "design_closest", "arm_closest", "resampled_min_p05",
              "resampled_min_median", "p_closest", "resample_closest_designs_closer", "raw_closest_clause_designs_closer",
              "design_median", "resampled_median_median", "p_median", "resample_median_designs_closer",
              "raw_median_clause_designs_closer", "pool_limited"]].to_string(index=False))

    sp = series_power(rng, lib_pools, arms, n_list, deltas, a.reps, a.boot, a.margin, a.alpha)
    sp.to_csv(os.path.join(a.out_dir, "series_level_power.csv"), index=False)
    for stat in ("resample_closest", "resample_median", "raw_both_clauses"):
        f = first_reaching(sp, stat, ["null_arm", "n_designs"], "true_shift_A", 0.8)
        print("series level, smallest true shift (A) with power 0.80, %s: %s" % (stat, "; ".join("%s n=%d: %s" % (k[0], k[1], fmt(v)) for k, v in f)))
    z = sp[sp.true_shift_A == 0.0]
    print("series level, designs called closer when there is no true shift (false-call rate):")
    print(z[["null_arm", "n_designs", "resample_closest", "resample_median", "raw_closest_clause", "raw_median_clause", "raw_both_clauses", "pool_limited"]].round(3).to_string(index=False))

    h_grid = [4, 5, 6, 8, 10, 13]
    d_grid = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
    p1 = []
    scen = [("main", 2, 0.3, sd_pair), ("noisier", 2, 0.3, 1.5 * sd_pair), ("rho0", 2, 0.0, sd_pair),
            ("rho0.6", 2, 0.6, sd_pair), ("one_design_per_head", 1, 0.3, sd_pair), ("three_per_head", 3, 0.3, sd_pair)]
    for name, g, rho, s_pair in scen:
        for h in h_grid:
            for d in d_grid:
                r = sim_p1(rng, h, g, d, s_pair, rho, a.reps, a.margin)
                p1.append({"scenario": name, "heads": h, "designs_per_head": g, "rho": rho, "sd_pair": round(s_pair, 3), "true_effect_A": d, **r})
    rng_tail = np.random.default_rng(a.seed + 2)
    for h in h_grid:
        for d in d_grid:
            r = sim_p1(rng_tail, h, 2, d, sd_pair_tail, 0.3, a.reps, a.margin)
            p1.append({"scenario": "tail", "heads": h, "designs_per_head": 2, "rho": 0.3, "sd_pair": round(sd_pair_tail, 3), "true_effect_A": d, **r})
    p1 = pd.DataFrame(p1)
    p1.to_csv(os.path.join(a.out_dir, "p1_matched_pair_power.csv"), index=False)
    for sc_name in ("main", "noisier", "tail"):
        f = first_reaching(p1[p1.scenario == sc_name], "test_and_margin_0.025", ["heads"], "true_effect_A", 0.8)
        print("P1 %s (SD of one pair %.2f A), smallest true paired effect (A) with power 0.80 at alpha 0.025, test and margin %.2f: %s" %
              (sc_name, p1[p1.scenario == sc_name].sd_pair.iloc[0], a.margin, "; ".join("%d heads: %s" % (k[0] if isinstance(k, tuple) else k, fmt(v)) for k, v in f)))
    t0 = p1[(p1.scenario == "main") & (p1.true_effect_A == 0.0)]
    print("P1 type I at zero effect, test and margin, alpha 0.025: %s" % dict(zip(t0.heads, t0["test_and_margin_0.025"].round(4))))
    t1_reps = 20000
    rng_t1 = np.random.default_rng(a.seed + 1)
    t1 = pd.DataFrame([{"heads": h, "designs_per_head": 2, "rho": 0.3, "reps": t1_reps, **sim_p1(rng_t1, h, 2, 0.0, sd_pair, 0.3, t1_reps, a.margin)} for h in h_grid])
    t1.to_csv(os.path.join(a.out_dir, "p1_type1_check.csv"), index=False)
    print("P1 exact test alone at zero effect, %d repetitions, rate of p at or below 0.025: %s" % (t1_reps, dict(zip(t1.heads, t1["test_only_0.025"].round(4)))))

    s_grid = [0.75 * within_sd[2], within_sd[2], 1.25 * within_sd[2]]
    p2 = []
    for s in s_grid:
        for h in h_grid:
            for d in d_grid:
                r = sim_p2(rng, h, 2, a.k_random, d, s, 0.2, a.reps, a.ps_rel)
                p2.append({"within_band_sd": round(s, 3), "heads": h, "true_advantage_A": d, **r})
    p2 = pd.DataFrame(p2)
    p2.to_csv(os.path.join(a.out_dir, "p2_parts_vs_joined_power.csv"), index=False)
    for s in s_grid:
        sub = p2[p2.within_band_sd == round(s, 3)]
        f = first_reaching(sub, "test_and_margin_0.025", ["heads"], "true_advantage_A", 0.8)
        print("P2 within-band SD %.2f A, smallest true advantage over random pairs (A) with power 0.80 at alpha 0.025: %s" %
              (s, "; ".join("%d heads: %s" % (k[0] if isinstance(k, tuple) else k, fmt(v)) for k, v in f)))
    ps_map = pd.DataFrame([{"within_band_sd": round(s, 3), "probability_of_superiority": q,
                            "advantage_A": round(float(np.sqrt(2.0) * s * norm.ppf(q)), 3)} for s in s_grid for q in (0.6, 0.7, 0.8)])
    ps_map.to_csv(os.path.join(a.out_dir, "probability_of_superiority_to_angstrom.csv"), index=False)
    print("probability of superiority to angstrom: %s" % "; ".join("SD %.2f PS %.1f = %.2f A" % (r.within_band_sd, r.probability_of_superiority, r.advantage_A) for r in ps_map.itertuples()))

    p3 = []
    for h in h_grid:
        for d3 in [0.0, 0.15, 0.25, 0.4, 0.55]:
            p3.append({"heads": h, "designs_per_head": 2, "control_rate": round(q_base, 3), "true_difference": d3, **sim_p3(rng, h, 2, q_base, d3, a.reps, a.zn_rel)})
    p3 = pd.DataFrame(p3)
    p3.to_csv(os.path.join(a.out_dir, "p3_zinc_contact_power.csv"), index=False)
    f = first_reaching(p3, "test_and_margin_0.05", ["heads"], "true_difference", 0.8)
    print("P3 control rate %.3f, smallest true difference in the proportion meeting the zinc criterion with power 0.80 at alpha 0.05: %s" %
          (q_base, "; ".join("%d heads: %s" % (k[0] if isinstance(k, tuple) else k, fmt(v)) for k, v in f)))

    d2 = []
    for need in (2, 3):
        for n in (6, 8, 10):
            for p_c, p_a, pb, label in ((0.6, 0.6, 0.6, "equal"), (0.6, 0.8, 0.85, "ad4zn_better_by_0.2"),
                                        (0.5, 0.8, 0.85, "ad4zn_better_by_0.3"), (0.8, 0.6, 0.4, "custom_better_by_0.2")):
                c, cp = sim_d2(rng, n, p_c, p_a, pb, 20000, need=need)
                d2.append({"extra_successes_needed": need, "complexes": n, "scenario": label, "p_custom": p_c, "p_ad4zn": p_a,
                           "p_pb_not_lower": pb, "switch_by_count_rule": round(c, 4), "switch_with_posebusters_condition": round(cp, 4)})
    d2 = pd.DataFrame(d2)
    d2.to_csv(os.path.join(a.out_dir, "d2_switch_rule_operating_characteristics.csv"), index=False)
    print("D2 rule, chance that AD4Zn replaces the custom file (needs 2 more successes, then PoseBusters not lower):")
    print(d2.to_string(index=False))

    d7 = []
    for tau in (100, 500):
        for pi in (0.3, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.99):
            q = sim_d7(rng, pi, tau, 1500, 5000, 0.80)
            d7.append({"true_contact_fraction": pi, "mean_contact_dwell_frames": tau, "production_frames": 1500,
                       "replica_persists": round(q, 4), "ligand_passes_2_of_3": round(3 * q ** 2 - 2 * q ** 3, 4)})
    d7 = pd.DataFrame(d7)
    d7.to_csv(os.path.join(a.out_dir, "d7_persistence_operating_characteristics.csv"), index=False)
    print("D7 rule, 1500 production frames, contact needed in at least 0.80 of them, 2 of 3 replicas:")
    print(d7.to_string(index=False))

    info = {"script": os.path.basename(os.path.abspath(__file__)), "script_sha256": sha256_of(os.path.abspath(__file__)),
            "args": vars(a), "numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__,
            "python": platform.python_version(), "sigma_design": sigma_design, "sigma_source": sigma_src,
            "seed_spread": spread, "sd_pair": sd_pair, "sigma_tail": sigma_tail, "n_tail": n_tail, "sd_pair_tail": sd_pair_tail, "zinc_base_rate": q_base,
            "inputs": {f: sha256_of(os.path.join(res, f)) for f in ("gate_comparison.csv", "murnac_gate_library_screen.csv", "round4_matched_pairs.csv")}}
    if a.per_seed:
        info["inputs"][os.path.basename(a.per_seed)] = sha256_of(a.per_seed)
    with open(os.path.join(a.out_dir, "power_run.json"), "w") as handle:
        json.dump(info, handle, indent=2)
    print("wrote %d tables and power_run.json to %s" % (len(glob.glob(os.path.join(a.out_dir, "*.csv"))), a.out_dir))


if __name__ == "__main__":
    main()
