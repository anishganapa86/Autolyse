import numpy as np
import pandas as pd
import exp_model as M
import exp_analysis as AN


def top_level(exp, code):
    lv = exp.compounds[code]["levels"]
    return int(np.argmax(lv)) + 1


def center_level(exp, code):
    lv = np.array(exp.compounds[code]["levels"], dtype=float)
    c = exp.compound_value(exp.p, code, "ind_center_uM")
    return int(np.argmin(np.abs(np.log10(lv) - np.log10(c)))) + 1


def _code_of(exp, t):
    return [exp.layout_slots[int(l)][int(s)] for l, s in zip(t["layout"], t["slot"])]


def _n_comp(exp):
    return exp.n_comp


def selectors(exp, scenario):
    if scenario == "growth_inhibition":
        col, kind = "ln_gr", "effect"
    elif scenario == "membrane_damage":
        col, kind = "pi_idx", "effect"
    elif scenario == "biofilm_specific":
        col, kind = "ln_nr", "effect"
    elif scenario == "subinhibitory_increase":
        col, kind = "ln_nr", "center"
    elif scenario == "interference_only":
        col, kind = "d_cv", "interference"
    else:
        raise ValueError(scenario)

    def pick(t):
        if len(t) == 0:
            return np.zeros(0, dtype=bool), np.zeros(0, dtype=bool)
        codes = _code_of(exp, t)
        tgt = np.zeros(len(t), dtype=bool)
        nul = np.zeros(len(t), dtype=bool)
        for i, (code, lvl, strain) in enumerate(zip(codes, t["level"], t["strain"])):
            cp = exp.compounds[code]
            eligible = True
            if kind == "effect":
                on, want = cp["effect_active"], top_level(exp, code)
            elif kind == "center":
                on, want = cp["effect_active"], center_level(exp, code)
                eligible = exp.compound_amp(code, strain) > 0
            else:
                on, want = cp["interference_active"], top_level(exp, code)
            if not on:
                nul[i] = True
            elif eligible:
                tgt[i] = int(lvl) == want
        return tgt, nul

    return col, pick


def _run(exp, scenario, seed, overrides=None):
    sim = M.simulate_scenario(exp, scenario, seed, overrides)
    df, idf = AN.summarise(sim)
    return sim, df, idf


def null_check(exp, seeds, overrides=None):
    rows = []
    nc = _n_comp(exp)
    for s in seeds:
        sim, df, idf = _run(exp, "none", s, overrides)
        for col, t in AN.tests(df, n_comp=nc).items():
            rows.append(dict(seed=s, readout=col, n_tests=len(t), raw=int((t["p"] < 0.05).sum()), adj=int((t["p_adj"] < 0.05).sum())))
        for col, t in AN.tests(idf, cols=("d_cv", "d_od", "d_pi"), n_comp=nc).items():
            rows.append(dict(seed=s, readout="nocell_" + col, n_tests=len(t), raw=int((t["p"] < 0.05).sum()), adj=int((t["p_adj"] < 0.05).sum())))
    r = pd.DataFrame(rows)
    out = []
    for name, g in r.groupby("readout", sort=False):
        total = int(g["n_tests"].sum())
        out.append(dict(readout=name, tests_per_run=int(g["n_tests"].iloc[0]), runs=len(g),
                        raw_false_positive_rate=(g["raw"].sum() / total) if total > 0 else np.nan,
                        runs_with_any_adjusted_call=float((g["adj"] > 0).mean())))
    return pd.DataFrame(out)


def interference_check(exp, seed, overrides=None):
    s0 = M.simulate_scenario(exp, "none", seed, overrides)
    s1 = M.simulate_scenario(exp, "interference_only", seed, overrides)
    dmax = dict(N24=0.0, B=0.0, dead=0.0)
    acc = {}
    for key, r1 in s1["results"].items():
        r0 = s0["results"][key]
        A = r1["A"]
        for nm, a, b in (("N24", r1["truth"]["N24"], r0["truth"]["N24"]), ("B", r1["truth"]["B"], r0["truth"]["B"]), ("dead", r1["truth"]["dead"], r0["truth"]["dead"])):
            dmax[nm] = max(dmax[nm], float(np.abs(a - b).max()))
        reads = {"od570": ("biofilm", "od570"), "od600": ("biofilm", "od600_24"), "pi": ("membrane", "pi")}
        for nm, (pt, field) in reads.items():
            if r1["ptype"] != pt:
                continue
            for slot in range(len(exp.layout_slots[r1["layout"]])):
                for level in AN._levels(A, "interference", slot):
                    ic = AN._idx(A, "compound", slot, level)
                    inn = AN._idx(A, "interference", slot, level)
                    if len(ic) == 0 or len(inn) == 0:
                        continue
                    label = "slot%d" % slot
                    acc.setdefault((nm, level, label, "cell_wells"), []).append(float(np.mean(r1[field][ic]) - np.mean(r0[field][ic])))
                    acc.setdefault((nm, level, label, "no_cell_wells"), []).append(float(np.mean(r1[field][inn]) - np.mean(r0[field][inn])))
    shifts = pd.DataFrame([dict(read=k[0], level=k[1], slot=k[2], wells=k[3], mean_shift=float(np.mean(v)), n_plates=len(v)) for k, v in acc.items()])
    if len(shifts):
        shifts = shifts.pivot_table(index=["read", "level", "slot"], columns="wells", values="mean_shift").reset_index()
    sim, df, idf = s1, *AN.summarise(s1)
    nc = _n_comp(exp)
    t = AN.tests(df, cols=("ln_nr",), n_comp=nc)["ln_nr"]
    if len(t):
        codes = _code_of(exp, t)
        keep = np.array([exp.compounds[c]["interference_active"] for c in codes], dtype=bool)
        uncorrected = t[keep][["strain", "layout", "slot", "level", "mean", "p_adj"]]
    else:
        uncorrected = t
    rows = []
    for rep in exp.reps:
        for strain in exp.strains:
            for lay in exp.layouts:
                b = s1["results"][(rep, strain, lay, "biofilm")]
                A = b["A"]
                med = AN._idx(A, "medium")
                dm = AN._idx(A, "dmso")
                bl6 = np.median(b["od600_24"][med])
                bl5 = np.median(b["od570"][med])
                gr = b["od600_24"] - bl6
                cv = b["od570"] - bl5
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = cv / gr
                    rows.append(dict(rep=rep, strain=strain, layout=lay, slot=-1, level=0, y_nr_corr=AN._nanmean(AN._ln(ratio[dm]))))
                    for slot, code in enumerate(exp.layout_slots[lay]):
                        if not exp.compounds[code]["interference_active"]:
                            continue
                        for level in AN._levels(A, "interference", slot):
                            ic = AN._idx(A, "compound", slot, level)
                            inn = AN._idx(A, "interference", slot, level)
                            if len(ic) == 0 or len(inn) == 0:
                                continue
                            rows.append(dict(rep=rep, strain=strain, layout=lay, slot=slot, level=level, y_nr_corr=AN._nanmean(AN._ln((cv[ic] - np.mean(cv[inn])) / (gr[ic] - np.mean(gr[inn]))))))
    cdf = pd.DataFrame(rows)
    corrected = AN.block_tests(cdf, "y_nr_corr", nc)
    return dict(truth_max_abs_difference=dmax, shifts=shifts, uncorrected=uncorrected, corrected=corrected)


def noise_sweep(exp, scenario, scales, seeds, overrides=None):
    rows = []
    nc = _n_comp(exp)
    col, pick = selectors(exp, scenario)
    for ns in scales:
        for s in seeds:
            ov = dict(overrides or {})
            ov["noise_scale"] = ns
            sim, df, idf = _run(exp, scenario, s, ov)
            src = idf if scenario == "interference_only" else df
            t = AN.tests(src, cols=(col,), n_comp=nc)[col]
            tgt, nul = pick(t)
            detect = float((t.loc[tgt, "p_adj"] < 0.05).mean()) if tgt.any() else np.nan
            null_call = float((t.loc[nul, "p_adj"] < 0.05).mean()) if nul.any() else np.nan
            rows.append(dict(scenario=scenario, noise_scale=ns, seed=s, detect=detect, null_call=null_call))
    r = pd.DataFrame(rows)
    return r.groupby(["scenario", "noise_scale"], sort=False)[["detect", "null_call"]].mean().reset_index()


def power_by_level(exp, scenario, seeds, overrides=None):
    rows = []
    nc = _n_comp(exp)
    col, pick = selectors(exp, scenario)
    for s in seeds:
        sim, df, idf = _run(exp, scenario, s, overrides)
        src = idf if scenario == "interference_only" else df
        t = AN.tests(src, cols=(col,), n_comp=nc)[col]
        rows.append(t.assign(seed=s, call=(t["p_adj"] < 0.05)))
    r = pd.concat(rows)
    return r.groupby(["strain", "layout", "slot", "level"], sort=True)["call"].mean().reset_index()
