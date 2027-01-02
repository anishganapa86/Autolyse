import numpy as np
import pandas as pd
import params as P
import layout as L
import model as M
import analysis as AN

TARGET = {
    "growth_inhibition": ("ln_gr", lambda t: (t["slot"] == 0) & (t["level"] == 1)),
    "membrane_damage": ("pi_idx", lambda t: (t["slot"] == 0) & (t["level"] == 1)),
    "biofilm_specific": ("ln_nr", lambda t: (t["slot"] == 0) & (t["level"] == 1)),
    "subinhibitory_increase": ("ln_nr", lambda t: (t["slot"] == 0) & (t["level"] == 4) & (t["strain"] == "ATCC12228")),
}


def _run(scenario, seed, overrides=None):
    sim = M.simulate_scenario(scenario, seed, overrides)
    df, idf = AN.summarise(sim)
    return sim, df, idf


def null_check(seeds, overrides=None):
    rows = []
    for s in seeds:
        sim, df, idf = _run("none", s, overrides)
        for col, t in AN.tests(df).items():
            rows.append(dict(seed=s, readout=col, n_tests=len(t), raw=int((t["p"] < 0.05).sum()), adj=int((t["p_adj"] < 0.05).sum())))
        for col, t in AN.tests(idf, cols=("d_cv", "d_od", "d_pi")).items():
            rows.append(dict(seed=s, readout="nocell_" + col, n_tests=len(t), raw=int((t["p"] < 0.05).sum()), adj=int((t["p_adj"] < 0.05).sum())))
    r = pd.DataFrame(rows)
    out = []
    for name, g in r.groupby("readout", sort=False):
        out.append(dict(readout=name, tests_per_run=int(g["n_tests"].iloc[0]), runs=len(g), raw_false_positive_rate=g["raw"].sum() / g["n_tests"].sum(),
                        runs_with_any_adjusted_call=float((g["adj"] > 0).mean())))
    return pd.DataFrame(out)


def interference_check(seed, overrides=None):
    s0 = M.simulate_scenario("none", seed, overrides)
    s1 = M.simulate_scenario("interference_only", seed, overrides)
    dmax = dict(N24=0.0, B=0.0, dead=0.0)
    acc = {}
    for key, r1 in s1["results"].items():
        r0 = s0["results"][key]
        A = r1["A"]
        cm = A["receives_cells"]
        for nm, a, b in (("N24", r1["truth"]["N24"], r0["truth"]["N24"]), ("B", r1["truth"]["B"], r0["truth"]["B"]), ("dead", r1["truth"]["dead"], r0["truth"]["dead"])):
            dmax[nm] = max(dmax[nm], float(np.abs(a - b).max()))
        reads = {"od570": ("biofilm", "od570"), "od600": ("biofilm", "od600_24"), "pi": ("membrane", "pi")}
        for nm, (pt, field) in reads.items():
            if r1["ptype"] != pt:
                continue
            for level in (1, 2):
                for slot, label in ((0, "slot0"), (1, "slot1")):
                    ic = AN._idx(A, "compound", slot, level)
                    inn = AN._idx(A, "interference", slot, level)
                    acc.setdefault((nm, level, label, "cell_wells"), []).append(float(np.mean(r1[field][ic]) - np.mean(r0[field][ic])))
                    acc.setdefault((nm, level, label, "no_cell_wells"), []).append(float(np.mean(r1[field][inn]) - np.mean(r0[field][inn])))
    shifts = pd.DataFrame([dict(read=k[0], level=k[1], slot=k[2], wells=k[3], mean_shift=float(np.mean(v)), n_plates=len(v)) for k, v in acc.items()])
    shifts = shifts.pivot_table(index=["read", "level", "slot"], columns="wells", values="mean_shift").reset_index()
    sim, df, idf = s1, *AN.summarise(s1)
    t = AN.tests(df, cols=("ln_nr",))["ln_nr"]
    uncorrected = t[(t["slot"] == 0) & (t["level"] <= 2)][["strain", "layout", "level", "mean", "p_adj"]]
    rows = []
    for rep in (1, 2, 3):
        for strain in L.STRAINS:
            for lay in (1, 2):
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
                    for level in (1, 2):
                        ic = AN._idx(A, "compound", 0, level)
                        inn = AN._idx(A, "interference", 0, level)
                        rows.append(dict(rep=rep, strain=strain, layout=lay, slot=0, level=level, y_nr_corr=AN._nanmean(AN._ln((cv[ic] - np.mean(cv[inn])) / (gr[ic] - np.mean(gr[inn]))))))
    cdf = pd.DataFrame(rows)
    corrected = AN.block_tests(cdf, "y_nr_corr")
    return dict(truth_max_abs_difference=dmax, shifts=shifts, uncorrected=uncorrected, corrected=corrected)


def noise_sweep(scenario, scales, seeds, overrides=None):
    rows = []
    for ns in scales:
        for s in seeds:
            ov = dict(overrides or {})
            ov["noise_scale"] = ns
            sim, df, idf = _run(scenario, s, ov)
            if scenario == "interference_only":
                t = AN.tests(idf, cols=("d_cv",))["d_cv"]
                tgt = (t["slot"] == 0) & (t["level"] == 1)
                nul = t["slot"] == 1
            else:
                col, sel = TARGET[scenario]
                t = AN.tests(df, cols=(col,))[col]
                tgt = sel(t)
                nul = t["slot"] == 1
            rows.append(dict(scenario=scenario, noise_scale=ns, seed=s, detect=float((t.loc[tgt, "p_adj"] < 0.05).mean()), null_call=float((t.loc[nul, "p_adj"] < 0.05).mean())))
    r = pd.DataFrame(rows)
    return r.groupby(["scenario", "noise_scale"], sort=False)[["detect", "null_call"]].mean().reset_index()


def power_by_level(scenario, seeds, overrides=None):
    rows = []
    for s in seeds:
        sim, df, idf = _run(scenario, s, overrides)
        if scenario == "interference_only":
            t = AN.tests(idf, cols=("d_cv",))["d_cv"]
        else:
            col, sel = TARGET[scenario]
            t = AN.tests(df, cols=(col,))[col]
        rows.append(t.assign(seed=s, call=(t["p_adj"] < 0.05)))
    r = pd.concat(rows)
    return r.groupby(["strain", "slot", "level"], sort=True)["call"].mean().reset_index()
