import argparse
import os
import sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import params as P
import exp_config as C
import exp_model as M
import exp_checks as K

SWEEP_SCENARIOS = ("growth_inhibition", "membrane_damage", "biofilm_specific", "subinhibitory_increase", "interference_only")


def stamped(df):
    df = df.copy()
    df["data_origin"] = M.DATA_ORIGIN
    df["stamp"] = P.STAMP
    return df


def save(df, outdir, name, written):
    path = os.path.join(outdir, name)
    stamped(df).to_csv(path, index=False)
    written.append(name)


def run(exp, outdir, n_seeds, sweep_seeds, scales, scenarios):
    os.makedirs(outdir, exist_ok=True)
    written = []
    seeds = list(range(1, n_seeds + 1))
    save(K.null_check(exp, seeds), outdir, "SIM_checks_null.csv", written)
    res = K.interference_check(exp, exp.seed)
    dmax = pd.DataFrame([dict(quantity=k, max_abs_difference=v) for k, v in res["truth_max_abs_difference"].items()])
    save(dmax, outdir, "SIM_checks_interference_truth.csv", written)
    save(res["shifts"], outdir, "SIM_checks_interference_shifts.csv", written)
    save(res["uncorrected"], outdir, "SIM_checks_interference_uncorrected.csv", written)
    save(res["corrected"], outdir, "SIM_checks_interference_corrected.csv", written)
    sweep = []
    power = []
    for s in scenarios:
        sweep.append(K.noise_sweep(exp, s, scales, list(range(1, sweep_seeds + 1))))
        power.append(K.power_by_level(exp, s, list(range(1, sweep_seeds + 1))).assign(scenario=s))
    save(pd.concat(sweep), outdir, "SIM_checks_noise_sweep.csv", written)
    save(pd.concat(power), outdir, "SIM_checks_power_by_level.csv", written)
    return written


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "config_default.json"))
    ap.add_argument("--out", default="out_checks")
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--sweep-seeds", type=int, default=10)
    ap.add_argument("--scales", default="0.5,1,2,4")
    ap.add_argument("--scenarios", default=",".join(SWEEP_SCENARIOS))
    a = ap.parse_args()
    print(P.STAMP)
    try:
        exp = C.load(a.config)
    except C.ConfigError as e:
        for line in e.problems:
            print("problem: " + line)
        sys.exit(2)
    except (OSError, ValueError) as e:
        print("problem: " + str(e))
        sys.exit(2)
    blocked = exp.analysis_problems()
    if blocked:
        for line in blocked:
            print("analysis: " + line)
        sys.exit(2)
    scales = [float(x) for x in a.scales.split(",")]
    scen = [s for s in a.scenarios.split(",") if s]
    for name in run(exp, a.out, a.seeds, a.sweep_seeds, scales, scen):
        print(name)
