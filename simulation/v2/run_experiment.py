import argparse
import hashlib
import json
import os
import shutil
import sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import params as P
import exp_config as C
import exp_model as M

OVERRIDE_COLUMNS = ["scope", "name", "default_value", "config_value", "tag", "lo", "hi", "outside_interval"]
KIND_COLUMNS = ["outer_pbs", "compound", "interference", "spare_pbs", "cells", "dmso", "medium", "pos", "pbs_inner"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def stamp_cols(df):
    df = df.copy()
    df["data_origin"] = M.DATA_ORIGIN
    df["stamp"] = P.STAMP
    return df


def design_summary(exp):
    rows = []
    for lay in exp.layouts:
        for pt in exp.ptypes:
            A = exp.plate_arrays(lay, pt)
            row = dict(layout=lay, plate_type=pt, compounds="+".join(exp.layout_slots[lay]), wells=exp.n_wells)
            for k in KIND_COLUMNS:
                row[k] = int(A["mask"][k].sum())
            row["receives_cells"] = int(A["receives_cells"].sum())
            row["dye_added"] = int(A["dye"].sum())
            rows.append(row)
    return pd.DataFrame(rows)


def write_all(exp, outdir, seed=None, scenarios=None, overrides=None):
    seed = exp.seed if seed is None else int(seed)
    scenarios = exp.scenarios if scenarios is None else tuple(scenarios)
    os.makedirs(outdir, exist_ok=True)
    man = []

    def log(path, scenario, rows):
        man.append(dict(file=os.path.basename(path), scenario=scenario, seed=seed, rows=rows, sha256=sha256(path)))

    for s in scenarios:
        sim = M.simulate_scenario(exp, s, seed, overrides)
        frames = M.to_frames(exp, sim)
        for kind in ("reads", "platemap", "truth"):
            path = os.path.join(outdir, "SIM_%s_seed%d_%s.csv" % (s, seed, kind))
            frames[kind].to_csv(path, index=False)
            log(path, s, len(frames[kind]))
    for name, reason in M.NOT_RUN.items():
        path = os.path.join(outdir, "SIM_%s_seed%d_NOT_RUN.txt" % (name, seed))
        with open(path, "w") as f:
            f.write(P.STAMP + "\n" + name + " " + reason + "\n")
        log(path, name, 0)
    tab = stamp_cols(pd.DataFrame(exp.parameter_rows()))
    ppath = os.path.join(outdir, "SIM_parameter_table.csv")
    tab.to_csv(ppath, index=False)
    log(ppath, "all", len(tab))
    cpath = os.path.join(outdir, "SIM_config_used.json")
    if exp.source and os.path.isfile(exp.source):
        shutil.copyfile(exp.source, cpath)
    else:
        with open(cpath, "w") as f:
            json.dump(exp.cfg, f, indent=2)
    log(cpath, "all", 0)
    odf = stamp_cols(pd.DataFrame(exp.overrides_rows(), columns=OVERRIDE_COLUMNS))
    opath = os.path.join(outdir, "SIM_overrides.csv")
    odf.to_csv(opath, index=False)
    log(opath, "all", len(odf))
    ddf = stamp_cols(design_summary(exp))
    dpath = os.path.join(outdir, "SIM_design_summary.csv")
    ddf.to_csv(dpath, index=False)
    log(dpath, "all", len(ddf))
    mdf = pd.DataFrame(man)
    mdf["data_origin"] = M.DATA_ORIGIN
    mdf["validation_status"] = M.VALIDATION_STATUS
    mdf["stamp"] = P.STAMP
    mdf.to_csv(os.path.join(outdir, "SIM_MANIFEST.csv"), index=False)
    return mdf


def check(path):
    try:
        exp = C.load(path)
    except C.ConfigError as e:
        for line in e.problems:
            print("problem: " + line)
        return None, 2
    except (OSError, ValueError) as e:
        print("problem: " + str(e))
        return None, 2
    for k, v in exp.summary().items():
        print("%s: %s" % (k, v))
    for line in exp.notes:
        print("note: " + line)
    for line in exp.analysis_problems():
        print("analysis: " + line)
    return exp, 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "config_default.json"))
    ap.add_argument("--out", default="out_v2")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--scenarios", default=None)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    print(P.STAMP)
    exp, code = check(a.config)
    if exp is None:
        sys.exit(code)
    if not a.check:
        scen = a.scenarios.split(",") if a.scenarios else None
        print(write_all(exp, a.out, a.seed, scen).to_string(index=False))
