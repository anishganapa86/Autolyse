import argparse
import hashlib
import os
import sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import params as P
import layout as L
import model as M


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_all(outdir, seed=20261230, scenarios=M.EFFECTS, overrides=None):
    os.makedirs(outdir, exist_ok=True)
    man = []
    for s in scenarios:
        sim = M.simulate_scenario(s, seed, overrides)
        frames = M.to_frames(sim)
        for kind in ("reads", "platemap", "truth"):
            path = os.path.join(outdir, "SIM_%s_seed%d_%s.csv" % (s, seed, kind))
            frames[kind].to_csv(path, index=False)
            man.append(dict(file=os.path.basename(path), scenario=s, seed=seed, rows=len(frames[kind]), sha256=sha256(path)))
    for name, reason in M.NOT_RUN.items():
        path = os.path.join(outdir, "SIM_%s_seed%d_NOT_RUN.txt" % (name, seed))
        with open(path, "w") as f:
            f.write(P.STAMP + "\n" + name + " " + reason + "\n")
        man.append(dict(file=os.path.basename(path), scenario=name, seed=seed, rows=0, sha256=sha256(path)))
    tab = pd.DataFrame(P.table())
    tab["data_origin"] = M.DATA_ORIGIN
    tab["stamp"] = P.STAMP
    ppath = os.path.join(outdir, "SIM_parameter_table.csv")
    tab.to_csv(ppath, index=False)
    man.append(dict(file=os.path.basename(ppath), scenario="all", seed=seed, rows=len(tab), sha256=sha256(ppath)))
    mdf = pd.DataFrame(man)
    mdf["data_origin"] = M.DATA_ORIGIN
    mdf["validation_status"] = M.VALIDATION_STATUS
    mdf["stamp"] = P.STAMP
    mdf.to_csv(os.path.join(outdir, "SIM_MANIFEST.csv"), index=False)
    return mdf


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261230)
    ap.add_argument("--out", default="out")
    a = ap.parse_args()
    print(P.STAMP)
    print(write_all(a.out, a.seed).to_string(index=False))
