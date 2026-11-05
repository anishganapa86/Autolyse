import sys
import pandas as pd
from scipy.stats import binomtest, wilcoxon

sys.path.insert(0, "scripts")
from pair_test import PAIRS, SURROGATES, core_of


def table(path):
    df = pd.read_csv(path)
    if df.shape[1] == 1:
        df = pd.read_csv(path, sep=r"\s+")
    cols = {str(c).lower().strip(): c for c in df.columns}
    lig = next(cols[c] for c in ("ligand", "name", "molecule") if c in cols)
    ob = next(cols[c] for c in ("obs_best", "obs", "observed") if c in cols)
    nm = next(cols[c] for c in ("null_med", "nullmed", "null_median") if c in cols)
    out = df[[lig, ob, nm]].copy()
    out.columns = ["ligand", "obs", "null_med"]
    for c in ("obs", "null_med"):
        out[c] = pd.to_numeric(out[c], errors="coerce")
    out["core"] = out["ligand"].map(core_of)
    out = out.dropna(subset=["obs", "null_med", "core"])
    out = out[~out["core"].isin(SURROGATES)]
    return out[~out["ligand"].astype(str).str.startswith("ctrl_")]


def run(tag, path):
    t = table(path)
    g = t.groupby("core")[["obs", "null_med"]].median()
    print("=" * 74)
    print(tag)
    print("%-22s %8s %8s  %-22s %8s %8s" % ("n-acyl", "obs", "null", "deacyl", "obs", "null"))
    dobs, dnull, adj = [], [], []
    for a, b in PAIRS:
        if a not in g.index or b not in g.index:
            continue
        oa, na = g.loc[a, "obs"], g.loc[a, "null_med"]
        ob, nb = g.loc[b, "obs"], g.loc[b, "null_med"]
        print("%-22s %8.3f %8.3f  %-22s %8.3f %8.3f" % (a, oa, na, b, ob, nb))
        dobs.append(oa - ob)
        dnull.append(na - nb)
        adj.append((oa - na) - (ob - nb))
    s = pd.Series(dobs)
    n = pd.Series(dnull)
    j = pd.Series(adj)
    print()
    print("delta_obs   (n-acyl minus deacyl, negative favours n-acyl): median %+.3f A, %d of %d negative"
          % (s.median(), (s < 0).sum(), len(s)))
    print("delta_null  (positive = n-acyl null is easier):             median %+.3f A, %d of %d positive"
          % (n.median(), (n > 0).sum(), len(n)))
    print("delta_adj   (obs minus own null, differenced):              median %+.3f A, %d of %d negative"
          % (j.median(), (j < 0).sum(), len(j)))
    print()
    k = int((s < 0).sum())
    m = int((s != 0).sum())
    if m:
        print("sign test on delta_obs ALONE: %d/%d, p = %.5f" % (k, m, binomtest(k, m, 0.5, alternative="greater").pvalue))
    nz = [x for x in dobs if x != 0]
    if nz:
        print("Wilcoxon on delta_obs: p = %.5f" % wilcoxon(nz, alternative="less").pvalue)
    k2 = int((j < 0).sum())
    m2 = int((j != 0).sum())
    if m2:
        print("sign test on delta_adj:       %d/%d, p = %.5f" % (k2, m2, binomtest(k2, m2, 0.5, alternative="greater").pvalue))


run("r4prot  (3LAT, occluding)", "results/murnac_gate_null_r4prot.csv")
run("r4dgx   (9DGX, open)", "results/murnac_gate_null_r4dgx.csv")
