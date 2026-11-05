import sys
import pandas as pd
from rdkit import Chem
from scipy.stats import spearmanr, mannwhitneyu

sys.path.insert(0, "scripts")
from pair_test import PAIRS, SURROGATES, core_of, load

HEAVY = {}
for m in Chem.SDMolSupplier("results/designs_r4_protstates.sdf", removeHs=True):
    if m is None:
        continue
    HEAVY[m.GetProp("_Name")] = m.GetNumHeavyAtoms()


def table(path):
    df = pd.read_csv(path)
    if df.shape[1] == 1:
        df = pd.read_csv(path, sep=r"\s+")
    cols = {str(c).lower().strip(): c for c in df.columns}
    lig = next(cols[c] for c in ("ligand", "name", "molecule") if c in cols)
    nm = next(cols[c] for c in ("null_med", "nullmed", "null_median") if c in cols)
    out = df[[lig, nm]].copy()
    out.columns = ["ligand", "null_med"]
    out["null_med"] = pd.to_numeric(out["null_med"], errors="coerce")
    out["heavy"] = out["ligand"].map(HEAVY)
    out["core"] = out["ligand"].map(core_of)
    return out.dropna(subset=["null_med", "heavy", "core"])


def run(tag, path):
    t = table(path)
    t = t[~t["core"].isin(SURROGATES)]
    t = t[~t["ligand"].astype(str).str.startswith("ctrl_")]
    print("=" * 60)
    print("%s  n = %d" % (tag, len(t)))
    rho, p = spearmanr(t["heavy"], t["null_med"])
    print("heavy atoms vs null_med: rho = %.3f, p = %.4f" % (rho, p))
    d = []
    for a, b in PAIRS:
        ma = t[t["core"] == a]["null_med"].median()
        mb = t[t["core"] == b]["null_med"].median()
        ha = t[t["core"] == a]["heavy"].median()
        hb = t[t["core"] == b]["heavy"].median()
        if pd.isna(ma) or pd.isna(mb):
            continue
        d.append((a, ma, ha, b, mb, hb, ma - mb))
    print()
    print("%-22s %8s %5s  %-22s %8s %5s  %8s" % ("n-acyl", "null_med", "hvy", "deacyl", "null_med", "hvy", "delta"))
    for a, ma, ha, b, mb, hb, dd in d:
        print("%-22s %8.3f %5d  %-22s %8.3f %5d  %+8.3f" % (a, ma, ha, b, mb, hb, dd))
    deltas = [x[-1] for x in d]
    print()
    print("pairs where n-acyl has the LARGER (easier) null: %d of %d" % (sum(1 for x in deltas if x > 0), len(deltas)))
    print("median delta: %+.3f A" % pd.Series(deltas).median())
    u = mannwhitneyu(t[t["core"].isin([x[0] for x in d])]["null_med"],
                     t[t["core"].isin([x[3] for x in d])]["null_med"], alternative="two-sided")
    print("class null_med Mann-Whitney (two-sided): p = %.4f" % u.pvalue)


run("r4prot", "results/murnac_gate_null_r4prot.csv")
run("r4dgx", "results/murnac_gate_null_r4dgx.csv")
