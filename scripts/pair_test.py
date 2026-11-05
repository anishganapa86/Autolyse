import argparse
import sys
import pandas as pd
from scipy.stats import binomtest, wilcoxon, mannwhitneyu, spearmanr

PAIRS = [
    ("glcnac_o3", "glc_o3"),
    ("galnac_o3", "gal_o3"),
    ("murnac_lactyl", "murnac_lactyl_deN"),
    ("mannac_o3", "man_o3"),
    ("deoxy_murnac", "deoxy_murnac_deN"),
    ("thio_glcnac_o3", "thio_glc_o3"),
    ("glcnac_c6", "glc_c6"),
    ("glcnac_o3_c3epi", "glc_o3_c3epi"),
    ("glcnac_o4", "glc_o4"),
    ("xylnac_o3", "xyl_o3"),
]

NACYL = [
    "glcnac_o3", "galnac_o3", "murnac_lactyl", "mannac_o3", "deoxy_murnac",
    "thio_glcnac_o3", "glcnac_c6", "glcnac_o3_c3epi", "glcnac_o4", "xylnac_o3",
    "glcnformyl_o3", "glcnpropanoyl_o3", "glcnbutanoyl_o3",
]

DEACYL = [
    "glc_o3", "gal_o3", "murnac_lactyl_deN", "man_o3", "deoxy_murnac_deN",
    "thio_glc_o3", "glc_c6", "glc_o3_c3epi", "glc_o4", "xyl_o3",
]

SURROGATES = {"thp_diol", "chx_triol"}

ACYL_SERIES = ["glcnformyl_o3", "glcnac_o3", "glcnpropanoyl_o3", "glcnbutanoyl_o3"]

ZBG = ("_hydroxamate", "_thiol")


def load(path):
    df = pd.read_csv(path)
    if df.shape[1] == 1:
        df = pd.read_csv(path, sep=r"\s+")
    cols = {str(c).lower().strip(): c for c in df.columns}
    lig = next((cols[c] for c in ("ligand", "name", "molecule") if c in cols), None)
    pcol = next((cols[c] for c in ("p", "p_null", "pval", "p_value") if c in cols), None)
    if lig is None or pcol is None:
        sys.exit("%s: no ligand/p columns among %s" % (path, list(df.columns)))
    out = df[[lig, pcol]].copy()
    out.columns = ["ligand", "p"]
    out["p"] = pd.to_numeric(out["p"], errors="coerce")
    return out.dropna()


def core_of(name):
    stem = str(name).split("__")[0]
    for z in ZBG:
        if stem.endswith(z):
            return stem[: -len(z)]
    return None


def core_medians(df):
    acc = {}
    for name, p in zip(df["ligand"], df["p"]):
        if str(name).startswith("ctrl_"):
            continue
        c = core_of(name)
        if c is None or c in SURROGATES:
            continue
        acc.setdefault(c, []).append(p)
    return {k: float(pd.Series(v).median()) for k, v in acc.items()}, {k: len(v) for k, v in acc.items()}


def report(tag, path):
    df = load(path)
    med, nvar = core_medians(df)
    print("=" * 68)
    print("%s   %s" % (tag, path))
    print("cores resolved: %d" % len(med))
    missing = [c for c in NACYL + DEACYL if c not in med]
    if missing:
        print("MISSING CORES: %s" % ", ".join(missing))

    print()
    print("matched pairs (per-core median null p)")
    print("%-22s %8s   %-22s %8s   %s" % ("n-acyl", "p", "deacyl", "p", "sign"))
    diffs = []
    wins = 0
    used = 0
    for a, b in PAIRS:
        if a not in med or b not in med:
            print("%-22s %8s   %-22s %8s   SKIP" % (a, "-", b, "-"))
            continue
        da, db = med[a], med[b]
        mark = "+" if da < db else ("-" if da > db else "tie")
        if da != db:
            used += 1
            wins += 1 if da < db else 0
        diffs.append(da - db)
        print("%-22s %8.4f   %-22s %8.4f   %s" % (a, da, b, db, mark))

    print()
    if used == 0:
        print("PRIMARY sign test: no untied pairs")
        sign_p = float("nan")
    else:
        sign_p = binomtest(wins, used, 0.5, alternative="greater").pvalue
        print("PRIMARY sign test (one-sided): %d/%d pairs favour n-acyl, p = %.5f" % (wins, used, sign_p))
        print("  floor for n=%d is %.5f" % (used, 0.5 ** used))

    nz = [d for d in diffs if d != 0]
    if len(nz) >= 1:
        w = wilcoxon(nz, alternative="less", zero_method="wilcox")
        print("Wilcoxon signed-rank (one-sided): W = %.1f, p = %.5f" % (w.statistic, w.pvalue))

    na = [med[c] for c in NACYL if c in med]
    de = [med[c] for c in DEACYL if c in med]
    if na and de:
        u = mannwhitneyu(na, de, alternative="less")
        print()
        print("SECONDARY class Mann-Whitney (one-sided), %d n-acyl vs %d deacyl: U = %.1f, p = %.6f"
              % (len(na), len(de), u.statistic, u.pvalue))
        print("  n-acyl median of medians %.4f, deacyl %.4f" % (pd.Series(na).median(), pd.Series(de).median()))

    series = [(c, med[c]) for c in ACYL_SERIES if c in med]
    if len(series) >= 3:
        print()
        print("acyl-length series (formyl, acetyl, propanoyl, butanoyl)")
        for c, v in series:
            print("  %-22s %8.4f  (%d variants)" % (c, v, nvar[c]))
        rho, rp = spearmanr(range(len(series)), [v for _, v in series])
        print("  Spearman rho = %.3f, p = %.4f" % (rho, rp))

    return sign_p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prot", default="results/murnac_gate_null_r4prot.csv")
    ap.add_argument("--dgx", default="results/murnac_gate_null_r4dgx.csv")
    a = ap.parse_args()
    p1 = report("r4prot  (3LAT, Ala63 occluding)", a.prot)
    p2 = report("r4dgx   (9DGX, open)", a.dgx)
    print("=" * 68)
    print("PRE-REGISTERED VERDICT")
    print("  r4prot sign test p = %.5f" % p1)
    print("  r4dgx  sign test p = %.5f" % p2)
    ok = (p1 <= 0.05) and (p2 <= 0.05)
    print("  criterion: sign test p <= 0.05 in BOTH receptors")
    print("  RESULT: %s" % ("PASS" if ok else "FAIL - the design arm reports a null"))


if __name__ == "__main__":
    main()
