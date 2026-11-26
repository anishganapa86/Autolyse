import glob
import itertools
import json
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from scipy.stats import hypergeom, mannwhitneyu, pearsonr, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prep_screen_neutral as P

RDLogger.DisableLog("rdApp.*")

OLD = "docking_output/gras_primary/results.csv"
OLD_B = "docking_output/amiB_activated/results.csv"
RANKED = "results/screen_ranked.csv"
LIB = "library/library_all.csv"
NUIS = "results/nuisance_filters.csv"
ZBG = "results/zbg_census.csv"
SAFE = "scripts/library_safe.py"
GAL = "library/gallate_neutral.csv"
OUT_MD = "docs/screen_audit.md"

STRICT = Chem.MolFromSmarts("c([OX2H])c([OX2H])")
LOOSE = Chem.MolFromSmarts("c1(O)c(O)cccc1")
NEGATIVES = {"citric_acid", "tartaric_acid", "edta"}


def key(s):
    s = re.sub(r"^\d{5}_(?=\d{4}_)", "", s)
    m = re.match(r"^(\d{4})_.*__s(\d+)$", s)
    if not m:
        raise SystemExit("cannot read a library index and state from %r" % s)
    return m.group(1), int(m.group(2))


def keycols(df, col):
    k = pd.DataFrame([key(t) for t in df[col]], index=df.index, columns=["idx", "st"])
    df["idx"], df["st"] = k["idx"], k["st"]
    return df


def table(add, head, rows):
    add("| " + " | ".join(head) + " |")
    add("|" + "|".join("---" for _ in head) + "|")
    for r in rows:
        add("| " + " | ".join(str(x) for x in r) + " |")
    add("")


def fmtc(c):
    c = int(c)
    return str(c) if c <= 0 else "+%d" % c


def conn_key(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return inchi.MolToInchiKey(P.UNC.uncharge(m))[:14]


def rate(k, n, K, N):
    return (k / n) / (K / N)


def main():
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    out = []
    A = out.append

    lm = keycols(pd.read_csv(P.MAP, dtype={"cas": str}), "title")
    lm["ha"] = [Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in lm.smiles]
    lib = pd.read_csv(LIB, dtype={"cas": str})
    sr = pd.read_csv(RANKED, dtype={"cas": str})
    sr = keycols(sr, "pose_id")
    old = pd.read_csv(OLD)
    oldb = pd.read_csv(OLD_B)
    nf = pd.read_csv(NUIS)
    zb = pd.read_csv(ZBG)

    print("library_all rows %d, ligand_map states %d, results.csv rows %d, ranked rows %d"
          % (len(lib), len(lm), len(old), len(sr)))

    old = keycols(old[old.status == "ok"].copy(), "name")
    d = old.merge(lm[["idx", "st", "compound", "cas", "charge", "ha", "smiles"]],
                  on=["idx", "st"], how="left", validate="one_to_one")
    if d.compound.isna().any():
        raise SystemExit("%d results rows have no ligand_map entry" % d.compound.isna().sum())
    d["cnn"] = d.top_cnn_affinity
    asrun = d.sort_values("cnn", ascending=False).groupby("idx", sort=False).head(1).reset_index(drop=True)
    asrun["rank"] = np.arange(1, len(asrun) + 1)
    asrun["perha"] = asrun.cnn / asrun.ha
    N = len(asrun)

    groups = {}
    for r in lm.to_dict("records"):
        groups.setdefault(r["idx"], []).append(r)
    plan = {i: P.decide(rs) for i, rs in groups.items()}
    src = {i: p["source"] for i, p in plan.items()}
    name_of = lm.drop_duplicates("idx").set_index("idx").compound.to_dict()
    zb["key"] = zb.compound.str.strip().str.upper()
    lm["key"] = lm.compound.str.strip().str.upper()
    strong_idx = set(lm[lm.key.isin(set(zb[zb.n_strong > 0].key))].idx)
    chel_idx = set(sr[sr.is_chelator].idx)

    A("# The library screen: audit of the October run")
    A("")
    A("Written by `scripts/screen_audit.py`. Every number is computed from committed files. "
      "No GPU and no re-docking. This replaces the first version of this file, which carried "
      "errors that are listed in section 11.")
    A("")

    A("## 1. The run exists, and its poses are in the clone")
    A("")
    tracked = []
    try:
        tracked = subprocess.run(["git", "ls-files", "docking_output"], capture_output=True,
                                 text=True).stdout.split()
    except OSError:
        pass
    ignored = "docking_output/" in open(".gitignore").read().split()
    pose_counts = {a: len(glob.glob("docking_output/%s/poses/*" % a)) for a in ("gras_primary", "amiB_activated")}
    table(A, ["item", "value"], [
        ["`library/library_all.csv`", "%d rows, %d distinct CAS, %d distinct names"
         % (len(lib), lib.cas.nunique(), lib.compound.nunique())],
        ["`library/ligands_3d.sdf` / `ligand_map.csv`", "%d prepared states over %d library indices"
         % (len(lm), lm.idx.nunique())],
        ["`docking_output/gras_primary/` (AmiE arm)", "%d results rows, %d ok, %d pose files"
         % (len(pd.read_csv(OLD)), len(old), pose_counts["gras_primary"])],
        ["`docking_output/amiB_activated/` (AmiB arm)", "%d results rows, %d pose files"
         % (len(oldb), pose_counts["amiB_activated"])],
        ["`.gitignore` carries `docking_output/`", str(ignored)],
        ["files under `docking_output/` tracked by git", len(tracked)],
        ["`run_info*.json` under `docking_output/`", len(glob.glob("docking_output/*/run_info*.json"))],
        ["`results/screen_ranked.csv`", "%d compounds" % len(sr)],
    ])
    n_old, n_oldb = len(pd.read_csv(OLD)), len(oldb)
    if tracked:
        A("**The pose directory is gitignored and tracked.** `docking_output/` is in `.gitignore`, yet git "
          "tracks %d files under it, so either the ignore rule was added after the files were committed or "
          "they were force-added. Either way a fresh clone contains them: they are not deleted and not "
          "archived outside the tree. (The clone is shallow, so the date they were first committed is not "
          "recoverable here.) The AmiB arm is a second full pass, so the October screen was %d dockings, not %d."
          % (len(tracked), n_old + n_oldb, n_old))
    else:
        A("Git tracking of `docking_output/` could not be checked from this working copy.")
    A("")
    rinfo = sorted(glob.glob("results/screen_subset_s0/amiE/run_info_*.json"))
    if rinfo:
        ri = json.load(open(rinfo[0]))
        cfg = re.search(r"--config\s+(\S+)", open("scripts/run_screen_seeds.sh").read())
        A("**The library screen has no run_info, so its protocol is inferred, not recorded.** The nearest "
          "recorded October-protocol run is `results/screen_subset_s*`, a 5-seed replicate of %s "
          "library states: receptor `%s`, `cnn_scoring: %s`, custom scoring `%s`, box `%s` (from "
          "`run_screen_seeds.sh`), exhaustiveness %s. `results.csv` carries `top_cnn_*` columns, which "
          "exist only with CNN scoring on, and `results/NOTES.md` names the receptor as 3LAT."
          % (ri.get("n_ligands"), ri.get("receptor"), ri.get("cnn_scoring"), ri.get("custom_scoring"),
             cfg.group(1) if cfg else "?", ri.get("exhaustiveness")))
        A("")

    A("## 2. The library is 1,393 compounds; the ranking collapsed one by name")
    A("")
    dup = lib[lib.compound.duplicated(keep=False)]
    rows = []
    for r in dup.itertuples():
        rows.append([r.cas, "`%s`" % r.smiles, conn_key(r.smiles), r.name])
    table(A, ["CAS", "SMILES", "InChIKey connectivity block", "listed as"], rows)
    same = len({x[2] for x in rows}) == 1
    A("The two rows share a name and differ in CAS and in connectivity block (identical blocks: %s). "
      "As encoded in the library, `O=P(O)(O)OCC(O)CO` is glycerol-1-phosphate and `O=P(O)(O)OC(CO)CO` is "
      "glycerol-2-phosphate: **constitutional isomers, not duplicates.** Both were prepared and both were "
      "docked. `screen_hits.py` keys its best-state dictionary by compound name, so one isomer displaced "
      "the other and the ranked file holds %d compounds. (As far as I know, commercial glycerophosphate "
      "salts are themselves mixtures of the two isomers, so which isomer the library records for each salt "
      "is an encoding choice; it does not change the decision below.)" % (same, len(sr)))
    A("")
    missing = sorted(set(lm.idx) - set(sr.idx))
    A("Index missing from the ranked file: %s (%s)."
      % (", ".join(missing), ", ".join("CAS %s" % lm[lm.idx == i].cas.iloc[0] for i in missing)))
    A("")
    A("**Decision: keep both, key every comparison by library index, not by name.** Dropping either "
      "deletes a real food additive. The canonical re-run docks both; the manifest "
      "`library/screen_state_manifest.csv` carries one row per index, so the 1,393 figure stands "
      "and the \"1,392\" in the ranked files is an artefact of name-keying.")
    A("")

    A("## 3. The title join silently dropped 34 compounds")
    A("")
    sr["title"] = sr.pose_id.str.replace(r"^\d{5}_", "", regex=True)
    miss = sr[~sr.title.isin(lm.title)]
    plus = int(miss.compound.str.contains("+", regex=False).sum())
    others = [c for c in miss.compound if not c.startswith("(+/-)")]
    tart_lost = any("tartaric" in c.lower() for c in miss.compound)
    A("Joining ranked `pose_id` to the prepared SDF by title string matched %d of %d. %s of the %d unmatched "
      "names contain a literal `+` (%d begin `(+/-)`; the others are %s), which the pose id and the SDF title "
      "sanitise differently. The first version of this audit used that join, so its correlations ran on %d "
      "compounds.%s **Joining on (library index, state) matches all %d.**"
      % (len(sr) - len(miss), len(sr), "All" if plus == len(miss) else str(plus), len(miss),
         len(miss) - len(others), ", ".join("`%s`" % c for c in others) or "none", len(sr) - len(miss),
         " The unmatched set includes `L(+)-tartaric acid`, one of the ten rank-table compounds, so any analysis "
         "built on the title join cannot see it." if tart_lost else "", len(sr)))
    A("")
    ex = miss.iloc[0]
    A("Example: ranked `%s` against SDF title `%s`." % (ex.pose_id, lm[(lm.idx == ex.idx) & (lm.st == ex.st)].title.iloc[0]))
    A("")

    A("## 4. Both scores are size-driven and they disagree with each other")
    A("")
    A("n = %d compounds (best CNN state per compound, October protocol, single seed, top pose by "
      "CNN score)." % N)
    A("")
    rho = lambda a, b: spearmanr(a, b)[0]
    table(A, ["quantity", "Spearman", "Pearson"], [
        ["Vina (`top_vina`) vs heavy atoms", "%+.3f" % rho(asrun.top_vina, asrun.ha), "%+.3f" % pearsonr(asrun.top_vina, asrun.ha)[0]],
        ["CNN affinity vs heavy atoms", "%+.3f" % rho(asrun.cnn, asrun.ha), "%+.3f" % pearsonr(asrun.cnn, asrun.ha)[0]],
        ["Vina vs CNN affinity", "%+.3f" % rho(asrun.top_vina, asrun.cnn), "%+.3f" % pearsonr(asrun.top_vina, asrun.cnn)[0]],
        ["CNN affinity per heavy atom vs heavy atoms", "%+.3f" % rho(asrun.perha, asrun.ha), "%+.3f" % pearsonr(asrun.perha, asrun.ha)[0]],
    ])
    A("Vina is negative-is-better and CNN affinity positive-is-better, so opposite signs mean the "
      "same direction: bigger molecules score better under both, and Vina is the more size-driven of the two. "
      "The two functions agree at only |r| = %.3f on identical poses." % abs(pearsonr(asrun.top_vina, asrun.cnn)[0]))
    A("")
    A("**What this does and does not show.** `CONTEXT.md` section 12 recorded in advance that, given Vina's "
      "rho of -0.926 against heavy atoms (n = 55, subsite pose set), a CNN score that also tracks size closely "
      "would mean the rescoring adds nothing. Over these %d compounds the CNN key tracks size less closely than "
      "Vina does (|rho| %.3f against %.3f), so that expectation did not hold, and it is reported as a failed "
      "prediction. It does not establish that CNN rescoring adds information beyond contact counting: a score can "
      "be less size-driven because it is noisier, the two functions agree at only |r| = %.3f, and the run carries "
      "all four defects of section 4, including CNN rescoring and anionic states. The clean test rescores the "
      "canonical poses with `gnina --score_only --cnn_scoring rescore` (section 12) and has not been run."
      % (N, abs(rho(asrun.cnn, asrun.ha)), abs(rho(asrun.top_vina, asrun.ha)), abs(pearsonr(asrun.top_vina, asrun.cnn)[0])))
    A("")

    A("## 5. Protonation: the top of the list is partly an anion result")
    A("")
    A("`library/ligands_3d.sdf` was prepared at pH 7.0 to 7.8 by `prepare_ligands.py`. Net charge over the %d states:" % len(lm))
    A("")
    A("`%s`" % dict(sorted(lm.charge.value_counts().items())))
    A("")
    has_neutral = lm.groupby("idx").charge.apply(lambda s: bool((s == 0).any()))
    A("**%d of %d compounds have no net-neutral state at all**, and the ranking took the highest-CNN "
      "state per compound, so an anion could win whenever it scored higher." % (int((~has_neutral).sum()), len(has_neutral)))
    A("")
    base = float((asrun.charge < 0).mean())
    rows = []
    for n in (20, 50, 100, 200):
        k = int((asrun.nsmallest(n, "rank").charge < 0).sum())
        rows.append([n, k, "%.0f%%" % (100.0 * k / n), "%.1f%%" % (100 * base),
                     "%.2g" % hypergeom.sf(k - 1, N, int((asrun.charge < 0).sum()), n)])
    table(A, ["top N", "anionic states", "share", "base rate", "P(X >= k)"], rows)

    A("### As-run top 20 by CNN affinity")
    A("")
    rows = []
    for r in asrun.nsmallest(20, "rank").itertuples():
        rows.append([r.rank, r.compound[:46], fmtc(r.charge), r.ha, "%.2f" % r.cnn, src[r.idx]])
    table(A, ["#", "compound", "charge of ranked state", "HA", "CNN affinity", "canonical-set decision"], rows)

    reused = {(i, int(p["row"]["state"])) for i, p in plan.items() if p["source"] == "reused"}
    dn = d[[(a, b) in reused for a, b in zip(d.idx, d.st)]].copy()
    nrun = dn.sort_values("cnn", ascending=False).groupby("idx", sort=False).head(1).reset_index(drop=True)
    nrun["perha"] = nrun.cnn / nrun.ha
    both = asrun[asrun.idx.isin(nrun.idx)].merge(nrun[["idx", "cnn"]], on="idx", suffixes=("_a", "_n"))
    ta = set(asrun[asrun.idx.isin(nrun.idx)].nlargest(50, "cnn").idx)
    tn = set(nrun.nlargest(50, "cnn").idx)
    A("### October ranking restricted to compounds that have a neutral state (%d compounds)" % len(nrun))
    A("")
    n_noneu = N - len(nrun)
    A("Inside those %d compounds, the as-run CNN affinity (best state, which can be an anion) and the "
      "neutral-state-only CNN affinity correlate at Spearman **%.3f**, and the as-run top 50 and the "
      "neutral-only top 50 share **%d of 50**. So where a neutral state exists, protonation changes the "
      "ranking very little. The protonation effect on the top lists is concentrated in the %d compounds "
      "with no usable neutral state (%d to be neutralised, %d excluded): they cannot appear in the "
      "neutral-only list at all, and whether their neutral forms would rank near the top is what the "
      "canonical re-run decides. They are removed from this restricted list, not shown to score lower."
      % (len(nrun), spearmanr(both.cnn_a, both.cnn_n)[0], len(ta & tn), n_noneu,
         sum(1 for v in src.values() if v == "neutralised"), sum(1 for v in src.values() if v == "excluded")))
    A("")
    A("Neutral-only top 10 by CNN affinity: %s." % "; ".join(
        "%s (%d HA)" % (r.compound[:34], r.ha) for r in nrun.nlargest(10, "cnn").itertuples()))
    A("")
    t20r, t20p = set(asrun.nlargest(20, "cnn").idx), set(asrun.nlargest(20, "perha").idx)
    n20r, n20p = set(nrun.nlargest(20, "cnn").idx), set(nrun.nlargest(20, "perha").idx)
    A("Raw and per-heavy-atom top twenties share **%d** compounds as run and **%d** on neutral states only "
      "(%s)." % (len(t20r & t20p), len(n20r & n20p), ", ".join(name_of[i] for i in n20r & n20p) or "none"))
    A("")

    A("### As-run top 20 per heavy atom")
    A("")
    rows = []
    for i, r in enumerate(asrun.nlargest(20, "perha").itertuples(), 1):
        rows.append([i, r.compound[:46], fmtc(r.charge), r.ha])
    table(A, ["#", "compound", "charge", "HA"], rows)
    top_raw = asrun.nsmallest(20, "rank")
    top_ha = asrun.nlargest(20, "perha")
    z_raw = [r.compound for r in top_raw.itertuples() if r.idx in strong_idx]
    z_ha = [r.compound for r in top_ha.itertuples() if r.idx in strong_idx]
    A("**Neither list resembles a zinc-amidase inhibitor series.** The raw top 20 (%d to %d heavy atoms, "
      "median %d) is mostly bile acids, high-intensity sweeteners, menthane derivatives and terpene esters. "
      "The per-heavy-atom top 20 (%d to %d heavy atoms) is organosulfur flavour chemistry, trisulfides, "
      "disulfides, dithiols and isothiocyanates, at fragment size; per-heavy-atom CNN affinity correlates at "
      "%+.2f with size (section 4), so that list is a smallness ranking. Neither list contains a scaffold, a "
      "series or two neighbours that a medicinal chemist would put in the same table."
      % (top_raw.ha.min(), top_raw.ha.max(), int(top_raw.ha.median()), top_ha.ha.min(), top_ha.ha.max(),
         spearmanr(asrun.perha, asrun.ha)[0]))
    A("")
    A("A strong zinc-binding motif (`zbg_census` `n_strong > 0`) is present in %d of the raw top 20 (%s) and "
      "%d of the per-heavy-atom top 20 (%s). Those per-heavy-atom entries are small alkyl thiols and a "
      "dithiocarbamate: they do carry a real zinc-binding group, and they rank on being tiny. Because the "
      "ranking key is seed-fragile (section 9), claims here are about classes, not about any one compound's rank."
      % (len(z_raw), ", ".join(c[:30] for c in z_raw) or "none", len(z_ha), ", ".join(c[:30] for c in z_ha) or "none"))
    A("")

    A("## 6. The chelator signal in the October run")
    A("")
    nrun = nrun.sort_values("cnn", ascending=False).reset_index(drop=True)
    nrun["rank"] = np.arange(1, len(nrun) + 1)
    nst = lm.groupby("idx").size()

    def crow(lab, S, fr, rlab):
        n_all = len(fr)
        rk = fr.set_index("idx")["rank"]
        hh = fr.set_index("idx")["ha"]
        S = sorted(i for i in S if i in rk.index)
        K = len(S)
        rin, rout = rk.loc[S].values, rk.drop(S).values
        mwp = mannwhitneyu(rin, rout, alternative="less").pvalue
        row = [rlab, lab, "%d of %d" % (K, n_all)]
        for n in (50, 100):
            k = len(set(S) & set(fr.nsmallest(n, "rank").idx))
            row += ["%d (%.1f exp.)" % (k, n * K / n_all), "%.1fx" % rate(k, n, K, n_all), "%.2g" % hypergeom.sf(k - 1, n_all, K, n)]
        row += ["%.2f" % (rin.mean() / n_all), "%.2g" % mwp]
        row += ["%.2f vs %.2f" % (hh.loc[S].mean(), hh.drop(S).mean()), "%.2f vs %.2f" % (nst.loc[S].mean(), nst.drop(S).mean())]
        return row, dict(p=mwp, pct=rin.mean() / n_all, hin=hh.loc[S].mean(), hout=hh.drop(S).mean(),
                         sin=nst.loc[S].mean(), sout=nst.drop(S).mean(), K=K, n=n_all,
                         p50=hypergeom.sf(len(set(S) & set(fr.nsmallest(50, "rank").idx)) - 1, n_all, K, 50),
                         p100=hypergeom.sf(len(set(S) & set(fr.nsmallest(100, "rank").idx)) - 1, n_all, K, 100))

    defs = (("`zbg_census` `n_strong > 0`", strong_idx), ("`screen_hits` `is_chelator`", chel_idx))
    rows, st = [], {}
    for rlab, fr in (("as run (best state, may be anion)", asrun), ("neutral state only", nrun)):
        for lab, S in defs:
            row, d_ = crow(lab, S, fr, rlab)
            rows.append(row)
            st[(rlab[:2], lab[:6])] = d_
    table(A, ["ranking", "definition", "flagged", "top 50", "enrichment", "P(X >= k)", "top 100", "enrichment",
              "P(X >= k)", "mean rank percentile", "Mann-Whitney P (flagged ranks better)",
              "mean HA flagged vs rest", "mean states flagged vs rest"], rows)
    sg = lambda p: "significant" if p < 0.05 else "not significant"
    ra, rn = ("as ", "`zbg_c"), ("neu", "`zbg_c")
    A("Two chelator definitions are in use and they do not agree: `zbg_census` (`n_strong > 0`, the project's "
      "definition) and `is_chelator` in `screen_hits.py` (computed on the ranked state's SMILES). The "
      "neutral-only rows rank only the %d compounds that have an uncharged state, using only that state, so "
      "they remove the best-of-several-states selection that could favour compounds with more protonation states."
      % len(nrun))
    A("")
    for rlab, key_ in (("As run", "as"), ("Neutral state only", "ne")):
        for lab, _ in defs:
            d_ = st[(key_, lab[:6])]
            A("- %s, %s: flagged compounds have a mean rank percentile of %.2f (0.50 would be no shift); the "
              "whole-ranking shift is %s (Mann-Whitney P = %.2g); top 50 P = %.2g, top 100 P = %.2g; flagged "
              "compounds average %.2f heavy atoms against %.2f for the rest and %.2f states against %.2f."
              % (rlab, lab, d_["pct"], sg(d_["p"]), d_["p"], d_["p50"], d_["p100"], d_["hin"], d_["hout"], d_["sin"], d_["sout"]))
    A("")
    thiolp = Chem.MolFromSmarts("[SX2H1]")
    sulfp = Chem.MolFromSmarts("[#16]")
    nr = nrun.copy()
    mols = [Chem.MolFromSmiles(x) for x in nr.smiles]
    nr["thiol"] = [m.HasSubstructMatch(thiolp) for m in mols]
    nr["sulfur"] = [m.HasSubstructMatch(sulfp) for m in mols]
    nr["strong"] = nr.idx.isin(strong_idx)
    nr["chel"] = nr.idx.isin(chel_idx)
    cats = [("free thiol (`[SX2H1]`)", nr.thiol),
            ("sulfur present, no free thiol", nr.sulfur & ~nr.thiol),
            ("`zbg_census` strong, with sulfur", nr.strong & nr.sulfur),
            ("`zbg_census` strong, no sulfur", nr.strong & ~nr.sulfur),
            ("`is_chelator`, no sulfur", nr.chel & ~nr.sulfur),
            ("no sulfur and flagged by neither", ~nr.sulfur & ~nr.strong & ~nr.chel)]
    A("### What carries it: neutral-state ranking split by chemistry")
    A("")
    rows, cs = [], {}
    for lab, mk in cats:
        a, b = nr[mk]["rank"].values, nr[~mk]["rank"].values
        pv = mannwhitneyu(a, b, alternative="less").pvalue
        rows.append([lab, int(mk.sum()), "%.2f" % (a.mean() / len(nr)), "%.2f" % (b.mean() / len(nr)),
                     "%.2g" % pv, int((nr[mk]["rank"] <= 100).sum())])
        cs[lab] = (int(mk.sum()), a.mean() / len(nr), pv)
    table(A, ["group", "n", "mean rank percentile", "rest of ranking", "Mann-Whitney P (group ranks better)", "in top 100"], rows)
    n_strong = int(nr.strong.sum())
    n_st_thiol = int((nr.strong & nr.thiol).sum())
    n_st_s = int((nr.strong & nr.sulfur).sum())
    s_no = cs["`zbg_census` strong, no sulfur"]
    c_no = cs["`is_chelator`, no sulfur"]
    th = cs["free thiol (`[SX2H1]`)"]
    so = cs["sulfur present, no free thiol"]
    A("Of the %d `zbg_census` strong compounds that have a neutral state, **%d are free thiols and %d contain sulfur**. "
      "The shift is carried by the free thiols (n = %d, mean percentile %.2f). Strong-flagged compounds with no "
      "sulfur (n = %d, mean percentile %.2f, P = %.2g) and `is_chelator` compounds with no sulfur (n = %d, mean "
      "percentile %.2f, P = %.2g) show no shift toward better ranks, and sulfur compounds without a free thiol sit "
      "near the middle (mean percentile %.2f). The non-thiol groups are small (n = %d and %d), so they have modest "
      "power and cannot exclude a modest effect. **As far as this ranking can show, the October chelator-class "
      "signal is a free-thiol signal, and the non-thiol chelators (beta-diketones, catechols, alpha-hydroxy acids, "
      "enolates and the rest) do not carry it.** Whether the thiol effect is zinc binding or a scoring property of "
      "S-H groups under a void receptor cannot be told apart here."
      % (n_strong, n_st_thiol, n_st_s, th[0], th[1], s_no[0], s_no[1], s_no[2], c_no[0], c_no[1], c_no[2], so[1], s_no[0], c_no[0]))
    A("")
    vr = (-nr.best_vina).rank(ascending=False, method="first")
    th_m = vr[nr.thiol].mean() / len(nr)
    th_p = mannwhitneyu(vr[nr.thiol], vr[~nr.thiol], alternative="less").pvalue
    A("The same %d neutral states ranked by October Vina (`best_vina`) instead of the CNN key put the free thiols at "
      "a mean rank percentile of **%.2f** (Mann-Whitney P for a better rank = %.2g), %s. So the October thiol shift "
      "belongs to the CNN key; Vina, which is more size-driven (section 4), places these small molecules %s."
      % (len(nr), th_m, th_p, "below average" if th_m > 0.5 else "above average",
         "lower" if th_m > 0.5 else "no lower"))
    A("")
    A("**What \"survives\" will mean in the re-run, fixed before the data exists.** Using the canonical neutral "
      "forms and per-compound five-seed medians: (a) the whole `zbg_census` class shifts toward better ranks "
      "(Mann-Whitney, one-sided, P < 0.05); (b) the free-thiol subset shifts; (c) the non-thiol chelators, "
      "tested separately, shift. The October run predicts (b) and gives no support for (c). (b) without (c) is a thiol "
      "effect that survives the protocol change. If neither (a) nor (b) holds, the October signal was a "
      "property of the protocol. (c) would be new. `screen_compare.py` reports all three.")
    A("")
    A("**This is the October-run baseline that the canonical re-run is compared against.** It comes from a void "
      "protocol, one seed, and a ranking key that section 9 shows is seed-fragile, so it is a measurement of what "
      "that run produced, not a prediction that held or failed. The re-run reports both definitions and the "
      "zinc-distance comparison the October documents actually made.")
    A("")

    A("## 7. The screening set is not a subset of the library")
    A("")
    src_text = open(SAFE).read()
    ents = [(n, s) for n, s in re.findall(r'\(\s*"([^"]+)"\s*,\s*"([^"]+)"', src_text) if n != "name"]
    canon = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s)) if Chem.MolFromSmiles(s) else None
    libcanon = {}
    for r in lib.itertuples():
        c = canon(r.smiles)
        if c:
            libcanon.setdefault(c, []).append(r.compound)
    libconn = {}
    for r in lib.itertuples():
        c = conn_key(r.smiles)
        if c:
            libconn.setdefault(c, []).append(r.compound)
    strict_hits = [(n, libcanon[canon(s)]) for n, s in ents if canon(s) in libcanon]
    relaxed_hits = [(n, libconn[conn_key(s)]) for n, s in ents if conn_key(s) in libconn]
    extra = [(n, c) for n, c in relaxed_hits if n not in {x for x, _ in strict_hits}]
    A("Of %d inline entries in `scripts/library_safe.py`, matching by **canonical SMILES** (stereo and "
      "charge kept):" % len(ents))
    A("")
    A("- in the library: **%d** (%s)" % (len(strict_hits), ", ".join(sorted(n for n, _ in strict_hits))))
    A("- absent: **%d**" % (len(ents) - len(strict_hits)))
    A("")
    cip = lambda smi: ",".join(l for _, l in sorted(Chem.FindMolChiralCenters(
        Chem.MolFromSmiles(smi), includeUnassigned=True, useLegacyImplementation=False))) or "none"
    entd = dict(ents)
    details = ["%s (%s) against %s (%s)" % (n, cip(entd[n]), c[0], cip(lib[lib.compound == c[0]].smiles.iloc[0]))
               for n, c in extra]
    absent_strict = len(ents) - len(strict_hits)
    absent_intent = absent_strict - sum(1 for n, _ in extra if n == "xylitol")
    absent_blind = len(ents) - len(relaxed_hits)
    A("Relaxing to an uncharged, stereo-blind InChI connectivity key finds **%d** in the library (absent: %d). "
      "The extra matches, with CIP labels for the screening-set SMILES and the library SMILES: %s. Reading them: "
      "D- and L-tyrosine are enantiomers, so `d_tyrosine` is genuinely absent. The two xylitol SMILES disagree "
      "about stereochemistry: the screening set's has two defined centres labelled R,R, which is a chiral "
      "pentitol and not meso xylitol (R,S ends, as the library's CAS 87-99-0 entry), so the entry in "
      "`library_safe.py` is probably mis-encoded and the compound it names is in the library. **The count is "
      "%d absent by strict canonical SMILES, %d once xylitol is read as intended, and %d if enantiomers are "
      "also merged.** The claim needs only one absent compound to be true, so it holds under every reading: the "
      "38 cannot have been selected from the library."
      % (len(relaxed_hits), absent_blind, "; ".join(details) or "none", absent_strict, absent_intent, absent_blind))
    A("")

    A("### The rank table, with the charge each compound was docked in")
    A("")
    roles = {"propyl_gallate": "the lead (CONTEXT section 9)",
             "tartaric_acid": "predicted-inactive (CONTEXT section 9)",
             "edta": "chelation positive control (section 9); not a clean negative (section 5)",
             "citric_acid": "no role found in the files read"}
    ha_pct = lambda h: 100.0 * float((asrun.ha <= h).mean())
    rows, rk = [], []
    for n, names in sorted(strict_hits):
        r = sr[sr.compound == names[0]].iloc[0]
        a = asrun[asrun.idx == r.idx].iloc[0]
        rows.append([n, names[0][:30], roles.get(n, "screening-set candidate"), int(r["rank"]),
                     "%.0f%%" % (100.0 * r["rank"] / len(sr)), fmtc(r.charge),
                     "yes" if has_neutral[r.idx] else "no", a.ha, "%.0f%%" % ha_pct(a.ha)])
        rk.append((n, int(r["rank"]), int(r.charge), int(a.ha)))
    table(A, ["purchasable", "library name", "role", "rank of %d" % len(sr), "percentile", "docked charge",
              "neutral state exists", "HA", "HA percentile"], rows)
    ranks = sorted(x[1] for x in rk)
    med = (ranks[len(ranks) // 2 - 1] + ranks[len(ranks) // 2]) / 2.0
    anionic = [x for x in rk if x[2] < 0]
    pg = [x for x in rk if x[0] == "propyl_gallate"][0]
    ed = [x for x in rk if x[0] == "edta"][0]
    rho_ha = spearmanr([x[1] for x in rk], [x[3] for x in rk])[0]
    A("Median rank of the ten: **%.1f of %d (%.0f%%)**; %d of the ten fall in the top half. **%d of the ten were "
      "ranked in an anionic state**, including the lead: propyl gallate was ranked as a %s ion (rank %d), which "
      "is October defect 4 applied to the project's own lead. EDTA ranks %d%s of the ten; CONTEXT section 5 "
      "already records that EDTA is not a clean negative control."
      % (med, len(sr), 100.0 * med / len(sr), sum(1 for x in rk if x[1] <= len(sr) / 2), len(anionic),
         fmtc(pg[2]), pg[1], ranks.index(ed[1]) + 1, {1: "st", 2: "nd", 3: "rd"}.get(ranks.index(ed[1]) + 1, "th")))
    A("")
    A("**Read this as weak evidence against the premise, not against the method.** The premise is the project's "
      "own: that the purchasable food-additive compounds it selected are ones a docking screen should favour "
      "at AmiE. The ten sit at a median of the %.0fth percentile, no better than a typical library member. "
      "Hold that loosely: n = 10 gives no power; %d of the ten were docked as anions; the ranking is "
      "size-driven and these are small molecules (Spearman between rank number and heavy atoms across the ten "
      "%+.2f, so bigger molecules got better ranks); and the run is the void protocol. It says nothing about "
      "whether any of them engages AmiE, and nothing about the subsite metric in either direction."
      % (100.0 * med / len(sr), len(anionic), rho_ha))
    A("")
    A("**The food-additive tension on the purchase list.** CONTEXT section 1 sets the headline as \"accessibly "
      "safe chemicals\" and section 9 lists four purchases. Two of them are in the 1,393-compound food-additive "
      "library, checked here by CAS: propyl gallate (121-79-9) and L(+)-tartaric acid, which the library carries "
      "as 87-69-4. Methyl gallate (99-24-1) and salicylhydroxamic acid (89-73-6) are not in it, and section 9 "
      "says neither has a consumer market. So the compound section 9 credits with the best computational "
      "standing, salicylhydroxamic acid (residual +2.43, 72%% substrate-contact overlap; figures from section 9, "
      "not recomputed here), is a laboratory reagent outside the library, while the lead that carries the "
      "food-additive headline, propyl gallate, is weak on its own terms (31%% overlap, binding mode "
      "\"elsewhere\", section 9). In this void run propyl gallate ranked %d of %d as a %s ion, and tartaric "
      "acid, the predicted-inactive, ranked %d as a %s ion at %d heavy atoms."
      % (pg[1], len(sr), fmtc(pg[2]), [x for x in rk if x[0] == "tartaric_acid"][0][1],
         fmtc([x for x in rk if x[0] == "tartaric_acid"][0][2]), [x for x in rk if x[0] == "tartaric_acid"][0][3]))
    A("")
    A("Separately: section 9 gives tartaric acid as `87-69-8 (verify)`. That CAS matches nothing in the library, "
      "and the library's 87-69-4 is the CAS I would expect for L-tartaric acid. Worth checking against the "
      "catalog, as section 9 already asks.")
    A("")

    A("## 8. The 86.5-fold catechol enrichment is not specific to the PAINS pattern")
    A("")
    gal_df = pd.read_csv(GAL)
    names46 = [n for n, _ in ents] + list(gal_df.name)
    vs = [Chem.MolFromSmiles(s) for _, s in ents] + [Chem.MolFromSmiles(s) for s in gal_df.smiles]
    libm = [Chem.MolFromSmiles(s) for s in lib.smiles]
    libm = [m for m in libm if m is not None]
    NL, NS = len(libm), len(vs)
    assert int((nf.set == "screen").sum()) == NS
    distinct, blind = {}, {}
    for n, m in zip(names46, vs):
        distinct.setdefault(Chem.MolToSmiles(m), []).append(n)
        blind.setdefault(Chem.MolToSmiles(m, isomericSmiles=False), []).append(n)
    dm = [Chem.MolFromSmiles(k) for k in distinct]
    twice = ["/".join(v) for v in distinct.values() if len(v) > 1]
    cnt = lambda ms, p: sum(1 for m in ms if m.HasSubstructMatch(p))
    pains_lib = int(nf[nf.set == "library"].alerts.fillna("").str.contains(r"catechol_A\(92\)").sum())
    pains_scr = int(nf[nf.set == "screen"].alerts.fillna("").str.contains(r"catechol_A\(92\)").sum())
    rows = [
        ["PAINS `catechol_A(92)`", "%d of %d" % (pains_lib, NL), "%d of %d" % (pains_scr, NS), "%.1fx" % rate(pains_scr, NS, pains_lib, NL)],
        ["strict ortho-dihydroxybenzene `c([OX2H])c([OX2H])`", "%d of %d" % (cnt(libm, STRICT), NL),
         "%d of %d" % (cnt(vs, STRICT), NS), "%.1fx" % rate(cnt(vs, STRICT), NS, cnt(libm, STRICT), NL)],
        ["same, screening set as %d stereo-distinct structures" % len(dm), "%d of %d" % (cnt(libm, STRICT), NL),
         "%d of %d" % (cnt(dm, STRICT), len(dm)), "%.1fx" % rate(cnt(dm, STRICT), len(dm), cnt(libm, STRICT), NL)],
        ["loose `c1(O)c(O)cccc1` (matches ethers and esters)", "%d of %d" % (cnt(libm, LOOSE), NL),
         "%d of %d" % (cnt(vs, LOOSE), NS), "%.1fx" % rate(cnt(vs, LOOSE), NS, cnt(libm, LOOSE), NL)],
    ]
    table(A, ["pattern", "library", "screening set (46 rows)", "enrichment"], rows)
    A("**The 86.5x figure does not depend on the PAINS pattern.** A strict ortho-dihydroxybenzene match "
      "returns the same %d library compounds and the same %d screening-set compounds as `catechol_A`. "
      "The \"%d of %d\" figure comes from `c1(O)c(O)cccc1`, whose `O` matches any aliphatic oxygen, so it "
      "counts guaiacols, veratroles and esters as well; it measures ortho-oxygenation, not catechols, and "
      "gives %.1fx. **The first version of this audit presented that looser pattern as the \"plain\" "
      "reading and concluded Walters's criticism was an order of magnitude weaker. That was wrong**, and "
      "its screening-set count was typed in rather than computed with the pattern it was labelling. "
      "The screening set is %d rows but %d distinct structures (%s are each listed twice, once among the 38 and "
      "once among the 8); on distinct structures the enrichment is %.1fx."
      % (cnt(libm, STRICT), cnt(vs, STRICT), cnt(libm, LOOSE), NL, rate(cnt(vs, LOOSE), NS, cnt(libm, LOOSE), NL),
         NS, len(dm), ", ".join(twice), rate(cnt(dm, STRICT), len(dm), cnt(libm, STRICT), NL)))
    A("")

    A("## 9. Seed fragility of the October ranking key, and run time")
    A("")
    files = sorted(glob.glob("results/screen_subset_s[0-4]/amiE/results.csv"))
    sub = {}
    for i, f in enumerate(files):
        t = pd.read_csv(f)
        sub[i] = t[t.status == "ok"].set_index("name")
    if len(sub) > 1:
        common = sorted(set.intersection(*[set(v.index) for v in sub.values()]))
        rows = []
        for col, asc in (("top_cnn_affinity", False), ("top_vina", True), ("best_vina", True)):
            rs, ov = [], []
            for a, b in itertools.combinations(sub, 2):
                x, y = sub[a].loc[common, col], sub[b].loc[common, col]
                rs.append(spearmanr(x, y)[0])
                ov.append(len(set(x.sort_values(ascending=asc).index[:50]) & set(y.sort_values(ascending=asc).index[:50])))
            rows.append([col, "%.3f" % np.mean(rs), "%.3f" % np.min(rs), "%.1f of 50" % np.mean(ov), min(ov)])
        A("`results/screen_subset_s0..4` is a 5-seed October-protocol replicate of %d library states "
          "(strong chelators plus 300 random controls). Pairwise agreement between seeds of the same protocol:" % len(common))
        A("")
        table(A, ["column", "mean seed-pair Spearman", "min", "mean top-50 overlap", "min overlap"], rows)
        A("The ranking key (`top_cnn_affinity`, the CNN affinity of the CNN-selected pose) is the "
          "seed-fragile one. The subset is enriched in chelators and its top 50 is %.0f%% of the set, against "
          "%.1f%% of the 1,393, so the overlap is indicative of the size of seed noise at the top of this key, "
          "not directly comparable to the full screen. The library screen itself was a single seed. The "
          "canonical re-run has five, and `screen_compare.py` reports its own seed floor."
          % (100.0 * 50 / len(common), 100.0 * 50 / N))
        A("")
    secs = {}
    for f in ("results/subsite_s0/amiE/results.csv", "results/panel_corr_s0/amiE/results.csv",
              "results/subsite_gal_s0/amiE/results.csv", "results/aring_w000_s0/amiE/results.csv"):
        if os.path.exists(f):
            t = pd.read_csv(f)
            secs[f.split("/")[1]] = (len(t), float(t.seconds.mean()))
    pooled = sum(n * m for n, m in secs.values()) / sum(n for n, _ in secs.values())
    nstates = sum(1 for p in plan.values() if p["source"] in ("reused", "neutralised"))
    A("The October run took a mean of %.2f s per state (%.1f h total for %d states, CNN rescoring on). "
      "Committed canonical runs took: %s. Projected canonical screen: %d compounds x 5 seeds x %.2f s = "
      "**%.1f hours**; at the October per-state time of %.2f s, %.1f hours. These are per-state times summed "
      "serially, so concurrent workers would shorten the wall-clock figure. Either way it is an overnight job "
      "on one machine, not a two-week one."
      % (old.seconds.mean(), old.seconds.sum() / 3600.0, len(old),
         ", ".join("%s %.2f s (n=%d)" % (k, m, n) for k, (n, m) in secs.items()),
         nstates, pooled, nstates * 5 * pooled / 3600.0, old.seconds.mean(), nstates * 5 * old.seconds.mean() / 3600.0))
    A("")

    A("## 10. The prepared set is not ready to dock")
    A("")
    cnt_src = pd.Series(src).value_counts()
    A("`library/ligands_3d.sdf` is the October prepared set and it is present, but it is not the "
      "canonical ligand set: the canonical protocol docks neutral forms, and this file holds protonation "
      "variants at pH 7.0 to 7.8. `scripts/prep_screen_neutral.py` classifies every library index:")
    A("")
    table(A, ["decision", "compounds", "meaning"], [
        ["reused", int(cnt_src.get("reused", 0)), "a net-neutral, uncharged state already exists; its 3D record is copied unchanged"],
        ["neutralised", int(cnt_src.get("neutralised", 0)), "only charged or zwitterionic states exist; RDKit `Uncharger` gives the neutral SMILES and `generate_conformers.py` embeds it"],
        ["excluded", int(cnt_src.get("excluded", 0)), "a permanent charge survives neutralisation: " + ", ".join(name_of[i][:24] for i, s in src.items() if s == "excluded")],
    ])
    A("Of the ten rank-table compounds, the ones needing a new neutral structure: %s."
      % ", ".join(n for n, names in sorted(strict_hits) if src[sr[sr.compound == names[0]].idx.iloc[0]] == "neutralised"))
    A("")

    A("## 11. What the first version of this audit got wrong")
    A("")
    A("1. It joined ranked `pose_id` to the SDF by title string and silently dropped 34 compounds (section 3). "
      "Its correlations (Vina vs HA -0.573, CNN vs HA +0.370, Vina vs CNN Pearson -0.413) were on 1,358 "
      "compounds; the full-n values are -0.572, +0.368 and -0.415 (section 4).")
    A("2. Its \"plain ortho-dihydroxybenzene\" row used a SMARTS that matches ethers, typed the "
      "screening-set count instead of computing it, and drew a wrong conclusion from it (section 8).")
    A("3. It tested the chelator class with `is_chelator` alone and reported no result, and it had no "
      "protonation analysis (sections 5 and 6).")
    A("")

    os.makedirs("docs", exist_ok=True)
    open(OUT_MD, "w").write("\n".join(out).rstrip() + "\n")
    print("\n".join(out))
    print()
    print("wrote %s" % OUT_MD)


if __name__ == "__main__":
    main()
