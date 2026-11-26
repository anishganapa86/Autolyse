import argparse
import glob
import itertools
import os
import re
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.stats import hypergeom, mannwhitneyu, pearsonr, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prep_screen_neutral as P

RDLogger.DisableLog("rdApp.*")

KEY = re.compile(r"^(?:\d{5}_)?(\d{4})_.*__s(\d+)$")
MIN_N = 100
THIOL = Chem.MolFromSmarts("[SX2H1]")
SULFUR = Chem.MolFromSmarts("[#16]")


def key(s):
    m = KEY.match(str(s))
    if not m:
        raise SystemExit("cannot read a library index and state from %r" % s)
    return m.group(1), int(m.group(2))


def addkey(df, col):
    k = [key(t) for t in df[col]]
    df["idx"] = [a for a, _ in k]
    df["st"] = [b for _, b in k]
    return df


def table(add, head, rows):
    add("| " + " | ".join(head) + " |")
    add("|" + "|".join("---" for _ in head) + "|")
    for r in rows:
        add("| " + " | ".join(str(x) for x in r) + " |")
    add("")


def fmtp(p):
    return "%.2g" % p


def topn(score, n):
    return set(score.sort_values(ascending=False).index[:n])


def pct_rank(score):
    return score.rank(ascending=False, method="first")


def group_row(label, score, members, n_tops=(50, 100)):
    N = len(score)
    S = [i for i in members if i in score.index]
    K = len(S)
    if K < 3:
        return [label, "%d of %d" % (K, N)] + ["n/a"] * (3 * len(n_tops) + 2), None
    rk = pct_rank(score)
    rin, rout = rk.loc[S].values, rk.drop(S).values
    mw = mannwhitneyu(rin, rout, alternative="less").pvalue
    row = [label, "%d of %d" % (K, N)]
    pvals = {}
    for n in n_tops:
        k = len(set(S) & topn(score, n))
        pv = hypergeom.sf(k - 1, N, K, n)
        pvals[n] = pv
        row += ["%d (%.1f exp.)" % (k, n * K / N), "%.1fx" % ((k / n) / (K / N)) if k else "0x", fmtp(pv)]
    row += ["%.2f" % (rin.mean() / N), fmtp(mw)]
    return row, dict(p=mw, pct=rin.mean() / N, p50=pvals.get(50), p100=pvals.get(100), K=K)


GH = ["group", "flagged", "top 50", "enrichment", "P", "top 100", "enrichment", "P",
      "mean rank percentile", "Mann-Whitney P (better rank)"]


def seed_of(path, fallback):
    m = re.search(r"_s(\d+)[/\\]", path)
    return int(m.group(1)) if m else fallback


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--canon", default="results/screen_canon_s*/amiE/results.csv")
    ap.add_argument("--old", default="docking_output/gras_primary/results.csv")
    ap.add_argument("--manifest", default=P.MANIFEST)
    ap.add_argument("--out-md", default="docs/screen_compare.md")
    ap.add_argument("--out-csv", default="results/screen_compare.csv")
    args = ap.parse_args()

    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    canon_pat = args.canon if os.path.isabs(args.canon) else os.path.join(root, args.canon)
    os.chdir(root)

    out = []
    A = out.append

    man = pd.read_csv(args.manifest, dtype={"cas": str, "idx": str})
    print("manifest rows %d; sources %s" % (len(man), man.source.value_counts().to_dict()))
    man["ha"] = [Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in man.smiles]
    man["old_state"] = [key(t)[1] if s == "reused" else -1 for t, s in zip(man.original_title, man.source)]
    docked = man[man.source.isin(["reused", "neutralised"])].set_index("idx")
    mols = {i: Chem.MolFromSmiles(s) for i, s in docked.smiles.items()}
    docked["thiol"] = [mols[i].HasSubstructMatch(THIOL) for i in docked.index]
    docked["sulfur"] = [mols[i].HasSubstructMatch(SULFUR) for i in docked.index]

    sr = pd.read_csv("results/screen_ranked.csv", dtype={"cas": str})
    sr["idx"] = [key(t)[0] for t in sr.pose_id]
    zb = pd.read_csv("results/zbg_census.csv")
    zbn = set(zb[zb.n_strong > 0].compound.str.strip().str.upper())
    strong_idx = {i for i, c in docked.compound.items() if c.strip().upper() in zbn}
    chel_idx = set(sr[sr.is_chelator].idx) & set(docked.index)
    thiol_idx = set(docked.index[docked.thiol])
    nonthiol_idx = (strong_idx | chel_idx) - thiol_idx
    nonthiol_nos = {i for i in nonthiol_idx if not docked.sulfur[i]}

    files = sorted(glob.glob(canon_pat))
    print("canonical results files found: %d (%s)" % (len(files), canon_pat))
    runs, secs = {}, []
    for n, f in enumerate(files):
        raw = pd.read_csv(f)
        print("%s: %d rows; status counts %s" % (f, len(raw), raw.status.value_counts().to_dict()))
        ok = addkey(raw[raw.status == "ok"].copy(), "name")
        if ok.idx.duplicated().any():
            raise SystemExit("%s holds duplicate library indices" % f)
        unknown = set(ok.idx) - set(docked.index)
        if unknown:
            raise SystemExit("%s holds %d indices that are not in the manifest as docked" % (f, len(unknown)))
        runs[seed_of(f, n)] = (ok.set_index("idx"), f)
        secs += list(ok.seconds)

    A("# Library screen: October run against the canonical re-dock")
    A("")
    A("Written by `scripts/screen_compare.py`. Pose set for every canonical number below: `results/%s` "
      "(a third canonical pose set, distinct from `panel_corr` and `subsite`), protocol `rec_9dgx_nowat_h.pdb`, "
      "`box_mid18.txt`, `score_zn_w050.txt`, `--cnn-scoring none`, exhaustiveness 8, 9 modes, one neutral state "
      "per compound, keyed by library index. October numbers come from `docking_output/gras_primary/results.csv` "
      "(inferred October protocol; see `docs/screen_audit.md`)." % os.path.basename(os.path.dirname(os.path.dirname(files[0]))).replace("_s0", "_s*") if files else
      "Written by `scripts/screen_compare.py`. No canonical results were found at the given pattern.")
    A("")

    A("## 1. Coverage")
    A("")
    cov = [[("seed %d" % s), len(v[0]), "%d of %d" % (len(v[0]), len(docked)), v[1]] for s, v in sorted(runs.items())]
    if not cov:
        A("No canonical results found at `%s`. Run `scripts/run_screen_canonical.sh` first." % args.canon)
        os.makedirs(os.path.dirname(args.out_md) or ".", exist_ok=True)
        open(args.out_md, "w").write("\n".join(out) + "\n")
        print("\n".join(out))
        return
    table(A, ["run", "docked ok", "of manifest", "file"], cov)
    A("Manifest: %d compounds to dock (%d reused, %d neutralised), %d excluded."
      % (len(docked), int((man.source == "reused").sum()), int((man.source == "neutralised").sum()),
         int((man.source == "excluded").sum())))
    A("")
    cmin = min(len(v[0]) for v in runs.values())
    if cmin < MIN_N:
        A("**Coverage is below %d compounds per seed, so every statistical section is skipped.** The top lists "
          "below are still printed so a smoke test can be eyeballed." % MIN_N)
        A("")

    V = pd.DataFrame({s: v[0].best_vina for s, v in runs.items()}).astype(float)
    C = docked[["compound", "cas", "source", "smiles", "ha", "thiol", "sulfur"]].copy()
    C["new_med"] = V.median(axis=1)
    C["new_min"] = V.min(axis=1)
    C["new_max"] = V.max(axis=1)
    C["n_seeds"] = V.notna().sum(axis=1)
    C = C[C.n_seeds > 0].copy()
    C["new_s"] = -C.new_med
    C["new_perha"] = C.new_s / C.ha
    C["strong"] = C.index.isin(strong_idx)
    C["chel"] = C.index.isin(chel_idx)

    old = pd.read_csv(args.old)
    print("October rows %d; status counts %s" % (len(old), old.status.value_counts().to_dict()))
    old = addkey(old[old.status == "ok"].copy(), "name")
    pref = {str(i)[:5]: (a, b) for i, a, b in zip(old.id, old.idx, old.st)}
    pub = old.sort_values("top_cnn_affinity", ascending=False).groupby("idx", sort=False).head(1).set_index("idx")
    C["old_pub_cnn"] = pub.top_cnn_affinity.reindex(C.index)
    C["old_pub_vina"] = pub.top_vina.reindex(C.index)
    om = old.set_index(["idx", "st"])
    mi = [(i, docked.old_state[i]) for i in C.index]
    ok_pair = [p in om.index for p in mi]
    C["old_m_best_vina"] = [om.loc[p, "best_vina"] if o else np.nan for p, o in zip(mi, ok_pair)]
    C["old_m_top_vina"] = [om.loc[p, "top_vina"] if o else np.nan for p, o in zip(mi, ok_pair)]
    C["old_m_cnn"] = [om.loc[p, "top_cnn_affinity"] if o else np.nan for p, o in zip(mi, ok_pair)]
    C["matched"] = C.source == "reused"

    A("## 2. Validation against the `subsite` pose set")
    A("")
    src = open("scripts/library_safe.py").read()
    ents = [(n, s) for n, s in re.findall(r'\(\s*"([^"]+)"\s*,\s*"([^"]+)"', src) if n != "name"]
    canon = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s))
    byc = {canon(s): i for i, s in docked.smiles.items()}
    shared = [(n, byc[canon(s)]) for n, s in ents if canon(s) in byc]
    sub_files = sorted(glob.glob("results/subsite_s[0-4]/amiE/results.csv"))
    if shared and sub_files:
        SV = pd.DataFrame({k: pd.read_csv(f).query("status == 'ok'").set_index("name").best_vina
                           for k, f in enumerate(sub_files)}).median(axis=1)
        rows = []
        for n, i in shared:
            if i in C.index and n in SV.index:
                rows.append([n, C.compound[i][:30], "%.2f" % SV[n], "%.2f" % C.new_med[i], "%+.2f" % (C.new_med[i] - SV[n])])
        table(A, ["compound", "library name", "subsite median vina", "screen median vina", "difference"], rows)
        if len(rows) > 2:
            d = np.array([float(r[4]) for r in rows])
            A("%d compounds appear in both pose sets. Mean absolute difference %.2f kcal/mol, mean signed "
              "difference %+.2f. Same protocol and same receptor, different ligand preparation (Dimorphite states "
              "and conformer generation against `generate_conformers.py`), so differences beyond the seed spread "
              "in section 4 point at ligand preparation, not at the protocol." % (len(rows), np.abs(d).mean(), d.mean()))
        A("")
    else:
        A("No shared compounds or no `subsite` results were found.")
        A("")

    A("## 3. Canonical top lists")
    A("")
    top_raw = C.sort_values("new_s", ascending=False).head(20)
    rows = []
    for r, (i, x) in enumerate(top_raw.iterrows(), 1):
        rows.append([r, x.compound[:46], x.source, x.ha, "%.2f" % x.new_med, "%.2f to %.2f" % (x.new_min, x.new_max),
                     "yes" if x.strong else "", "yes" if x.thiol else ""])
    A("### Top 20 by median `best_vina` (raw)")
    A("")
    table(A, ["#", "compound", "state", "HA", "median vina", "range over seeds", "strong chelator", "free thiol"], rows)
    top_ha = C.sort_values("new_perha", ascending=False).head(20)
    rows = []
    for r, (i, x) in enumerate(top_ha.iterrows(), 1):
        rows.append([r, x.compound[:46], x.source, x.ha, "%.3f" % x.new_perha, "yes" if x.strong else "", "yes" if x.thiol else ""])
    A("### Top 20 per heavy atom")
    A("")
    table(A, ["#", "compound", "state", "HA", "-vina / HA", "strong chelator", "free thiol"], rows)
    A("Raw and per-heavy-atom top twenties share %d compounds. Strong chelators in the raw list: %d; in the per-HA "
      "list: %d. Free thiols: %d and %d. Look at these lists as chemistry before reading any statistic: a list "
      "of fragments or of one compound class is a property of the scoring function, not a series."
      % (len(set(top_raw.index) & set(top_ha.index)), int(top_raw.strong.sum()), int(top_ha.strong.sum()),
         int(top_raw.thiol.sum()), int(top_ha.thiol.sum())))
    A("")
    A("Canonical `best_vina` against heavy atoms across all %d compounds: Spearman %+.3f." %
      (len(C), spearmanr(C.new_s, C.ha)[0]))
    A("")

    if cmin >= MIN_N and len(runs) > 1:
        A("## 4. Canonical seed noise floor")
        A("")
        common = V.dropna().index
        S1 = -V.loc[common]
        S2 = S1.div(C.ha.loc[common], axis=0)
        rows = []
        for lab, col in (("best_vina", S1), ("best_vina per heavy atom", S2)):
            rs, ov = [], []
            for x_, y_ in itertools.combinations(col.columns, 2):
                rs.append(spearmanr(col[x_], col[y_])[0])
                ov.append((len(topn(col[x_], 50) & topn(col[y_], 50)), len(topn(col[x_], 100) & topn(col[y_], 100))))
            rows.append([lab, "%.3f" % np.mean(rs), "%.3f" % np.min(rs), "%.1f of 50" % np.mean([o[0] for o in ov]),
                         "%.1f of 100" % np.mean([o[1] for o in ov])])
        table(A, ["ranking key", "mean seed-pair Spearman", "min", "mean top-50 overlap", "mean top-100 overlap"], rows)
        A("Compounds docked in every seed: %d. Median across compounds of the seed standard deviation of "
          "`best_vina`: %.3f kcal/mol. October-versus-canonical agreement below is interpretable only "
          "against these floors." % (len(common), float(V.loc[common].std(axis=1).median())))
        A("")

    if cmin >= MIN_N:
        A("## 5. October against canonical")
        A("")
        rows = []

        def cmp_row(lab, old_s, sub):
            a = old_s.loc[sub.index]
            b = sub.new_s
            good = a.notna() & b.notna()
            a, b = a[good], b[good]
            sp, pe = spearmanr(a, b)[0], pearsonr(a, b)[0]
            o50, o100 = len(topn(a, 50) & topn(b, 50)), len(topn(a, 100) & topn(b, 100))
            n = len(a)
            return [lab, n, "%+.3f" % sp, "%+.3f" % pe, "%d (%.1f by chance)" % (o50, 50.0 * 50 / n),
                    "%d (%.1f by chance)" % (o100, 100.0 * 100 / n), "%+.3f" % spearmanr(a, sub.ha.loc[a.index])[0],
                    "%+.3f" % spearmanr(b, sub.ha.loc[b.index])[0]]

        M = C[C.matched]
        rows.append(cmp_row("state-matched, October best_vina vs canonical", -C.old_m_best_vina, M))
        rows.append(cmp_row("state-matched, October top_vina vs canonical", -C.old_m_top_vina, M))
        rows.append(cmp_row("state-matched, October CNN affinity (published key) vs canonical", C.old_m_cnn, M))
        rows.append(cmp_row("all docked, October as published (best CNN state, may be anion) vs canonical", C.old_pub_cnn, C))
        table(A, ["comparison", "n", "Spearman", "Pearson", "top-50 shared", "top-100 shared",
                  "October key vs HA (Spearman)", "canonical vs HA (Spearman)"], rows)
        A("Signs are arranged so that positive means agreement (better is higher on both sides). State-matched rows "
          "hold the ligand state fixed, so receptor, box, scoring term, CNN rescoring and seeds are the only differences. "
          "The 'all docked' row also changes the ligand state for compounds whose October winner was an anion.")
        A("")
        pubv = C.old_pub_vina.dropna()
        A("**The CNN result.** `CONTEXT.md` section 12 recorded in advance that, given Vina's rho of -0.926 against "
          "heavy atoms (n = 55, subsite pose set), a CNN score that also tracks size closely would mean the rescoring "
          "adds nothing. In the October run the published CNN key tracks size less closely than October Vina does "
          "(|rho| %.3f against %.3f, n = %d), so the expectation did not hold and is reported as a failed prediction. "
          "Two limits on what that shows: the run is void (`CONTEXT.md` section 4), and a score can track size less "
          "closely because it is noisier rather than because it carries information, so it does not establish that CNN "
          "rescoring adds anything beyond contact counting. The clean test is `gnina --score_only --cnn_scoring "
          "rescore` on the canonical poses, then `score_confounds.py` again. The canonical screen's own size "
          "dependence is in section 3."
          % (abs(spearmanr(C.old_pub_cnn.dropna(), C.ha.loc[C.old_pub_cnn.dropna().index])[0]),
             abs(spearmanr(pubv, C.ha.loc[pubv.index])[0]), len(pubv)))
        A("")

        A("## 6. Does the chelator-class signal survive")
        A("")
        A("October baseline (neutral state only, from `docs/screen_audit.md` section 6): chelators ranked better "
          "than average and the shift was carried by free thiols, not by non-thiol chelators. The three tests below "
          "were fixed in the audit before the canonical data existed.")
        A("")
        groups = [("(a) `zbg_census` strong, all", strong_idx), ("(b) free thiols", thiol_idx),
                  ("(c) non-thiol chelators (strong or `is_chelator`, no free thiol)", nonthiol_idx),
                  ("(c') same, no sulfur", nonthiol_nos), ("`is_chelator`, all", chel_idx)]
        res = {}
        for ordinal, (lab, score, sub) in enumerate((
                ("canonical, all %d docked" % len(C), C.new_s, C),
                ("canonical, reused states only (%d)" % int(C.matched.sum()), C.new_s[C.matched], C[C.matched]),
                ("October, same states, best_vina", -C.old_m_best_vina[C.matched], C[C.matched]),
                ("October, same states, CNN affinity", C.old_m_cnn[C.matched], C[C.matched]))):
            A("**%s**" % lab)
            A("")
            sc = score.dropna()
            rows = []
            for g, mem in groups:
                row, st = group_row(g, sc, mem)
                rows.append(row)
                res[(ordinal, g[:3])] = st
            table(A, GH, rows)
        ca, cb, cc = res[(0, "(a)")], res[(0, "(b)")], res[(0, "(c)")]
        shifts = lambda st: bool(st and st["p"] < 0.05 and st["pct"] < 0.5)
        sa, sb, sc_ = shifts(ca), shifts(cb), shifts(cc)
        if sb and not sc_:
            verdict = "a free-thiol effect survives the protocol change and no non-thiol chelator effect appears; this is what the October run predicted"
        elif sb and sc_:
            verdict = "the free-thiol effect survives and a non-thiol chelator effect appears that the October run did not show"
        elif not sb and sc_:
            verdict = "the free-thiol effect does not survive and a non-thiol chelator effect appears that the October run did not show"
        else:
            verdict = "neither the thiol effect nor a non-thiol chelator effect is present; the October signal did not survive the protocol change"
        A("**Result against the pre-registered rule.** (a) whole class: %s; (b) free thiols: %s; (c) non-thiol "
          "chelators: %s. Reading: %s." % ("shifts" if sa else "no shift", "shifts" if sb else "no shift",
                                         "shifts" if sc_ else "no shift", verdict))
        A("")

        zs = []
        for s, (okdf, f) in sorted(runs.items()):
            zf = os.path.join(os.path.dirname(os.path.dirname(f)), "distances.csv")
            if os.path.exists(zf):
                z = pd.read_csv(zf)
                pm = {str(i)[:5]: a for i, a in zip(okdf.id, okdf.index)}
                nosuf = int((~z.ligand.astype(str).str.match(KEY)).sum())
                lost = sorted({str(t)[:5] for t in z.ligand} - set(pm))
                print("%s: %d distance rows, %d pose ids without a state suffix recovered by run prefix, %d prefixes not in results.csv" % (zf, len(z), nosuf, len(lost)))
                if lost:
                    raise SystemExit("%s holds %d run prefixes absent from the matching results.csv" % (zf, len(lost)))
                z["idx"] = [pm[str(t)[:5]] for t in z.ligand]
                zs.append(z.drop_duplicates("idx").set_index("idx")[["top_pose_dist", "all_pose_dist"]].rename(
                    columns=lambda c: "%s_%d" % (c, s)))
        if zs:
            Z = pd.concat(zs, axis=1)
            C["zc_all"] = Z[[c for c in Z.columns if c.startswith("all_")]].median(axis=1).reindex(C.index)
            C["zc_top"] = Z[[c for c in Z.columns if c.startswith("top_")]].median(axis=1).reindex(C.index)
            zo = pd.read_csv("results/zn_distances.csv")
            n_trunc = int((~zo.pose_id.str.match(KEY)).sum())
            missing_pref = sorted({t[:5] for t in zo.pose_id} - set(pref))
            if missing_pref:
                raise SystemExit("zn_distances.csv holds %d run prefixes absent from the October results" % len(missing_pref))
            zo["idx"] = [pref[t[:5]][0] for t in zo.pose_id]
            zo["st"] = [pref[t[:5]][1] for t in zo.pose_id]
            print("zn_distances.csv: %d rows, %d pose ids truncated and recovered by run prefix" % (len(zo), n_trunc))
            zom = zo.set_index(["idx", "st"]).dist
            C["zo"] = [zom.get(p, np.nan) for p in mi]
            A("### Zinc distance (closest N/O/S of the ligand to the zinc, over all poses)")
            A("")
            A("`results/zn_distances.csv` has %d rows, of which %d have pose ids truncated at a period in the "
              "compound name (for example `FD&C RED NO. 1` becomes `...RED_NO`), losing the state suffix and the "
              "compound column. They are recovered here through the five-digit run prefix, which maps uniquely to "
              "(library index, state) in the October `results.csv`." % (len(zo), n_trunc))
            A("")
            rows = []
            for lab, col, sub in (("October, same states", "zo", C[C.matched]), ("canonical, same states", "zc_all", C[C.matched]),
                                  ("canonical, all docked", "zc_all", C),
                                  ("canonical, same states, top pose only", "zc_top", C[C.matched]),
                                  ("canonical, all docked, top pose only", "zc_top", C)):
                d = sub[col].dropna()
                for g, mem in groups[:4]:
                    S = [i for i in mem if i in d.index]
                    R = d.drop(S)
                    if len(S) < 3:
                        rows.append([lab, g, len(S), "n/a", "n/a", "n/a", "n/a"])
                        continue
                    mw = mannwhitneyu(d.loc[S].values, R.values, alternative="less").pvalue
                    rows.append([lab, g, len(S), "%.2f" % d.loc[S].median(), "%.2f" % R.median(),
                                 "%.0f%% vs %.0f%%" % (100 * (d.loc[S] <= 2.5).mean(), 100 * (R <= 2.5).mean()), fmtp(mw)])
            table(A, ["set", "group", "n", "median distance flagged", "median rest", "within 2.5 A, flagged vs rest",
                      "Mann-Whitney P (flagged closer)"], rows)
            A("The October file is `results/zn_distances.csv`; the canonical file is each seed's `distances.csv` "
              "(`all_pose_dist` for the first two canonical rows, `top_pose_dist` for the last two, median over seeds; the October file has no top-pose column). Closeness of a donor atom to the zinc is the check the October "
              "documents used for chelator engagement; it is reported here beside the score ranking, not instead of it.")
            A("")

    os.makedirs(os.path.dirname(args.out_csv) or ".", exist_ok=True)
    C.drop(columns=["smiles"]).to_csv(args.out_csv)
    A("Per-compound table written to `%s`." % args.out_csv)
    A("")


    os.makedirs(os.path.dirname(args.out_md) or ".", exist_ok=True)
    open(args.out_md, "w").write("\n".join(out).rstrip() + "\n")
    print("\n".join(out))
    print("wrote %s" % args.out_md)


if __name__ == "__main__":
    main()
