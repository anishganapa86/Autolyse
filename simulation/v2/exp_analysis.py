import numpy as np
import pandas as pd
from scipy import stats

Y_COLUMN = {"ln_nr": "y_nr", "ln_gr": "y_gr", "pi_idx": "y_pi", "d_cv": "y_cv", "d_od": "y_od", "d_pi": "y_pi"}


def holm(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    adj = np.empty(n)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (n - rank) * p[i])
        adj[i] = min(1.0, run)
    return adj


def _idx(A, kind, slot=None, level=None):
    m = A["mask"][kind].copy()
    if slot is not None:
        m &= A["slot"] == slot
    if level is not None:
        m &= A["level"] == level
    return np.where(m)[0]


def _ln(x):
    x = np.asarray(x, dtype=float)
    with np.errstate(invalid="ignore"):
        return np.log(np.where(x > 0, x, np.nan))


def _nanmean(x):
    x = np.asarray(x, dtype=float)
    ok = np.isfinite(x)
    return float(x[ok].mean()) if ok.any() else np.nan


def _levels(A, kind, slot):
    m = A["mask"][kind] & (A["slot"] == slot)
    return sorted(int(v) for v in np.unique(A["level"][m]) if v > 0)


def summarise(sim):
    exp = sim["exp"]
    res = sim["results"]
    rows, irows = [], []
    with np.errstate(all="ignore"):
        for rep in sorted({k[0] for k in res}):
            for strain in exp.strains:
                for lay in exp.layouts:
                    b = res[(rep, strain, lay, "biofilm")]
                    m = res[(rep, strain, lay, "membrane")]
                    A = b["A"]
                    Am = m["A"]
                    med = _idx(A, "medium")
                    dm = _idx(A, "dmso")
                    bl6 = np.median(b["od600_24"][med])
                    bl5 = np.median(b["od570"][med])
                    gr = b["od600_24"] - bl6
                    cv = b["od570"] - bl5
                    ratio = cv / gr
                    ratio_dm = np.median(ratio[dm])
                    gr_dm = np.median(gr[dm])
                    pmed = np.median(m["pi"][_idx(Am, "medium")])
                    pdm = np.median(m["pi"][_idx(Am, "dmso")])
                    ppos = np.median(m["pi"][_idx(Am, "pos")])
                    den = ppos - pdm
                    den_med = ppos - pmed
                    pi_all = (m["pi"] - pmed) / den_med if den_med > 0 else np.full(len(m["pi"]), np.nan)
                    rows.append(dict(rep=rep, strain=strain, layout=lay, slot=-1, level=0, conc=0.0, ln_nr=0.0, ln_gr=0.0, pi_idx=0.0,
                                     y_nr=_nanmean(_ln(ratio[dm])), y_gr=_nanmean(_ln(gr[dm])), y_pi=float(np.mean(pi_all[_idx(Am, "dmso")]))))
                    for slot in range(len(exp.layout_slots[lay])):
                        for level in _levels(A, "compound", slot):
                            ix = _idx(A, "compound", slot, level)
                            ixm = _idx(Am, "compound", slot, level)
                            if len(ix) == 0 or len(ixm) == 0:
                                continue
                            rows.append(dict(rep=rep, strain=strain, layout=lay, slot=slot, level=level, conc=A["conc"][ix].mean(),
                                             ln_nr=_nanmean(_ln(ratio[ix] / ratio_dm)), ln_gr=_nanmean(_ln(gr[ix] / gr_dm)),
                                             pi_idx=float(np.mean((m["pi"][ixm] - pdm) / den)) if den > 0 else np.nan,
                                             y_nr=_nanmean(_ln(ratio[ix])), y_gr=_nanmean(_ln(gr[ix])), y_pi=float(np.mean(pi_all[ixm]))))
                    irows.append(dict(rep=rep, strain=strain, layout=lay, slot=-1, level=0, d_cv=0.0, d_od=0.0, d_pi=0.0,
                                      y_cv=float(np.mean(b["od570"][med])), y_od=float(np.mean(b["od600_24"][med])), y_pi=float(np.mean(m["pi"][_idx(Am, "medium")]))))
                    for slot in range(len(exp.layout_slots[lay])):
                        for level in _levels(A, "interference", slot):
                            ix = _idx(A, "interference", slot, level)
                            ixm = _idx(Am, "interference", slot, level)
                            if len(ix) == 0 or len(ixm) == 0:
                                continue
                            irows.append(dict(rep=rep, strain=strain, layout=lay, slot=slot, level=level, d_cv=np.mean(cv[ix]), d_od=np.mean(gr[ix]), d_pi=np.mean(m["pi"][ixm] - pmed),
                                              y_cv=float(np.mean(b["od570"][ix])), y_od=float(np.mean(b["od600_24"][ix])), y_pi=float(np.mean(m["pi"][ixm]))))
    return pd.DataFrame(rows), pd.DataFrame(irows)


def block_tests(df, col, n_comp=4):
    recs = []
    for strain, gs in df.groupby("strain", sort=True):
        for layout_id, gl in gs.groupby("layout", sort=True):
            ctrl = gl[gl["slot"] == -1].set_index("rep")[col]
            for slot in sorted(int(s) for s in gl["slot"].unique() if s >= 0):
                g = gl[gl["slot"] == slot].pivot(index="rep", columns="level", values=col)
                g = g.join(ctrl.rename(0)).dropna()
                R, G = g.shape
                if R < 2 or G < 2:
                    continue
                cols = list(g.columns)
                Y = g.to_numpy(dtype=float)
                gm = Y.mean(axis=0)
                resid = Y - Y.mean(axis=1, keepdims=True) - gm[None, :] + Y.mean()
                dof = (R - 1) * (G - 1)
                s2 = float((resid ** 2).sum() / dof)
                se = np.sqrt(2.0 * s2 / R)
                ci = cols.index(0)
                levels = [c for c in cols if c != 0]
                diffs = [float(gm[cols.index(l)] - gm[ci]) for l in levels]
                raw = [float(2.0 * stats.t.sf(abs(d / se), dof)) if se > 0 else 1.0 for d in diffs]
                adj = holm(np.array(raw))
                for l, d, pr, pa in zip(levels, diffs, raw, adj):
                    recs.append(dict(strain=strain, layout=layout_id, slot=slot, level=l, mean=d, p=pr, p_adj=min(1.0, pa * n_comp)))
    return pd.DataFrame(recs, columns=["strain", "layout", "slot", "level", "mean", "p", "p_adj"])


def tests(df, cols=("ln_nr", "ln_gr", "pi_idx"), n_comp=4):
    return {c: block_tests(df, Y_COLUMN.get(c, c), n_comp) for c in cols}
