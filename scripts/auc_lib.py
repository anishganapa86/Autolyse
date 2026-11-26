import math

import numpy as np


def avg_ranks(values):
    values = np.atleast_2d(np.asarray(values, dtype=float))
    rows, n = values.shape
    order = np.argsort(values, axis=1, kind="stable")
    sorted_vals = np.take_along_axis(values, order, axis=1)
    idx = np.broadcast_to(np.arange(n), (rows, n))
    new_group = np.ones((rows, n), dtype=bool)
    new_group[:, 1:] = sorted_vals[:, 1:] != sorted_vals[:, :-1]
    start = np.maximum.accumulate(np.where(new_group, idx, 0), axis=1)
    last = np.ones((rows, n), dtype=bool)
    last[:, :-1] = new_group[:, 1:]
    end = np.minimum.accumulate(np.where(last, idx, n)[:, ::-1], axis=1)[:, ::-1]
    averaged = (start + end) / 2.0 + 1.0
    ranks = np.empty((rows, n))
    np.put_along_axis(ranks, order, averaged, axis=1)
    return ranks


def auc_rows(scores, labels):
    scores = np.atleast_2d(np.asarray(scores, dtype=float))
    positive = np.atleast_2d(np.asarray(labels)) == 1
    n_pos = positive.sum(axis=1)
    n_neg = positive.shape[1] - n_pos
    rank_sum = (avg_ranks(scores) * positive).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    out[(n_pos == 0) | (n_neg == 0)] = np.nan
    return out


def auc(scores, labels, min_group=1):
    labels = np.asarray(labels)
    n_pos = int((labels == 1).sum())
    n_neg = len(labels) - n_pos
    if n_pos < max(1, min_group) or n_neg < max(1, min_group):
        return float("nan")
    return float(auc_rows(scores, labels)[0])


def auc_groups(pos, neg, lower_is_better=False):
    pos, neg = list(pos), list(neg)
    if not pos or not neg:
        return None
    scores = np.array(pos + neg, dtype=float)
    labels = np.array([1] * len(pos) + [0] * len(neg))
    return auc(-scores if lower_is_better else scores, labels)


def cut_size(n, fraction):
    return min(n, max(1, int(math.ceil(fraction * n - 1e-9))))


def top_hits(scores, labels, k):
    scores = np.atleast_2d(np.asarray(scores, dtype=float))
    positive = (np.atleast_2d(np.asarray(labels)) == 1).astype(float)
    kth = -np.partition(-scores, k - 1, axis=1)[:, k - 1]
    above = scores > kth[:, None]
    tied = scores == kth[:, None]
    slots = k - above.sum(axis=1)
    return (positive * above).sum(axis=1) + slots * (positive * tied).sum(axis=1) / tied.sum(axis=1)


def enrichment_rows(scores, labels, k):
    positive = np.atleast_2d(np.asarray(labels)) == 1
    n = positive.shape[1]
    n_pos = positive.sum(axis=1)
    hits = top_hits(scores, labels, k)
    with np.errstate(divide="ignore", invalid="ignore"):
        ef = (hits / k) / (n_pos / n)
    ef[n_pos == 0] = np.nan
    return ef, hits


def enrichment_detail(scores, labels, fraction):
    labels = np.asarray(labels)
    k = cut_size(len(labels), fraction)
    ef, hits = enrichment_rows(scores, labels, k)
    return float(ef[0]), float(hits[0]), k


def enrichment(scores, labels, fraction):
    return enrichment_detail(scores, labels, fraction)[0]


def paired_bootstrap(scores, labels, fractions, n_boot, seed, chunk=250):
    names = list(scores)
    arrays = {name: np.asarray(scores[name], dtype=float) for name in names}
    y = np.asarray(labels)
    n = len(y)
    ks = {f: cut_size(n, f) for f in fractions}
    rng = np.random.default_rng(seed)
    parts = {name: {"auc": [], **{f: [] for f in fractions}} for name in names}
    kept = 0
    done = 0
    while done < n_boot:
        size = min(chunk, n_boot - done)
        pick = rng.integers(0, n, size=(size, n))
        yb = y[pick]
        n_pos = (yb == 1).sum(axis=1)
        ok = (n_pos > 0) & (n_pos < n)
        pick, yb = pick[ok], yb[ok]
        for name in names:
            sb = arrays[name][pick]
            parts[name]["auc"].append(auc_rows(sb, yb))
            for f in fractions:
                parts[name][f].append(enrichment_rows(sb, yb, ks[f])[0])
        kept += int(ok.sum())
        done += size
    draws = {name: {key: np.concatenate(vals) for key, vals in d.items()} for name, d in parts.items()}
    return draws, kept


def percentile_interval(values, level=95.0):
    tail = (100.0 - level) / 2.0
    lo, hi = np.percentile(values, [tail, 100.0 - tail])
    return float(lo), float(hi)


def paired_difference(a, b):
    d = np.asarray(a) - np.asarray(b)
    lo, hi = percentile_interval(d)
    below = int((d <= 0).sum())
    above = int((d >= 0).sum())
    p = min(1.0, 2.0 * (min(below, above) + 1) / (len(d) + 1))
    return lo, hi, p


def holm(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues, kind="stable")
    m = len(pvalues)
    adjusted = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, min(1.0, (m - rank) * pvalues[idx]))
        adjusted[idx] = running
    return adjusted
