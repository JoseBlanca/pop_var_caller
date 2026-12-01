"""The hidden-duplication filter's prior and posterior, re-implemented from a VCF's PARALOG_LR.

pvc's pass two (src/run/paralog_filter/pass_two.rs) turns each record's log likelihood ratio into a
posterior in three steps, all copied here line for line:

1. the run-wide rate pi: EM over a histogram of the ratios (src/paralog/prior.rs: 2,000 bins over
   [-100, 100], start 0.03, stop when |change| < 1e-9, at most 500 rounds);
2. a rate per 10,000-base bin, from the records within 25,000 bases of the bin's centre, pulled
   toward an anchor as if 10 records sat at the anchor's rate (src/paralog/windowed_prior.rs:
   start at the anchor, stop when |change| < 1e-7, at most 50 rounds, rates clamped to
   [1e-9, 1 - 1e-9]); done once with pi as the anchor, then again with the median bin rate;
3. posterior = sigmoid(ratio + logit(bin rate)); the cut flags the longest run of the highest
   posteriors whose mean (1 - posterior) stays at or below the target FDR.

`solved=True` replaces each EM by the exact maximiser of the same objective (a bisection on its
derivative), so the two can be compared: the objectives are concave in the rate, so the maximiser
is unique and is what the EM would reach if it ran to the end.
"""

import gzip
import math

import numpy as np

BIN_BASES = 10_000
LOCAL_TOL = 1e-7
LOCAL_MAX_ITER = 50
LOCAL_FLOOR = 1e-9
SHRINK = 10.0
GLOBAL_START = 0.03
GLOBAL_TOL = 1e-9
GLOBAL_MAX_ITER = 500
HIST_LO, HIST_HI, HIST_BINS = -100.0, 100.0, 2000


def sigmoid(x):
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    pos = x >= 0
    out[pos] = 1.0 / (1.0 + np.exp(-x[pos]))
    e = np.exp(x[~pos])
    out[~pos] = e / (1.0 + e)
    return out


def logit(p):
    return math.log(p / (1.0 - p))


def read_records(path):
    """(contig, pos, lr, post, filter) for every record carrying PARALOG_LR, plus the header line."""
    opener = gzip.open if path.endswith(".gz") else open
    records, header = [], None
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("##paralogFilter="):
                header = line.strip()
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            info = f[7]
            lr = post = None
            for kv in info.split(";"):
                if kv.startswith("PARALOG_LR="):
                    lr = float(kv[11:])
                elif kv.startswith("PARALOG_POST="):
                    post = float(kv[13:])
            if lr is None:
                continue
            records.append((f[0], int(f[1]), lr, post, f[6]))
    return records, header


def histogram_centres(lrs):
    """The histogram pass two folds the ratios into, as (bin centre, count) pairs."""
    width = (HIST_HI - HIST_LO) / HIST_BINS
    idx = np.clip(np.floor((np.asarray(lrs) - HIST_LO) / (HIST_HI - HIST_LO) * HIST_BINS), 0,
                  HIST_BINS - 1).astype(int)
    counts = np.bincount(idx, minlength=HIST_BINS)
    nz = np.nonzero(counts)[0]
    return HIST_LO + (nz + 0.5) * width, counts[nz].astype(float)


def global_rate_em(lrs, tol=GLOBAL_TOL, max_iter=GLOBAL_MAX_ITER, start=GLOBAL_START):
    """pvc's run-wide pi: EM over the binned ratios. Returns (pi, rounds, converged)."""
    centres, counts = histogram_centres(lrs)
    total = counts.sum()
    pi = start
    for k in range(max_iter):
        p = min(max(pi, 1e-12), 1 - 1e-12)
        new = float((counts * sigmoid(centres + logit(p))).sum() / total)
        done = abs(new - pi) < tol
        pi = new
        if done:
            return pi, k + 1, True
    return pi, max_iter, False


def _maximiser(ratios, anchor, shrink, floor=LOCAL_FLOOR):
    """Unique maximiser over p of sum log(1 - p + p e^r) + shrink*(a log p + (1-a) log(1-p)).

    The EM step p <- (sum sigmoid(r + logit p) + shrink a) / (n + shrink) is this objective's EM; its
    fixed point is where g(p) = rhs(p) - p changes sign, found by bisection on the logit scale."""
    r = np.asarray(ratios, dtype=float)
    n = len(r)

    def g(p):
        return (float(sigmoid(r + logit(p)).sum()) + shrink * anchor) / (n + shrink) - p

    lo, hi = floor, 1 - floor
    if g(lo) <= 0:
        return lo
    if g(hi) >= 0:
        return hi
    a, b = logit(lo), logit(hi)
    for _ in range(200):
        m = 0.5 * (a + b)
        if g(1 / (1 + math.exp(-m))) > 0:
            a = m
        else:
            b = m
    return 1 / (1 + math.exp(-0.5 * (a + b)))


def global_rate_solved(lrs, binned=True):
    """The exact maximum-likelihood pi of the same mixture (no pull)."""
    if binned:
        centres, counts = histogram_centres(lrs)
        r = np.repeat(centres, counts.astype(int))
    else:
        r = np.asarray(lrs)
    return _maximiser(r, 0.0, 0.0, floor=1e-12)


def local_rate(ratios, anchor, shrink=SHRINK, solved=False):
    anchor = min(max(anchor, LOCAL_FLOOR), 1 - LOCAL_FLOOR)
    if solved:
        return _maximiser(ratios, anchor, shrink)
    r = np.asarray(ratios, dtype=float)
    denom = len(r) + shrink
    rate = anchor
    for _ in range(LOCAL_MAX_ITER):
        expected = float(sigmoid(r + logit(rate)).sum()) if len(r) else 0.0
        nxt = min(max((expected + shrink * anchor) / denom, LOCAL_FLOOR), 1 - LOCAL_FLOOR)
        settled = abs(nxt - rate) < LOCAL_TOL
        rate = nxt
        if settled:
            break
    return rate


def windowed(records, global_pi, window=50_000, shrink=SHRINK, solved=False, fixed_anchor=None):
    """Per-record posteriors under pvc's windowed rate. Returns (posteriors, rates, pulled_to).

    `fixed_anchor`, when given, skips the median round and pulls every bin toward that value."""
    half = window // 2
    by_contig = {}
    for i, (c, p, lr, *_rest) in enumerate(records):
        by_contig.setdefault(c, []).append((p, lr, i))
    contigs = []
    for c, items in by_contig.items():
        items.sort()
        pos = np.array([x[0] for x in items])
        lrs = np.array([x[1] for x in items])
        idx = [x[2] for x in items]
        bins = sorted(set(int(p // BIN_BASES) for p in pos))
        contigs.append((pos, lrs, idx, bins))

    def rates_toward(anchor):
        out = []
        for pos, lrs, _idx, bins in contigs:
            rates = {}
            for b in bins:
                centre = b * BIN_BASES + BIN_BASES // 2
                lo, hi = max(centre - half, 0), centre + half
                first = np.searchsorted(pos, lo, "left")
                past = np.searchsorted(pos, hi, "right")
                rates[b] = local_rate(lrs[first:past], anchor, shrink, solved)
            out.append(rates)
        return out

    if fixed_anchor is None:
        first = sorted(v for d in rates_toward(global_pi) for v in d.values())
        pulled = first[(len(first) - 1) // 2] if first else global_pi
    else:
        pulled = fixed_anchor
    rates = rates_toward(pulled)
    post = np.full(len(records), np.nan)
    rate_of = np.full(len(records), np.nan)
    for (pos, lrs, idx, _bins), rmap in zip(contigs, rates):
        for p, lr, i in zip(pos, lrs, idx):
            rt = rmap[int(p // BIN_BASES)]
            rate_of[i] = rt
            post[i] = float(sigmoid(np.array([lr + logit(rt)]))[0])
    return post, rate_of, pulled


def posterior_cut(posteriors, target=0.01):
    """pvc's tail_fdr_posterior_cut: the lowest posterior flagged, or None."""
    s = np.sort(np.asarray(posteriors)[np.isfinite(posteriors)])[::-1]
    cut, taken, acc, start = None, 0, 0.0, 0
    while start < len(s):
        v = s[start]
        end = start
        while end < len(s) and s[end] == v:
            end += 1
        group = (end - start) * (1 - v)
        if (acc + group) / (taken + end - start) > target:
            break
        acc += group
        taken = end
        cut = v
        start = end
    return cut


def fixed_prior_posteriors(records, rate):
    lrs = np.array([r[2] for r in records])
    return sigmoid(lrs + logit(rate))
