"""Spectrum per labelled group against one spectrum for the cohort, scored on the same reads.

    uv run --no-project --with numpy --with scipy --with pandas --with openpyxl python groups.py \
        <in.npz> <classifications.xlsx> <label column> <min group size> <out.json> [region_bp] [params.toml]

Two models of the same held-out reads:
- **cohort**: at each site one population frequency for every sample, drawn from one spectrum;
- **groups**: at each site one frequency per group, each drawn from that group's own spectrum,
  independently. Groups smaller than <min group size> are pooled into one group `other`.
Both are probabilities of every sample's reads at the held-out sites, so their logs compare directly.
Each is fitted as pvc's four-number density, the empirical spectrum and the blend (as evaluate.py),
genome-wide and, with region_bp, per region (each region's spectrum blended toward the genome-wide
one).

The labels serve only as a yardstick (a calling run has none): how much a spectrum per group could add.
"""

import json
import sys

import numpy as np
import pandas as pd

import evaluate as ev
import sfslib as sl


def fit_three(L, w, grid):
    p4, _ = sl.fit_parametric("pvc4", L, w, grid)
    emp = sl.fit_empirical(L, w, grid)
    th, _ = sl.fit_parametric("theory", L, w, grid)
    bl = sl.fit_blend(L, w, th)
    return {"pvc4": p4, "empirical": emp, "blend": bl}


def per_class(d, idx, F, grid):
    """Per-site log-likelihood over the grid for samples idx: ordinary class, and error-prone class
    (None without one)."""
    Lo = sl.site_loglik(d["gl"][:, idx], F[idx], grid)
    Ln = sl.site_loglik(d["gl_noisy"][:, idx], F[idx], grid) if "gl_noisy" in d else None
    return Lo, Ln


def marginal(w, L):
    """log Σ_k w_k exp(L_ik) per site."""
    return sl.logsumexp(L + np.log(np.maximum(w, 1e-300))[None, :], axis=1)


def score(parts, s, mask, weight):
    """Exact held-out log-likelihood when the error-prone class is shared by every sample at a
    position: parts = list of (w, Lo, Ln), one per independent set of samples."""
    ordinary = sum(marginal(w, Lo[mask]) for w, Lo, Ln in parts)
    if s > 0:
        noisy = sum(marginal(w, Ln[mask]) for w, Lo, Ln in parts)
        tot = np.logaddexp(np.log1p(-s) + ordinary, np.log(s) + noisy)
    else:
        tot = ordinary
    return float(tot @ weight[mask])


def mix(Lo, Ln, s):
    return Lo if (Ln is None or s <= 0) else np.logaddexp(np.log1p(-s) + Lo, np.log(s) + Ln)


def main(inp, xlsx, column, min_size, out, region_bp=0, params=""):
    d = sl.load_cohort(inp, params or None)
    pos, contig, weight = d["position"], d["contig"], d["weight"].astype(np.float64)
    # thin the evidence-free rows from 1 position in 20 to 1 in 100 (same rule, by position alone)
    keep = (weight == 1) | (pos % 100 == 0)
    for k in ("gl", "gl_noisy"):
        if k in d:
            d[k] = d[k][keep]
    pos, contig, weight = pos[keep], contig[keep], weight[keep]
    weight[weight > 1] *= 5
    s_noisy = float(d.get("noisy_share", 0.0) or 0.0)
    samples = [s for s in d["samples"]]
    lab = pd.read_excel(xlsx).set_index("IndividualID")
    def label(s):
        b = s.split("_")[0]
        if b not in lab.index:
            return "unlabelled"
        v = lab.loc[b]
        v = v.iloc[0] if isinstance(v, pd.DataFrame) else v
        x = v.get(column)
        if pd.isna(x):
            x = v.get("species")
        return "unlabelled" if pd.isna(x) else str(x)
    labels = np.array([label(s) for s in samples])
    names, counts = np.unique(labels, return_counts=True)
    big = set(names[counts >= min_size])
    labels = np.array([l if l in big else "other" for l in labels])
    groups = {g: np.where(labels == g)[0] for g in np.unique(labels)}
    grid = sl.make_grid()
    F = ev.estimate_F(d["gl"][weight == 1][::3], grid)
    code = np.unique(contig, return_inverse=True)[1]
    train = ((pos // 20000 + code) % 2) == 0
    test = ~train
    res = {"groups": {g: int(len(i)) for g, i in groups.items()}, "column": column,
           "noisy_share": s_noisy, "scores": {}}
    allidx = np.arange(len(samples))
    Co, Cn = per_class(d, allidx, F, grid)
    G = {g: per_class(d, i, F, grid) for g, i in groups.items()}
    cohort = fit_three(mix(Co, Cn, s_noisy)[train], weight[train], grid)
    per_group = {g: fit_three(mix(*G[g], s_noisy)[train], weight[train], grid) for g in groups}
    base = score([(cohort["pvc4"], Co, Cn)], s_noisy, test, weight)
    for k in cohort:
        res["scores"][f"cohort_{k}"] = score([(cohort[k], Co, Cn)], s_noisy, test, weight) - base
        res["scores"][f"groups_{k}"] = score([(per_group[g][k], *G[g]) for g in groups], s_noisy,
                                             test, weight) - base
    if region_bp:
        region = code * 10 ** 10 + pos // region_bp
        sc_c, sc_g, sc_cg = 0.0, 0.0, 0.0
        Cm = mix(Co, Cn, s_noisy)
        Gm = {g: mix(*G[g], s_noisy) for g in groups}
        for r in np.unique(region):
            m = region == r
            tr, te = m & train, m & test
            if tr.sum() < 20 or te.sum() < 20:
                continue
            wc = sl.fit_blend(Cm[tr], weight[tr], cohort["blend"])
            sc_c += score([(wc, Co, Cn)], s_noisy, te, weight)
            parts = []
            for g in groups:
                wg = sl.fit_blend(Gm[g][tr], weight[tr], per_group[g]["blend"])
                parts.append((wg, *G[g]))
            sc_g += score(parts, s_noisy, te, weight)
            sc_cg += score([(cohort["blend"], Co, Cn)], s_noisy, te, weight)
        res["scores"]["cohort_region_blend"] = sc_c - sc_cg + res["scores"]["cohort_blend"]
        res["scores"]["groups_region_blend"] = sc_g - sc_cg + res["scores"]["cohort_blend"]
    res["test_positions_weighted"] = float(weight[test].sum())
    res["test_rows_with_evidence"] = int((test & (weight == 1)).sum())
    json.dump(res, open(out, "w"))
    print(json.dumps(res))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), a[4], int(a[5]) if len(a) > 5 else 0, a[6] if len(a) > 6 else "")
