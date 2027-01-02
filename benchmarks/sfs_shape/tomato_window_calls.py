"""Windowed-spectrum report R8: does a region's own spectrum call tomato1's genotypes at 3 reads
better than the genome-wide spectrum, scored against the same samples at full depth?

    uv run --no-project --with numpy --with scipy python tomato_window_calls.py \
        <x3.npz> <x3 params.toml> <full.npz> <full params.toml> <out.json>

Both npz files come from dump_psps.py over the same regions (tomato1: 80 regions of 100 kb, 63 runs).
Genotype likelihoods are built from the read counts with each set's fitted error multipliers
(sfslib.load_cohort, ordinary positions only), and each sample takes its genome-wide inbreeding
coefficient from its own set's parameters file.

**Truth.** At full depth (about 11 reads), each sample's genotype under the full-depth genome-wide
spectrum, kept only where its posterior is at least 0.99; elsewhere the sample is not scored at
that row. A row is scored only if both sets hold it with the same non-reference base.

**Arms, at 3 reads.** Each region is one window. In it:
- `genome_blend`, `genome_theory`: the genome-wide spectrum, fitted once on up to 60,000 rows spread
  evenly over every region;
- `window_blend`: the region's free spectrum pulled toward the genome-wide blend, c chosen by the
  alternate-row split (spec §3.4), fitted on every row of the region (in-sample, R2);
- `window_theory`: the 4-number curve fitted on the region alone.
Each calls the region's rows with the exact leave-one-out posterior (sfslib.genotype_posteriors).

**Scores,** weighted by the positions a row stands for: wrong genotypes where the truth carries a
non-reference allele, false non-reference calls where it does not, both per 1,000 true non-reference
genotypes; among genotypes called with at least 99% posterior, how many are wrong; and the mean
−log posterior of the true genotype (lower is better calibrated), over true non-reference genotypes
and over all scored genotypes.
"""

import json
import sys
import time
import tomllib

import numpy as np

import sfslib as sl


def inbreeding(params_toml, samples):
    p = tomllib.load(open(params_toml, "rb"))
    f = {r["sample"]: r["inbreeding_coefficient"]["value"] for r in p.get("inbreeding", {}).get("by_sample", [])}
    if not f:  # the table may sit under another key; find any list of {sample, inbreeding_coefficient}
        def walk(x):
            if isinstance(x, dict):
                if "sample" in x and "inbreeding_coefficient" in x:
                    f[x["sample"]] = x["inbreeding_coefficient"]["value"]
                for v in x.values():
                    walk(v)
            elif isinstance(x, list):
                for v in x:
                    walk(v)
        walk(p)
    missing = [s for s in samples if s not in f]
    if missing:
        print(f"{params_toml}: no inbreeding coefficient for {missing}; taken as 0", flush=True)
    return np.array([f.get(s, 0.0) for s in samples])


def load(npz, params):
    d = dict(np.load(npz, allow_pickle=False))
    samples = [str(s) for s in d["samples"]]
    cal = sl.read_calibration(params, samples)
    return d, samples, cal["multiplier"], inbreeding(params, samples)


def gl_rows(d, mult, rows, order):
    return sl.gl_from_counts(d["counts"][rows][:, order], mult[order])


def genome_fit(d, mult, F, order, grid):
    n = len(d["position"])
    gi = np.unique(np.linspace(0, n - 1, min(n, 60_000)).astype(int))
    w = d["weight"][gi].astype(np.float64)
    L = sl.site_loglik(gl_rows(d, mult, gi, order), F, grid)
    theory, x = sl.fit_parametric("theory", L, w, grid)
    blend, c = sl.fit_blend(L, w, theory, return_c=True, split="alternate")
    return theory, x, blend, c


def score(post, truth, known, weight):
    call = post.argmax(axis=2)
    pmax = post.max(axis=2)
    wrong = (call != truth) & known
    var = (truth > 0) & known
    ref = (truth == 0) & known
    conf = (pmax >= 0.99) & known
    p_true = np.take_along_axis(post, np.clip(truth, 0, 2)[..., None], axis=2)[..., 0]
    nll = -np.log(np.maximum(p_true, 1e-300))
    W = weight[:, None]
    return {
        "true_variant_genotypes": float((var * W).sum()),
        "scored_genotypes": float((known * W).sum()),
        "wrong_true_variant": float(((wrong & var) * W).sum()),
        "false_variant": float(((wrong & ref) * W).sum()),
        "conf99_called": float((conf * W).sum()),
        "conf99_wrong": float(((conf & wrong) * W).sum()),
        "nll_true_variant": float((nll * var * W).sum()),
        "nll_all": float((nll * known * W).sum()),
    }


def regions_of(contig, pos):
    """Runs of rows on one contig with no gap above 50 kb (tomato1's regions are far apart)."""
    brk = np.where((contig[1:] != contig[:-1]) | (np.diff(pos) > 50_000))[0] + 1
    b = np.concatenate([[0], brk, [len(pos)]])
    return list(zip(b[:-1], b[1:]))


def main(x3_npz, x3_params, full_npz, full_params, out):
    """Full depth first (its truth kept as small arrays), then 3 reads: one set in memory at a time."""
    t0 = time.time()
    grid = sl.make_grid()
    sx = [str(s) for s in np.load(x3_npz)["samples"]]

    # ---- full depth: genome-wide fit, then each row's confident genotypes
    df, sf, mf, Ff = load(full_npz, full_params)
    common = [s for s in sx if s in set(sf)]
    of = np.array([sf.index(s) for s in common])
    Ff = Ff[of]
    gf = genome_fit(df, mf, Ff, of, grid)
    print(f"{len(common)} samples in both sets; full depth: F median {np.median(Ff):.3f}, theory "
          f"{np.round(gf[1], 3).tolist()} c {gf[3]}, {time.time() - t0:.0f}s", flush=True)
    # truth as arrays, rows sorted by (contig, position): no per-row Python objects
    ctg_code = {c: i for i, c in enumerate(np.unique(df["contig"]))}
    key_f = np.array([ctg_code[c] for c in df["contig"]], np.int64) * 10 ** 10 + df["position"]
    truth_f = np.zeros((len(key_f), len(common)), np.int8)
    known_f = np.zeros((len(key_f), len(common)), bool)
    for r0, r1 in regions_of(df["contig"], df["position"]):
        rows = np.arange(r0, r1)
        pf = sl.genotype_posteriors(gl_rows(df, mf, rows, of), Ff, grid, gf[2])
        truth_f[r0:r1] = pf.argmax(axis=2)
        known_f[r0:r1] = pf.max(axis=2) >= 0.99
    order = np.argsort(key_f)
    key_f, truth_f, known_f, alt_f = key_f[order], truth_f[order], known_f[order], df["alt"][order]
    del df, order
    print(f"truth built, {len(key_f)} rows, {time.time() - t0:.0f}s", flush=True)

    # ---- 3 reads
    dx, sx, mx, Fx = load(x3_npz, x3_params)
    ox = np.array([sx.index(s) for s in common])
    Fx = Fx[ox]
    gx = genome_fit(dx, mx, Fx, ox, grid)
    print(f"3 reads: F median {np.median(Fx):.3f}, theory {np.round(gx[1], 3).tolist()} c {gx[3]}, "
          f"{time.time() - t0:.0f}s", flush=True)
    res = {"samples": len(common), "genome_x3_theory": gx[1].tolist(), "genome_x3_c": gx[3],
           "genome_full_theory": gf[1].tolist(), "genome_full_c": gf[3], "windows": []}
    contig, pos = dx["contig"], dx["position"]
    for r0, r1 in regions_of(contig, pos):
        rows = np.arange(r0, r1)
        kx = np.array([ctg_code.get(c, -1) for c in contig[rows]], np.int64) * 10 ** 10 + pos[rows]
        j = np.clip(np.searchsorted(key_f, kx), 0, len(key_f) - 1)
        ok = (key_f[j] == kx) & (alt_f[j] == dx["alt"][rows])
        rows, j = rows[ok], j[ok]
        if len(rows) < 100:
            continue
        truth, known = truth_f[j], known_f[j]
        w = dx["weight"][rows].astype(np.float64)
        glx = gl_rows(dx, mx, rows, ox)
        L = sl.site_loglik(glx, Fx, grid)
        wt, xt = sl.fit_parametric("theory", L, w, grid)
        wb, cb = sl.fit_blend(L, w, gx[2], return_c=True, split="alternate")
        row = {"contig": str(contig[r0]), "start": int(pos[r0]), "end": int(pos[r1 - 1]) + 1,
               "rows": int(len(rows)), "variable_rows": int(((truth > 0) & known).any(axis=1).sum()),
               "window_theory": xt.tolist(), "window_c": cb, "calls": {}}
        for name, spec in (("genome_theory", gx[0]), ("genome_blend", gx[2]),
                           ("window_theory", wt), ("window_blend", wb)):
            row["calls"][name] = score(sl.genotype_posteriors(glx, Fx, grid, spec), truth, known, w)
        res["windows"].append(row)
        print(f"{row['contig']}:{row['start']}-{row['end']}: {row['rows']} rows, "
              f"{row['variable_rows']} variable, c {cb}, {time.time() - t0:.0f}s", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh)
    res["seconds"] = time.time() - t0
    with open(out, "w") as fh:
        json.dump(res, fh)


if __name__ == "__main__":
    main(*sys.argv[1:6])
