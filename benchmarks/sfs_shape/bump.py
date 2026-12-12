"""Where the high-frequency end of a cohort's spectrum comes from: the reference or the samples.

    uv run --no-project --with numpy --with scipy python bump.py <in.npz> <out prefix> [region_bp]

For every region (default 200 kb) and every sample, the sample's distance from the reference: the
expected number of non-reference copies per kb, from its posterior genotypes under the cohort's
genome-wide empirical spectrum (inbreeding coefficients estimated as in evaluate.py). And per region,
the share of the region's variable sites whose posterior mean cohort frequency is above 0.8.

Two causes give two patterns:
- the reference carries a foreign haplotype in the region: every sample is far from the reference;
- some samples carry a foreign haplotype: only those samples are far from it.

Writes <prefix>.regions.tsv (one line a region) and <prefix>.distance.npz (samples × regions).
"""

import sys

import numpy as np

import evaluate as ev
import sfslib as sl


def main(inp, prefix, region_bp=200000):
    d = np.load(inp)
    gl = d["gl"].astype(np.float64)
    pos = d["position"].astype(np.int64)
    contig = d["contig"]
    samples = d["samples"]
    grid = sl.make_grid()
    F = ev.estimate_F(gl[::3], grid)
    L = sl.site_loglik(gl, F, grid)
    w = sl.fit_empirical(L, np.ones(len(pos)), grid)
    post = sl.genotype_posteriors(gl, F, grid, w)
    alt_copies = post[:, :, 1] + 2 * post[:, :, 2]  # (S, N)
    lw = np.log(np.maximum(w, 1e-300))
    pf = np.exp(L + lw - sl.logsumexp(L + lw, axis=1, keepdims=True))
    mean_f = pf @ grid["nodes"]
    variable = 1 - pf[:, 0]
    region_key = np.char.add(np.char.add(contig.astype(str), ":"), (pos // region_bp).astype(str))
    keys, inv = np.unique(region_key, return_inverse=True)
    order = np.lexsort(((np.array([int(k.split(":")[1]) for k in keys])),
                        np.array([k.split(":")[0] for k in keys])))
    dist = np.zeros((len(samples), len(keys)))
    lines = ["region\tvariable_sites\thigh_freq_share\tmid_freq_share\tdist_min\tdist_q10\tdist_median"
             "\tdist_q90\tsamples_near_ref"]
    span_kb = np.zeros(len(keys))
    for r in range(len(keys)):
        m = inv == r
        span_kb[r] = max(1.0, (pos[m].max() - pos[m].min()) / 1000)
        dist[:, r] = alt_copies[m].sum(axis=0) / span_kb[r]
    for r in order:
        m = inv == r
        v = variable[m].sum()
        hi = (variable[m] * (mean_f[m] > 0.8)).sum() / max(v, 1e-9)
        mid = (variable[m] * ((mean_f[m] > 0.2) & (mean_f[m] <= 0.8))).sum() / max(v, 1e-9)
        q = np.quantile(dist[:, r], [0, 0.1, 0.5, 0.9])
        near = int((dist[:, r] < 0.2 * q[2]).sum()) if q[2] > 0 else 0
        lines.append(f"{keys[r]}\t{v:.0f}\t{hi:.3f}\t{mid:.3f}\t{q[0]:.3f}\t{q[1]:.3f}\t{q[2]:.3f}"
                     f"\t{q[3]:.3f}\t{near}")
    open(prefix + ".regions.tsv", "w").write("\n".join(lines) + "\n")
    np.savez_compressed(prefix + ".distance.npz", distance=dist[:, order], regions=keys[order],
                        samples=samples, F=F, weights=w, nodes=grid["nodes"])
    print(f"{len(keys)} regions, {len(samples)} samples; F mean {F.mean():.2f}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *(int(x) for x in sys.argv[3:4]))
