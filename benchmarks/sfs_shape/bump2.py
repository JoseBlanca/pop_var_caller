"""Where a cohort's high-frequency sites sit, and which samples match the reference there.

    uv run --no-project --with numpy --with scipy python bump2.py <in.npz> <eval.json> <params.toml> <region_bp>

Uses the positions kept whole (dump_psps.py) and the genome-wide blend fitted by evaluate.py. A site
is *high-frequency* when its posterior mean non-reference frequency is above 0.8. At each such site a
sample *matches the reference* when it has at least 2 reference reads and no non-reference read.

The test between the two causes of the bump:
- the reference carries a rare haplotype in a region: the high-frequency sites cluster there, and the
  same few samples match the reference at most of them;
- some samples carry an introgression: those samples are the far ones, and the high-frequency sites
  are where the others are many (no fixed minority matches the reference).
"""
import json, sys
import numpy as np

import evaluate as ev
import sfslib as sl

inp, evj, params, bp = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
d = sl.load_cohort(inp, params)
w1 = d["weight"] == 1
for k in ("gl", "gl_noisy"):
    if k in d:
        d[k] = d[k][w1]
counts = np.load(inp)["counts"][w1]
pos = d["position"][w1].astype(np.int64); contig = d["contig"][w1]; samples = list(d["samples"])
grid = sl.make_grid()
F = ev.estimate_F(d["gl"][::3], grid)
L = sl.site_loglik_mixture(d, F, grid)
wb = np.array(json.load(open(evj))["weights"]["blend"])
lw = np.log(np.maximum(wb, 1e-300))
pf = np.exp(L + lw - sl.logsumexp(L + lw, axis=1, keepdims=True))
mean_f = pf @ grid["nodes"]
hi = mean_f > 0.8
print(f"positions kept whole: {len(pos)}; high-frequency (posterior mean f > 0.8): {hi.sum()}")
key = np.char.add(np.char.add(contig.astype(str), ":"), (pos // bp).astype(str))
ks, inv, cnt = np.unique(key[hi], return_inverse=True, return_counts=True)
order = np.argsort(-cnt)
print(f"regions of {bp // 1000} kb with any: {len(ks)}; median per such region {np.median(cnt):.0f}; "
      f"top 5 hold {cnt[order[:5]].sum()} of {cnt.sum()}")
match = (counts[:, :, 0] >= 2) & (counts[:, :, 2] == 0)  # (sites, N)
for r in order[:8]:
    m = np.where(hi)[0][inv == r]
    share = match[m].mean(axis=0)
    top = np.argsort(-share)[:12]
    n_mostly = int((share >= 0.5).sum())
    print(f"{ks[r]}: {cnt[r]} sites; samples matching the reference at >=half of them: {n_mostly}; "
          f"top: " + ", ".join(f"{samples[j]}={share[j]:.2f}" for j in top if share[j] >= 0.3))
# Outside the top regions: how many samples match the reference at a typical high-frequency site
rest = np.isin(key, ks[order[:5]], invert=True) & hi
nm = match[rest].sum(axis=1)
print(f"elsewhere ({rest.sum()} sites): samples matching the reference per site: median {np.median(nm):.0f}, "
      f"quartiles {np.quantile(nm, 0.25):.0f}–{np.quantile(nm, 0.75):.0f}")
# how often the same samples recur: for sites elsewhere, the share of sites at which each sample matches
share_rest = match[rest].mean(axis=0)
print("elsewhere, the samples that match most often: " +
      ", ".join(f"{samples[j]}={share_rest[j]:.2f}" for j in np.argsort(-share_rest)[:10]))
