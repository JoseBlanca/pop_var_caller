"""Sites where each genetic group carries its own minor allele: per-group shares against the
cohort's (`calling_multiallelic_posterior.md` §7.2).

    uv run --no-project --with numpy --with scipy python private_minors.py

Group 1, 40 samples: A 70%, b 30%, no c. Group 2, 10 samples: A 70%, c 30%, no b. Half of each
group at F = 0.99. Reads with 1% sequencing errors to any other base. F_ST 0.79 in the integral.
"""

import numpy as np

import proto
import proto_groups as pg


def main():
    alpha = np.array([4.75, 0.0054, 0.0054])
    z = pg.grid()
    pairs = proto.genotype_pairs(3)
    Q = np.zeros((50, 2))
    Q[:40, 0] = 1
    Q[40:, 1] = 1
    F = np.zeros(50)
    F[:20] = 0.99
    F[40:45] = 0.99
    freqs = np.array([[0.7, 0.3, 0.0], [0.7, 0.0, 0.3]])
    for depth in (2, 3, 5, 10):
        rng = np.random.default_rng(int(depth) * 7)
        tally = {}
        for _ in range(100):
            fr = Q @ freqs
            ibd = rng.random(50) < F
            h1 = np.array([rng.choice(3, p=fr[j]) for j in range(50)])
            h2 = np.where(ibd, h1, np.array([rng.choice(3, p=fr[j]) for j in range(50)]))
            d = rng.poisson(depth, 50)
            L, truth, seen = proto.reads_to_likelihoods(rng, h1, h2, d, np.array([], dtype=int))
            if not seen:
                continue
            arms = pg.call_site(dict(L=L, F=F, Q=Q), alpha, 0.79, z)
            covered = d > 0
            for name, post in arms.items():
                call = post.argmax(axis=1)
                wrong = (call != truth) & covered
                extra = np.array([bool(set(pairs[x]) - set(pairs[t])) for x, t in zip(call, truth)]) & covered
                t = tally.setdefault(name, [0, 0, 0, 0])
                t[0] += int(wrong[:40].sum())
                t[1] += int(wrong[40:].sum())
                t[2] += int(extra.sum())
                t[3] += int(covered.sum())
        print(f"{depth}x, 100 sites: " + "  ".join(
            f"{k}: wrong {v[0]} in group 1 + {v[1]} in group 2 (false allele {v[2]})" for k, v in tally.items())
            + f"  of {tally['loop_groups'][3]}", flush=True)


if __name__ == "__main__":
    main()
