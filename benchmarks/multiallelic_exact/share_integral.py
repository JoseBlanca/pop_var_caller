"""Each minor allele's share from its own leave-one-out integral: a prototype of the fix to the
"major against the rest" method that `calling_multiallelic_posterior.md` §8 lists as "doubt that a
minor allele exists".

    uv run --no-project --with numpy --with scipy python share_integral.py sim <samples> <depth> [seed] [alpha_alt]
    uv run --no-project --with numpy --with scipy python share_integral.py vcf <calls.vcf> [alpha_ref,alpha_alt] [F]

**What is wrong with the built method.** It splits the minor frequency `u` among the minor alleles
with shares that treat the other samples' expected copies as counted copies: sample i's shares are
a Dirichlet with `β_b = α_b + C_b − c_i(b)`. Thirteen samples each half-likely to carry `T` then
make "`T` has about seven copies", and nothing says "or `T` is not there". The exact posterior
integrates over `T`'s share with the seed's Beta prior, which at a small `α` puts most of its mass
near zero, and keeps it there unless the reads are strong. The built method agrees with it on
tomato315 only because its preliminary pass, five passes from the seed, has not converged.

**What this does instead** (`shares`):

1. The preliminary pass as built, for a first set of shares `s̄` and the major allele.
2. The integral over `u` at `s̄`, as built, for the cohort's posterior mean `ū`.
3. **For each minor allele b, a one-dimensional integral over its share `v_b`** of the minor
   frequency, prior `Beta(α_b, Σ_{c≠b} α_c)` (the Dirichlet's own marginal), `u` held at `ū` and
   the other minor alleles splitting `1 − v_b` in proportion to `s̄`. From the cohort posterior:
   new shares `s*` (the posterior means, normalised to sum to one).
4. The integral over `u` again, at `s*`: each sample's leave-one-out `E[u]`, `E[u²]`.
5. Step 3 again at the new `ū`, leave-one-out this time: each sample's `E[s_b]`, `E[s_b²]`.
6. The prior from those moments, as built: `E[p_M p_b] = (E[u] − E[u²]) E[s_b]`,
   `E[p_b p_c] = E[u²] E[s_b s_c]`.

At three alleles step 3 is exact in `v` given `u`; the only approximation left is holding `u` at
its mean while integrating `v`. At four or more each minor allele's share is taken against the
rest of the minor frequency, and `E[s_b s_c]` for two minor alleles is filled so each row sums to
`E[s_b]`.
"""

import json
import os
import sys
import time

import numpy as np

import proto
from proto import (Genotypes, beta_cells, coarse_edges, refined_edges, log_safe,
                   total_log_evidence, preliminary_copies, genotype_pairs)


def u_integral(gt, L, F, alpha, shares):
    """The integral over u with the minor alleles split by `shares` (allele 0 the major).
    → each sample's leave-one-out E[u], E[u²], and the cohort's posterior mean of u."""
    minor = np.arange(1, gt.k)

    def points(z):
        u, uc, mu = beta_cells(alpha[minor].sum(), alpha[0], z)
        p = np.concatenate([uc[:, None], u[:, None] * shares[None, :]], axis=1)
        return u, p, log_safe(mu)

    u, p, lp = points(coarse_edges())
    post = lp + total_log_evidence(gt, L, F, p)
    u, p, lp = points(refined_edges(np.exp(post - post.max())))
    T = total_log_evidence(gt, L, F, p)
    whole = np.exp(lp + T - (lp + T).max())
    u_bar = float(whole @ u / whole.sum())
    lm = log_safe(gt.marginals(L, F, p))
    lw = (lp + T)[None, :] - lm
    w = np.exp(lw - lw.max(axis=1, keepdims=True))
    w /= w.sum(axis=1, keepdims=True)
    return w @ u, w @ u ** 2, u_bar


def share_integral(gt, L, F, alpha, u_bar, shares, b):
    """The integral over minor allele b's share v of the minor frequency, u held at u_bar, the
    other minor alleles splitting 1 − v in proportion to `shares`.
    → each sample's leave-one-out E[v], E[v²], and the cohort's posterior mean of v."""
    k = gt.k
    others = [c for c in range(1, k) if c != b]
    rest = np.array([shares[c - 1] for c in others])
    rest = rest / rest.sum() if rest.sum() > 0 else np.full(len(others), 1.0 / len(others))
    a_rest = sum(alpha[c] for c in others)

    def points(z):
        v, vc, mv = beta_cells(alpha[b], a_rest, z)
        p = np.zeros((len(v), k))
        p[:, 0] = 1 - u_bar
        p[:, b] = u_bar * v
        for c, r in zip(others, rest):
            p[:, c] = u_bar * vc * r
        return v, p, log_safe(mv)

    v, p, lp = points(coarse_edges())
    post = lp + total_log_evidence(gt, L, F, p)
    v, p, lp = points(refined_edges(np.exp(post - post.max())))
    T = total_log_evidence(gt, L, F, p)
    whole = np.exp(lp + T - (lp + T).max())
    v_bar = float(whole @ v / whole.sum())
    lm = log_safe(gt.marginals(L, F, p))
    lw = (lp + T)[None, :] - lm
    w = np.exp(lw - lw.max(axis=1, keepdims=True))
    w /= w.sum(axis=1, keepdims=True)
    return w @ v, w @ v ** 2, v_bar


def shares_method(L, F, alpha, passes=5):
    """Allele 0 the major. → posteriors (N, G)."""
    k = len(alpha)
    gt = Genotypes(k)
    minor = np.arange(1, k)
    per_sample = preliminary_copies(gt, L, F, alpha, passes)
    c = per_sample[:, minor].sum(axis=0)
    s_bar = (alpha[minor] + c) / (alpha[minor].sum() + c.sum())
    _, _, u_bar = u_integral(gt, L, F, alpha, s_bar)
    s_star = np.array([share_integral(gt, L, F, alpha, u_bar, s_bar, b)[2] for b in minor])
    s_star = s_star / s_star.sum()
    Eu, Eu2, u_bar = u_integral(gt, L, F, alpha, s_star)
    N = len(L)
    Es = np.empty((N, k - 1))
    Es2 = np.empty((N, k - 1))
    for i, b in enumerate(minor):
        Es[:, i], Es2[:, i], _ = share_integral(gt, L, F, alpha, u_bar, s_star, b)
    if k == 3:
        # One share: s_2 = 1 − s_1, exactly.
        Es[:, 1] = 1 - Es[:, 0]
        Es2[:, 1] = 1 - 2 * Es[:, 0] + Es2[:, 0]
        Ess = np.empty((N, 2, 2))
        Ess[:, 0, 0], Ess[:, 1, 1] = Es2[:, 0], Es2[:, 1]
        Ess[:, 0, 1] = Ess[:, 1, 0] = Es[:, 0] - Es2[:, 0]
    else:
        total = Es.sum(axis=1, keepdims=True)
        Es = Es / total
        Es2 = Es2 / total ** 2
        Ess = np.empty((N, k - 1, k - 1))
        for i in range(k - 1):
            off = np.delete(np.arange(k - 1), i)
            spare = np.maximum(Es[:, i] - Es2[:, i], 0)
            Ess[:, i, i] = Es2[:, i]
            Ess[:, i, off] = spare[:, None] * Es[:, off] / Es[:, off].sum(axis=1, keepdims=True)
        Ess = 0.5 * (Ess + Ess.transpose(0, 2, 1))
    Ep = np.concatenate([(1 - Eu)[:, None], Eu[:, None] * Es], axis=1)
    Epp = np.empty((N, len(gt.pairs)))
    for g, (a, b) in enumerate(gt.pairs):
        if a == 0 and b == 0:
            Epp[:, g] = 1 - 2 * Eu + Eu2
        elif a == 0:
            Epp[:, g] = (Eu - Eu2) * Es[:, b - 1]
        else:
            Epp[:, g] = Eu2 * Ess[:, a - 1, b - 1]
    out = L * gt.prior(F, Epp, Ep)
    return out / out.sum(axis=1, keepdims=True)


def arms_at(L, F, alpha):
    """Every arm at one three-allele site, in the input's genotype order: the exact posterior,
    the built method, the built method with its preliminary pass converged, the share integrals
    (with the built and the converged preliminary pass), and the loop."""
    gt = Genotypes(3)
    per_sample = preliminary_copies(gt, L, F, alpha)
    major = int(np.argmax(per_sample.sum(axis=0)))
    order = [major] + [a for a in range(3) if a != major]
    Lr, ar, idx, _ = proto.reorder(L, alpha, order)
    back = np.argsort(idx)
    out = {"exact": proto.exact3(Lr, F, ar)[0][:, back]}
    built_passes = proto.preliminary_copies

    def converged(gt_, L_, F_, alpha_, passes=5):
        return built_passes(gt_, L_, F_, alpha_, 200)

    out["built"] = proto.collapse(Lr, F, ar)[:, back]
    proto.preliminary_copies = converged
    try:
        out["built_converged"] = proto.collapse(Lr, F, ar)[:, back]
    finally:
        proto.preliminary_copies = built_passes
    out["shares"] = shares_method(Lr, F, ar)[:, back]
    out["shares_converged"] = shares_method(Lr, F, ar, passes=200)[:, back]
    out["loop"] = proto.frequency_loop(L, F, alpha)
    return out


ARMS = ("built", "built_converged", "shares", "shares_converged", "loop")


def run_sim(N, depth, seed, alpha):
    rng = np.random.default_rng(seed)
    sites = int(os.environ.get("ME_SITES", 25))
    F = np.where(np.arange(N) % 2 == 0, 0.99, 0.0)
    pairs = genotype_pairs(3)
    total = {}
    for scenario in proto.SCENARIOS:
        made = 0
        while made < sites:
            L, truth, d, all_seen = proto.simulate_site(rng, N, depth, F, scenario)
            if not all_seen:
                continue
            made += 1
            arms = arms_at(L, F, alpha)
            covered = d > 0
            for key in (scenario, "all"):
                t = total.setdefault(key, {"genotypes": 0})
                t["genotypes"] += int(covered.sum())
                for name, post in arms.items():
                    call = post.argmax(axis=1)
                    t.setdefault(("wrong", name), 0)
                    t[("wrong", name)] += int(((call != truth) & covered).sum())
                    extra = np.array([bool(set(pairs[c]) - set(pairs[x])) for c, x in zip(call, truth)])
                    t.setdefault(("false_allele", name), 0)
                    t[("false_allele", name)] += int((extra & covered).sum())
                    if name != "exact":
                        t.setdefault(("vs_exact", name), 0)
                        t[("vs_exact", name)] += int((call != arms["exact"].argmax(axis=1)).sum())
    return total


def print_sim(N, depth, alpha, total):
    for key, t in total.items():
        names = ("exact",) + ARMS
        print(f"{N} samples {depth}x alpha_alt {alpha[1]:.4g} {key:17s} genotypes {t['genotypes']:6d}"
              f"  wrong " + " ".join(f"{n}={t[('wrong', n)]}" for n in names)
              + "  | false allele " + " ".join(f"{n}={t[('false_allele', n)]}" for n in names)
              + "  | differ from exact " + " ".join(f"{n}={t[('vs_exact', n)]}" for n in ARMS),
              flush=True)


def run_vcf(path, alpha, F_value):
    counts = {n: 0 for n in ARMS}
    calls = sites = 0
    worst = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f[4].split(",")) != 2 or "STR" in f[7].split(";"):
            continue
        keys = f[8].split(":")
        pi = keys.index("PL")
        L = []
        for s in f[9:]:
            v = s.split(":")
            pl = v[pi] if pi < len(v) else "."
            L.append(np.zeros(6) if pl.startswith(".") else -np.array([float(x) for x in pl.split(",")]) / 10)
        L = 10 ** np.array(L)
        L /= L.max(axis=1, keepdims=True)
        informative = np.ptp(L, axis=1) > 0
        F = np.full(len(L), F_value)
        arms = arms_at(L, F, alpha)
        exact = arms["exact"][informative].argmax(axis=1)
        here = {n: int((arms[n][informative].argmax(axis=1) != exact).sum()) for n in ARMS}
        for n in ARMS:
            counts[n] += here[n]
        calls += int(informative.sum())
        sites += 1
        if max(here.values()) >= 3:
            worst.append((int(f[1]), here))
    print(f"{os.path.basename(os.path.dirname(path))}: {sites} three-allele sites, {calls} calls; "
          f"calls differing from exact: {counts}")
    for w in worst:
        print("   ", w)
    return counts


def main():
    mode = sys.argv[1]
    t0 = time.time()
    if mode == "sim":
        N, depth = int(sys.argv[2]), float(sys.argv[3])
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 11
        alpha_alt = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0054
        alpha_ref = 4.75 if alpha_alt > 0.001 else 1.0
        alpha = np.array([alpha_ref, alpha_alt, alpha_alt])
        print_sim(N, depth, alpha, run_sim(N, depth, seed, alpha))
    else:
        alpha_ref, alpha_alt = (float(x) for x in (sys.argv[3] if len(sys.argv) > 3 else "1,0.0005").split(","))
        F = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
        run_vcf(sys.argv[2], np.array([alpha_ref, alpha_alt, alpha_alt]), F)
    print(f"seconds {time.time() - t0:.0f}")


if __name__ == "__main__":
    main()
