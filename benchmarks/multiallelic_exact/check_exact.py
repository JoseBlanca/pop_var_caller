"""Checks proto.py's grid integral against a closed form, for a few samples.

With n samples the product of their terms m_j(p) is a polynomial in (p_0, p_1, p_2); each monomial
integrates against the Dirichlet(α) in closed form, E[Π p_a^{k_a}] = Π Γ(α_a + k_a)/Γ(α_a) ·
Γ(A)/Γ(A + Σk). So the leave-one-out posterior is exact with no grid at all.

    uv run --no-project --with numpy --with scipy python check_exact.py
"""

from collections import defaultdict

import numpy as np
from scipy.special import gammaln

import proto


def poly_mul(a, b):
    out = defaultdict(float)
    for ka, va in a.items():
        for kb, vb in b.items():
            out[tuple(x + y for x, y in zip(ka, kb))] += va * vb
    return out


def unit(a):
    e = [0, 0, 0]
    e[a] = 1
    return tuple(e)


def sample_poly(Lrow, F, pairs):
    """m_j(p) as a polynomial: Σ_g L(g) P(g | p, F)."""
    out = defaultdict(float)
    for g, (a, b) in enumerate(pairs):
        if a == b:
            out[tuple(2 * x for x in unit(a))] += Lrow[g] * (1 - F)
            out[unit(a)] += Lrow[g] * F
        else:
            out[tuple(x + y for x, y in zip(unit(a), unit(b)))] += Lrow[g] * 2 * (1 - F)
    return out


def dirichlet_moment(alpha, k):
    A = alpha.sum()
    return np.exp(sum(gammaln(alpha[a] + k[a]) - gammaln(alpha[a]) for a in range(3))
                  + gammaln(A) - gammaln(A + sum(k)))


def exact_closed(L, F, alpha):
    pairs = proto.genotype_pairs(3)
    N = len(L)
    out = np.empty_like(L)
    for i in range(N):
        poly = {(0, 0, 0): 1.0}
        for j in range(N):
            if j != i:
                poly = poly_mul(poly, sample_poly(L[j], F[j], pairs))
        Z = sum(v * dirichlet_moment(alpha, k) for k, v in poly.items())
        for g, (a, b) in enumerate(pairs):
            pg = sample_poly(np.eye(len(pairs))[g], F[i], pairs)  # P(g | p, F_i) itself
            num = sum(v * dirichlet_moment(alpha, k) for k, v in poly_mul(poly, pg).items())
            out[i, g] = L[i, g] * num / Z
    return out / out.sum(axis=1, keepdims=True)


def main():
    rng = np.random.default_rng(3)
    worst = 0.0
    for case in range(12):
        N = int(rng.integers(1, 6))
        depth = [3, 10, 30][case % 3]
        F = np.where(np.arange(N) % 2 == 0, 0.99, 0.0)
        scenario = list(proto.SCENARIOS)[case % 4]
        L, *_ = proto.simulate_site(rng, N, depth, F, scenario)
        for alpha in (np.array([4.75, 0.0054, 0.0054]), np.array([1.0, 0.3, 0.2])):
            ref = exact_closed(L, F, alpha)
            grid, _ = proto.exact3(L, F, alpha)
            d = np.abs(grid - ref).max()
            worst = max(worst, d)
            print(f"case {case}: {N} samples {depth}x {scenario:17s} α {alpha}  largest difference {d:.2e}")
    print(f"worst {worst:.2e}")


if __name__ == "__main__":
    main()
