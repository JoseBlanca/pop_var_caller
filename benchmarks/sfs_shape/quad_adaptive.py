"""Quadrature points placed by each site's own frequency posterior.

The exact leave-one-out posterior integrates, for each sample i and genotype g,

    ∫ Beta(p; α_alt, α_ref) · Π_{j≠i} m_j(p) · P(g | p, F_i) dp,   m_j(p) = Σ_g P(g | p, F_j) L_j(g).

A fixed set of points (grid or Gauss–Jacobi) fails at large cohorts because the cohort's posterior over
p is a peak far narrower than the spacing. Here the points are chosen per site, shared by every sample
at the site (so leaving one out stays a subtraction), in z = logit(p):

1. Ends. [0, p_e] and [1 − p_e, 1], p_e = END_COPIES / (2n), by Gauss–Jacobi with the Beta's own
   singular factor as weight (p^(α_alt − 1) at 0, (1 − p)^(α_ref − 1) at 1). The Beta's pile-up against
   zero, most of its mass, is here.
2. Peak. Newton's method on the cohort's log posterior in z, from the best coarse point, gives the mode
   z* and its width σ; WINDOW_NODES Gauss–Legendre points cover z* ± WINDOW_SIGMAS·σ.
3. The rest. [logit p_e, logit(1 − p_e)] is cut into COARSE_CELLS equal cells; each cell outside the
   window is integrated with 3 Gauss–Legendre points (its midpoint is one) and kept only if some sample's
   leave-one-out density reaches TOL of that sample's total at the cell or a neighbour.

m_j is a quadratic in p, A + B p + C p², so the cohort's derivatives for Newton are exact and cheap.
"""

import os

import numpy as np
from scipy.special import betaln, expit, logit, logsumexp, roots_jacobi

END_COPIES = float(os.environ.get("QA_END_COPIES", 0.01))
END_NODES = int(os.environ.get("QA_END_NODES", 4))
COARSE_CELLS = int(os.environ.get("QA_COARSE_CELLS", 12))
WINDOW_NODES = int(os.environ.get("QA_WINDOW_NODES", 24))
WINDOW_SIGMAS = float(os.environ.get("QA_WINDOW_SIGMAS", 7.0))
NEWTON_STEPS = 10
CELL_NODES = int(os.environ.get("QA_CELL_NODES", 3))
TOL = float(os.environ.get("QA_TOL", 1e-10))



def quad_coefficients(lik, F):
    """m_j(p) = A + B p + C p² for every sample: lik (N, 3) likelihoods (not logs), F (N,)."""
    L0, L1, L2 = lik[:, 0], lik[:, 1], lik[:, 2]
    A = L0
    B = -L0 * (2 - F) + 2 * (1 - F) * L1 + F * L2
    C = (1 - F) * (L0 - 2 * L1 + L2)
    return A, B, C


def log_m(A, B, C, p):
    """log m_j(p_k): (N, K)."""
    return np.log(np.maximum(A[:, None] + B[:, None] * p[None, :] + C[:, None] * p[None, :] ** 2, 1e-300))


def end_rules(n, a, b):
    """Nodes and log weights (Beta normalisation included) for [0, p_e] and [1 − p_e, 1]."""
    pe = min(0.25, END_COPIES / (2 * n))
    lB = betaln(a, b)
    x, w = roots_jacobi(END_NODES, 0.0, a - 1)        # weight (1 + x)^(a − 1)
    t = (1 + x) / 2
    p0 = pe * t
    lw0 = np.log(w) - a * np.log(2) + a * np.log(pe) + (b - 1) * np.log1p(-p0) - lB
    x, w = roots_jacobi(END_NODES, b - 1, 0.0)        # weight (1 − x)^(b − 1)
    s = (1 - x) / 2
    p1 = 1 - pe * s
    lw1 = np.log(w) - b * np.log(2) + b * np.log(pe) + (a - 1) * np.log(p1) - lB
    return pe, np.concatenate([p0, p1]), np.concatenate([lw0, lw1])


def gl_rule(z1, z2, k, a, b):
    """k Gauss–Legendre points on [z1, z2] in z; log weights include the Beta density and dp/dz."""
    x, w = np.polynomial.legendre.leggauss(k)
    z = 0.5 * (z1 + z2) + 0.5 * (z2 - z1) * x
    p = expit(z)
    lw = np.log(w * 0.5 * (z2 - z1)) + a * np.log(p) + b * np.log1p(-p) - betaln(a, b)
    return p, lw


def newton_mode(A, B, C, a, b, z0, z_lo, z_hi):
    """Mode of a·log p + b·log(1 − p) + Σ log m_j(p) in z, and the curvature there."""
    z = z0
    d2 = None
    steps = 0
    for _ in range(NEWTON_STEPS):
        steps += 1
        p = expit(z)
        m = A + B * p + C * p * p
        m = np.maximum(m, 1e-300)
        m1 = B + 2 * C * p
        S = (m1 / m).sum()
        S1 = ((2 * C * m - m1 * m1) / (m * m)).sum()
        q = p * (1 - p)
        d1 = a * (1 - p) - b * p + q * S
        d2 = -(a + b) * q + q * ((1 - 2 * p) * S + q * S1)
        if d2 < 0:
            step = -d1 / d2
        else:
            step = np.sign(d1) * 1.0
        step = float(np.clip(step, -2.0, 2.0))
        z = float(np.clip(z + step, z_lo, z_hi))
        if abs(step) < 1e-6:
            break
    return z, d2, steps


def site_nodes(lik, F, a, b):
    """Nodes p and log weights for one site, chosen from its cohort posterior."""
    n = lik.shape[0]
    A, B, C = quad_coefficients(lik, F)
    pe, p_end, lw_end = end_rules(n, a, b)
    z_lo, z_hi = logit(pe), logit(1 - pe)
    edges = np.linspace(z_lo, z_hi, COARSE_CELLS + 1)
    # every cell's 3 points, the middle one first used for the scan
    cell_p, cell_lw = [], []
    for k in range(COARSE_CELLS):
        p, lw = gl_rule(edges[k], edges[k + 1], CELL_NODES, a, b)
        cell_p.append(p)
        cell_lw.append(lw)
    mid_p = expit(0.5 * (edges[:-1] + edges[1:]))
    lm_mid = log_m(A, B, C, mid_p)                                       # (N, cells)
    prior_mid = a * np.log(mid_p) + b * np.log1p(-mid_p)
    cohort_mid = lm_mid.sum(axis=0) + prior_mid
    z0 = logit(mid_p[int(cohort_mid.argmax())])
    zs, d2, steps = newton_mode(A, B, C, a, b, z0, z_lo, z_hi)
    window = None
    if d2 is not None and d2 < 0 and z_lo < zs < z_hi:
        sig = 1 / np.sqrt(-d2)
        w1, w2 = max(z_lo, zs - WINDOW_SIGMAS * sig), min(z_hi, zs + WINDOW_SIGMAS * sig)
        if w2 > w1:
            window = (w1, w2)
    # leave-one-out envelope at the cell midpoints, each sample against its own total
    # one-point mass of each cell: density at the midpoint times the cell's width in z
    lw_mid = np.log(edges[1] - edges[0]) + prior_mid - betaln(a, b)
    lm_end = log_m(A, B, C, p_end)
    loo_mid = lm_mid.sum(axis=0)[None, :] - lm_mid + lw_mid[None, :]    # Σ_{j≠i} log m_j + cell mass
    loo_end = lm_end.sum(axis=0)[None, :] - lm_end + lw_end[None, :]
    parts = [loo_mid, loo_end]
    if window is not None:
        p_w, lw_w = gl_rule(window[0], window[1], WINDOW_NODES, a, b)
        lm_w = log_m(A, B, C, p_w)
        parts.append(lm_w.sum(axis=0)[None, :] - lm_w + lw_w[None, :])
    total = logsumexp(np.concatenate(parts, axis=1), axis=1)            # (N,)
    env = (loo_mid - total[:, None]).max(axis=0)                         # (cells,)
    keep = env > np.log(TOL)
    keep = keep | np.roll(keep, 1) & (np.arange(COARSE_CELLS) > 0) | \
        np.roll(keep, -1) & (np.arange(COARSE_CELLS) < COARSE_CELLS - 1)
    nodes, lws = [p_end], [lw_end]
    if window is not None:
        nodes.append(p_w)
        lws.append(lw_w)
    for k in np.flatnonzero(keep):
        c1, c2 = edges[k], edges[k + 1]
        if window is None or c2 <= window[0] or c1 >= window[1]:
            nodes.append(cell_p[k])
            lws.append(cell_lw[k])
            continue
        for s1, s2 in ((c1, window[0]), (window[1], c2)):   # the parts of the cell outside the window
            if s2 - s1 > 1e-9:
                p, lw = gl_rule(s1, s2, CELL_NODES, a, b)
                nodes.append(p)
                lws.append(lw)
    # extra work beyond the final points: scan midpoints of dropped cells, plus Newton passes
    # (each one pass over the samples, about the cost of evaluating one point)
    extra = int((~keep).sum()) + steps
    if window is not None and CELL_NODES % 2 == 1:
        extra += int(sum(1 for k in np.flatnonzero(keep)
                         if not (edges[k + 1] <= window[0] or edges[k] >= window[1])))
    return np.concatenate(nodes), np.concatenate(lws), extra


def posteriors(gl, F, a_ref, a_alt):
    """(S, N, 3) leave-one-out genotype posteriors with per-site points; also the points used per site."""
    S, N, _ = gl.shape
    out = np.empty((S, N, 3))
    used = np.empty(S, dtype=int)
    extra = np.empty(S, dtype=int)
    a, b = a_alt, a_ref
    for s in range(S):
        g = gl[s] - gl[s].max(axis=1, keepdims=True)
        lik = np.exp(g)
        p, lw, extra[s] = site_nodes(lik, F, a, b)
        used[s] = len(p)
        A, B, C = quad_coefficients(lik, F)
        lm = log_m(A, B, C, p)                                    # (N, K)
        loo = lm.sum(axis=0)[None, :] - lm + lw[None, :]
        e = np.exp(loo - loo.max(axis=1, keepdims=True))          # (N, K)
        f = p[None, :]
        Fi = F[:, None]
        gp0 = (1 - f) ** 2 * (1 - Fi) + (1 - f) * Fi
        gp1 = 2 * f * (1 - f) * (1 - Fi)
        gp2 = f ** 2 * (1 - Fi) + f * Fi
        prior_g = np.stack([(e * gp0).sum(1), (e * gp1).sum(1), (e * gp2).sum(1)], axis=1)
        post = lik * prior_g
        out[s] = post / post.sum(axis=1, keepdims=True)
    return out, used, extra
