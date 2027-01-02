"""The exact leave-one-out posterior at a site with three alleles, and the "major against the rest"
approximation: a Python prototype.

    uv run --no-project --with numpy --with scipy python proto.py sim <samples> <depth> [seed]
    uv run --no-project --with numpy --with scipy python proto.py vcf <calls.vcf> [inbreeding]

**What a sample's call needs.** A diploid genotype's probability given the allele frequencies p,
at inbreeding F, is a polynomial of degree two:

    P(a/a | p) = (1 − F) p_a² + F p_a,        P(a/b | p) = 2 (1 − F) p_a p_b.

So the leave-one-out prior of sample i needs only E[p_a] and E[p_a p_b] under the distribution of p
given every other sample, and its posterior is L_i(g) times that prior. Three ways of getting
those moments are compared:

- `exact`: the frequencies are a Dirichlet(α), split exactly (stick-breaking) into u, the total
  frequency of the two minor alleles, u ~ Beta(α_1 + α_2, α_major), and v, allele 1's share of it,
  v ~ Beta(α_1, α_2), independent. The integral over (u, v) is a product grid of cells on the logit
  scale, refined where the posterior sits; each cell's prior mass is exact (betainc).
- `collapse`: the owner's idea, kept proportional. One preliminary pass (a plug-in EM over every
  sample) gives each minor allele's expected copies. The minor alleles are then one allele: the
  integral is over u alone, every sample's evidence taken at the fixed shares s̄ (the copies plus
  the prior, over every sample). Sample i's own prior uses u's leave-one-out moments times the
  moments of a Dirichlet over the shares built from the copies of every *other* sample:
      E[p_b] = E[u] E[s_b],  E[p_b p_c] = E[u²] E[s_b s_c],  E[p_M p_b] = (E[u] − E[u²]) E[s_b].
  Works at any number of alleles.
- `collapse_equal`: the same with the minor frequency split equally and the shares held fixed
  (no spread): the owner's first form.

The approximations are judged against `exact` (largest difference in a genotype probability, calls
that change) and, on simulated data, against the truth.
"""

import json
import os
import sys
import time

import numpy as np
from scipy.special import betainc, expit, logit

F_LOW = 1e-8
COARSE_CELLS = int(os.environ.get("ME_COARSE", 64))
REFINE = int(os.environ.get("ME_REFINE", 24))
REGION_TAIL = 1e-13  # posterior mass a coarse cell must reach to be refined
CHUNK = 40  # samples per block in the two-dimensional sums
ERROR = 0.01


# ---------------------------------------------------------------- genotypes

def genotype_pairs(k):
    """Genotypes in VCF order: (a, b) with a <= b, index b(b+1)/2 + a."""
    return [(a, b) for b in range(k) for a in range(b + 1)]


class Genotypes:
    def __init__(self, k):
        self.k = k
        self.pairs = genotype_pairs(k)
        self.coef = np.array([1.0 if a == b else 2.0 for a, b in self.pairs])
        self.diag = np.array([self.pairs.index((a, a)) for a in range(k)])

    def features(self, p):
        """p: (P, k) → the products p_a p_b in genotype order (P, G)."""
        return np.stack([p[:, a] * p[:, b] for a, b in self.pairs], axis=1)

    def marginals(self, L, F, p):
        """m_j(p) = Σ_g L_j(g) P(g | p, F_j) for samples (N) at points (P) → (N, P)."""
        phi = self.features(p) * self.coef[None, :]
        return (1 - F)[:, None] * (L @ phi.T) + F[:, None] * (L[:, self.diag] @ p.T)

    def prior(self, F, Epp, Ep):
        """Genotype prior from the moments: Epp (N, G) = E[p_a p_b], Ep (N, k) = E[p_a] → (N, G)."""
        out = (1 - F)[:, None] * Epp * self.coef[None, :]
        out[:, self.diag] += F[:, None] * Ep
        return out


# ---------------------------------------------------------------- one-dimensional cells

def beta_cells(a, b, z_edges):
    """Nodes and exact Beta(a, b) masses: a point at 0 holding [0, first edge], one node per cell
    at its logit midpoint, a point at 1 holding [last edge, 1]. Masses near 1 from the upper tail,
    so nothing cancels."""
    edges = expit(z_edges)
    lower = betainc(a, b, edges)
    upper = betainc(b, a, expit(-z_edges))  # 1 − cdf, computed directly
    use_upper = edges[1:] > 0.5
    cell = np.where(use_upper, upper[:-1] - upper[1:], lower[1:] - lower[:-1])
    mass = np.concatenate([[lower[0]], np.maximum(cell, 0), [upper[-1]]])
    z_mid = 0.5 * (z_edges[:-1] + z_edges[1:])
    node = np.concatenate([[0.0], expit(z_mid), [1.0]])
    node_c = np.concatenate([[1.0], expit(-z_mid), [0.0]])  # 1 − node, exact
    return node, node_c, mass


def coarse_edges():
    return np.linspace(logit(F_LOW), logit(1 - F_LOW), COARSE_CELLS + 1)


def refined_edges(posterior_by_node):
    """Split every coarse cell (and two neighbours each side) whose posterior mass reaches
    REGION_TAIL of the total into REFINE cells. posterior_by_node is over the coarse nodes,
    end points included."""
    z = coarse_edges()
    interior = posterior_by_node[1:-1] / posterior_by_node.sum()
    keep = interior >= REGION_TAIL
    # an end point carrying mass pulls in the cells beside it
    if posterior_by_node[0] / posterior_by_node.sum() >= REGION_TAIL:
        keep[:2] = True
    if posterior_by_node[-1] / posterior_by_node.sum() >= REGION_TAIL:
        keep[-2:] = True
    grow = keep.copy()
    for s in (1, 2):
        grow[s:] |= keep[:-s]
        grow[:-s] |= keep[s:]
    out = [z[0]]
    for c in range(COARSE_CELLS):
        if grow[c]:
            out.extend(np.linspace(z[c], z[c + 1], REFINE + 1)[1:])
        else:
            out.append(z[c + 1])
    return np.array(out)


def log_safe(x):
    return np.log(np.maximum(x, 1e-300))


# ---------------------------------------------------------------- exact, three alleles

def exact_points(alpha, zu, zv):
    """Product grid over (u, v); alleles in the order (major, minor 1, minor 2)."""
    u, uc, mu = beta_cells(alpha[1] + alpha[2], alpha[0], zu)
    v, vc, mv = beta_cells(alpha[1], alpha[2], zv)
    U, V = np.meshgrid(np.arange(len(u)), np.arange(len(v)), indexing="ij")
    U, V = U.ravel(), V.ravel()
    p = np.stack([uc[U], u[U] * v[V], u[U] * vc[V]], axis=1)
    return p, log_safe(mu[U] * mv[V]), U, V, len(u), len(v)


def total_log_evidence(gt, L, F, p):
    T = np.zeros(len(p))
    for s in range(0, len(L), CHUNK):
        T += log_safe(gt.marginals(L[s:s + CHUNK], F[s:s + CHUNK], p)).sum(axis=0)
    return T


def loo_moments(gt, L, F, p, log_prior, T):
    """E[p_a p_b] and E[p_a] for every sample, leaving its own evidence out."""
    phi = gt.features(p)
    Epp = np.empty((len(L), len(gt.pairs)))
    Ep = np.empty((len(L), gt.k))
    for s in range(0, len(L), CHUNK):
        lm = log_safe(gt.marginals(L[s:s + CHUNK], F[s:s + CHUNK], p))
        lw = (log_prior + T)[None, :] - lm
        w = np.exp(lw - lw.max(axis=1, keepdims=True))
        z = w.sum(axis=1, keepdims=True)
        Epp[s:s + CHUNK] = (w @ phi) / z
        Ep[s:s + CHUNK] = (w @ p) / z
    return Epp, Ep


def exact3(L, F, alpha):
    """L: (N, 6) likelihoods, alleles (major, minor 1, minor 2). → posteriors (N, 6)."""
    gt = Genotypes(3)
    z = coarse_edges()
    p, lp, U, V, nu, nv = exact_points(alpha, z, z)
    post = lp + total_log_evidence(gt, L, F, p)
    w = np.exp(post - post.max())
    zu = refined_edges(np.bincount(U, w, nu))
    zv = refined_edges(np.bincount(V, w, nv))
    p, lp, *_ = exact_points(alpha, zu, zv)
    T = total_log_evidence(gt, L, F, p)
    Epp, Ep = loo_moments(gt, L, F, p, lp, T)
    out = L * gt.prior(F, Epp, Ep)
    return out / out.sum(axis=1, keepdims=True), len(p)


# ---------------------------------------------------------------- calling's frequency loop

def frequency_loop(L, F, alpha, threshold=1e-3, max_passes=50):
    """What pvc runs today at a site with more than two alleles: each sample's prior is the
    Dirichlet-multinomial at α plus the other samples' expected copies, iterated until the expected
    copies stop moving (pvc's threshold and pass limit), samples with no reads contributing none."""
    k = len(alpha)
    gt = Genotypes(k)
    copies = np.array([[(a == x) + (b == x) for a, b in gt.pairs] for x in range(k)], dtype=float)
    has = np.ptp(L, axis=1) > 0
    informative = max(1, int(has.sum()))
    post = L / L.sum(axis=1, keepdims=True)

    def step(post):
        e = (post @ copies.T) * has[:, None]  # (N, k)
        beta = alpha[None, :] + e.sum(axis=0)[None, :] - e
        B = beta.sum(axis=1, keepdims=True)
        Ep = beta / B
        Epp = np.stack([beta[:, a] * (beta[:, b] + (a == b)) for a, b in gt.pairs], axis=1) / (B * (B + 1))
        new = L * gt.prior(F, Epp, Ep)
        return new / new.sum(axis=1, keepdims=True)

    for _ in range(max_passes):
        new = step(post)
        moved = np.abs((new - post) @ copies.T * has[:, None]).sum(axis=0).max() / (2 * informative)
        post = new
        if moved < threshold:
            break
    return step(post)


# ---------------------------------------------------------------- major against the rest

def preliminary_copies(gt, L, F, alpha, passes=5):
    """A plug-in EM over every sample: each sample's expected copies of each allele (N, k)."""
    p = alpha / alpha.sum()
    copies = np.array([[(a == x) + (b == x) for a, b in gt.pairs] for x in range(gt.k)])  # (k, G)
    for _ in range(passes):
        pri = gt.prior(F, np.tile(gt.features(p[None])[0], (len(L), 1)), np.tile(p, (len(L), 1)))
        post = L * pri
        post /= post.sum(axis=1, keepdims=True)
        per_sample = post @ copies.T
        p = (alpha + per_sample.sum(axis=0)) / (alpha.sum() + per_sample.sum())
    return per_sample


def collapse(L, F, alpha, equal=False):
    """Any number of alleles, allele 0 the major. → posteriors (N, G)."""
    k = len(alpha)
    gt = Genotypes(k)
    minor = np.arange(1, k)
    if equal:
        share_all = np.full(k - 1, 1.0 / (k - 1))
    else:
        per_sample = preliminary_copies(gt, L, F, alpha)
        c = per_sample[:, minor].sum(axis=0)
        share_all = (alpha[minor] + c) / (alpha[minor].sum() + c.sum())

    def points(z):
        u, uc, mu = beta_cells(alpha[minor].sum(), alpha[0], z)
        p = np.concatenate([uc[:, None], u[:, None] * share_all[None, :]], axis=1)
        return u, p, log_safe(mu)

    u, p, lp = points(coarse_edges())
    post = lp + total_log_evidence(gt, L, F, p)
    u, p, lp = points(refined_edges(np.exp(post - post.max())))
    T = total_log_evidence(gt, L, F, p)
    lm = log_safe(gt.marginals(L, F, p))
    lw = (lp + T)[None, :] - lm
    w = np.exp(lw - lw.max(axis=1, keepdims=True))
    w /= w.sum(axis=1, keepdims=True)
    Eu, Eu2 = w @ u, w @ u ** 2

    N = len(L)
    if equal:
        Es = np.tile(share_all, (N, 1))
        Ess = np.einsum("nb,nc->nbc", Es, Es)
    else:
        beta = alpha[minor][None, :] + np.maximum(c[None, :] - per_sample[:, minor], 0)
        B = beta.sum(axis=1, keepdims=True)
        Es = beta / B
        Ess = np.einsum("nb,nc->nbc", beta, beta) / (B * (B + 1))[:, :, None]
        Ess[:, np.arange(k - 1), np.arange(k - 1)] += beta / (B * (B + 1))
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


# ---------------------------------------------------------------- one site, every arm

def reorder(L, alpha, order):
    """Relabel alleles so order[0] is allele 0: likelihood columns and α follow."""
    k = len(alpha)
    old = genotype_pairs(k)
    inv = {o: n for n, o in enumerate(order)}
    new_pairs = genotype_pairs(k)
    idx = []
    for a, b in new_pairs:
        oa, ob = order[a], order[b]
        idx.append(old.index((min(oa, ob), max(oa, ob))))
    return L[:, idx], alpha[list(order)], idx, inv


def call_site(L, F, alpha):
    """Every arm at one three-allele site. Returns posteriors in the input's genotype order."""
    gt = Genotypes(3)
    per_sample = preliminary_copies(gt, L, F, alpha)
    major = int(np.argmax(per_sample.sum(axis=0)))
    minors = [a for a in range(3) if a != major]
    order = [major] + minors
    Lr, ar, idx, _ = reorder(L, alpha, order)
    back = np.argsort(idx)
    out = {}
    t0 = time.time()
    ex, points = exact3(Lr, F, ar)
    out["exact"] = ex[:, back]
    t1 = time.time()
    out["collapse"] = collapse(Lr, F, ar)[:, back]
    t2 = time.time()
    out["collapse_equal"] = collapse(Lr, F, ar, equal=True)[:, back]
    out["loop"] = frequency_loop(L, F, alpha)
    return out, dict(exact_seconds=t1 - t0, collapse_seconds=t2 - t1, points=points, major=major)


# ---------------------------------------------------------------- simulation

SCENARIOS = {
    "common_and_rare": lambda r: (r.uniform(0.05, 0.4), r.uniform(0.002, 0.03)),
    "two_rare": lambda r: (r.uniform(0.005, 0.05), r.uniform(0.005, 0.05)),
    "two_common": lambda r: (r.uniform(0.1, 0.35), r.uniform(0.1, 0.35)),
    "common_and_noise": lambda r: (r.uniform(0.05, 0.4), 0.0),
    "noise_only": lambda r: (0.0, 0.0),
}
NOISE = 0.01  # share of reads turned into an allele nobody carries, where the site has one


def simulate_site(rng, N, depth, F, scenario):
    f1, f2 = SCENARIOS[scenario](rng)
    freq = np.array([1 - f1 - f2, f1, f2])
    if rng.random() < 0.2:  # sometimes an alternative allele is the major one
        freq = freq[rng.permutation(3)]
    ibd = rng.random(N) < F
    h1 = rng.choice(3, N, p=freq)
    h2 = np.where(ibd, h1, rng.choice(3, N, p=freq))
    d = rng.poisson(depth, N)
    L, truth, seen = reads_to_likelihoods(rng, h1, h2, d, np.flatnonzero(freq == 0))
    return L, truth, d, seen


def reads_to_likelihoods(rng, h1, h2, d, noise_alleles):
    """Reads drawn from each sample's two copies, with sequencing errors to any other base and,
    where some allele has frequency zero, NOISE of the reads turned into one of those alleles.
    → likelihoods (N, 6), the true genotypes, whether every allele was seen in some read."""
    N = len(h1)
    counts = np.zeros((N, 4))
    noise = NOISE if len(noise_alleles) else 0.0
    for j in range(N):
        for _ in range(d[j]):
            t = h1[j] if rng.random() < 0.5 else h2[j]
            x = t
            if rng.random() < ERROR:
                x = rng.choice([b for b in range(4) if b != t])
            elif noise and t not in noise_alleles and rng.random() < noise:
                x = noise_alleles[0] if len(noise_alleles) == 1 else rng.choice(noise_alleles)
            counts[j, x] += 1
    q = np.full((4, 3), ERROR / 3)
    q[np.arange(3), np.arange(3)] = 1 - ERROR
    pairs = genotype_pairs(3)
    logL = np.stack([counts @ np.log(0.5 * q[:, a] + 0.5 * q[:, b]) for a, b in pairs], axis=1)
    L = np.exp(logL - logL.max(axis=1, keepdims=True))
    truth = np.array([pairs.index((min(x, y), max(x, y))) for x, y in zip(h1, h2)])
    seen = counts[:, :3].sum(axis=0) > 0
    return L, truth, seen.all()


def compare(post, ref):
    diff = np.abs(post - ref).max(axis=1)
    return diff, post.argmax(axis=1) != ref.argmax(axis=1)


def run_sim(N, depth, seed):
    rng = np.random.default_rng(seed)
    sites = int(os.environ.get("ME_SITES", 25))
    alpha = np.array([4.75, 0.0054, 0.0054])  # tomato16's fitted seed, split as pvc splits it
    F = np.where(np.arange(N) % 2 == 0, 0.99, 0.0)
    rows = []
    for scenario in SCENARIOS:
        made = 0
        while made < sites:
            L, truth, d, all_seen = simulate_site(rng, N, depth, F, scenario)
            if not all_seen:
                continue
            made += 1
            arms, info = call_site(L, F, alpha)
            covered = d > 0
            row = dict(scenario=scenario, **{k: (float(v) if k != "points" and k != "major" else int(v))
                                             for k, v in info.items()})
            for name in ("collapse", "collapse_equal", "loop"):
                diff, flip = compare(arms[name], arms["exact"])
                row[name] = dict(max_diff=float(diff.max()), over_1e3=int((diff > 1e-3).sum()),
                                 over_1e2=int((diff > 1e-2).sum()), call_changes=int(flip.sum()))
            pairs = genotype_pairs(3)
            for name, post in arms.items():
                call = post.argmax(axis=1)
                row.setdefault("wrong", {})[name] = int(((call != truth) & covered).sum())
                extra = np.array([bool(set(pairs[c]) - set(pairs[t])) for c, t in zip(call, truth)])
                row.setdefault("false_allele", {})[name] = int((extra & covered).sum())
            row["samples"] = int(covered.sum())
            rows.append(row)
    return rows


def summarise(rows):
    out = {}
    for scenario in list(SCENARIOS) + ["all"]:
        rs = [r for r in rows if scenario in ("all", r["scenario"])]
        s = dict(sites=len(rs), genotypes=sum(r["samples"] for r in rs))
        for name in ("collapse", "collapse_equal", "loop"):
            s[name] = dict(max_diff=max(r[name]["max_diff"] for r in rs),
                           over_1e3=sum(r[name]["over_1e3"] for r in rs),
                           over_1e2=sum(r[name]["over_1e2"] for r in rs),
                           call_changes=sum(r[name]["call_changes"] for r in rs))
        s["wrong"] = {k: sum(r["wrong"][k] for r in rs) for k in rs[0]["wrong"]}
        s["false_allele"] = {k: sum(r["false_allele"][k] for r in rs) for k in rs[0]["false_allele"]}
        s["seconds"] = dict(exact=round(sum(r["exact_seconds"] for r in rs), 1),
                            collapse=round(sum(r["collapse_seconds"] for r in rs), 1))
        out[scenario] = s
    return out


# ---------------------------------------------------------------- real calls

def run_vcf(path, inbreeding):
    alpha_ref, alpha_alt = 4.750927245651561, 0.010773839211546753
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        alts = f[4].split(",")
        if len(alts) != 2 or "STR" in f[7].split(";"):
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
        F = np.full(len(L), inbreeding)
        alpha = np.array([alpha_ref, alpha_alt / 2, alpha_alt / 2])
        arms, info = call_site(L, F, alpha)
        informative = np.ptp(L, axis=1) > 0
        row = dict(pos=int(f[1]), major=info["major"], informative=int(informative.sum()),
                   exact_seconds=info["exact_seconds"], points=info["points"])
        for name in ("collapse", "collapse_equal", "loop"):
            diff, flip = compare(arms[name][informative], arms["exact"][informative])
            row[name] = dict(max_diff=float(diff.max()), over_1e3=int((diff > 1e-3).sum()),
                             over_1e2=int((diff > 1e-2).sum()), call_changes=int(flip.sum()))
        rows.append(row)
    return rows


def main():
    mode = sys.argv[1]
    if mode == "sim":
        N, depth = int(sys.argv[2]), float(sys.argv[3])
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 11
        t0 = time.time()
        rows = run_sim(N, depth, seed)
        result = dict(samples=N, depth=depth, seed=seed, coarse=COARSE_CELLS, refine=REFINE,
                      summary=summarise(rows), rows=rows, seconds=round(time.time() - t0, 1))
        for scenario, s in result["summary"].items():
            print(f"{N} samples {depth}x {scenario:17s} sites {s['sites']} genotypes {s['genotypes']}  "
                  + "  ".join(f"{n}: max {s[n]['max_diff']:.2g} >1e-3 {s[n]['over_1e3']} >1e-2 {s[n]['over_1e2']} "
                              f"calls {s[n]['call_changes']}" for n in ("collapse", "collapse_equal", "loop"))
                  + f"  wrong {s['wrong']}  false_allele {s['false_allele']}  s {s['seconds']}", flush=True)
    else:
        path = sys.argv[2]
        F = float(sys.argv[3]) if len(sys.argv) > 3 else 0.99
        rows = run_vcf(path, F)
        result = dict(vcf=path, inbreeding=F, rows=rows)
        for n in ("collapse", "collapse_equal", "loop"):
            print(f"{os.path.basename(os.path.dirname(path))} {len(rows)} sites, "
                  f"{sum(r['informative'] for r in rows)} genotypes with reads  {n}: "
                  f"max {max(r[n]['max_diff'] for r in rows):.2g} "
                  f">1e-3 {sum(r[n]['over_1e3'] for r in rows)} >1e-2 {sum(r[n]['over_1e2'] for r in rows)} "
                  f"calls {sum(r[n]['call_changes'] for r in rows)}", flush=True)
    out = os.environ.get("ME_OUT")
    if out:
        with open(out, "w") as fh:
            json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main()
