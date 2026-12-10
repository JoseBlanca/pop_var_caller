"""Cohorts with a known demography, for measuring site frequency spectra.

Coalescent genealogies come from msprime, so every region has its own history, as in a real genome:
recombination makes neighbouring regions share ancestry and distant ones differ. Mutations are
two-allele (msprime's binary model), so every variable site has one non-reference allele.

Reads are not aligned. Each sample's reads at each position are drawn directly. The depth is Poisson
with the chosen mean. Each read gets one of three base qualities (85 in 100 at Q37, 12 at Q25, 3 at
Q12, as in `benchmarks/pop_structure_sim`). A read shows its true base, or, with its error
probability, one of the other three bases at random. The genotype likelihoods use the true qualities.
So the reads carry sequencing errors but no mapping problems, contamination or duplications.

Scenarios (all sizes in diploid individuals; ancestral Ne 10,000, μ = 2.5e-8, r = 1e-8 a base per
generation, so θ = 4Neμ = 1e-3 a base):

| name | demography |
|---|---|
| neutral | one population, constant size |
| bottleneck | crop-like: size 10,000 until 4,000 generations ago, then 500 for 1,000 generations, then 20,000 |
| structured | two populations split 20,000 generations ago; the cohort is 80 in 100 from A, 20 from B |
| admixed | B split from A 20,000 generations ago; 200 generations ago A received 30 in 100 of its lineages from B; the cohort is all A |
| refintro | neutral, but the reference carries blocks of 2 Mb taken from a population that split 40,000 generations ago, 1 block in 5 |

The reference is one extra chromosome from the cohort's population (from A in `structured`, from A in
`admixed`). Inbreeding: each sample has an inbreeding coefficient F; its genome is cut into segments
of mean length 1 Mb, each autozygous (one haplotype twice) with chance F.

    uv run --no-project --with msprime --with numpy python simulate.py \
        <scenario> <samples> <depth> <length_mb> <F> <seed> <out.npz> [invariant_keep] [error_keep]

With `error_keep`, invariant positions are drawn at that rate, and those showing at least two
non-reference reads are all kept with weight 1/error_keep; the others are kept at `invariant_keep`.
A false variant call can then only come from a row of small weight (fit_size.py).

The .npz holds, for every position that carries a variant or at least one non-reference read in some
sample (plus a subsample of the rest, `invariant_keep` of them, default 1 in 50, each weighted up):
`position`, `gl` (sites × samples × 3, natural-log genotype likelihoods), `truth` (true genotypes,
0/1/2 non-reference copies), `weight`, `F` (each sample's planted coefficient), `group`.
"""

import sys

import msprime
import numpy as np

NE = 10_000
MU = 2.5e-8
RHO = 1e-8
QUALS = np.array([37, 25, 12])
QUAL_SHARE = np.array([0.85, 0.12, 0.03])
SEG_MEAN = 1_000_000


def demography(scenario):
    d = msprime.Demography()
    if scenario in ("neutral",):
        d.add_population(name="A", initial_size=NE)
        return d, {"A": 1.0}
    if scenario in ("bottleneck", "crop"):
        d.add_population(name="A", initial_size=20_000)
        d.add_population_parameters_change(time=3_000, initial_size=500, population="A")
        d.add_population_parameters_change(time=4_000, initial_size=NE, population="A")
        return d, {"A": 1.0}
    if scenario == "structured":
        d.add_population(name="A", initial_size=NE)
        d.add_population(name="B", initial_size=NE)
        d.add_population(name="O", initial_size=NE)
        d.add_population_split(time=20_000, derived=["A", "B"], ancestral="O")
        return d, {"A": 0.8, "B": 0.2}
    if scenario == "admixed":
        d.add_population(name="A", initial_size=NE)
        d.add_population(name="B", initial_size=NE)
        d.add_population(name="O", initial_size=NE)
        d.add_mass_migration(time=200, source="A", dest="B", proportion=0.3)
        d.add_population_split(time=20_000, derived=["A", "B"], ancestral="O")
        return d, {"A": 1.0}
    if scenario == "refintro":
        d.add_population(name="A", initial_size=NE)
        d.add_population(name="D", initial_size=NE)
        d.add_population(name="O", initial_size=NE)
        d.add_population_split(time=40_000, derived=["A", "D"], ancestral="O")
        return d, {"A": 1.0}
    raise ValueError(scenario)


def simulate(scenario, n, depth, length_mb, F, seed, invariant_keep=0.02, error_keep=None):
    rng = np.random.default_rng(seed)
    L = int(length_mb * 1e6)
    dem, shares = demography(scenario)
    # haplotype counts per population: 2 per sample, plus 1 reference (+1 donor for refintro)
    groups = []
    for pop, share in shares.items():
        groups += [pop] * int(round(n * share))
    groups = (groups + [list(shares)[0]] * n)[:n]
    samples = {}
    for pop in shares:
        samples[pop] = 2 * groups.count(pop)
    samples[list(shares)[0]] += 1  # reference
    if scenario == "refintro":
        samples["D"] = 1
    samples = [msprime.SampleSet(k, population=p, ploidy=1) for p, k in samples.items() if k > 0]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=L,
                              recombination_rate=RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=MU, model=msprime.BinaryMutationModel(), random_seed=seed,
                               discrete_genome=True)
    G = ts.genotype_matrix()  # (variants, haplotypes) 0/1 derived
    pos = ts.tables.sites.position.astype(np.int64)
    keep = np.r_[True, np.diff(pos) > 0]
    G, pos = G[keep], pos[keep]
    pops = ts.tables.nodes.population[ts.samples()]
    popname = {i: p.metadata["name"] for i, p in enumerate(ts.populations())}
    hap_pop = np.array([popname[int(p)] for p in pops])
    # assign haplotypes: cohort pairs, reference, donor
    idx = {p: list(np.where(hap_pop == p)[0]) for p in set(hap_pop)}
    first = list(shares)[0]
    ref_hap = idx[first].pop()
    donor_hap = idx["D"].pop() if scenario == "refintro" else None
    hapA = np.empty(n, dtype=int)
    hapB = np.empty(n, dtype=int)
    for j, g in enumerate(groups):
        hapA[j] = idx[g].pop()
        hapB[j] = idx[g].pop()
    ref = G[:, ref_hap].copy()
    if scenario == "refintro":
        block = 2_000_000
        for b0 in range(0, L, block):
            if rng.random() < 0.2:
                m = (pos >= b0) & (pos < b0 + block)
                ref[m] = G[m, donor_hap]
    # inbreeding: autozygous segments
    F = np.full(n, F) if np.isscalar(F) else np.asarray(F)
    auto = np.zeros((len(pos), n), dtype=bool)
    segs = []  # (sample, start, end) of every autozygous segment, for per-site truth at any row
    for j in range(n):
        x = 0
        while x < L:
            ln = rng.exponential(SEG_MEAN)
            if rng.random() < F[j]:
                auto[(pos >= x) & (pos < x + ln), j] = True
                segs.append((j, int(x), int(min(L, x + ln))))
            x += ln
    segs = np.array(segs, dtype=np.int64).reshape(-1, 3)
    a1 = G[:, hapA]
    a2 = np.where(auto, a1, G[:, hapB])
    # non-reference copies: allele differs from the reference's
    truth = (a1 != ref[:, None]).astype(np.int8) + (a2 != ref[:, None]).astype(np.int8)
    var = truth.sum(axis=1) > 0
    n_inv = L - var.sum()
    if error_keep:
        out = _with_error_stratum(pos, var, truth, n, L, depth, rng, invariant_keep, error_keep,
                                  F, groups)
        out["autozygous_segments"] = segs
        return out
    # positions: every variable one, plus a subsample of the invariant ones
    k_inv = int(n_inv * invariant_keep)
    taken = set(pos[var].tolist())
    inv_pos = rng.choice(L, size=k_inv * 2, replace=False)
    inv_pos = np.array([p for p in inv_pos if p not in taken][:k_inv])
    all_pos = np.concatenate([pos[var], inv_pos])
    all_truth = np.concatenate([truth[var], np.zeros((len(inv_pos), n), dtype=np.int8)])
    weight = np.concatenate([np.ones(var.sum()), np.full(len(inv_pos), n_inv / max(1, len(inv_pos)))])
    gl, nonref = reads_to_gl(all_truth, depth, rng)
    order = np.argsort(all_pos)
    out = dict(position=all_pos[order], gl=gl[order], truth=all_truth[order], weight=weight[order],
               nonref_reads=nonref[order], F=F, group=np.array(groups), length=L,
               cohort_alt_true=all_truth[order].sum(axis=1), autozygous_segments=segs)
    return out


def autozygous_at(position, segments, n):
    """(rows, samples) bool: whether each row lies in an autozygous segment of each sample."""
    out = np.zeros((len(position), n), dtype=bool)
    for j, a, b in segments:
        lo, hi = np.searchsorted(position, [a, b])
        out[lo:hi, j] = True
    return out


def _with_error_stratum(pos, var, truth, n, L, depth, rng, invariant_keep, error_keep, F, groups):
    """Invariant positions in two strata, so that the ones that can be miscalled carry a small weight.

    Invariant positions are drawn at rate `error_keep` and their reads simulated. Those with at least
    two non-reference reads in the cohort are all kept (weight 1/error_keep); the rest are kept at
    rate invariant_keep (weight 1/invariant_keep). Works through the genome 1 Mb at a time."""
    var_pos = pos[var]
    gl_v, nonref_v = reads_to_gl(truth[var], depth, rng)
    parts_pos, parts_gl, parts_nr, parts_w = [var_pos], [gl_v], [nonref_v], [np.ones(len(var_pos))]
    step = 1_000_000
    for x0 in range(0, L, step):
        cand = x0 + np.flatnonzero(rng.random(min(step, L - x0)) < error_keep)
        cand = cand[~np.isin(cand, var_pos)]
        if len(cand) == 0:
            continue
        g, nr = reads_to_gl(np.zeros((len(cand), n), dtype=np.int8), depth, rng)
        hi = nr >= 2
        lo_keep = ~hi & (rng.random(len(cand)) < invariant_keep / error_keep)
        for m, w in ((hi, 1 / error_keep), (lo_keep, 1 / invariant_keep)):
            parts_pos.append(cand[m]); parts_gl.append(g[m]); parts_nr.append(nr[m])
            parts_w.append(np.full(m.sum(), w))
    all_pos = np.concatenate(parts_pos)
    order = np.argsort(all_pos)
    all_truth = np.concatenate([truth[var], np.zeros((len(all_pos) - var.sum(), n), dtype=np.int8)])
    return dict(position=all_pos[order], gl=np.concatenate(parts_gl)[order], truth=all_truth[order],
                weight=np.concatenate(parts_w)[order], nonref_reads=np.concatenate(parts_nr)[order],
                F=F, group=np.array(groups), length=L, cohort_alt_true=all_truth[order].sum(axis=1))


def reads_to_gl(truth, depth, rng):
    """Genotype log-likelihoods from reads drawn at each (site, sample)."""
    S, N = truth.shape
    gl = np.zeros((S, N, 3), dtype=np.float32)
    nonref = np.zeros(S, dtype=np.int32)
    alt_frac = truth / 2.0
    for qi, q in enumerate(QUALS):
        e = 10 ** (-q / 10)
        d = rng.poisson(depth * QUAL_SHARE[qi], size=(S, N))
        from_alt = rng.binomial(d, alt_frac)
        from_ref = d - from_alt
        # each read: correct with 1-e; else one of 3 other bases (1 of which is the other allele)
        err_ref = rng.binomial(from_ref, e)
        err_alt = rng.binomial(from_alt, e)
        ref_to_alt = rng.binomial(err_ref, 1 / 3)
        alt_to_ref = rng.binomial(err_alt, 1 / 3)
        n_ref = from_ref - err_ref + alt_to_ref
        n_alt = from_alt - err_alt + ref_to_alt
        n_oth = (err_ref - ref_to_alt) + (err_alt - alt_to_ref)
        nonref += (n_alt + n_oth).sum(axis=1)
        # P(read | allele): matching base 1-e, each other base e/3
        p_match, p_mis = np.log(1 - e), np.log(e / 3)
        for g, h in enumerate((0.0, 0.5, 1.0)):
            p_ref = np.log((1 - h) * (1 - e) + h * e / 3)
            p_alt = np.log(h * (1 - e) + (1 - h) * e / 3)
            gl[:, :, g] += n_ref * p_ref + n_alt * p_alt + n_oth * p_mis
    return gl, nonref


if __name__ == "__main__":
    a = sys.argv[1:]
    keep = float(a[7]) if len(a) > 7 else 0.02
    error_keep = float(a[8]) if len(a) > 8 else None
    # F: one value for every sample, or a comma list cycled over the samples (e.g. 0,0.5,0.99)
    Fs = [float(x) for x in a[4].split(",")]
    F = Fs[0] if len(Fs) == 1 else np.array([Fs[j % len(Fs)] for j in range(int(a[1]))])
    out = simulate(a[0], int(a[1]), float(a[2]), float(a[3]), F, int(a[5]), keep, error_keep)
    np.savez_compressed(a[6], **out)
    v = out["cohort_alt_true"] > 0
    print(f"{a[0]} n={a[1]} depth={a[2]}: {v.sum()} variable sites, {len(v)} rows")
