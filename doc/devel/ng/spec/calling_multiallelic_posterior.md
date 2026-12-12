# Calling a site with three or more alleles: the major allele against the rest

**At an ordinary site with three or more candidate alleles, each sample's genotype probabilities
come from leave-one-out integrals over one frequency at a time, a fixed number of them, with no
iteration to convergence.** The minor alleles are taken together as one allele for the integral
over their total frequency, and each minor allele's share of that total gets an integral of its
own. This replaces the frequency loop of `calling_em_loop.md` at those sites. The two-allele exact
posterior (`calling_exact_posterior.md`) does every integral; this spec adds the steps that turn a
site with more alleles into its inputs, and the step that turns their outputs back into a prior
over every genotype.

Status: specified 2026-12-12 on the owner's decision after the prototype comparison (§7); share
rule for split cohorts settled the same day (§3.4, §7.2). Built and checked by the oracle with
shares taken from the other samples' copies (§9, steps 2–4). **The share step was replaced the same
day by the share integrals of §3.4** (§7.3), built and checked by the oracle the same day (§9, step 5).
Branch `multiallelic-exact`; prototypes in `benchmarks/multiallelic_exact/`.

## 1. What this replaces, and why

The frequency loop still calls every ordinary site with more than two alleles: in the code-quality
oracle's tomato63 run, 178 of 5,081 ordinary-site records. It has the *echo* the two-allele exact
posterior removed (`calling_exact_posterior.md` §1): a sample's reads reach its own prior a second
time through the other samples' expected copies.

A fully exact computation is affordable only at three alleles. With `K` alleles the frequencies
are `K − 1` numbers, and an integral over them costs (points per dimension)^(K − 1) evaluations
of every sample: about 2,500 at three alleles, 125,000 at four.

**The owner's proposal** (2026-12-12): at most such sites one allele is common and the others are
rare, so treat the rare ones as a single allele for the frequency, and share that frequency out
among them. The prototype measured three versions against the exact integral and the truth (§7):

| version | errors against the truth, 300 samples at 10 reads |
|---|---|
| exact integral over both frequencies | 196 |
| **the minor alleles together, shares from the other samples' copies** (first version) | 198 |
| calling's frequency loop | 199 |
| the minor alleles together, frequency split equally | 249 |

The equal split is ruled out: it raises the prior of an allele carried by nobody (an allele made by
sequencing errors) to that of a real one. The proportional version is as accurate as the loop or
better at every cohort size and depth measured, has no iteration, and reuses the two-allele
integral and its genetic groups. The owner's criterion (2026-12-12): take it if its error rate is
like the loop's; coverage below about 5 reads is left to refinement and imputation.

The oracle then showed the version in that table agreeing with the exact integral partly by
accident (§9, step 4): its shares could not say that a minor allele might not exist. The shares now
come from integrals of their own (§3.4), which brings the calls closer to the exact integral's on
real records and in simulation (§7.3).

## 2. The idea

Call the allele with the most expected copies in the cohort the **major allele**, and every other
candidate a **minor allele**. Two numbers describe the site's frequencies:

- `u`, the **total frequency of the minor alleles** (so the major allele's is `1 − u`);
- `s_b`, **minor allele `b`'s share of `u`**, so allele `b`'s frequency is `u · s_b` and the shares
  sum to one.

The seed prior over the frequencies is a Dirichlet (`calling_priors.md` §2.3): concentration
`α_ref` for the reference and `α_alt_total / (K − 1)` for each alternative allele
(`seed_generic.rs`). **Under a Dirichlet, `u` and the shares are independent**: `u` is a
Beta(sum of the minor alleles' concentrations, the major allele's concentration), and the shares
are a Dirichlet over the minor alleles' concentrations. That is exact, and it is what makes the
split clean.

The data couple them, so the method takes them in turn, each integral holding the other quantity
at a value:

1. **For the integral over `u`, every sample's reads are read at fixed shares.** That turns each
   sample's genotype likelihoods into the three numbers (at ploidy two) the two-allele computation
   takes: "no minor copy", "one", "two". The integral itself is the two-allele one, with its
   points, its leave-one-out subtraction and, in a split cohort, its genetic groups, unchanged.
2. **For the integral over a minor allele's share, every sample's reads are read at a fixed `u`**:
   its own leave-one-out mean of `u` from step 1. That again gives three numbers a sample, and the
   same two-allele computation runs over the share, with the seed's prior for it.
3. **Sample `i`'s own prior** uses `u`'s leave-one-out moments times its share's, independent of
   each other as under the seed.

The shares are computed twice and `u` twice (§3.4), so that the integral over `u` the samples are
called with reads the other samples at shares from the share integral, not from the starting
estimate.

**Why an integral for the share.** A share taken from the other samples' expected copies counts
thirteen samples each half-likely to carry an allele as "about seven copies", and nothing in it
says "or the allele is not there". The share's integral weighs that: under a seed that makes a
minor allele rare a priori, its posterior keeps mass near zero unless the reads are strong. That is
what the exact integral over both frequencies does (§9, step 4).

**A sample's own reads reach its own prior by one path only, and a weak one.** Every integral leaves
the sample out, as at two alleles. But the starting shares of §3.1 count every sample's copies, the
sample's own included, and the first integral over `u` reads the other samples at those shares, so a
sample's reads move, a little, the `u` its share integral is read at. The prototype's errors (§7)
include this effect; it was not measured on its own.

## 3. The steps

### 3.1 The preliminary copies

Every sample's expected copies of every allele, from a plug-in posterior over all samples:

```text
p ← α / Σα
repeat 5 times:
    post_j(g) ∝ L_j(g) · P(g | p, F_j)          for every sample j
    c_j(a)    = Σ_g post_j(g) · copies_a(g)      sample j's expected copies of allele a
    p         ← (α + Σ_j c_j) / (Σα + Σ_j Σ_a c_j(a))
```

`P(g | p, F)` is the random-mating genotype probability with identity by descent, as in
`calling_priors.md` §3.2. A sample whose reads said nothing contributes no copies, as in the loop
(`calling_em_loop.md` §7). Five passes is what the prototype measured; the copies only rank the
alleles and set the starting shares, and need not converge. **Run to convergence (200 passes)
instead, they change none of the share integrals' counts in §7.3**, on real records and in
simulation, one group or split (the one-group counts measured with the one-group prototype).

- **The major allele** is the allele with the most copies, `Σ_j c_j(a)`. On a tie, the lower allele
  index: the reference before any alternative.
- **The starting shares**, `s̄_b = (α_b + C_b) / Σ_minor (α + C)`, with `C_b = Σ_j c_j(b)`. In a
  split cohort, for a sample wholly in one group `g` (share at least 0.999, as in
  `calling_exact_posterior_groups.md` §4.1), `C_b` is the group's own count,
  `C_g(b) = Σ_j Q_jg · c_j(b)`: every sample's copies weighted by its share `Q_jg` in the group, so
  an admixed sample counts in each of its groups in proportion. A sample with shares in several
  groups uses the cohort's `C_b`.

### 3.2 Each sample's evidence, collapsed

At ploidy `m`, the genotypes with `k` minor copies collapse to one entry. Sample `j`'s collapsed
likelihood of "`k` minor copies", under random mating at fixed shares `s̄`: the starting shares of
§3.1 the first time, the sample's own leave-one-out shares from §3.4 the second. Each row may have
its own shares.

```text
L̃_j(k) = Σ_{g with k minor copies}  [ C(m; counts of g) / C(m, k) ] · Π_b s̄_b^{c_b(g)} · L_j(g)
```

`C(m; counts)` is the genotype's multinomial coefficient (`GenotypeTable::log_multinomial_coeffs`),
`C(m, k)` the binomial one, `c_b(g)` the copies of minor allele `b` in `g`. At ploidy two:

```text
L̃(0) = L(M/M)
L̃(1) = Σ_b s̄_b L(M/b)
L̃(2) = Σ_b s̄_b² L(b/b)  +  Σ_{b<c} 2 s̄_b s̄_c L(b/c)
```

**Identity by descent needs one more entry.** An inbred sample's two copies are one draw, so its
"all minor" probability is `Σ_b s̄_b L(b^m)`, not `L̃(m)`. So the collapsed row carries
`L̃_IBD = Σ_b s̄_b · L_j(b^m)` beside `L̃(0..m)`, and sample `j`'s probability of its reads at
minor frequency `u` is

```text
m_j(u) = (1 − F_j) Σ_k C(m, k) u^k (1 − u)^(m−k) L̃_j(k)  +  F_j [ (1 − u) L̃_j(0) + u L̃_IBD ]
```

At two alleles `L̃_IBD = L̃(m)`, and this is the two-allele `m_j(p)` exactly.

### 3.3 The integral over `u`

The two-allele computation, unchanged except that a row may carry its own `L̃_IBD`:

- **one group**: `ExactPosteriorScratch` (`calling_exact_posterior.md` §2–3), seed
  `Beta(Σ_minor α, α_major)`;
- **a split cohort**: `GroupedExactPosteriorScratch` (`calling_exact_posterior_groups.md`), the
  same seed as the ancestral prior.

Both already compute, for every sample, its leave-one-out distribution over the frequency. They
must now **return its moments** as well as the posterior row:

```text
M_i(k) = E_{−i}[ u^k (1 − u)^(m − k) ]   for k = 0 … m        (random mating)
E_i    = E_{−i}[ u ]                                          (identity by descent)
```

where `E_{−i}` is over `u` given every sample but `i`. For a sample with shares in several genetic
groups the grouped computation already has `E[π]` and `E[π²]`; at ploidy two
`M(0) = 1 − 2E[π] + E[π²]`, `M(1) = E[π] − E[π²]`, `M(2) = E[π²]`, `E = E[π]`.

### 3.4 Each minor allele's share, from its own integral

**The order of the integrals:**

1. The integral over `u` (§3.3), every row collapsed at the starting shares of §3.1: each sample's
   leave-one-out mean `ū_j = E_{−j}[u]`.
2. **The share integral** below: each sample's leave-one-out mean share `E_{−j}[s_b]` of every minor
   allele.
3. The integral over `u` again, each row collapsed at its own shares from step 2: each sample's
   leave-one-out moments `M_i(k)`, `E_i` (§3.3), and new `ū_j`.
4. The share integral again, at the new `ū_j`: each sample's leave-one-out moments of its shares,
   which with `M_i` and `E_i` make its prior (§3.5).

**The share integral at three alleles.** With minor alleles 1 and 2, let `v` be allele 1's share,
so allele 2's is `1 − v`. Under the seed `v` is `Beta(α_1, α_2)`, independent of `u` (§2). Sample
`j`'s probability of its reads at share `v`, with `u` held at `ū_j`, is its genotype likelihoods
under the frequencies `(1 − ū_j, ū_j v, ū_j (1 − v))`:

```text
n_j(v) = Σ_g L_j(g) · P(g | 1 − ū_j, ū_j v, ū_j (1 − v); F_j)
```

At ploidy `m` this is a polynomial of degree `m` in `v`, so it is exactly a two-allele row in `v`
with **identity by descent folded in**: its Bernstein coefficients `n_j = (n_j(0), …, n_j(m))` with
`n_j(v) = Σ_k C(m, k) v^k (1 − v)^(m − k) n_j(k)`, handed to the two-allele computation as a row
with `F = 0`. At ploidy two, writing `M` for the major allele and `L(·)` for `L_j(·)`:

```text
n(0) = (1 − F) [ (1 − ū)² L(M/M) + 2ū(1 − ū) L(M/2)                      + ū² L(2/2) ]  +  F [ (1 − ū) L(M/M) + ū L(2/2) ]
n(1) = (1 − F) [ (1 − ū)² L(M/M) + ū(1 − ū) (L(M/1) + L(M/2))            + ū² L(1/2) ]  +  F [ (1 − ū) L(M/M) + ū (L(1/1) + L(2/2)) / 2 ]
n(2) = (1 − F) [ (1 − ū)² L(M/M) + 2ū(1 − ū) L(M/1)                      + ū² L(1/1) ]  +  F [ (1 − ū) L(M/M) + ū L(1/1) ]
```

Every coefficient is a sum of likelihoods with non-negative weights, so the row's entries are never
negative and can be held as log-probabilities. The sample's own `F` is not lost: it is in the row,
and the integral leaves the sample's own row out of its own moments anyway. The integral returns,
for every sample, `E_{−i}[v^k (1 − v)^(m − k)]` for `k = 0 … m` (§3.3's moments, in `v`), which are
the share moments §3.5 needs.

- **One group**: `ExactPosteriorScratch`, seed `Beta(α_1, α_2)`.
- **A split cohort**: `GroupedExactPosteriorScratch`, the same seed as the ancestral prior, and
  each group's drift at the **share's own F_ST** below.

**How much a share drifts between groups.** Under Balding–Nichols with three alleles, a group's
frequencies are `Dirichlet(c · p0)` around the ancestral `p0`, with `c = (1 − F_ST) / F_ST`. By
the same stick-breaking as §2, the group's minor total is `Beta(c u0, c (1 − u0))` and,
independently, its share is `Beta(c u0 v0, c u0 (1 − v0))`. **A share drifts like a frequency with
concentration `c · u0`**, an effective

```text
F_ST' = 1 / (1 + c · u0)
```

`u0` is the mean of the samples' `ū_j`. With few minor copies (`u0` small) a share drifts almost
freely: at `F_ST` 0.3 and a minor total of 5%, `F_ST'` is 0.9, and the groups say little about each
other's shares. That is why per-group shares were chosen (below); the model now sets how little.

**`F_ST'` is held inside the range every group's F_ST is held in**, 0.001 to 0.99
(`GROUP_FST_RANGE`, `calling_exact_posterior_groups.md` §3). It reaches the top often: at `F_ST`
0.79, at any site whose minor total is under 3.8%, and the oracle's tomato16 run met 0.99998, which
the grouped integral refuses. At 0.99 the drift concentration is 0.01 and the groups already say
almost nothing about each other's shares. In the prototype the cap changes no count of §7.3's
split-cohort tables (F_ST 0.3 and 0.79 at 3 and 5 reads, and each group with its own minor allele
at 2 to 10 reads).

**Why per group** (owner, 2026-12-12): two groups can carry different minor alleles, as
*S. pimpinellifolium* and *S. lycopersicum* can. Cohort-wide shares split the minor frequency the
same way in both, so a sample gets half the prior its own allele deserves and real prior for an
allele only the other group carries. Measured in §7.2: at sites where each group has its own minor
allele, cohort-wide shares make 1.7 times as many wrong calls in the smaller group as per-group
shares, as many as ignoring the groups altogether.

**Four or more alleles.** Each minor allele `b` gets the integral above against the rest of the
minor frequency: its share `v_b`, prior `Beta(α_b, Σ_{c≠b} α_c)`, the other minor alleles
splitting `1 − v_b` in proportion to their current shares. That gives `E[s_b]` and `E[s_b²]` for
each; the means are normalised to sum to one (the second moments divided by the same total
squared), and the cross moments are filled so that each row sums to its mean:

```text
E[s_b s_c] = (E[s_b] − E[s_b²]) · E[s_c] / Σ_{d≠b} E[s_d]           (then made symmetric)
```

At one sample this fill gives the Dirichlet's cross moments exactly. Otherwise it is not exact, and
it was not measured against an exact referee (§8). It reaches second moments only, so **four
alleles or more at a ploidy above two keep the loop**: a genotype there can carry three minor
copies.

**At a ploidy other than two** the share rows are written at degree `max(m, 2)` (a polynomial of
lower degree raised to it), so that the integral's moments reach `E[v²]` even at ploidy one; at
three alleles the moment `E[v^a (1 − v)^b]` of a genotype with `k = a + b` minor copies is read
from the integral's prior over the share's copies `R(j)` at degree `M` as
`Σ_t C(M − k, t) · R(a + t) / C(M, a + t)`.

### 3.5 Sample `i`'s prior and posterior

For a genotype `g` with `k` minor copies, `c_b` of each, and `D_i(c) = E_{−i}[Π_b s_b^{c_b}]` the
share moments of §3.4's last share integral:

```text
prior_i(g) = (1 − F_i) · C(m; counts of g) · M_i(k) · D_i(c)
           + F_i · [g homozygous]  ·  ( 1 − E_i                 if g = M^m
                                        E_i · E_{−i}[s_b]        if g = b^m )

P(g | every read) ∝ L_i(g) · prior_i(g)
```

At ploidy two, the moments in words: the probability of `M/b` is `2(1 − F)·E[u(1 − u)]·E[s_b]`, of
`b/c` is `2(1 − F)·E[u²]·E[s_b s_c]`, of `b/b` is `(1 − F)·E[u²]·E[s_b²] + F·E[u]·E[s_b]`. At three
alleles, `E[s_1²]`, `E[s_1 s_2]` and `E[s_2²]` are the share integral's `E[v²]`, `E[v(1 − v)]` and
`E[(1 − v)²]`.

**At one sample this is the loop's prior exactly**, up to the quadrature. There are no other
samples, so every integral returns its prior's own moments: a Beta for `u` and, independently, a
Beta for each share (at four or more alleles, with the fill of §3.4, the Dirichlet's moments). A
Beta for `u` times an independent Dirichlet for the shares is the original Dirichlet, so the
product is the Dirichlet-multinomial the loop uses.

**A sample whose reads said nothing** has rows that are the same at every `u` and every share, so
it changes nothing in any integral, and it contributes no preliminary copies, so it changes no
starting share. Its own posterior is its prior.

## 4. What leaves the locus

As at two alleles (`calling_exact_posterior.md` §4):

- **the posterior row**, over every genotype of the table in its order, for the final pass;
- **each sample's expected copies of every allele**, from that row, zero for a sample whose reads
  said nothing; their sum is the cohort row that emission and site filtering read;
- **`passes` is 1 and `converged` is true**;
- **site quality is unchanged**: it reads the likelihood table and the seed, never the posterior.

`CallingScratch::load_exact_posterior_row` takes `K` copies a row, from this computation where the
locus has three or more alleles.

## 5. Where it applies

A locus is called this way when all of these hold, the two-allele exact posterior's conditions with
the allele count changed:

- an ordinary site (the generic path);
- **three or more** candidate alleles;
- no reassembly (`calling_exact_posterior.md` §5);
- in a split cohort, ploidy two, as for the grouped two-allele computation.

Repeat tracts keep the loop: their alleles are often several common lengths, with no single major
one (§8).

**The switch.** `CallingLoopConfig::exact_posterior_at_two_allele_sites` keeps its meaning. A
second one, `minor_alleles_together_at_multi_allele_sites` (on by default), turns this method off
so the loop's tests and the comparison can run. Its doc comment, and the first switch's, say which
loci each covers; the first switch's comment is out of date today (it still lists genetic groups
among the loci it leaves to the loop).

## 6. Cost

Per site: 5 preliminary passes over the samples' genotype rows (as many as a short loop run), two
passes to collapse the rows, two integrals over `u` and two share integrals for each minor allele
but one (about 44 evaluations of every sample's row each), and one prior row per sample. At three
alleles that is four two-allele integrals where the first build ran one. The loop costs a
Dirichlet-multinomial row per sample per pass, for typically 3 to 5 passes. Three-allele sites are
3.5 in 100 of tomato63's ordinary-site records (178 of 5,081, §1), so even at several times the loop's cost there
the run's total moves little; measured on the oracle's timing pass after the build.

## 7. Measured so far

§7.1 and §7.2 measured the **first version**, shares taken from the other samples' expected copies
(the Rust module as built in §9 steps 2–4). §7.3 measures the share integrals that replaced it.

### 7.1 One group

Prototype `benchmarks/multiallelic_exact/proto.py` (commits dbc05842, 2e37c17a), three-allele sites
only, the cohort as one group. Seed `α_ref = 4.75`, `α_alt = 0.0054` per allele (tomato16's fit,
split as pvc splits it). Half the samples at `F = 0.99`, half at 0. Four kinds of site, 25 each per
row:

- a common minor allele (5–40%) and a rare one (0.2–3%);
- two rare minor alleles (0.5–5%);
- two common minor alleles (10–35%);
- a common minor allele and a third "allele" that only sequencing errors produce (1% of reads).

In one site in five an alternative allele is the major one.

**The exact reference** is a product grid over `u` and allele 1's share, refined where the
posterior sits. Against the closed form (Dirichlet moments of the expanded polynomial) for 1 to 5
samples: within 8 in 10 million (`check_exact.py`). Doubling either resolution at 50 and 300
samples moves no genotype probability by more than 1 in a million.

Errors against the truth, and in brackets the wrong calls that carry an allele the sample does
not have:

| samples | reads | exact | first version | frequency loop | equal split |
|---|---|---|---|---|---|
| 1 | 10 | 2 (0) | 2 (0) | 2 (0) | 2 (0) |
| 10 | 10 | 13 (5) | 13 (5) | 13 (5) | 16 (10) |
| 50 | 10 | 24 (6) | 25 (7) | 26 (8) | 29 (11) |
| 300 | 10 | 196 (70) | 198 (72) | 199 (72) | 249 (117) |
| 300 | 30 | 1 (0) | 1 (0) | 1 (0) | 3 (2) |
| 50 | 3 | 340 (105) | 343 (117) | 346 (119) | 350 (154) |
| 300 | 3 | 1,667 (525) | 1,674 (543) | 1,689 (546) | 1,813 (755) |

Calls that differ from the exact integral: at 10 reads and above at most 2 in 30,000; at 3 reads
13 in 960 (10 samples), 29 in 4,760 (50), 35 in 28,535 (300).

**Real records** (code-quality oracle outputs, three-allele ordinary sites, every sample at
`F = 0.99`), calls that differ from the exact integral: tomato63, 2 of 9,333 genotypes with reads
(153 sites); tomato315 (about 3 reads a sample), 12 of 9,439 (36 sites). The equal split: 33 and
52.

**Sites with no real variant**, where sequencing errors alone make both minor alleles (1% of reads
turned into one of them), 40 sites a row. False-allele calls, exact / first version / loop:

| samples | reads | false-allele calls | calls differing from exact: first version / loop |
|---|---|---|---|
| 10 | 5 | 2 / 2 / 3 | 0 / 1 |
| 50 | 5 | 2 / 2 / 3 | 0 / 3 |
| 300 | 5 | 3 / 3 / 7 | 0 / 4 |
| 300 | 10 | 2 / 2 / 3 | 0 / 1 |

At 30 reads every count is 0.

### 7.2 A split cohort

`benchmarks/multiallelic_exact/proto_groups.py` (1179caa4): groups of 24, 16 and 10 samples, half
of each at `F = 0.99`, and three outbred samples admixed half and half between each pair of groups;
each group's frequencies drawn around the site's ancestral ones (Balding–Nichols with three
alleles). Five kinds of site, the four of §7.1 and the no-variant one, 40 each. Judged against the
truth only: an exact grouped integral over two frequencies per group is not affordable. Wrong calls
of about 10,600 genotypes, false-allele calls in brackets:

| F_ST | reads | loop with groups (pvc today) | per-group shares | cohort-wide shares | groups ignored |
|---|---|---|---|---|---|
| 0.05 | 5 | 292 (80) | 289 (76) | 288 (78) | 306 (94) |
| 0.05 | 10 | 55 (21) | 58 (23) | 56 (21) | 56 (22) |
| 0.3 | 5 | 233 (88) | 224 (74) | 225 (77) | 269 (121) |
| 0.3 | 10 | 55 (22) | 55 (20) | 51 (21) | 56 (27) |
| 0.79 | 5 | 106 (53) | 98 (32) | 104 (39) | 191 (138) |
| 0.79 | 10 | 20 (13) | 12 (5) | 11 (3) | 32 (25) |

At 30 reads every arm makes 0 or 1. The three admixed samples come out the same under every arm,
within one call.

**Each group with its own minor allele** (`private_minors.py`): 40 samples at A 70%, b 30%, and 10
at A 70%, c 30%, half of each inbred, F_ST 0.79 in the integral, 100 sites. Wrong calls in the
group of 10, false-allele calls over both groups in brackets:

| reads | loop with groups | per-group shares | cohort-wide shares | groups ignored |
|---|---|---|---|---|
| 3 | 81 (103) | 84 (96) | 93 (125) | 85 (133) |
| 5 | 37 (63) | 32 (52) | 55 (80) | 52 (82) |
| 10 | 9 (9) | 9 (9) | 15 (16) | 15 (17) |

The group of 40 changes by at most 9 wrong calls between arms.

### 7.3 The share integrals

Prototypes `benchmarks/multiallelic_exact/share_integral.py` (ddc45681, one group) and
`group_share_integral.py` (706f92b8, split cohorts, and one group as its special case). **The
procedure of §3.4 is the grouped prototype's**; with one group it differs from the one-group
prototype only in reading each sample's share evidence at its own `ū_j` rather than the cohort's
mean, and it is the closer of the two to the exact integral. "Built" below is the method of §3.4's
first version, shares from the other samples' copies, as the Rust module has it today.

**Real records**, every three-allele record of the baseline VCFs (default seed, `F` 0, over the
samples whose reads said something). Calls that differ from the exact three-allele posterior:

| cohort | sites | calls | built | built, converged pass | loop | share integrals |
|---|---:|---:|---:|---:|---:|---:|
| tomato315 | 36 | 9,439 | 23 | 38 | 38 | **6** |
| tomato63 | 153 | 9,333 | 42 | 43 | 45 | **5** |

With the one-group prototype's version (the cohort's mean `ū`): 9 and 8, and the same 9 and 8 with
its preliminary pass converged. The largest site of §9 step 4,
`SL4.0ch01:3426878`, agrees with the exact posterior on all 13 samples.

**Simulated, one group**, §7.1's cohort and kinds of site, 300 samples at 3 reads (35,656 calls),
default seed (`α_alt` 0.0005). Wrong calls against the truth, false-allele calls in brackets, and
calls differing from the exact integral:

| | exact | built | loop | share integrals |
|---|---:|---:|---:|---:|
| wrong | 1,671 (526) | 1,672 (540) | 1,697 (555) | 1,671 (526) |
| differing from exact | — | 46 | 84 | **0** |

At the site kind with a third allele made only by sequencing errors, false-allele calls: exact 105,
built 117, loop 122, share integrals 105. In five more runs of the one-group prototype (the fitted
seed, `α_alt` 0.0054, at 300 samples and 3 reads, 300 and 10, 50 and 5; the default seed at 300 and
10, 50 and 5), it differs from the exact integral in at most 3 calls a run, the built method in up
to 35, the loop in up to 59; converging its preliminary pass changes none of these counts.

**Small cohorts**, measured after the Rust build (§9 step 5), §7.1's kinds of site, 40 of each.
Wrong calls against the truth for the exact integral / the built method / the loop / the share
integrals, and calls differing from the exact integral for the last three:

| seed | samples | reads | wrong | differing from exact |
|---|---:|---:|---|---|
| default (`α_alt` 0.0005) | 6 | 3 | 128 / 114 / 102 / 132 | 35 / 58 / 5 |
| default | 6 | 5 | 75 / 72 / 65 / 77 | 13 / 20 / 6 |
| default | 10 | 3 | 147 / 126 / 138 / 150 | 42 / 45 / 5 |
| default | 10 | 5 | 83 / 74 / 66 / 84 | 15 / 25 / 5 |
| default | 20 | 3 | 223 / 211 / 209 / 225 | 31 / 56 / 3 |
| default | 20 | 5 | 111 / 102 / 103 / 111 | 15 / 19 / 0 |
| fitted (`α_alt` 0.0054) | 6 | 3 | 110 / 96 / 97 / 109 | 22 / 44 / 5 |
| fitted | 6 | 5 | 67 / 67 / 64 / 67 | 6 / 12 / 0 |
| fitted | 10 | 3 | 154 / 139 / 143 / 153 | 34 / 42 / 1 |
| fitted | 10 | 5 | 72 / 71 / 71 / 72 | 3 / 6 / 0 |

About 1,200 calls a row at 6 samples, 2,000 at 10, 3,900 at 20. **The share integrals follow the
exact integral here too** (at most 6 calls differ). **But in cohorts of 6 to 20 the exact
integral makes more wrong calls than the loop**: under the default seed up to a quarter more (83
against 66 at 10 samples and 5 reads); under the fitted seed at 5 reads within 4. Every simulated
site carries real minor alleles, which the default seed holds rare a priori, and the loop's echo
(a sample's reads counted twice) happens to push the other way. That reading is not measured
(§8). One case is in the integration test: six samples at three reads, where the share integrals
call a sample showing three `T` reads `A/A` and the exact integral `A/T`; at five reads every
method agrees.

**Split cohorts**, §7.2's cohort, 40 sites of each kind. Wrong calls against the truth, false-allele
calls in brackets; no exact referee:

| F_ST | reads | loop with groups | built, per-group shares | share integrals | share integrals, groups ignored |
|---|---|---:|---:|---:|---:|
| 0.05 | 3 | 509 (189) | 500 (178) | 507 (174) | 508 (187) |
| 0.05 | 5 | 292 (80) | 289 (76) | 287 (73) | 304 (91) |
| 0.05 | 10 | 55 (21) | 58 (23) | 56 (21) | 54 (20) |
| 0.3 | 3 | 437 (138) | 412 (111) | 425 (114) | 472 (183) |
| 0.3 | 5 | 233 (88) | 224 (74) | 226 (71) | 273 (123) |
| 0.3 | 10 | 55 (22) | 55 (20) | 53 (20) | 57 (27) |
| 0.79 | 3 | 234 (109) | 207 (70) | **198 (52)** | 398 (272) |
| 0.79 | 5 | 106 (53) | 98 (32) | 96 (30) | 192 (138) |
| 0.79 | 10 | 20 (13) | 12 (5) | 10 (3) | 33 (25) |

About 10,000 to 10,600 calls a row. **Against the built per-group shares, the share integrals make
as many wrong calls (within 13 a row, either way) and fewer or as many false-allele calls in every
row but one** (0.3 at 3 reads: 114 against 111).

**Each group with its own minor allele**, §7.2's sites:

| reads | wrong in the group of 10: loop / built / share integrals | false-allele calls, both groups: loop / built / share integrals |
|---|---|---|
| 2 | 94 / 104 / 109 | 143 / 132 / **122** |
| 3 | 81 / 84 / 86 | 103 / 96 / **82** |
| 5 | 37 / 32 / 33 | 63 / 52 / **46** |
| 10 | 9 / 9 / 9 | 9 / 9 / 9 |

The one place the share integrals do worse is the group of 10 at 2–3 reads: 2 to 15 more wrong
calls than the loop or the built method, the coverage the owner leaves to refinement and imputation
(§1). **With the preliminary pass converged, no count in either split-cohort table changes.**

## 8. Not settled

- **A very small group.** Group `g`'s starting shares come from its own copies, so a group of 2
  samples (tomato16's second) sets them from 4 chromosomes. The share integral carries the
  uncertainty of a group's share through the drift model, and the starting shares are only read
  once; but the simulated groups had 10 samples or more. To be read in the oracle's tomato16 calls.
- **Four or more alleles.** Each share's integral against the rest, and the fill of the cross
  moments (§3.4), were not measured: the exact reference is affordable only at three alleles, and
  the grouped prototype was written for three. 25 of 5,081 tomato63 records have four or more
  alleles.
- **The share's F_ST' from one `u0`.** Every group's share drifts at the F_ST' of the cohort's mean
  minor total; a group whose own minor total differs a lot from the cohort's drifts at the wrong
  rate. Not measured on its own; inside the §7.3 split-cohort figures.
- **The seed in small cohorts.** With 6 to 20 samples, the exact integral, and the share integrals
  with it, make more wrong calls than the loop under the default seed (§7.3). If the cause is the
  seed holding minor alleles rarer than at sites that passed candidate selection, the remedy is
  the seed, not this method, and it would hold at two alleles as well. Not measured.
- **Ploidy above two.** The formulas hold; only diploid was measured, and one sample at ploidy
  four in the tests. Four alleles or more at a ploidy above two keep the loop.
- **Repeat tracts.** Several common allele lengths, no single major allele: the premise does not
  hold. They keep the loop.

## 9. Build plan

1. **Prototype, groups**: done (§7.2); per-group shares chosen.
2. **The mathematics**, in `src/calling/inference/exact_posterior/minor_alleles.rs`: the
   preliminary copies, the collapsed rows, the moments the two-allele computations return, the
   shares and the prior. Tests:
   - at two alleles, the same posteriors as `ExactPosteriorScratch` to 1e-11;
   - at one sample, the loop's Dirichlet-multinomial prior to 1e-7 (measured 5e-9: the
     quadrature's accuracy, since the integral runs even at one sample);
   - a sample whose reads said nothing changes no other sample's posterior;
   - relabelling the minor alleles relabels the output and changes nothing else;
   - an alternative allele as the major one;
   - against fixed numbers from the prototype at three and four alleles, and in a split cohort
     with an admixed sample, to 1e-4 (`benchmarks/multiallelic_exact/fixtures.py`).

   Done.

3. **Wiring**: the branch in `summarise_condition.rs`, the scratch's `K`-wide rows, the second
   switch, the integration test of `tests/ng_calling_loop_calls_genotypes.rs` at a three-allele
   site.

   Done. A split cohort that is not diploid is refused under either switch. The library tests
   that measure the loop's own passes and costs at three-allele loci ask for the loop by name.
   The integration test's fixture, at three reads a sample, has one sample showing only `T` and
   one only `C`; **both methods call them heterozygous with the major allele**, with genotype
   qualities within 0.3 of each other.

4. **The oracle**: which calls move on tomato16, tomato63, tomato315, and that the one-sample cases
   (hg002, tomato3x) do not move.

   Done 2026-12-12 (one pass, `--identity`, against the baseline recorded on 3c5f959b). **With the
   switch off, every output is byte-identical to the baseline**, so every change below comes from
   sites with three or more candidates. With it on, hg002, tomato3x, tomato1, every psp, both
   parameters files and both catalogs are unchanged, and each cohort's two calling routes still
   write the same VCF. Called genotypes that moved:

   | output | moved | of | records |
   |---|---:|---:|---|
   | tomato16, from psps | 7 | 27,846 | 1,780, unchanged |
   | tomato63, from alignments | 5 | 319,270 | 5,214 → 5,212 |
   | tomato315, from psps | 57 | 204,295 | 769 → 767 |
   | tomato16, refined | 1 | 28,341 | unchanged |
   | tomato315, refined | 873 | 240,454 | 769 → 767 |

   The two records tomato63 loses had QUAL 4.0 and 1.7. Most of tomato315's moves are the rarer
   minor allele's heterozygotes called homozygous for the major allele, at one or two reads a
   sample. At the largest, `SL4.0ch01:3426878` (13 `G/T` → `G/G`), **the prototype's exact
   three-allele posterior on the same likelihoods also calls none of the 13 `G/T`**; the loop
   called them through its echo. Refinement moves more because it draws from the posteriors.

   **The five preliminary passes from the seed do work the method depends on.** At that site,
   under the default seed (`α` 0.0005 an alternative), they leave `T` 0.14 of the minor
   frequency; converged, it is 0.36. Given the converged share (equal starting frequencies, or
   200 passes), the method calls all 13 `G/T`, as the loop did, and the exact posterior none.
   The reason: **a fixed share cannot say that a minor allele may not exist.** The exact posterior
   weighs that, and with a seed that makes a second alternative rare a priori and thirteen
   single reads that look like errors, it decides `T` is probably noise. The unconverged share
   happens to carry that doubt.

   Over every three-allele record of the baseline VCFs, calls that differ from the exact
   three-allele posterior (`share_integral.py vcf`, default seed, `F` 0, over the samples whose
   reads said something):

   | cohort | sites | calls | built (5 passes from the seed) | built, converged pass | loop |
   |---|---:|---:|---:|---:|---:|
   | tomato315 | 36 | 9,439 | 23 | 38 | 38 |
   | tomato63 | 153 | 9,333 | 42 | 43 | 45 |

   The built method agreed with the exact posterior on tomato315 only through its unconverged
   preliminary pass. **That led to the share integrals of §3.4**, which carry the doubt on
   purpose and do not depend on the preliminary pass (§7.3).
5. **The share integrals in Rust**, in `minor_alleles.rs`: the share-integral rows of §3.4, the
   order of the four integrals, the share's F_ST' in a split cohort, the cross-moment fill at four
   or more alleles, and the prior of §3.5 from the share moments in place of the Dirichlet's.
   Tests: step 2's list, with the fixtures regenerated from `group_share_integral.py` (three
   alleles, one group and split) and `share_integral.py` (four alleles, one group); and that the
   preliminary pass's length changes no call on the fixtures. Then the oracle again, as in step 4.

   Built (a697c47e). The fixtures come from `spec_shares.py`, the procedure of §3.4 at any
   allele count, identical to `group_share_integral.py` at three alleles; a 4,800-cell grid
   moves them by at most 7 in a million. Against them the module is within 1e-4; with the
   preliminary pass at 200 rounds no call moves; one sample at ploidy four gets the
   Dirichlet-multinomial prior to 1e-7. Four alleles or more at a ploidy above two are routed
   to the loop (`summarise_condition.rs`). The integration test moved from three reads a sample
   to five (§7.3, small cohorts).

   **The oracle** (one pass, `--identity`, d48de869) first stopped on tomato16, a split cohort:
   the share's F_ST came out at 0.99998, which the grouped integral refuses; it is now held
   inside the groups' range (§3.4). Then, as in step 4: hg002, tomato3x, tomato1, every psp,
   both parameters files and both catalogs unchanged; tomato16's and tomato315's two calling
   routes write the same VCF. Called genotypes that moved against the baseline (the loop) and
   against the first version:

   | output | against the baseline | against the first version | records |
   |---|---:|---:|---|
   | tomato16, from psps | 6 | 3 | 1,780, unchanged |
   | tomato63, from alignments | 43 | 42 | 5,214 → 5,213 |
   | tomato315, from psps | 55 | 29 | 769 → 767 |
   | tomato16, refined | 4 | 5 | unchanged |
   | tomato315, refined | 440 | 403 | 769 → 767 |

   **pvc's own calls against the exact three-allele posterior** (`tmp/pvc_vs_exact.py`: the
   prototype's exact integral on each baseline record's likelihoods, default seed, `F` 0, the
   calls compared by bases):

   | cohort | calls | baseline (the loop) | first version | share integrals |
   |---|---:|---:|---:|---:|
   | tomato315 | 9,439 | 40 | 28 | **10** |
   | tomato63 | 9,278 | 42 | 41 | **8** |

   tomato16 is a split cohort, which the one-group exact integral does not describe; its count
   is 34 of 537 calls in all three.
6. **Accuracy on rick**, with the owner's go-ahead: inbreeding_sim and giab_trio.
