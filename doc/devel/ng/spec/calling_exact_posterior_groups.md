# The exact posterior for a cohort split into genetic groups

**At an ordinary two-allele site in a cohort split into genetic groups, each sample's genotype
probabilities come from a two-level model: one ancestral allele frequency for the site, and each
group's frequency drawn around it.** The computation is the exact posterior of
[`calling_exact_posterior.md`](calling_exact_posterior.md), taken over the two levels instead of
one. It replaces the refusal of that spec's §5: a split cohort is called, not stopped.

Status: specified 2026-12-11 on the owner's decision, after a Python prototype
(`benchmarks/group_exact/proto.py`, branch `group-exact`; §8). Built on branch `group-exact`
2026-12-11: the computation in `calling::inference::exact_posterior::groups`, called at every
two-allele ordinary site of a split cohort (§6). Not yet measured on real data.

## 1. What this adds, and why

**Before this, a split cohort stopped before calling** while the exact posterior was on
(`RunError::SplitCohortUnderTheExactPosterior`, now removed). The two ways out both lost something:

- **Calling the cohort as one group** (`groups = 1` in the parameters file) gives up what the groups
  are for. A sample in a group where the allele is rare gets a prior from the whole cohort, where it
  may be common, and is called heterozygous too often. In the prototype's structured cohort at
  F_ST 0.25 and 3 reads a sample, that is 10,941 false heterozygous calls in outbred samples, against
  6,882 under the model below (§8).
- **The frequency loop with groups** (`cohort_groups_prior.md`), which is what pvc did before the
  refusal, brings back the loop's echo: a sample's own reads return to its prior through the other
  samples (`calling_exact_posterior.md` §1). In the same cohort it made 26,829 false variant calls at
  positions with no variant, against 99.

The model below keeps the groups and has no echo.

## 2. The model

**In words.** A site has one ancestral frequency of the alternative allele, `p₀`, which the groups
inherited. Each group then drifted away from it on its own: group `g`'s frequency `p_g` is drawn
around `p₀`, spread more widely the more that group has diverged (its F_ST). A sample wholly in
group `g` draws its two copies from `p_g`. This is the Balding–Nichols model, the standard model of
population structure behind F_ST, and the one the groups research simulated
(`benchmarks/cohort_groups/glsim.py`).

**The two levels.**

```text
p₀            ~ Beta(α_alt, α_ref)                              the locus's seed, unchanged
p_g | p₀      ~ Beta(p₀·c_g, (1 − p₀)·c_g),   c_g = (1 − f_g) / f_g
```

- `f_g` is group `g`'s F_ST from the ancestral population (§3). Its frequency has mean `p₀` and
  variance `f_g·p₀(1 − p₀)`.
- The seed `Beta(α_alt, α_ref)` is the locus's seed concentration (`calling_priors.md` §2.3),
  unchanged. It now describes the ancestral frequency instead of the cohort's (§9).
- **Given `p₀`, the groups are independent.** That is what keeps the computation to integrals over
  one frequency at a time (§4).

**With one group there is no second level.** The group's frequency is the population's, the seed
is its prior, and the computation is exactly `calling_exact_posterior.md`'s, to the bit. An unsplit
cohort is one group (`genetic_groups::membership`), so every run that is not split calls exactly as
it does today.

**Only diploid cohorts are split.** The groups fit refuses any other ploidy
(`OneGroupReason::NotDiploid`), so a run with two or more groups is always diploid. The formulas
below use two copies a sample.

## 3. Each group's F_ST, from the parameters file

**The parameters file stores the F_ST between each pair of groups** (`fst_between_groups`, Hudson's
estimator with the estimation noise taken off; `parameters_file.md`). The model needs each group's
F_ST from the ancestral population instead.

Under the model the two are tied: for groups `g` and `h`,

```text
E[(p_g − p_h)²]                       = (f_g + f_h) · p₀(1 − p₀)
E[p_g(1 − p_h) + p_h(1 − p_g)]        = 2 · p₀(1 − p₀)
so Hudson's F_ST between g and h      = (f_g + f_h) / 2
```

so each pair's F_ST is the mean of the two groups' own.

- **Two groups**: one pair and two unknowns. Each group gets the pair's value: `f₁ = f₂ = F₁₂`.
- **Three or more**: the pairs outnumber or equal the groups, and `f` is the least-squares solution
  of `(f_g + f_h)/2 = F_gh` over all pairs, solved once per run.
- **Every `f_g` is held inside [0.001, 0.99].** The lower bound keeps `c_g` finite. A pair's F_ST
  is at least its break-even (the merge rule, `cohort_groups_prior.md` §9.6), and the run logs the
  values before clamping. *Corrected 2026-12-20 (review,
  `exact_posterior_groups_multiallelic_2026-12-20.md`):* a solution below 0.001 does not mean the
  pairs disagree with the model. A group that sits between two others fits it exactly at 0: pairs'
  F_ST of 0.8, 0.5 and 0.3 solve to 0.99 (clamped from 1.0), 0.6 and 0, reproducing all three. Such
  a group is held at 0.001, the narrowest drift any group gets.

**Where the values live.** The run's group membership holds each group's `f_g`
(`GroupMembership::with_fst_between_groups`), solved once when the membership is built: from the
fit's pairs, rounded to three decimals as the file writes them, so a run that fits and calls in one
go calls as one that reads the file; or from the file's `fst_between_groups`. **A file that splits
the cohort must carry one F_ST a pair**, each a fraction, or it is refused when read. The membership
keeps the pairs as given, and a run writes them back unchanged.

The prototype measured how much an error in `f` costs: at half and at twice the true F_ST, the
errors at true variants moved by less than 4 in 1,000 (§8).

## 4. The posterior

Write `m_j(p)` for how probable sample `j`'s reads are if its group's frequency is `p`, averaged
over its genotypes, as in `calling_exact_posterior.md` §2. Each group's **evidence** at frequency
`p` is the product of its samples' `m_j(p)`:

```text
E_g(p)    = Π_j m_j(p)^(Q_jg)          Q_jg: sample j's share in group g
```

A sample wholly in `g` has `Q_jg = 1` there and 0 elsewhere. A sample with shares in several groups
contributes to each in proportion to its share (§4.2).

**How likely the group's reads are, given the ancestral frequency**, is its evidence averaged over
where the group's frequency may have drifted:

```text
I_g(p₀)   = ∫ Beta(p; p₀·c_g, (1 − p₀)·c_g) · E_g(p) dp
```

and the whole cohort's reads, given `p₀`, is the product `Π_g I_g(p₀)`, because given `p₀` the
groups are independent.

### 4.1 A sample wholly in one group: exact

For sample `i` wholly in group `g`, the prior on its group's frequency, given **every other
sample's reads**, is

```text
prior_i(p)  ∝  R_g(p) · E_g(p) / m_i(p)

R_g(p)      = ∫ Beta(p₀; α_alt, α_ref) · Π_{h ≠ g} I_h(p₀) · Beta(p; p₀·c_g, (1 − p₀)·c_g) dp₀
```

In words: what the other groups' reads say about the ancestral frequency (`R_g`), passed down to
group `g` and multiplied by the evidence of group `g`'s other samples. The genotype posterior is then
`calling_exact_posterior.md` §2's:

```text
P(k | all reads) ∝ L_i(k) · ∫ prior_i(p) · P(k | p, F_i) dp
```

**`R_g` is the same for every sample of the group**, so after it is computed each sample costs
what it costs in the one-group posterior: a sum over the group's points.

### 4.2 A sample with shares in several groups: two approximations

A sample with shares in several groups is mixed: each of its copies comes from group `g` with
chance `Q_ig`, so its frequency is `π_i = Σ_g Q_ig · p_g`. Its reads depend on several group
frequencies at once, which breaks the one-frequency-at-a-time structure. Two approximations restore
it:

1. **As evidence for the other samples**, its `m_i` enters each group's evidence raised to its
   share in that group: `m_i(p)^(Q_ig)` in `E_g`. This is exact at shares of 0 and 1, and is the
   same weighting by share the loop's group prior uses for copies (`group_cohort.rs`).
2. **For its own genotype**, the prior needs only the first two moments of `π_i`, because a diploid
   genotype prior is a quadratic in the frequency:

   ```text
   P(0) = (1 − F)·(1 − 2E[π] + E[π²]) + F·(1 − E[π])
   P(1) = (1 − F)·2·(E[π] − E[π²])
   P(2) = (1 − F)·E[π²] + F·E[π]
   ```

   Given `p₀`, the groups are independent, so `E[π | p₀]` and `E[π² | p₀]` come exactly from each
   group's mean and second moment given `p₀`, each computed with the sample's own `m_i^(Q_ig)`
   taken out of that group's evidence. They are then averaged over `p₀`, weighted by
   `Beta(p₀; α_alt, α_ref) · Π_g I_g^(−i)(p₀)`, where `I_g^(−i)` is `I_g` with the same factor
   taken out.

**"Wholly in one group" means a share of at least 0.999.** Below that a sample takes §4.2's
route. The threshold is the prototype's, and §9 lists it as not settled: NGSadmix's shares are
rarely exactly 1, and at F_ST 0.05 only 9 of 53 simulated samples reached 0.999.

## 5. The points

Every integral is a weighted sum over frequencies, the **points**, as in
`calling_exact_posterior.md` §3. There are two sets:

- **each group's points**, over its own frequency `p_g`;
- **the ancestral points**, over `p₀`.

Both are placed at each site from that site's evidence.

### 5.1 Each group's points

**Placed from the group's evidence alone, under a flat prior on `p`**: the curve `E_g(p)` in
`z = logit p`.
Leaving the prior out lets the points cover wherever any ancestral frequency could send the group.

The rule is `calling_exact_posterior.md` §3's, with the group in place of the cohort:

1. **A peak.** Newton's method finds the curve's mode and width `σ`, with exact derivatives
   (each `m_j` is a polynomial in `p`, raised to its share). 24 Gauss–Legendre points cover the
   mode ± 7σ. Where there is no interior maximum, there is no peak.
2. **The rest** of `[p_e,g, 1 − p_e,g]` is cut into 12 equal cells in `z`. A cell is kept, with
   three Gauss–Legendre points, where some member's curve with its own reads taken out
   (`E_g / m_i^(Q_ig)`) reaches 1 in 10¹⁰ of that member's total at the cell's midpoint, or a
   neighbouring cell's does.
3. **The two ends**, `[0, p_e,g]` and `[1 − p_e,g, 1]`, with
   `p_e,g = 0.01 / (2·W_g)` capped at 0.25, and `W_g = Σ_j Q_jg` the group's summed shares (at
   least 1). On an end, **the evidence is taken as a straight line** between its values at the two
   ends of the interval. Its value at `p = 0` needs no evaluation: `m_j(0) = L_j(0)`, the
   likelihood of carrying no copy. The integral against the drift Beta is then exact from that
   Beta's incomplete moments:

   ```text
   ∫₀^(p_e) Beta(p; a, b) · p^r dp  =  B(a + r, b) / B(a, b) · I_(p_e)(a + r, b),     r = 0 … 3
   ```

   with `I_x` the regularised incomplete Beta (`genetics::regularised_incomplete_beta`). `r` up to
   3 covers the straight line times the genotype prior's quadratic.

   **The upper end is integrated as a lower end**, in `q = 1 − p` against `Beta(q; b, a)`, and
   the polynomial is rewritten in `q`. Written directly as `I_1(…) − I_(1 − p_e)(…)`, it would
   subtract two numbers close to 1 and lose the digits that matter when the drift Beta's mass near
   1 is small.

**Why a straight line is enough on an end.** An end matters only where the group's reads are
consistent with the allele being absent from the group (or fixed in it). There the evidence barely
changes over an interval a hundredth of a chromosome wide. Where a group's reads show the allele,
the evidence at the end is negligible against its peak, and the error there does not reach the
posterior.

**Why the drift Beta needs no points of its own.** Between the ends, the integrand is
`Beta(p; p₀c_g, (1 − p₀)c_g) · E_g(p)`, and the points follow only `E_g`. The drift Beta's width
is `√(f_g·p₀(1 − p₀))`. The evidence peak's is about `√(p(1 − p)/(2·n_g))`, for `n_g` samples' worth
of information. **A pair of groups is kept only above its break-even**, the F_ST at which a group's
frequency is better estimated from its own samples than from the cohort (`cohort_groups_prior.md`
§9.6), and that is about where the drift becomes wider than the evidence. So in a fitted split the
drift Beta is at least about as wide as the evidence peak, and the evidence's points resolve it.

**Where it is not, the peak's points are cut into pieces.** Below the merge rule, or with deep
groups, the drift Beta can be narrower than the evidence peak; 24 points spread over the peak's
± 7σ then sample a narrow Beta too coarsely. Measured against the dense grid, F_ST 0.01 with ten
reads a sample was off by 2 in 10,000. So the peak interval is cut into `⌈σ / σ_drift⌉` equal
pieces, at most 8 (`PEAK_PIECES_MAX`), each with its own 24 points, where
`σ_drift = √(f_g / (p(1 − p)))` is the drift Beta's width in `z` at the peak. A split fitted
above its break-even gets one piece, as before. With the pieces, every case tried (F_ST 0.003 to
0.03, 3 to 30 reads) is within 3 in 100,000 of the dense grid.

### 5.2 The ancestral points

The integrand over `p₀` is `Beta(p₀; α_alt, α_ref) · Π_g I_g(p₀)`. Evaluating it at a new `p₀`
costs no sample evaluation, only a sum over each group's points of the drift Beta's density
(§6). Its points follow `calling_exact_posterior.md` §3 again:

1. **The two ends**, `[0, p_e]` and `[1 − p_e, 1]`, `p_e = 0.01/(2n)` as today, with four
   Gauss–Jacobi points weighted by the seed's own pile-up. As `p₀ → 0` the drift Beta collapses
   onto 0 and `I_g(p₀)` tends to the group's evidence at 0, a smooth limit.
2. **The peak**, by Newton's method on `ln Beta(p₀) + Σ_g ln I_g(p₀)` in `z = logit p₀`. The
   derivatives are taken by **finite differences**, a step of 10⁻³ in `z` (`ANCESTRAL_STEP`).
   Exact ones would need digamma and trigamma of `p₀·c_g` and `(1 − p₀)·c_g` inside every
   `I_g`; the curve is smooth on the scale of the step, and only the peak's position and width
   come from it, not any weight. 24 Gauss–Legendre points over ± 7σ.
3. **The rest**: 12 cells in `z`, kept where the integrand reaches 1 in 10¹⁰ of its total at the
   cell's midpoint, or where it does **with any one group's `I_g` left out**, or a neighbouring
   cell's does. Leaving a group out stands in for leaving one sample out. One sample can never move
   the curve further than its whole group does, and testing each sample separately would cost an
   evaluation per sample.

### 5.3 Leaving one sample out

**Shared points keep leaving one out a subtraction**, as today:

- `R_g` is built from every group but `g`;
- a member's own `ln m_i` is taken off `ln E_g` at each of `g`'s points;
- on an end, it is taken off the straight line's two values.

## 6. What leaves the locus

Unchanged from `calling_exact_posterior.md` §4:

- the genotype probabilities, the call and the genotype quality come from each sample's posterior;
- the cohort's expected copies are summed in row order;
- `passes` is 1 and `converged` true;
- site quality reads the likelihood table and the seed.

**The refusal goes.** `RunError::SplitCohortUnderTheExactPosterior` is removed, and
`a_split_cohort_is_refused_while_the_exact_posterior_is_on` is replaced by
`a_split_cohort_is_called_where_it_is_diploid_and_refused_where_it_is_not`. Whether a two-allele
ordinary site is called exactly does not depend on the groups, so the sample that splits a cohort
changes the prior and never the computation. `tests/ng_calling_loop_calls_genotypes.rs` calls a
split cohort through the shipped path
(`a_cohort_split_into_two_groups_is_called_by_the_exact_posterior_with_the_groups`).

**One narrower refusal replaces it: a split cohort that is not diploid**
(`RunError::SplitCohortThatIsNotDiploid`). §4.2's moments are a diploid's, and the pre-pass never
splits a cohort of another ploidy (its group fit answers one group, "not diploid"), so only a
hand-edited file reaches it. The message gives the same way out, `groups = 1`. With the exact
posterior off, the loop calls a split cohort at any ploidy.

The rest of `calling_exact_posterior.md` §5 stands:

- a repeat tract or a contaminated site is called by the loop. *Amended 2026-12-20:* a site with
  three or more alleles is not, where `minor_alleles_together_at_multi_allele_sites` is on (the
  default): it is called by the major allele against the rest, each group's split of the minor
  frequency included (`calling_multiallelic_posterior.md`);
- the loop keeps its group prior and its pull of 10 chromosomes towards the cohort
  (`POOLED_PULL_CHROMOSOMES`).

The two-level model has no pull constant. A small group's frequency borrows from the ancestral
frequency, a lot when its F_ST is low and little when it is high.

**The same bits on every platform and at any thread count**, as in `calling_exact_posterior.md`
§3:

- every logarithm, exponential, `lgamma` and incomplete Beta goes through `crate::float` or the
  portable functions in `genetics.rs`;
- groups are taken in their order, samples in row order, points in their order.

## 7. Cost

Per site, with `G` groups, about 30 points a group and 30 ancestral points:

| work | count | compared with today |
|---|---|---|
| a sample's reads evaluated at a frequency (a few multiplications and a logarithm) | a sample wholly in one group: its group's points, about 44 with the peak search; a mixed sample: every group it has a share in | the same for a sample wholly in one group |
| the drift Beta's density at a group point, for an ancestral point (one exponential) | `30 · 30 · G` | new; about 2,700 at 3 groups |
| incomplete Beta moments on the ends | `30 · G · 2 ends · 4 moments` | new; about 720 at 3 groups |
| `R_g` at a group's points | `30 · 30 · G`, reusing the densities above | new |
| a mixed sample's moments | `30 · 30 · G` per mixed sample | new; dominates where most samples are mixed |

At 100 samples wholly in groups, the cohort's evaluations are about 4,400 a site, and the drift
terms add 3,400 or so: on the order of the posterior's cost again. At 1,000 samples the drift
terms are a tenth. **A cohort of mostly mixed samples costs 30 times more per mixed sample**, which
is why the threshold of §4.2 needs measuring on real shares (§9).

## 8. Measured so far

The Python prototype, on `glsim.py`'s structured cohort:

- **The samples:** groups of 24, 16 and 10, half of each inbred at F = 0.97, plus 3 outbred
  samples mixed half and half between two groups.
- **The positions:** 20,000 variable positions, and positions with no variant standing for 99
  times as many.
- **What every method gets:** the same seed, the shares fitted by NGSadmix's EM (as pvc fits them),
  and the true inbreeding coefficients.
- **How the points differ:** the prototype integrates on a fixed grid of 122 frequencies, not the
  points of §5.

F_ST 0.25, 3 reads a sample:

| method | wrong genotypes at true variants (of 570,330) | false variant calls at positions with no variant | outbred samples: true heterozygotes found (of 69,964) / false heterozygotes |
|---|---|---|---|
| frequency loop with groups | 29,349 | 26,829 | 50,862 / 7,559 |
| exact posterior, cohort as one group | 31,223 | 99 | 50,965 / 10,941 |
| this model | 29,521 | 99 | 50,270 / 6,882 |
| this model, F_ST set to half the truth | 29,520 | 99 | 50,393 / 7,106 |
| this model, F_ST set to twice the truth | 29,625 | 99 | 50,079 / 6,759 |

The other settings:

- **At 10 reads** the three methods are within 5 in 100 of each other at true variants. The loop
  still makes 693 false calls at positions with no variant, and neither exact method makes any.
- **At F_ST 0.05** they are within 3 in 1,000 at true variants. This model makes the fewest false
  heterozygotes in outbred samples: 8,899, against 8,934 for the loop and 9,398 for one group.
- **True shares instead of fitted ones** change the false heterozygotes by under 1 in 100.

## 9. Not settled

- **The points of §5 are untested.** The prototype used a fixed grid. The build compares them with
  a dense grid of 2,000 frequencies on `glsim.py` cohorts:
  - 15, 50, 200 and 1,000 samples;
  - 1 to 10 reads a sample;
  - F_ST from each pair's break-even up to 0.8.

  It must hold every genotype probability of a sample wholly in a group within 10⁻⁴, the one-group
  posterior's measured accuracy. A mixed sample is held to the same approximation on the dense grid.
- **Real data.** The prototype's cohort was drawn from the model itself, so it favours the model.
  Tomato's groups have pairwise F_ST of 0.76 to 0.80 (`cohort_groups_prior.md` §11.3), well
  above anything simulated here. The tomato 100-accession run and the structured simulation with
  mapped reads (`benchmarks/cohort_groups/structured_sim/`) are the checks; both run on rick.
- **The share threshold** of 0.999 for "wholly in one group" sets both the cost and how many
  samples take the approximation. To be measured on real fitted shares.
- **The seed as the ancestral prior.** The seed is fitted from the cohort's pooled frequencies,
  which spread less than any one group's. Under the model the pooled frequency is closer to `p₀`
  than any group's is, so the seed is the better fit of the two, but not an exact one.
- **The 172 extra errors at true variants** against the loop (F_ST 0.25, 3 reads, the table in §8)
  are probably the loop's echo helping a sample whose own reads show the variant. Not confirmed.
- **Groups and contamination together** still go to the loop, as contamination alone does.
