# Calling a two-allele site from the exact posterior

**At an ordinary site with two alleles, each sample's genotype probabilities are computed directly
from every sample's reads, with no iteration.** This replaces the frequency loop of
`calling_em_loop.md` at those sites. The loop still calls every other locus (§5).

Status: built (2026-12-11; on `principled` since its merge, c3863a51), on the owner's decision
after the frequency-loop report (`doc/devel/reports/freq_loop_2026-12-10.md`) and the quadrature report
(`doc/devel/reports/gauss_quadrature_2026-12-11.md`).

## 1. What it replaces, and why

The frequency loop estimates the site's allele frequency from the samples' genotype probabilities,
scores every sample against that estimate, and repeats until the estimate settles. Each sample's
prior is built from the other samples' expected allele copies, but those copies were computed
under a prior that already held this sample's own expected copies. So **a sample's reads reach its
own prior a second time, through the other samples** — the loop's *echo*.

The echo makes a site where a few samples show weak evidence for a variant look more certain than
the reads justify. In simulations with the same seed, the loop made more errors than the exact
posterior at every cohort size above one sample and every depth below ten reads, and far more
false variant calls: up to 263 more errors per 1,000 true variant genotypes, at 5 outbred samples
and 1 read (freq-loop report, Table 1). The exact posterior's reported probabilities were also
honest where the loop's were not.

## 2. The posterior

For sample `i` and a genotype carrying `k` copies of the alternative allele, out of `m` (the ploidy):

```text
P(k | all reads) ∝ L_i(k) · ∫ Beta(p; α_alt, α_ref) · Π_{j≠i} m_j(p) · P(k | p, F_i) dp

m_j(p)      = Σ_k P(k | p, F_j) · L_j(k)
P(k | p, F) = (1 − F) · C(m, k) p^k (1 − p)^(m−k)  +  F · ( [k = 0] (1 − p) + [k = m] p )
```

- `p` is the alternative allele's frequency in the population.
- `L_j(k)` is how probable sample `j`'s reads are if it carries `k` copies: the genotype
  likelihood row the loop also reads (`read_likelihoods.md`).
- `m_j(p)` is how probable sample `j`'s reads are at frequency `p`, averaged over its genotypes.
- `F_j` is sample `j`'s inbreeding coefficient, as the loop uses it (`calling_priors.md` §3.2).
- `Beta(α_alt, α_ref)` is the locus's seed concentration (`calling_priors.md` §2.3), unchanged.

In words: the frequency is weighted by how well it explains **every other sample's reads**, and the
sample's genotype prior is averaged over that weighting. The other samples enter through their
reads, never through their posteriors, so there is no echo and nothing to iterate.

**At one sample there is no other sample**, the integral is the Dirichlet-multinomial on the seed
alone, and the posterior is the loop's to within the integral's accuracy (§3). A test pins this
(`call_locus_calls_a_cohort_of_one`).

**A sample whose reads said nothing** has an `m_j(p)` that is the same at every `p`, so it changes
no other sample's posterior without a rule saying so. Its own posterior is the prior given the
others. Its expected copies are held at zero, as the loop holds them (`calling_em_loop.md` §7).

## 3. The integral's points

The integral is computed as a weighted sum over frequencies, the *points*. All samples at a site
share the same points, which keeps leaving one sample out a subtraction: the cohort's
`Σ_j ln m_j(p)` at each point, less the sample's own term.

**No fixed set of points serves the whole range of cohort sizes** (quadrature report, Tables 1
and 2). With *n* samples the integrand is a polynomial of degree `m·n` against the Beta, so
Gauss–Jacobi quadrature with `n + 1` points is exact, and 20 points change no call up to 63
samples. At a thousand samples, however, the frequency posterior at a common variant is a peak a
few hundredths wide, and 40 fixed points, Gauss–Jacobi or a logit-spaced grid, move genotype
probabilities by up to 0.3.

So the points are chosen at each site from that site's own cohort posterior, in `z = logit p`:

1. **The two ends**, `[0, p_e]` and `[1 − p_e, 1]` with `p_e` a hundredth of one chromosome's share
   of the cohort (`0.01 / (m·n)`, at most 0.25). Four Gauss–Jacobi points each, weighted by the
   Beta's own pile-up at that end (`p^(α_alt − 1)` at 0, `(1 − p)^(α_ref − 1)` at 1). Most of the
   seed's mass is against zero, where the integrand barely varies.
2. **The peak.** Newton's method on the cohort's log posterior in `z` finds its mode and width
   `σ`. Each `m_j` is a polynomial in `p`, so the derivatives are exact and a Newton step costs one
   pass over the samples. 24 Gauss–Legendre points cover the mode ± 7σ. Where there is no interior
   maximum (a site no read varies at), there is no peak and the cells below carry the integral.
3. **The rest** of `[p_e, 1 − p_e]` is cut into 12 equal cells in `z`. Each cell's midpoint is
   evaluated first. A cell is kept, with three Gauss–Legendre points (the midpoint is one), where
   some sample's leave-one-out density at its midpoint reaches 1 in 10¹⁰ of that sample's total, or
   a neighbouring cell's does. This catches the second hump a sample's own reads can leave behind:
   a singleton's posterior, with its own reads taken out, sits near zero, away from the cohort's peak.

Measured against the exact answer on simulated cohorts of 5 to 1,000 samples at 1 to 10 reads,
outbred, inbred and admixed: **every genotype probability within 8 in 100,000**, one call in 27
million changed (a tie), at about 28 points and 44 evaluations of the samples' read probabilities
a site (quadrature report, §5). The worst cases are rare variants, 1 to 4 copies in the cohort.

**The same bits on every platform.** Every logarithm and exponential goes through `crate::float`;
the Gauss–Legendre points are constants; the Gauss–Jacobi points are computed by an eigenvalue
routine using only `+ − × ÷` and `sqrt`. Sums over samples run in row order, so the same evidence
gives the same bits at any thread count. **Swapping two samples moves the last binary place** of
other samples' probabilities, because the cohort's sum is taken in a different order; the loop's
sum over expected copies had the same property and its tests happened not to show it.

## 4. What leaves the locus

The final pass (`calling_em_loop.md` §2's `finally`) reads each row's exact posterior instead of
scoring the sample once more; genotype quality, the call and the posterior row written to the
VCF come from it exactly as from the loop's last E-step.

- **The cohort's expected allele copies**, which emission and site filtering read, are the sum
  over samples of each sample's expected copies under its exact posterior, in row order, with zero
  for a sample whose reads said nothing.
- **`passes` is 1 and `converged` is true.** There is no iteration to run out of passes.
- **Site quality is unchanged**: it reads the genotype likelihood table and the seed, never the
  loop (`calling_quality.md` §3.2).

## 5. Where it applies, and where the loop stays

The exact posterior calls a locus when all of these hold:

| condition | why the loop keeps the others |
|---|---|
| an ordinary site (the generic path) | a repeat tract has many alleles and its own seed from allele length variation (`calling_loop_ssr.md`) |
| exactly two candidate alleles | with three or more, the frequency is a vector of proportions; the points of §3 cover one dimension. Such a site is called by the major allele against the rest instead, also without the loop, where `minor_alleles_together_at_multi_allele_sites` is on (on by default; [`calling_multiallelic_posterior.md`](calling_multiallelic_posterior.md)) |
| the cohort is one genetic group, or a split cohort of diploids | a split cohort needs a frequency per group: built, [`calling_exact_posterior_groups.md`](calling_exact_posterior_groups.md) (below). A split cohort that is not diploid is refused |
| no fitted contamination | the contaminant term reads the site's own frequency estimate and moves with the loop (`read_likelihoods.md` §3.6) |

`CallingLoopConfig::exact_posterior_at_two_allele_sites` (on by default) turns it off at every
locus, which the loop's own tests and any comparison of the two need.

**A cohort split into genetic groups is called by the same rule, never handed to the loop**
(amended 2026-12-11, twice). Every run is called with a group membership, and a cohort that is not
split is one group holding every sample (`genetic_groups::membership`). At a two-allele ordinary
site of a split cohort, the exact posterior takes the groups into account
([`calling_exact_posterior_groups.md`](calling_exact_posterior_groups.md)), so one more sample, the
one whose arrival splits the cohort, changes the prior and never which computation runs. Between
the first amendment and that build, such a cohort was refused
(`RunError::SplitCohortUnderTheExactPosterior`, removed). A split cohort that is not diploid is
still refused (`RunError::SplitCohortThatIsNotDiploid`): the grouped computation is written for
diploids.

## 6. Cost

Per site, about 44 evaluations of every sample's `m_j(p)` (each a few multiplications and one
logarithm), then one exponential per sample per point for the posterior. The loop costs one prior
evaluation per sample per pass, typically 3 passes plus the first and final ones, each prior a
Dirichlet-multinomial row with `lgamma` terms. Measured cost on real runs: §7.

*Amended 2026-12-20 (review, `exact_posterior_core_2026-12-20.md`):* the code takes about two
exponentials a sample a point, not one: the second is the test that decides which scan cells are
kept. Newton's search for the peak (up to 10 passes over the samples) is not counted above either.

## 7. Not settled

- **Real data.** The simulations have no mapping errors, contamination or duplications. A model
  that discounts a lone non-reference read should be more robust to them, not less; untested.
- **Cohorts above 1,000 samples.** The peak's points follow its width, so they should hold.
- **A spectrum that is not a Beta** (the windowed or group spectrum): only the points' weights
  change, but untested.
- **Sites with three or more alleles**: built as the major allele against the rest
  ([`calling_multiallelic_posterior.md`](calling_multiallelic_posterior.md)); its four-allele fill
  was not measured against an exact referee.
- **Speed on real runs**, from the code-quality oracle's timing pass.
