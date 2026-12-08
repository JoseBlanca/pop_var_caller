# Implementation plan: genetic groups in the genotype prior, genome-wide (2026-12-08)

*Owner decision, 2026-12-08: build the genome-wide version — the Wigner rule for how many axes are
real, plus soft group membership — following
[`../../reports/cohort_groups_2026-12-08.md`](../../reports/cohort_groups_2026-12-08.md). Grouping by
region is not part of this plan. Branch `cohort-groups`.*

## 1. What changes, in words

Today every sample's genotype prior at a locus is built from what **all the other samples** showed
there: their expected allele copies, summed, added to the run's starting concentration
([`../spec/calling_priors.md`](../spec/calling_priors.md) §6). In a cohort made of genetic groups that
sum describes no group, and each sample looks more homozygous than it is (the Wahlund effect).

After this change:

1. **The parameter pre-pass fits each sample's membership in G genetic groups**: a share in each
   group, summing to 1. G is one more than the number of axes the Wigner rule keeps. A cohort with no
   axis above noise has one group, and everything downstream is exactly today's.
2. **Calling weights the other samples by shared membership.** At each locus, each group's allele
   copies are the samples' expected copies weighted by their share in that group. A sample's
   frequency is its own mixture of its groups' frequencies, with itself left out. That frequency is
   pulled towards the cohort's, more strongly when the sample's groups are small.
3. **The inbreeding coefficient offered to calling is measured against those frequencies** (within
   the sample's own groups), not against the pooled ones. Otherwise the Wahlund excess would be
   corrected twice: once by the frequencies, once by an inflated coefficient.

## 2. Where this departs from the spec, and why

[`calling_priors.md`](../spec/calling_priors.md) §10 deferred this change and set three conditions.

- **"Borrow strength across the panel, never partition it."** The case behind it was contamination
  with frequencies fitted inside groups of twelve, each sample's frequency from its group alone. Soft
  membership with the pull does not partition:
  - every sample's frequency draws on every sample whose membership it shares;
  - small groups are pulled towards the whole cohort.

  The report measured it within 0.5 in 100 heterozygotes of the continuous regression §10 proposes
  (report §4.1), with the pull halving the false heterozygotes small groups add (§4.2).
- **"Gate on how many components are significant under the Tracy–Widom criterion."** Measured
  unusable here: it found 10 axes in a single simulated group of 200 samples, because inbred samples
  and uneven depth make the noise unequal across samples (report §3.2). Replaced by the Wigner rule.
- **About twenty samples per fitted parameter.** The Wigner rule found no axis at 10 samples or fewer
  in any simulated case, and did find them at 50. This plan adds no separate sample-count gate.
  Whether one is needed between 10 and 50 samples is to be measured in step 5.

§10's two other requirements are kept:

- the evidence the cohort supplies, Σα′, stays an effective count of chromosomes (§4.2 below);
- every frequency is held inside [0, 1].

§10's leak — a sample's membership is fitted from data that include its own reads — stays, and is
stated in the code.

## 3. The pre-pass: axes and membership

**Where.** In the joint fit, after the read-group error rates are fitted, beside the contamination
fit (`parameter_estimation/joint/contamination.rs`). That fit already builds what is needed:

- markers from the census, where the census is the sampled positions;
- each sample's read counts at each marker;
- the similarity matrix and its leading eigenvectors.

Today all of that runs only when sequencing batches are declared. The marker and matrix code moves
into a module both fits use, and the group fit runs on every cohort of 8 or more samples with reads.

**Steps.**

1. **Markers and their likelihoods.** Start from the contamination fit's markers: census positions
   with at least 8 samples with reads, leaving out positions the fit judges mismapped or noisy, as
   now. Then, *owner decision 2026-12-08*:
   - keep only common ones, pooled minor-allele frequency of at least 0.05 (major allele below
     0.95), the cut the research used;
   - cut the analysed genome (the run's regions, or every contig) into **5,000 segments of equal
     length** and keep **one marker per segment**: the one whose census hash is lowest, so the
     choice is random within the segment, the same in every run, and not biased towards a
     segment's start. A segment without a common marker contributes nothing.

   Why one per segment: the similarity between samples is a sum over markers, so a stretch dense in
   variants would otherwise outvote the rest of the genome. Measured on the research scripts
   (report §9): on tomato1 and tomato2 the axes kept are the same as with every common site and the
   groups nearly so; at F_ST 0.05 and 3x the groups were found in 2 of 3 simulated cohorts, against
   3 of 3 with every common site and 0 of 3 at 1,000 segments. The owner judged structure that weak
   irrelevant to the prior.

   At least 100 markers must remain, or G = 1 with the reason logged. A marker's genotype
   likelihoods come from its read counts and the read groups' fitted error, the binomial the
   contamination fit's `dosage_of` already uses.
2. **Axes.** The similarity matrix with its diagonal set to zero. Keep each eigenvalue above 1.5 ×
   2s√N, where s is the spread of the off-diagonal entries and N the number of samples. K axes give
   G = K + 1 groups. A cap of 6 axes bounds the cost.
3. **Membership.** NGSadmix's EM over the markers' likelihoods: shares Q[sample][group] and a
   frequency per group per marker. It starts from k-means on the K axes. It stops when the
   log-likelihood gains less than 1 in 10⁶, or at 500 rounds.
4. **Output.** G, and Q per sample by name. The per-marker group frequencies are not kept: calling
   refits them at its own loci.

**At the ends of the range.**

- One sample, or fewer than 8 with reads at enough markers: G = 1, logged with the reason.
- Thousands of samples: the similarity matrix is the cost the contamination fit already pays
  (about 40 s on one thread at 2,000 samples and 35,000 markers). The EM costs samples × markers × G
  per round; the report measured 43 s for 100 rounds at 1,000 samples × 5,000 sites on one thread.
  The fit should run on at most 1,000 samples, with the rest's membership fitted against the group
  frequencies held fixed, which is cheap. I propose to build that cap only if step 5 measures a cost
  worth it.

## 4. Calling

### 4.1 The cohort term

Notation for one locus: e_j(a) is sample j's expected copies of allele a under its current
posterior, m_j its ploidy, and Q_jg its share in group g.

```text
group copies          C_g(a) = Σ_j Q_jg · e_j(a)          N_g = Σ_j Q_jg · m_j
sample i, group g     p_g(a | not i) = (C_g(a) − Q_ig · e_i(a)) / (N_g − Q_ig · m_i)
sample i's frequency  f_i(a) = Σ_g Q_ig · p_g(a | not i)
its evidence          n_i = Σ_g Q_ig · (N_g − Q_ig · m_i)        (chromosomes' worth)
pulled                w_i = n_i / (n_i + c),   f′_i(a) = w_i · f_i(a) + (1 − w_i) · f_pooled(a | not i)
concentration         α′_i(a) = α_seed(a) + n_i · f′_i(a)
```

c is the pull's strength in chromosomes. I propose c = 10, five diploid samples, as measured in the
report; it is a constant, not a fitted value.

**With one group the formula is today's, exactly.** With G = 1, Q_i1 = 1, so n_i is the cohort's
chromosomes minus the sample's own, and f_i = f′_i is the pooled leave-one-out frequency. Then
n_i · f′_i(a) is cohort(a) − own(a), §6's term. The code keeps today's path for G = 1, so the output
is byte-identical by construction, not by rounding.

### 4.2 Where it goes in the code

- **Scratch.**
  - Per row: the sample's Q next to its inbreeding coefficient.
  - Per locus: a G × alleles table of group copies, beside today's pooled sum. The pooled sum is kept:
    it feeds the convergence test, the VCF's AF and the site quality, all of which stay pooled.
- **`sum_cohort_expected_copies` and `advance_cohort_expected_copies`** also fill the group table,
  in the same fixed sample order, so results do not depend on threads.
- **`fill_sample_concentration`** takes the sample's Q and the group table when G > 1.
- **The flank-change prior at STR bundles** uses `cohort − own` copies too. It changes the same way.
- **STR loci** go through the same loop, so they get the same prior. The STR seed is unchanged.
- **Unchanged:**
  - the contamination term, whose contaminant frequency is per sequencing batch, a separate axis;
  - the inbreeding-segment model (branch `windowed-f-en2`, not on main);
  - the site quality's exchangeable prior.

**Cost.** Per sample per pass, G × alleles extra additions; per locus, a G × alleles table. Small
against the likelihoods.

## 5. The inbreeding coefficient

Today calling gets each sample's homozygote excess from the joint fit, measured against the joint
fit's pooled frequency density. When G > 1, the coefficient offered to calling is instead fitted on
the markers:

- the sample's likelihood at each marker, with prior Hardy–Weinberg at its own leave-one-out
  frequency from step 3's group frequencies and its Q, mixed with identity by descent at F;
- maximised over F in [0, 0.99].

This is what the report did (`inbreeding_against`). The joint fit's internal excess is left alone:
there it is a nuisance parameter of the error model's fit, not the prior's coefficient. With G = 1
nothing changes.

The parameters file records which frequencies the coefficient was measured against.

## 6. Parameters file

- A `[population_structure]` section:
  - G;
  - the axes kept, with their eigenvalues and the noise edge;
  - the markers used;
  - per sample, `membership = [..]` keyed by name, as `[inbreeding]` is.
- `FORMAT_VERSION` 10 → 11.
- With G = 1, the section says so with its reason, and holds no rows.
- `RunParameters` / `FrozenParameters` gain `membership_by_sample` (samples × G, run order).
- A file declaring G > 1 for a run whose samples it does not cover is refused, as a missing
  inbreeding row is today.

## 7. Steps, each stopping for the owner

1. **Types and file** (§6). G = 1 everywhere. Gate: the oracle's outputs byte-identical apart from
   the parameters file's version line.
2. **Pre-pass fit** (§3). The file gains real memberships; calling still ignores them. Gates:
   - unit tests on a synthetic cohort (one group → G = 1; three groups → G = 3, shares match);
   - tomato1 and tomato2 memberships match the report's groups;
   - VCFs byte-identical.
3. **Coefficient** (§5) and **calling** (§4), together, because either alone is the double or
   missing correction §1 describes. Gates:
   - G = 1 cohorts byte-identical;
   - unit tests of the cohort term against a hand computation, and of the G = 1 identity.
4. **Measure.** On a cohort with known truth:
   - the `pop-structure` branch's three-group simulation, regenerated at F_ST 0.25 and 0.05, 48
     samples, 3x and 10x, with admixed samples;
   - plus 10 samples drawn from it.

   Record true heterozygotes found, false heterozygotes, and outbred samples' F, against today's
   main. Then tomato1 and tomato2 against today's main, and the run time and memory of the pre-pass
   at their sizes.
5. **Decide the open constants** with the owner from step 4: c, the 1.5 margin, and whether a
   sample-count gate is needed between 10 and 50 samples.

## 8. Not in this plan

- Grouping by region.
- Using groups in the contamination fit. It keeps its own per-sample regression.
- Using groups in the inbreeding-segment model. It lives on `windowed-f-en2`; that model's emissions
  should take the same per-sample frequency once both are on main.
- A relatedness-aware prior (`calling_priors.md` §10, second item).
