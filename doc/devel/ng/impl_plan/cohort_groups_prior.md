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

*Amended 2026-12-11 (branch `one-group`): the pooled path is gone.* A cohort that is not split is
called as one group, every sample's share 1 (`GroupMembership::whole_cohort`), through this formula;
there is no second way to build the prior. The output equals the pooled term up to rounding, not by
construction: the two weights `w_i` and `1 − w_i` sum to one in exact arithmetic only. The group
sums are now filled in the same step as the pooled sum (`sum_cohort_expected_copies`), so the two
cannot be a pass apart.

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
- taken on a grid of F over [0, 0.99]; the coefficient is the sample's posterior mean under the
  cohort's own distribution of F, fitted from every sample's likelihood (owner, 2026-12-21; §10.2).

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

## 9. Step 2 in detail: the group fit in `estimate-parameters`

*Owner, 2026-12-08: build it as a module the rest of the caller can use, and call the groups
**genetic groups** in prose and `group` in code; `cohort` is the whole sample set.*

### 9.1 Two layers

- **`src/genetic_groups/`, at the crate root: the method, with no census types.** Its input is a
  table of genotype likelihoods (markers × samples × three genotypes) and each marker's pooled
  frequency; its output is how many groups there are and each sample's shares, or why there is one
  group. Any other part of the caller that has likelihoods at a set of markers can call it.
  - `similarity.rs`: the samples' similarity matrix, moved here from the contamination fit, which
    then calls it. Same arithmetic, so contamination's results do not move.
  - `axes.rs`: the Wigner rule. The matrix with its diagonal set to zero; s the spread of its
    off-diagonal entries; keep each eigenvalue above 1.5 × 2s√N, at most 6.
  - `kmeans.rs`: k-means on the kept axes, each scaled by the square root of its eigenvalue, 20
    starts from a fixed seed (k-means++ seeding), the lowest within-group sum kept.
  - `admixture.rs`: NGSadmix's EM from the k-means groups (shares 0.02 off the hard group), until
    the log-likelihood gains less than 1 in 10⁶ of itself or 500 rounds.
  - `thinning.rs`: one marker per segment (§3, step 1).
  - `mod.rs`: `fit_genetic_groups(&MarkerLikelihoods, &GroupFitConfig) -> GroupFit`.
- **`parameter_estimation/joint/genetic_groups.rs`: the census adapter.** It turns the contamination
  fit's markers into the likelihood table, thins them, calls the method, and logs the result.

### 9.2 Decisions taken while designing

- **Segments are counted in census positions, not in bases.** The census draws its ordinary
  positions uniformly over the analysed genome outside repeats (`parameter_prepass_joint_loci.md`
  §2), so 5,000 runs of equal numbers of census positions are 5,000 stretches of nearly equal length
  — about 400 positions each at the two-million budget, so within about 5% of each other. This
  needs no contig lengths or regions inside the fit, and a region list that leaves gaps (the
  tomato benchmarks' windows) is handled without a special case. Within a segment the marker kept
  is the one whose census index has the lowest `splitmix64` value: random, fixed, the same in every
  run.
- **The markers are chosen by the same code, not built once.** The contamination fit's marker
  choice is split so its first pass (which positions qualify, from sums across samples) is a
  function both fits call; the group fit then reads each sample's reads at the 5,000 it keeps,
  rather than holding every candidate's per-library counts as contamination does. That costs the
  group fit three single-threaded passes over every sample's ordinary positions, and a fourth
  pair when contamination is also asked for. Measured on tomato1 (63 samples): everything from the
  end of the contamination step to the groups took about a second. It grows with the samples, so
  about half a minute is expected at 2,000. Contamination's markers and results are unchanged.
- **A sample with reads at fewer than 50 markers does not place the groups** (review, 2026-12-08):
  it is left out of the axes and k-means, does not count towards the minimum sample count, and starts
  the share fit at the cohort's group proportions. Left in, a sample with no reads sat at the
  centre of the axes and was given about 96% of an arbitrary group.
- **A marker's likelihoods** pool each sample's libraries and use the mean read-group error, as the
  contamination fit's dosage already does (the binomial of `dosage_of`). A sample with no reads at
  a marker has equal likelihoods there.
- **The eigenvalues of the zero-diagonal matrix.** Up to 64 samples, the full Jacobi solve. Above,
  the Krylov solver, which needs a positive semi-definite matrix: it is given the zero-diagonal
  matrix plus the largest diagonal entry times the identity, which is the similarity matrix plus a
  non-negative diagonal and so positive semi-definite; the eigenvectors are the same and the
  eigenvalues are shifted back.
- **Diploid only.** The likelihoods have three genotypes. A run at another ploidy gets one group,
  with that reason.
- **When the fit gives one group**, with the reason written to the parameters file: fewer than 8
  samples; fewer than 100 markers after thinning; ploidy other than two; no axis above the noise
  edge.
- **Memory.** The likelihood table is 12 bytes a sample a marker: at 5,000 markers, 60 KB a sample,
  120 MB at 2,000 samples. The EM's work is samples × markers × groups a round.
- **Same output at any thread count.** The similarity matrix already is. The EM sums each sample's
  share contributions over markers in fixed blocks of markers, added in block order.

### 9.3 What the parameters file gains

`[population_structure]` (format 11, unreleased, so no new version):

- `groups`;
- `reason`, when `groups = 1`;
- `markers`: markers the fit used, after thinning;
- `eigenvalues_over_noise_edge` (up to seven, three decimals), so a reader can see how far above
  noise each kept axis stood;
- `rounds` and `converged`, the EM's;
- `merged`, `fst_between_groups`, `break_even_fst` (§9.6);
- `by_sample`, as in step 1.

Calling still reads only `groups` and `by_sample`.

### 9.4 Gates

- Unit tests of the method on simulated likelihoods: one group of 50 → one group; three groups at
  F_ST 0.25 → three, every sample's largest share in its own group; ten samples → one group; same
  result at 1 and 4 threads.
- Contamination unchanged: its tests pass, and the oracle's contamination numbers are identical.
- The oracle (`scripts/code_quality_oracle.sh --identity`): VCF records identical to main. The
  parameters files differ by the new section only.
- Tomato: `estimate-parameters` on tomato1 and tomato2 gives the report's groups (§5).
- Code review before handing back.

### 9.6 Groups too alike to be worth separate priors are merged

**Owner, 2026-12-09:** the goal is groups that give different priors, not the true number of
populations; two groups at F_ST 0.05 have nearly the same frequencies. The report's §4.1 agrees:
at 3x, groups of about 14 at F_ST 0.05 gained 5 true heterozygotes in 1,000 over the pooled prior,
against 42 in 1,000 at F_ST 0.25.

The Wigner rule tests whether structure can be detected, so a second test runs after the EM
(`src/genetic_groups/separation.rs`), for every pair of groups `g`, `h`:

- **Their F_ST**: Hudson's, `Σ(F_g − F_h)²  / Σ F_g(1−F_h) + F_h(1−F_g)` over the markers, with the
  squared difference the frequencies' estimation noise adds, `Σ σ_g² + σ_h²`, taken off the top.
- **Its break-even**: merging puts each sample of `g` off by `(W_h/W)·δ` from its group's true
  frequency, splitting leaves it off by its group's noise. Summed over the samples (`W` the groups'
  summed shares) the split pays when `(W_g·W_h/W)·Σδ² > Σ W_g·σ_g² + W_h·σ_h² − W·σ_c²`, with `σ_c²`
  the merged frequency's noise. Divided by Hudson's denominator, that is an F_ST.
- **σ² from the reads**: each sample carries `Q_ig² · (2 − v/(π(1−π))) / (π(1−π))` of Fisher
  information about `F_g`, where `v` is the variance of its genotype given its reads: two
  chromosomes' worth when its genotype is certain, none when it has no reads.

The pair farthest below its break-even (by ratio) is merged: its starting k-means members become
one group, and the EM reruns with one group fewer, until every pair clears
`GroupFitConfig::split_margin` (1.0) times its break-even or one group is left
(`OneGroupReason::GroupsTooAlike`).

**Simulated** (three groups, 5,000 markers, true groups as the EM's start; `separation_probe`):

| groups, depth | measured F_ST at true 0 / 0.02 / 0.05 / 0.25 | break-even |
|---|---|---|
| 3 × 16, 3x | 0.008 / 0.025 / 0.055 / 0.256 | 0.048 |
| 3 × 16, 10x | 0.003 / 0.024 / 0.055 / 0.258 | 0.034 |
| 3 × 50, 3x | 0.001 / 0.023 / 0.057 / 0.256 | 0.016 |
| 3 × 5, 3x | 0.018 / 0.038 / 0.065 / 0.256 | 0.15 |

The measured F_ST is close to the truth, a little high in small groups (the noise correction is
not complete there). The table starts the EM from the true groups; the fit starts it from k-means,
whose groups are chosen to differ as much as possible, so its F_ST of weakly separated groups will
read somewhat higher still. Both errors lean towards keeping groups apart.

**Approximations** (code review, 2026-12-09): each group's information leaves out what an admixed
sample's other groups share with it, so its σ² is somewhat low for admixed samples; a pair's merged
information is computed with `(Q_g + Q_h)²`, exact. A frequency with less than four chromosomes'
worth of information is given the variance 1/4 of one nothing is known of. The break-even ignores
calling's pull towards the cohort (§4.1), which lowers the split's noise, so the true break-even is
somewhat lower; `split_margin` is set in step 5 with the other constants.

## 10. Step 3 in detail: calling reads the groups

**Owner, 2026-12-09: go ahead.** §4 and §5 as written, with these choices.

### 10.1 The cohort term

`src/calling/genotype_prior/group_cohort.rs`. §4.1's formula is computed without dividing by a
group's size, so a group with no other member gives a zero term, not a `NaN`:

```text
term_i(a) = w_i · Σ_g Q_ig · (C_g(a) − Q_ig · e_i(a))  +  (n_i · c / (n_i + c)) · (C(a) − e_i(a)) / (N − m)
```

which is `n_i · f′_i(a)`. `c = POOLED_PULL_CHROMOSOMES = 10`.

- **Scratch** (`calling/scratch.rs`): `claim_group_shares` copies each claimed row's shares after the
  rows are claimed; `sum_group_copies` fills `C_g` and `N_g` right after the pooled sum, in row order,
  at the frequency loop's start and after every pass. `prepare_for_locus` clears both, so a locus
  that does not claim shares is scored pooled. *(2026-12-11: `prepare_for_locus` now sets one group
  with every row wholly in it, and the pooled sum fills the group sums in the same call.)*
- **`score_one_sample`**: with groups, the concentration is the seed plus the term
  (`fill_sample_concentration_from_term`), and the flank-change prior at an STR bundle reads the
  same term (`FlankChangePrior::add_to_prior_row_from_others`). Without groups, the code is the one
  that ran before, untouched, so a one-group run is byte-identical by construction. *(2026-12-11:
  no longer — one group goes through the same term, and the pooled functions were removed.)*
- **The final pass** reads the group sums the loop's last pass left, as it reads the pooled sum.
- **Pooled, still**: convergence, the VCF's AF, the site quality and the contamination term.
- **STR loci** go through the same loop and get the same term.

### 10.2 The inbreeding coefficient

`src/genetic_groups/inbreeding.rs`, run in the group fit after the merges, on the same markers:

- each sample's frequency at a marker is `Σ_g Q_ig · F_g`, with its own expected copies taken out of
  each group's (credited as the share fit credits them);
- each sample's log-likelihood, the sum of `log Σ_G L(G) · P(G | π, F)`, is taken at `F` = 0, 0.01,
  …, 0.99;
- the cohort's distribution of `F` over those points is the one that makes every sample's
  likelihood together most probable, fitted by EM from a flat start; each sample's coefficient is
  its posterior mean under it, and its standard error the posterior's spread (owner, 2026-12-21).
  A deep sample's reads decide its own coefficient; a shallow sample, whose likelihood is nearly
  flat (a marker with one read adds the same whatever `F`), takes what the cohort shows. Every
  sample gets one.

Why (review, 2026-12-21). Each sample's own maximum put outbred simulated samples at 0.2 reads a
marker at F 0.29, 0.25, 0 and 0.18 (standard errors about 0.25) and one at 0.05 reads at 0.99. The
joint fit's coefficient is no fallback where there are groups: on 2,000,000 positions it gives the
same 0.2x samples 0.12 to 0.25, because the groups inflate every sample's excess (its 3x samples
average 0.18). Under the cohort's prior: every shallow sample of that outbred cohort below 0.02;
every sample of a cohort at F 0.9 within 0.01 of it at 0.5x and below; in a cohort of selfers
(0.9) alternating with outcrossers (0), the 0.5x and 0.2x samples within 0.1 of their own value
and the 0.05x ones in between with standard errors above 0.2. On tomato (63 samples, 323 markers)
three samples the maximum put at 0, 0.23 and 0.57 come out at 0.91, 0.92 and 0.90, in line with the
joint fit's excess for them on about 13,000 positions (0.88, 0.97, 0.98), and the samples at the
0.99 cap come out a little below it (median of all 63: 0.96, from 0.99).

`estimate-parameters` offers these to calling in place of the homozygote excess, through
`fitted_inbreeding_with_groups`: the middle rung of the inbreeding ladder, so a supplied coefficient
still wins; every sample of a cohort with groups gets one, with its standard error. The file
writes `inbreeding_against_groups = true` in `[population_structure]`; the homozygote excess stays
in `[snp_indel_fit]`'s rows.

### 10.3 Gates

- One-group cohorts byte-identical: the oracle's HG002 and one-sample tomato cases.
- Unit tests: the cohort term against a hand computation; one group gives the pooled leave-one-out
  term; a group of one gives zero; three outbred groups at F_ST 0.25 measure a mean coefficient
  below 0.05 against their groups.
- Code review.

## 11. Step 4: measured against main (2026-12-09)

Main is `caa2c8c5`; the branch `88bc6028` plus measurement switches. Runs on rick
(`benchmarks/cohort_groups/structured_sim/`: `step4.sh`, `sweep.sh`, `summarise.py`,
`tomato_agreement.py`; outputs under the rick worktree's `tmp/sim/` and `tmp/tomato100/`).

### 11.1 Simulated structured cohort

`simulate.py` (from branch `pop-structure`): 3 Mb of SL4.0ch01, 48 samples in groups of 24, 16
and 10 — 22 inbred lines, 18 outbred, 3 admixed, 5 contaminated — scored against the truth.
Outbred samples, 3x, 48 samples; main → branch (margin 1.5):

| F_ST | groups found | true het found (of) | false het | outbred F offered |
|---|---|---|---|---|
| 0.25 | 3 | 14,145 → 14,924 (22,282) | 1,007 → 1,217 | 0.12–0.24 → 0.00–0.10 |
| 0.05 | 2 | 19,144 → 19,054 (28,169) | 1,724 → 1,638 | 0.00–0.08 → 0.00–0.07 |

At 10x the calls move by about 1 in 1,000 (F_ST 0.25: +26 found, +5 false); the outbred
coefficients still fall from 0.10–0.26 to 0.00–0.11. Ten-sample cohorts: one group, identical to
main. Inbred samples move by at most 5 calls anywhere. Cost: the group fit about 1 s and +16 MB in
`estimate-parameters` (232 → 248 MB).

### 11.2 Cohort-size sweep, F_ST 0.25, 3x

Outbred samples; main / margin 1.5 / margin 1.0 (`PVC_GROUP_NOISE_MARGIN`):

| samples | groups | true het found | false het | outbred F offered |
|---|---|---|---|---|
| 10 | 1 / 1 / 2 | 4,543 / 4,543 / 4,504 | 356 / 356 / 293 | 0.15–0.21 / same / 0.00–0.33 |
| 15 | 1 / 1 / 3 | 7,000 / 7,000 / 7,091 | 561 / 561 / 490 | 0.12–0.21 / same / 0.00–0.09 |
| 20 | 1 / 2 / 3 | 8,586 / 8,739 / 8,825 | 681 / 684 / 709 | 0.12–0.21 / 0.02–0.20 / 0.00–0.09 |
| 30 | 1 / 3 / 3 | 11,690 / 12,215 / 12,215 | 852 / 965 / 965 | 0.12–0.23 / 0.00–0.13 / same |

Without structure (`margin_probe`, 20 cohorts a size, 3x, 2,000 markers): at margin 1.0 a spurious
axis in 20, 20, 20, 17 and 15 of 20 cohorts of 10, 15, 20, 30 and 48 samples; at 1.5 in 8 of 20 at
10 samples and none above. The merge rule (§9.6) joined every one: no cohort kept groups. Not
tested against spurious axes from linked blocks (report §9).

### 11.3 Tomato, 100 accessions, SL4.0ch01, about 3x

The suite's server cohort (its GATK joint calls' samples); psps made once with main.

| | main | branch |
|---|---|---|
| groups | — | 3 (74, 15, 11 accessions; 9 with no share above 0.9), F_ST 0.76–0.80, break-even 0.01–0.03 |
| inbreeding offered: lowest / median / highest; at the 0.99 cap | 0.27 / 0.98 / 0.99; 19 | 0.07 / 0.94 / 0.99; 0 |
| records | 1,898,147 | 1,904,960 |
| fit: wall / peak memory | 60 min / 951 MB | 56 min / 950 MB |
| call: wall / peak memory | 43 min / 666 MB | 39 min / 676 MB |

Wall times are not comparable (the sweep ran beside main's runs). Agreement with GATK's joint calls
(the suite's unit: one sample's genotype at one variant where either caller gives the allele):

| | same genotype | other genotype | only pvc | only GATK | GATK no call |
|---|---|---|---|---|---|
| SNPs, main | 15,942,695 | 220,961 | 1,385,035 | 6,564,441 | 404,205 |
| SNPs, branch | 15,997,313 | 229,120 | 1,444,094 | 6,501,428 | 428,884 |
| indels, main | 3,772,594 | 109,910 | 827,951 | 1,386,475 | 193,306 |
| indels, branch | 3,776,448 | 113,322 | 845,044 | 1,379,162 | 189,630 |

Main against the branch: the branch gives the allele to 170,678 SNP and 55,718 indel sample
genotypes main does not, and drops it from 24,164 and 35,035; 35,277 and 10,688 change copy number.
GATK is not truth: it uses no inbreeding coefficient, so in selfing tomato it is expected to call
more heterozygotes than an inbreeding-aware caller.

### 11.4 Owner decisions (2026-12-10)

- **Wigner margin stays 1.5.** Margin 1.0 found the three groups at 15 and 20 samples, but the goal
  is groups different enough to change the prior, not every split that can be detected. The
  measurement switch `PVC_GROUP_NOISE_MARGIN` is removed.
- **Minimum cohort: 15 samples** (was 8). At 10 samples the split gained no true heterozygotes and
  gave one outbred sample a coefficient of 0.33. Cohorts of 8 to 14 samples get the pooled prior,
  as on main.
- **The pull, c = 10 chromosomes, stays.** Nothing measured argued for a change.
