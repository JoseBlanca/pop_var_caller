# Code review: the cohort's genetic groups, 2026-12-21

*First correctness review of the genetic-group fit since it was merged (cohort groups 2026-12-10,
"merge groups too alike" 2026-12-09, "one group always" 2026-12-11). `estimate-parameters` splits
the cohort into **genetic groups** — clusters of related samples — and gives each sample a
**share** in each group, its estimated fraction of ancestry from it, the shares of a sample summing
to one. Calling builds each sample's genotype prior from the groups it shares with the others, and
measures each sample's inbreeding coefficient against its own groups' allele frequencies instead
of the cohort's pooled ones. Code: `src/genetic_groups/` (`mod.rs`, `similarity.rs`, `axes.rs`,
`kmeans.rs`, `admixture.rs`, `separation.rs`, `inbreeding.rs`, `membership.rs`, `thinning.rs`),
`src/parameter_estimation/joint/genetic_groups.rs`, `fitted_inbreeding_with_groups` in
`src/parameter_estimation/joint/fit/inbreeding.rs`, the file's `[population_structure]` in
`src/run/census_fit.rs`, `src/calling/parameters_file/` (`from_run_parameters.rs`,
`to_run_parameters.rs`, `validate.rs`, `bindings.rs`), and the cohort term in
`src/calling/genotype_prior/group_cohort.rs`. Plan and specs: `impl_plan/cohort_groups_prior.md`,
`spec/parameters_file.md` §3.5a. The exact posterior's arithmetic for groups is not reviewed here;
it was on 2026-12-20 (`exact_posterior_groups_multiallelic_2026-12-20.md`). Line numbers are at
HEAD of `review-principled` (ac88569c; none of these files changed since 64cf66be, where the tests
were run).*

*Unlike the reviews of 2026-12-20, **every test below was compiled and run** in the dev container,
pasted into the module's tests and removed again. The tests and their logs are in
`tmp/review/tests_groups/`; each file's header says where it goes and what it gave.*

**Terms.** The fit works on about 5,000 **markers**: common two-allele SNPs, one per stretch of
genome. It builds the samples' **similarity matrix** (how alike two samples' genotypes are, summed
over markers), sets its diagonal to zero, and keeps each **axis of variation** — an eigenvector —
whose eigenvalue stands above the **noise edge**, 1.5 × 2s√N, where `s` is the spread of the
off-diagonal entries and `N` the number of samples; this is the **Wigner rule**, and below the edge
lie the eigenvalues of pure noise. K axes give K + 1 groups. **k-means** places the samples in
hard groups along the axes; an EM fit (NGSadmix's) turns them into shares and gives each group an
allele frequency at each marker. Then each pair of groups is compared: its **F_ST** (how far apart
their frequencies are, with the part estimation noise adds taken off) against its **break-even**,
the F_ST above which separate frequencies give the pair's samples a closer prior than one merged
frequency. A pair below its break-even is **merged** and the shares refitted.

## Summary

**The fit is sound where it matters most: it is deterministic at any thread count and in any
sample order, shares never go negative and always sum to one, no step divides by zero on a marker
with no reads, a cohort of 1 to 14 samples is one group before anything is computed, and the
parameters file read back gives calling the same shares and F_ST the fitting run used.** On
simulated cohorts the fit found three groups at F_ST 0.25 and 3x in inbred samples (F 0.9) as well
as outbred ones, and measured the inbred samples' coefficient at 0.900 on average. A thousand
samples took 1.5 s on 8 threads.

Two defects matter, neither of which changes calls in the cohorts tested. **First, a sample read at
well under one read a position has its inbreeding coefficient measured from markers that carry no
information about it**, and the number reaches calling: four outbred samples at 0.2x came out at
F 0.29, 0.25, 0 and 0.18, and one at 0.05x at 0.99 (test E). **Second, the Wigner rule finds axes in
a single population whose samples are read at very different depths** — a few deep samples among
many shallow ones — up to 2.7 times the noise edge, including 10 samples at 30x among 390 at 3x.
The merge rule removed every such group in all 26 runs, but in two the margin was thin: a pair at
F_ST 0.17 against a break-even of 0.19, in a cohort with no structure at all.

| severity | finding | where | shown by |
|---|---|---|---|
| Minor | A sample's inbreeding against its groups needs 50 markers with reads, but a marker with one read says nothing about inbreeding; at 0.2x outbred samples measure F up to 0.29, at 0.05x one measures 0.99, and the value reaches calling with no standard error | `inbreeding.rs:71–95`; `fit/inbreeding.rs:95–109` | test E (fails today) |
| Minor | The Wigner rule assumes every sample equally noisy; a few deep samples among many shallow ones give axes up to 2.7× the edge in a cohort with no structure, removed only by the merge rule | `axes.rs:81–86`, `:105–122`; `mod.rs:356–360` | probes A3, A4 (measurements) |
| Nit | A pair whose break-even is zero is never merged, even with its F_ST below zero | `separation.rs:54–60`, `:97–101`, `:111–117` | test C (fails today) |
| Nit | The groups' numbering follows the samples' order, so the same cohort listed in another order writes its membership columns and pairs' F_ST permuted | `kmeans.rs:34`, `:59`; `mod.rs:379–383` | test B2 (fails today) |
| Nit | Three samples × samples matrices are held at once: 2.4 GB at 10,000 samples | `mod.rs:356`; `axes.rs:81`, `:155` | arithmetic below |
| Nit | A cohort merged into one group writes the last pair's F_ST unclamped, which can be below zero; a split cohort writes it clamped to zero | `census_fit.rs:704–708`; `mod.rs:432–435`; `validate.rs:1372–1380` | reasoned |

## Findings

### Minor

- `src/genetic_groups/inbreeding.rs:71–95`; `src/parameter_estimation/joint/fit/inbreeding.rs:95–109` —
  **[Minor] A shallow sample's inbreeding coefficient against its groups is measured from markers
  that carry no information about it, and is used at face value**
- **Confidence:** High; test E reproduces it.
- **Problem:** Where the cohort splits into groups, each sample's coefficient is re-measured at the
  group markers: the value of F in [0, 0.99] that best explains its likelihoods under
  Hardy–Weinberg at its groups' frequency mixed with identity by descent at F. A sample is measured
  if it has reads at 50 markers or more (`inbreeding.rs:75`, `with_reads[sample] >=
  min_markers_with_reads`). But **a marker where the sample has one read says nothing about F**:
  one read is drawn from either of its two copies, so the chance it shows the allele is the
  frequency `π` whether the sample is inbred or not. Only markers with two or more reads inform F.
  Of a sample's markers with reads, Poisson sampling puts one read at about 3 in 4 at 0.5x, 9 in 10
  at 0.2x and 39 in 40 at 0.05x. At 5,000 markers a 0.2x sample has about 900 markers with reads
  and about 90 with two or more; a 0.05x sample about 245 and about 6. The coefficient then
  replaces the joint fit's homozygote excess for calling (`fit/inbreeding.rs:95–109`) with
  `standard_error: None` and `observations` set to the markers with reads (`:104–105`), so the file
  says 264 markers back a value that rests on about six. Calling uses it as the genome-wide
  coefficient, and where windowed inbreeding is on, for every sample it judges `not_inbred` or
  `untrustworthy` (`src/calling/local_inbreeding/mod.rs:46–47`).
- **Concrete input:** test E. Three groups of 16 outbred samples at F_ST 0.25 and 3x, plus 12
  outbred samples of the first group, four each at 0.5x, 0.2x and 0.05x; 5,000 markers. The 3x
  samples measure F 0.016 on average (largest 0.058). The 0.5x samples measure 0, 0.078, 0, 0.009:
  fine. The 0.2x samples measure **0.292, 0.251, 0, 0.178**; the 0.05x samples 0, 0, 0 and
  **0.99**, the cap. An outbred sample called at 0.99 is told its heterozygous sites are nearly
  impossible.
- **Range:** this is below "a few reads a position", the depth range the caller commits to, but
  the code admits these samples and calls them; a sample at 0.2x in a cohort at 3x is an ordinary
  failed library. The one-group path is not affected: it keeps the joint fit's excess, which
  carries a standard error.
- **Fix:** count, for the threshold, the markers whose likelihoods could inform F — those with two
  or more reads, which a one-read triple (`[e, ½, 1 − e]` up to scale) identifies — or better,
  compute the curvature of the log-likelihood at the maximum, record it as the standard error, and
  keep the joint fit's coefficient where that error is above, say, 0.1. **Cost:** about 30 lines in
  `inbreeding.rs` and `fit/inbreeding.rs`. **Risk:** changes the coefficient of shallow samples
  only; deep samples' values are unchanged.
- **Test:** `tmp/review/tests_groups/e_shallow_inbreeding.rs` (goes into `genetic_groups/mod.rs`
  tests; **fails today**).

---

- `src/genetic_groups/axes.rs:81–86`, `:105–122`; `src/genetic_groups/mod.rs:356–360` —
  **[Minor] A cohort with no structure but very uneven depth has axes above the noise edge; only
  the merge rule keeps them from becoming groups**
- **Confidence:** High that the axes appear (19 of 26 runs); medium on how often the merge rule
  could fail to remove them, since it removed all 26.
- **Problem:** The noise edge `2s√N` is where the eigenvalues of a random matrix end when every
  off-diagonal entry has the same spread. A sample's centred dosage shrinks towards zero as its
  reads thin, so the entries between two deep samples spread far more than those between two
  shallow ones. When a small fraction of the cohort is deep, the deep samples' block alone has an
  eigenvalue above an edge computed from the average spread (`axes.rs:85–86`,
  `spread_above_the_diagonal` at `:105–122`). The module comment (`axes.rs:11–13`) says the rule
  "found no axis in any cohort of one group … with uneven depth"; the report's simulations varied
  depth by about 40 in 100 around the mean (`cohort_groups_2026-12-08.md` §2), not by a factor of
  ten.
- **Concrete input:** one population (F_ST 0), 5,000 markers, a few samples at 30x and the rest
  shallow. Leading eigenvalue over the noise edge, two seeds each:

  | cohort | leading eigenvalue / edge | groups at the end | last pair's F_ST / break-even |
  |---|---|---|---|
  | 10 at 30x + 390 at 3x | 1.48, 1.41 | 1, 1 | 0.003 / 0.027, 0.002 / 0.027 |
  | 10 at 30x + 390 at 1x | 2.68, 2.71 | 1, 1 | 0.002 / 0.030 |
  | 20 at 30x + 980 at 1x | 2.01, 2.00 | 1, 1 | 0.001 / 0.014 |
  | 10 at 30x + 390 at 0.5x | 2.54, 2.64 | 1, 1 | 0.015 / 0.075, 0.003 / 0.036 |
  | 10 at 30x + 390 at 0.3x | 1.80, 1.67 | 1, 1 | **0.172 / 0.187**, **0.170 / 0.188** |
  | 5 at 30x + 495 at 3x | 0.98, 0.97 | 1, 1 | no axis |

  In 19 of the 26 runs of probes A3 and A4 an axis stood above the edge; every run ended as one
  group. At 80 to 200 samples (probes A, A2, 22 runs) no axis appeared (largest 0.94 of the edge).
  The last row of 0.3x shows the risk: after three or four merges the remaining pair measured
  F_ST 0.17 in a cohort with none, 0.9 of its break-even. The merge rule's noise correction is
  for groups drawn at random; k-means groups are chosen to differ, which the plan already notes
  (`cohort_groups_prior.md` §9.6, "both errors lean towards keeping groups apart").
- **What it costs today:** the file reports `eigenvalues_over_noise_edge` above 1 for a cohort with
  no structure, which a reader takes as structure found and then merged; and each spurious axis
  costs one EM fit (1.5 s at 1,000 samples).
- **Fix:** make the entries equally noisy before the rule: divide each sample's centred dosages by
  the square root of its expected dosage variance (its diagonal entry over the markers), which
  turns the matrix into a correlation; or compute the edge from the entries' variance profile.
  **Cost:** a few lines in `mod.rs:356–359` or `axes.rs`. **Risk:** changes the axes of every
  cohort, so the report's simulations and tomato1/tomato2 have to be rerun before adoption.
- **Tests:** `tmp/review/tests_groups/a3_mixed_depth_large.rs`, `a4_mixed_depth_kept.rs`
  (measurements, `#[ignore]`); `a_mixed_depth.rs` (passes: 10 at 30x + 70 at 0.3x stay one group
  with no axis; a guard), `a2_mixed_depth_probe.rs`.

### Nit

- `src/genetic_groups/separation.rs:54–60`, `:97–101`, `:111–117` — **[Nit] A pair whose
  break-even is zero is never merged, whatever its F_ST**
- **Confidence:** High for the function; low that a real cohort reaches it.
- **Problem:** `over_break_even` returns infinity when `break_even` is not above zero
  (`:55–59`), and the merge loop merges the pair with the smallest ratio (`mod.rs:389–393`), so
  such a pair is never merged. The break-even is zero when every marker's information about both
  groups and about the merged pair is at most 4 chromosomes' worth: every variance is then the cap
  of ¼ (`:111–117`) and the cost `W_g·¼ + W_h·¼ − W·¼` is zero (`:95`, `:101`). That needs two
  tiny groups with at most about one read between them at each marker. The pair's F_ST can then be
  below zero — the groups differ by less than their noise — and the ratio is still infinite.
- **Concrete input:** test C. Two one-sample groups, each with one read at alternate markers,
  equal frequencies: `GroupPair { fst: -1.0, break_even: 0.0 }`, `over_break_even() = inf`.
- **Fix:** where the break-even is zero, return infinity only for an F_ST above zero, and
  otherwise a value below the margin. **Cost:** three lines. **Risk:** none.
- **Test:** `tmp/review/tests_groups/c_break_even_zero.rs` (goes into `separation.rs` tests;
  **fails today**).

---

- `src/genetic_groups/kmeans.rs:34`, `:59`; `src/genetic_groups/mod.rs:379–383` — **[Nit] The
  groups' numbering depends on the samples' order**
- **Confidence:** High.
- **Problem:** k-means draws its first centre by index from a fixed seed (`kmeans.rs:34`, `:59`),
  so the group a sample lands in is numbered by where the samples sit in the list. The same cohort
  given to `estimate-parameters` with its psps in another order gets the same groups and the same
  shares, to the fourth decimal (test B: 4 cohorts × 2 orders, difference 0.0), but numbered
  differently, so `by_sample`'s columns and `fst_between_groups` come out permuted. Calling then
  visits the groups in another order, and its sums over groups can differ in their last bits; that
  part is reasoned, not run.
- **Concrete input:** test B2. Three groups of 20, 16 and 12 at F_ST 0.25: sample 7 is
  `[0.0003, 0.9997, 0.0]` in one order and `[0.9997, 0.0003, 0.0]` in the other; pairs' F_ST
  `[0.269, 0.262, 0.26]` against `[0.269, 0.26, 0.262]`.
- **Fix:** renumber the final groups canonically — by decreasing summed share, ties by the first
  sample name holding its largest share there. **Cost:** about 20 lines after `mod.rs:417`.
  **Risk:** none for calls; files written before the change keep their numbering.
- **Tests:** `tmp/review/tests_groups/b2_group_numbering.rs` (**fails today**);
  `b_sample_order.rs` (passes: the guard that the shares themselves do not depend on order).

---

- `src/genetic_groups/mod.rs:356`; `src/genetic_groups/axes.rs:81`, `:155` — **[Nit] Three
  samples × samples matrices at once**
- **Confidence:** High (arithmetic).
- **Problem:** the similarity matrix (`mod.rs:356`) lives until `fit_genetic_groups` returns;
  `axes_above_noise` copies it to zero its diagonal (`axes.rs:81`) and, above 64 samples, copies
  that again to shift the diagonal for the Krylov solver (`:155`). That is 24 bytes a pair of
  samples: 96 MB at 2,000 samples, 600 MB at 5,000, 2.4 GB at 10,000 — beside the likelihood table's
  60 KB a sample.
- **Fix:** zero and shift the diagonal in place, keeping only the largest diagonal entry, and drop
  the matrix once the axes are taken. **Cost:** about 10 lines. **Risk:** none; the eigenvectors are
  the same.

---

- `src/run/census_fit.rs:704–708`; `src/genetic_groups/mod.rs:432–435`;
  `src/calling/parameters_file/validate.rs:1372–1380` — **[Nit] The file's pairs' F_ST is clamped
  for a split and not for one group**
- **Confidence:** High.
- **Problem:** a pair's F_ST has the estimation noise taken off and can be below zero
  (`separation.rs:43–45`). For a split cohort the file writes the membership's values, clamped to
  [0, 1] (`mod.rs:432–435`); for a cohort merged into one group it writes the last pair's from the
  report, unclamped (`census_fit.rs:704–708`), and `validate` returns before checking them
  (`validate.rs:1372–1380`). The spec says each is "a fraction in [0, 1]" for a split and "nothing
  reads it" for one group (`parameters_file.md` §3.5a), so this breaks nothing; a reader may still
  meet an "F_ST" of −0.003.
- **Fix:** write both the same way, or say in the spec that one group's value can be negative.
  **Cost:** one line. **Risk:** none.

## Across the range

- **1 to 14 samples.** One group before any marker is read
  (`parameter_estimation/joint/genetic_groups.rs:61–69`), the file writes `groups = 1` with the
  reason, and calling uses the cohort pooled; at one sample the cohort term is zero
  (`group_cohort.rs`, module comment), so the prior is the seed. Inbreeding stays the joint fit's.
- **15 samples or more** with reads at 50 markers each: the fit runs. The owner set 15
  (`mod.rs:161–165`); groups of about five shallow samples were judged too noisy.
- **Thousands of samples.** Time: 0.4 s at 250 samples, 0.8 s at 500, 1.5 s at 1,000 (5,000 markers,
  four groups, 3x, 8 threads; probe T). Each merge reruns the EM from the start, at most six times.
  Memory: the likelihood table is 12 bytes a sample a marker (60 KB a sample) and the inbreeding
  step's frequencies 4 (20 KB); the matrices are the Nit above. The plan's cap of 1,000 samples in
  the EM (`cohort_groups_prior.md` §3) is not built and, at these times, not needed.
- **3 reads a position.** Three groups at F_ST 0.25 found and every sample placed, outbred
  (existing test) and inbred at F 0.9 (test D: mean F 0.900, range 0.851–0.948). One population at
  3x is one group. Uneven depth: see the second Minor finding.
- **Below 1 read a position.** A sample with reads at fewer than 50 markers takes the cohort's
  group proportions and keeps the joint fit's coefficient (existing test). Between that and about
  0.5x its coefficient against the groups is unreliable (first Minor finding).
- **Hundreds of reads a position.** The likelihoods are worked in logarithms
  (`parameter_estimation/joint/genetic_groups.rs:158–171`); 2,000 reads do not underflow (its test).

## What I checked and found sound

- **Determinism.** The existing test gives the same fit at 1 and 4 threads. The EM adds its
  64-marker tasks in task order (`admixture.rs:95–110`), the similarity matrix sums in marker order
  (`similarity.rs:23–27`), the separation sums markers serially (`separation.rs:87–96`). Sample
  order: test B, 4 cohorts (F_ST 0.04 to 0.25, two and three groups) each reversed and shuffled:
  same group count, same merges, shares identical once groups are matched. Thinning chooses markers
  by census index, which does not depend on sample order (`thinning.rs:49–64`).
- **Shares.** Each round credits a sample exactly 2 copies a marker across its groups, so the new
  shares sum to one before the floor of 1 in a million and are renormalised after it
  (`admixture.rs:112–117`); none can be negative. Rounded to four decimals, a row moves by at most
  0.00035 at seven groups, inside the file's tolerance of 0.001 (`membership.rs:24`).
- **No division by zero.** A sample with no reads at a marker has three equal likelihoods
  (`joint/genetic_groups.rs:159–161`); its dosage is twice the pooled frequency, centred to zero
  (`mod.rs:132–148`, `similarity.rs:67–73`). Every frequency is held inside (10⁻⁶, 1 − 10⁻⁶) before
  it divides (`admixture.rs:155–160`, `inbreeding.rs:121–126`); every total is checked before
  dividing (`admixture.rs:168–172`, `:184–188`; `separation.rs:154–156`); Hudson's denominator is
  held above zero (`separation.rs:97`).
- **k-means.** Seeded from a fixed sequence; a group left empty keeps its centre
  (`kmeans.rs:136–145`) and, if it starts the EM empty, starts at the pooled frequencies
  (`admixture.rs:216–221`); ties go to the lower group (`min_by`, `:107–115`).
- **The merge's renumbering** (`mod.rs:406–416`): the pair is `[lower, higher]`
  (`separation.rs:41–42`), so the higher group's members join the lower and the last group takes the
  freed number, with no member lost when the higher is the last.
- **Writing and reading back.** Calling in the same run uses the shares and F_ST rounded as the
  file writes them (`mod.rs:418–439`); the file keys rows by sample name, and a calling run whose
  samples differ from the file's is refused, naming each sample on either side
  (`bindings.rs:390–415`). So a sample not in the fit cannot be called with a guessed share.
  `validate` refuses rows that miss a sample, have the wrong length, hold a share outside [0, 1] or
  do not sum to one (`validate.rs:1352–1443`).
- **One group is the pooled prior.** With `Q = 1` the cohort term is every other sample's copies
  (`group_cohort.rs`, `fill_group_cohort_term`); I checked the algebra: the two weights are
  `(N − m)/(N − m + c)` and `c/(N − m + c)`, summing to one.
- **Inbreeding at one group against several.** One group keeps the joint fit's homozygote excess
  (`fit/inbreeding.rs:88–94`); a split re-measures it against the groups, leaving each sample's own
  copies out of its groups' frequencies (`inbreeding.rs:98–161`). The log-likelihood is concave in
  F and the golden-section search checks both ends (`inbreeding.rs:163–194`). Windowed inbreeding
  compares every sample with the cohort as one group whatever the file holds, by the owner's
  decision of 2026-12-14 (`spec/local_autozygosity.md` amendment).
- **Ploidy other than two** gives one group with that reason (`joint/genetic_groups.rs:58–60`).

## What was done with each finding (2026-12-21, branch `review-principled`)

| finding | decision | commit |
|---|---|---|
| Inbreeding against the groups unreliable below about 0.5 reads a marker | **owner's decision**: changes calls at very shallow samples; `doc/devel/todo.md` topic 17 | — |
| Uneven depth creates axes in an unstructured cohort | **owner's decision**, `todo.md` topic 17; the merge step removed every resulting split in the runs measured | — |
| A pair with a zero break-even never merged | **fixed**: a pair whose F_ST is at or below zero is merged; test C | ac0789a8 |
| Group numbering follows sample order | **fixed**: groups numbered by their summed allele frequency; test B2. On the 63 tomato accessions the fit's sections are unchanged, and the psps reversed give a byte-identical parameters file | 89fb8642 |
| Three samples × samples matrices at once | not changed: 600 MB at 5,000 samples | — |
| The pairs' F_ST written raw in the fit's report | not changed: it is the diagnostic written beside each pair's break-even, raw so a value below zero shows how far below its noise a pair was; calling reads the clamped membership value | — |
