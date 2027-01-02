# Code review: the exact posterior's two extensions — genetic groups and sites of three or more alleles, 2026-12-20

*Correctness review of the two computations built on the two-allele exact posterior: the
two-level model for a cohort split into genetic groups (merged into `principled` by 3c5f959b:
`src/calling/inference/exact_posterior/groups.rs`, `src/genetic_groups/membership.rs`, the
`[population_structure]` checks in `src/calling/parameters_file/validate.rs`), the minor alleles
taken together at sites of three or more alleles (430dccfa: `exact_posterior/minor_alleles.rs` and
its changes to `exact_posterior.rs` and `groups.rs`), and "one group always" (d99ab4bc). Specs:
`doc/devel/ng/spec/calling_exact_posterior_groups.md` and `calling_multiallelic_posterior.md`.
Line numbers are at HEAD of `review-principled` (0da0db6a). Nothing was built or run: every finding
is reasoned from the code, and each test below is written to be run, not yet run. The tests are in
`tmp/review/tests_exact/`.*

**Terms used below.** A *genetic group* is one of the clusters the cohort is split into; each
sample has a *share* in each group, summing to one. A sample is *wholly in* a group when its share
there is at least 0.999, and *mixed* otherwise. The model gives the site one *ancestral frequency*
`p₀` of the alternative allele, and each group a frequency drawn around it; how far it may drift is
the group's own *F_ST* (written `f`), through the *drift Beta* `Beta(p₀·c, (1 − p₀)·c)` with
`c = (1 − f)/f`: a small `f` means a large `c` and a group frequency held close to `p₀`. A group's
*evidence* `E_g(p)` is how probable its samples' reads are if its frequency is `p`. The integrals are
sums over chosen frequencies, the *points*: each group has its own, placed from its evidence, and
the ancestral frequency has its own. *One group* is the unsplit cohort.

## Summary

**The arithmetic of both extensions matches their specs term for term, and one group goes to the
two-allele computation unchanged, so an unsplit cohort calls exactly as before. One defect stops a
run: a mixed sample's prior can come back "not a number" and the run panics.** It needs a group of
about 200 or more samples that all show one allele at a site, a narrow drift for that group
(`f` near 0.001, which the least-squares solve gives any group lying between two others), and one
mixed sample with a share in it. The second Major finding is cost: a mixed sample costs about 100 to
200 times what a sample wholly in a group costs, and in a fit with little structure most samples
are mixed, so a cohort of thousands would be slowed by that factor.

| severity | finding | where | shown by |
|---|---|---|---|
| Major | A mixed sample's moments are `0 / 0` when a large one-allele group has a narrow drift; the run panics | `groups.rs:1028–1062`, `:1078–1098`, `:1127–1132` | test `ext_mixed_nan.rs` (fails today) |
| Major | A mixed sample costs ~100–200× a sample wholly in a group, and finding its row in each group is quadratic in the cohort | `groups.rs:1003–1064`, `:1011` | reasoned from the loops |
| Minor | Sixteen groups or more panic at the first two-allele site; the parameters file accepts any count | `groups.rs:699–700`; `validate.rs:1352–1443` | test `ext_sixteen_groups.rs` (fails today) |
| Minor | Spec §3 calls an F_ST solved below 0.001 a disagreement with the model; a group between two others fits the model exactly at 0 | spec `calling_exact_posterior_groups.md:82–84`; `membership.rs:265–286` | test `ext_central_group_fst.rs` (a guard) |
| Minor | At four or more alleles, normalising the share moments can make `E[s²] > E[s]`, so a pair of minor alleles gets a negative cross moment and the genotype `b/c` a prior of 0 | `minor_alleles.rs:629–633`, `:743–752`, `:790` | reasoned |
| Minor | The ancestral points cost about 2,000–2,600 incomplete-Beta evaluations a site at three groups, not the 720 spec §7 counts | `groups.rs:779–803`, `:806–857`, `:1221–1232` | reasoned |
| Minor | Untested: a group of one sample, a group with no sample at the locus, more than 30 reads, more than three groups | `groups/tests.rs` | tests `ext_small_and_empty_groups.rs` (guards) |
| Nit | A NaN prior is turned into 0 by `max(0.0)`, so finding 1 surfaces as "posterior has no mass" | `groups.rs:1127`, `minor_alleles.rs:790` | — |
| Nit | `WHOLLY_IN_ONE_GROUP` is defined twice | `groups.rs:49`, `minor_alleles.rs:48` | — |
| Nit | Groups spec §6 still sends sites of three or more alleles to the loop | spec `calling_exact_posterior_groups.md:288–292` | — |
| Nit | The drift density is computed twice per point | `groups.rs:1177`, `:1189` | — |

## Findings

### Major

- `src/calling/inference/exact_posterior/groups.rs:1028–1062`, `:1078–1098`, `:1127–1132` —
  **[Major] A mixed sample's mean frequency is `0 / 0` when a large group shows one allele only and
  its drift is narrow, and the run panics**
- **Confidence:** High that the arithmetic does this on the input below (both tests should fail as
  the code stands); the size of the affected range is computed, not measured.
- **Problem:** for a mixed sample, `fill_mixed` computes, at each ancestral point `t` and each group
  `g`, the group's mean and second moment of its frequency with the sample's own reads taken out.
  It scales every term by one `reference`:

  ```rust
  let term =
      |k: usize| group.log_drift[t * points + k] + group.log_weight[k] + evidence(k);
  let reference = (0..points)
      .filter(|&k| group.log_weight[k].is_finite())
      .map(term)
      .chain((0..4).map(end_evidence))
      .fold(f64::NEG_INFINITY, f64::max);
  ```

  The interior terms include the drift density; the four end values do not — the end's drift mass
  multiplies them later, in the linear domain (`z += alpha * m[0] + beta * m[1]`, `:1050`). When a
  group's evidence is largest at an end (every member shows the reference, so `E_g` peaks at
  `p = 0`) and the drift Beta at this `p₀` has no mass near that end, the reference is the end value,
  every interior term is more than 745 below it, and the end's moment is 0. Then `z`, `first` and
  `second` are all exactly 0, and `out[1] = first / z` is NaN (`:1061`). The average over `p₀`
  multiplies it by a weight, and `0 × NaN` is NaN, so the sample's mean is NaN whatever that point's
  weight (`:1090`, `:1095`). `write_posterior` turns each NaN prior into 0 (`prior[k].max(0.0)`,
  `:1127`) and the assertion `total > 0.0` panics (`:1130`).

  `log_drift_integral`, which computes the same group integral for every sample, does not fail
  here: it keeps the interior on its own scale and joins the ends in log space (`:1175–1210`). Only
  the mixed-sample copy does the sum in one linear pass.
- **Concrete input** (test A): 200 samples wholly in group 0, 10 reads each, every read the
  reference; 5 samples in group 1 whose reads said nothing; one sample half in each, its 10 reads
  the reference; both groups at `f = 0.001`. At the ancestral points nearest 1 (always placed, from
  the seed's end rule), the drift Beta is about `Beta(999, 0.02)`, piled against 1. Group 0's points
  run from 0 up to about `p = 0.73` (its peak at `p ≈ 0.0025`, ± 7 widths), and its evidence there is
  about `(1 − p)^400`. The largest interior term, near `p = 0.71`, is about
  `998·ln 0.71 + 400·ln 0.29 ≈ −837`, below the smallest number a double holds (about `e^−745`). The
  end at `p = 0` has value 0, but the drift's mass in `[0, 2.5·10⁻⁵]` is about `(2.5·10⁻⁵)^999`, which
  is 0. So `z = 0`.
- **Where in the range it happens.** The condition is that `(c − 1)·ln p + 2N·ln(1 − p)` stays below
  about −745 over the group's points, for `N` samples showing one allele:
  - at `f = 0.001`, from about 175 such samples at 10 reads (a little more at 3 reads, where a
    reference-only sample's evidence falls more slowly);
  - with 1,000 samples in the group, up to `f ≈ 0.003`; at `f = 0.005` the largest term is about
    −675 and the sum survives;
  - at every site where the group is monomorphic in its reads and another group carries the
    variant, which in a split cohort is most sites with a rare variant;
  - and only if some mixed sample has a share in that group.

  **`f = 0.001` is not an edge case.** The least-squares solve of spec §3 gives exactly 0 to any
  group lying between two others — pairs A–B 0.8, A–C 0.5, B–C 0.3 solve to A 1.0, B 0.6, C 0.0,
  which reproduce all three pairs — and that is held at the floor 0.001 (see the Minor finding on
  spec §3). A central group of a few hundred samples, with admixed samples sharing in it, is the
  layout a crop cohort of wild, intermediate and cultivated material produces. At a cohort of
  thousands with fine structure (pairs of 0.002 to 0.005), the same holds without any clamp.
- **The same code serves three-allele sites**: the integral over the minor alleles' total runs the
  grouped computation with the same F_ST (`minor_alleles.rs:470–484`), so a split cohort's
  three-allele sites panic the same way. The share integrals do not: their drift is held at
  `f' = f / (f + (1 − f)·u₀)`, much larger than `f` when the minor total `u₀` is small.
- **Suggested fix:** compute each `(t, g)` pair the way `log_drift_integral` does: the interior on its
  own scale (its largest term), each end's contribution in log space including the log of its moment,
  and the two joined with `log_sum_exp_2`; carry `first` and `second` on the interior's and the ends'
  own scales and divide after joining. Where an `(t, g)` pair still integrates to nothing, give
  `t` weight 0 and skip it in the average instead of multiplying a NaN. About 30 lines; it changes
  the last bits of mixed samples' posteriors in split cohorts (the cross-platform digests of split
  runs may move), and nothing in an unsplit cohort.
- **Test A** and **test B** (`tmp/review/tests_exact/ext_mixed_nan.rs`), in
  `calling::inference::exact_posterior::groups::tests`. Test A is the input above; test B is the
  central-group layout: three groups at the F_ST solved from pairs 0.8, 0.5, 0.3; groups A and B of
  10 samples carrying the alternative allele; group C of 200 reference-only samples; one sample half B,
  half C. Both should panic today.

  ```rust
  #[test]
  fn review_a_mixed_sample_beside_a_large_reference_only_group_at_narrow_drift_is_called() {
      let mut likelihoods = Vec::new();
      let mut shares = Vec::new();
      for _ in 0..200 {
          likelihoods.push(reads(10, 0));
          shares.push(vec![1.0, 0.0]);
      }
      for _ in 0..5 {
          likelihoods.push([1.0, 1.0, 1.0]);
          shares.push(vec![0.0, 1.0]);
      }
      likelihoods.push(reads(10, 0));
      shares.push(vec![0.5, 0.5]);
      let rows = likelihoods.len();
      let cohort = Cohort { likelihoods, inbreeding: vec![0.0; rows], shares };
      let got = run(&cohort, SEED, &[0.001, 0.001]);
      assert_every_row_normalised(&got, rows);
      assert!(got.posterior(rows - 1)[0] > 0.99, "{:?}", got.posterior(rows - 1));
  }
  ```

- `src/calling/inference/exact_posterior/groups.rs:1003–1064`, `:1011` — **[Major] A mixed sample
  costs about 100 to 200 times a sample wholly in a group, and finding its row in a group is linear in
  the group's size**
- **Confidence:** High on the loop counts; the timing is an estimate (about 5–10 ns an exponential),
  not measured.
- **Problem:** for each mixed sample, `fill_mixed` walks every kept ancestral point (about 40 to 70)
  and, for every group the sample has a share in, every kept point of that group (about 30, up to
  `24 × 8 + 36 = 228` where the peak is cut into pieces), with one `exp` a term (`:1040`). At three
  groups and ~50 points each that is about 7,500 exponentials a mixed sample. A sample wholly in a
  group costs one pass over its group's points, about 30 exponentials (`:961–974`), plus the ~44
  evaluations of its reads every sample costs. Spec §7 says "30 times more per mixed sample"; the
  loops give 100 to 200 times at three groups, and the factor grows with the groups.
  Separately, `group.members.iter().position(|&r| r == row)` (`:1011`) scans the group's member list
  for each mixed sample and group: with `N` mixed samples that is `N²·G/2` comparisons a site (12
  million at 2,000 samples and 3 groups, before any arithmetic).
- **Why it matters:** spec §4.2 reports that at F_ST 0.05 only 9 of 53 simulated samples reached a
  share of 0.999. In a cohort of 2,000 with mild structure most samples are therefore mixed: about
  15 million exponentials a site, 0.1 s a site on one core, against a few milliseconds for the same
  cohort unsplit. Spec §9 lists the threshold as unsettled; this is the cost behind it, at the top of
  the cohort range the caller commits to.
- **Suggested fix:**
  - **Cheap, exact:** store each row's index in each group when the groups are built
    (`finish_rows`, `:341–355`), removing the scan.
  - **Same arithmetic, fewer exponentials:** the terms `exp(log_drift[t,k] + log_weight[k] +
    log_evidence[k] − reference_tg)` do not depend on the sample. Compute them once per `(t, g)`
    (the ancestral points × the group's points, as `fill_wholly_in_group` already does once a group),
    and per mixed sample multiply by `exp(−share·ln m_i(p_k))`, which needs one exponential a group
    point, not one a group point *and* ancestral point. That takes a mixed sample from
    ~7,500 exponentials to ~150 plus ~7,500 multiply-adds. Do it with the NaN fix above, which
    touches the same loop.
  - Then measure on real shares, as spec §9 asks.

### Minor

- `src/calling/inference/exact_posterior/groups.rs:699–700`; `src/calling/parameters_file/validate.rs:1352–1443`
  — **[Minor] Sixteen groups or more panic at the first two-allele site**
- **Confidence:** High.
- **Problem:** the ancestral scan keeps one total per "group left out" in a fixed array:

  ```rust
  let mut totals = [f64::NEG_INFINITY; 16];
  assert!(variants <= totals.len(), "at most fifteen groups");
  ```

  Neither the spec nor the parameters file's check (`the_population_structure_is_shares_of_each_sample`)
  caps the groups. The fit stops at seven (six axes, `genetic_groups/mod.rs:192`), so only a file
  written by hand or by another clustering tool reaches it — and the owner's plan is to take groups
  from a separate clustering tool.
- **Suggested fix:** keep the totals in a scratch `Vec` grown to the group count (no allocation after
  the first site), or refuse more than fifteen groups when the file is read. The first is a few lines
  and leaves no limit.
- **Test** (`ext_sixteen_groups.rs`, in `groups::tests`): sixteen groups of three samples at
  `f = 0.2`; every posterior normalised. Fails today with "at most fifteen groups".

- Spec `calling_exact_posterior_groups.md:82–84`; `src/genetic_groups/membership.rs:265–286` —
  **[Minor] An F_ST solved below the floor is not a sign that the pairs disagree with the model**
- **Problem:** spec §3: "a solution below 0.001 means the pairs disagree with the model, and the run
  logs the values before clamping". Under the model a group's F_ST of 0 means its frequency is the
  ancestral one, and a group lying between two others solves to that exactly: pairs A–B 0.8, A–C 0.5,
  B–C 0.3 give A 1.0, B 0.6, C 0.0, and `(f_g + f_h)/2` reproduces each pair. The run then logs the
  solution as if it were suspect, and holds C at 0.001, where the Major finding above bites.
- **Why it matters:** it is the realistic route to `f = 0.001` for a large group, and the spec's
  wording would lead a reader to treat the log line as a fit problem.
- **Suggested fix:** reword spec §3 and the `tracing::info!` at `membership.rs:196`; and either fix
  the Major finding (then the floor is harmless) or raise the floor for a group with many members.
- **Test** (`ext_central_group_fst.rs`, in `genetic_groups::membership::tests`): the three pairs above
  solve to `[0.99, 0.6, 0.001]` after clamping, and the unclamped solution reproduces each pair.
  Passes today; it pins the fact the Major finding relies on.

- `src/calling/inference/exact_posterior/minor_alleles.rs:629–633`, `:743–752`, `:790` — **[Minor] At
  four or more alleles the normalised share moments can give `E[s²] > E[s]`**
- **Confidence:** High on the arithmetic; whether real sites reach it is not known.
- **Problem:** each minor allele's share is integrated separately, so the means need not sum to one;
  the code divides the means by their total `T` and the second moments by `T²`:

  ```rust
  let total: f64 = mean.iter().sum();
  for (m, s) in mean.iter_mut().zip(second.iter_mut()) {
      *m /= total;
      *s /= total * total;
  }
  ```

  For a share `E[s²] ≤ E[s]` always, but after this step `E[s²]/T² > E[s]/T` whenever
  `E[s²] > T·E[s]`. With `T = 0.99`, `E[s_b] = 0.995` and `E[s_b²] = 0.990`, the normalised values are
  1.005 and 1.010. The cross moment for `b/c` is then `(mean[b] − second[b])·mean[c]/(1 − mean[b])`
  (`:747`), negative here, the prior of `b/c` is negative and is held at 0 (`:790`), and a sample that
  carries `b/c` cannot be called so.
- **When:** one minor allele with almost all the minor frequency and the others' separately
  integrated means summing to less than that allele's share variance divided by its mean. Spec
  §3.4 says the four-allele fill was not measured against an exact referee.
- **Suggested fix:** after normalising, hold each `second[b]` at or below `mean[b]` and at or above
  `mean[b]²`. One line; no change wherever the moments were already consistent.

- `src/calling/inference/exact_posterior/groups.rs:779–803`, `:806–857`, `:1221–1232` — **[Minor] The
  ancestral points cost about three times the incomplete-Beta evaluations spec §7 counts**
- **Problem:** every ancestral point, and every probe of the ancestral Newton search (three a step, up
  to ten steps), calls `log_drift_integral` for every group, which calls `end_moments`: eight
  regularised incomplete Beta evaluations (two ends × four moments), each three `lgamma` and a
  continued fraction, plus three more `lgamma` for the density's constant. With 40–70 kept ancestral
  points and up to 30 probes, that is 600–800 evaluations a group, about 2,000–2,600 at three groups,
  against spec §7's 720. This is per site and does not grow with the cohort, so it is the main cost
  of a split cohort of tens of samples.
- **Suggested fix:** measure first (the oracle's timing pass on tomato16 split). If it shows, the
  four moments share their prefactor: the `lgamma` of `a + r` and `a + r + b` follow from `r = 0` by
  `ln(a + r − 1)` steps, and the moments are `ratio_r × I_e(a + r, b)` already. The recurrence
  `I_x(a + 1, b) = I_x(a, b) − x^a(1 − x)^b / (a·B(a, b))` would save the continued fractions but
  subtracts two numbers near 1 exactly where `a` is tiny (`p₀` at an end), so it is not a safe swap.

- `src/calling/inference/exact_posterior/groups/tests.rs` — **[Minor] Gaps in the dense-grid tests**
- **Problem:** the tests that compare with a dense grid use groups of 3 to 500 samples, every group
  with members, three groups at most, and 1 to 30 reads. Not covered:
  - a group of one sample (its own reads out, its evidence is flat, and every cell is kept);
  - a group with no sample at the locus (the calling scratch holds the callable samples only
    (`scratch.rs:331–336`), so a group whose members were all ruled uncallable at a locus is called
    with no members);
  - 100 reads a sample, where every member's evidence is sharp;
  - more than three groups, and a mixed sample beside a narrow drift (the Major finding).
- **Tests** (`ext_small_and_empty_groups.rs`, in `groups::tests`): the first three against the dense
  grid at `1e-4`. Expected to pass; reading the code I found nothing that would break them (a
  memberless group keeps every cell and integrates the drift Beta against 1).

### Nits

- `groups.rs:1127`, `minor_alleles.rs:790` — `prior[k].max(0.0)` returns 0 for a NaN prior (Rust's
  `max` drops the NaN), so the Major finding surfaces as "posterior has no mass: 0" instead of at its
  cause. A `debug_assert!(prior.iter().all(|p| p.is_finite()))` before it would name the cause.
- `minor_alleles.rs:48` defines its own `WHOLLY_IN_ONE_GROUP = 0.999` beside `groups.rs:49`'s
  `pub(crate)` one. Two constants that must agree: import the one.
- Spec `calling_exact_posterior_groups.md:288–292` still says "a repeat tract, a site with three or
  more alleles, or a contaminated site is called by the loop"; since 430dccfa three-allele sites are
  called by `minor_alleles`, groups included. The spec's status line (`:9–12`) predates both.
- `groups.rs:1177` and `:1189` compute each point's drift density twice in `log_drift_integral`;
  keeping the first pass's values in a working row saves one multiply-add pair a point and
  ancestral point.

## Across the range

- **One sample.** Never split: the groups fit answers one group below its sample minimum, so one
  sample goes to the two-allele computation. At sites of three or more alleles, one sample gets the
  seed's Dirichlet-multinomial prior (tested at ploidy two and four).
- **Thousands of samples.** Correct in principle; the two Major findings are both about this end:
  low drifts of large groups (the NaN), and mixed samples' cost.
- **Many groups.** Up to fifteen; sixteen panic (Minor). Cost grows linearly in the groups for samples
  wholly in one, and per mixed sample with the groups it has a share in.
- **Three reads to hundreds.** Tested at 1 to 30 reads against the dense grid. Nothing in the code
  depends on depth except through the sharpness of each sample's evidence; a test at 100 reads is
  supplied. One effect worth knowing at depth and size, not a defect: where a group's evidence and
  the ancestral points the other groups favour are far apart under a narrow drift, `R_g` (what the
  other groups say about this group's frequency) can fall below its floor (`:923`, `f64::MIN_POSITIVE`)
  at every one of the group's points, and is then flat: the group's own samples alone set the prior.
  That is the sensible answer for a fixed difference the model calls impossible, and it does not crash.

## What I checked and found sound

- **One group is the two-allele computation, exactly.** `run_two_allele_exact_posterior` sends
  `group_count() == 1` to `ExactPosteriorScratch::compute` (`summarise_condition.rs:1018`, `:1049–1066`),
  so an unsplit cohort's two-allele sites run the core unchanged; at three or more alleles,
  `minor_alleles` runs its integrals on `ExactPosteriorScratch` when the rows name one group
  (`minor_alleles.rs:485–496`, `:584–595`). `GroupMembership::try_new` holds a one-group table as
  `whole_cohort()` (`membership.rs:151–153`); every row's shares are then `[1.0]`.
- **The two-level model against spec §4.** `E_g` raises each member's `m_j` to its share; `I_g`
  integrates the drift Beta against `E_g` with the ends' straight lines integrated exactly from the
  Beta's incomplete moments, the upper end as a lower end of `Beta(b, a)` (`:1221–1232`); `R_g` is
  built from every group but `g` (`u_l = W_l − ln I_g(l)`, `:906–924`); a wholly-in-group sample's own
  `m_i^share` is taken off at the group's points and on the ends' two values (`:945–952`); the ends'
  polynomials in `x = p` and `x = 1 − p` (`add_end`, `:1236–1260`) are the genotype prior's, with the
  homozygotes swapped on the upper end. The mixed sample's `E[π²] = (Σ q μ)² − Σ q²μ² + Σ q²E[p²]`
  is the independence of groups given `p₀` (`:1090–1096`); its averaging weight uses every `I_g` with
  its own reads out, as spec §4.2 says.
- **Log-domain sums.** `log_drift_integral` scales the interior by its own largest term and joins the
  ends in log space, and asserts a finite total (`:1167–1215`); `fill_wholly_in_group` floors `R_g`
  and scales by the largest of the values it sums (`:907–957`). Only `fill_mixed` has the gap above.
- **The peak's pieces** (spec §5.1): the drift Beta's width in `z` at the peak is `√(f/(p(1 − p)))`
  (`:465`), the pieces `⌈σ/σ_drift⌉` capped at 8.
- **Membership.** The least-squares inverse `4/(G − 2)·(I − J/(2G − 2))` is the inverse of
  `((G − 2)I + J)/4` (`membership.rs:280–285`) and is tested for three and four groups; two groups
  take the pair's value; values outside `[0.001, 0.99]` are clamped and logged.
- **Parameters-file checks** (3c5f959b): `groups = 1` with rows is refused; a split must have one
  row a sample, each share a fraction, sums within `1e-3` of one, and one F_ST a pair, each a
  fraction (NaN refused by the range test). A split that is not diploid is refused at the run
  (`RunError::SplitCohortThatIsNotDiploid`, `run/callers.rs:2339`).
- **Shares from the fit** are rounded to four decimals (`genetic_groups/mod.rs:421–429`), so a
  sample clearly in one group gets exact zeros elsewhere and is not a member of the other groups;
  a 0.9995 share still counts as wholly in.
- **The minor alleles against spec §3.** The collapsed rows `L̃(k)` with `C(m; counts)/C(m, k)` and
  `L̃_IBD = Σ s_b L(b^m)` (`:413–445`); the share rows' Bernstein coefficients at degree `max(m, 2)`,
  checked by hand for `M/1` at ploidy two, with identity by descent folded in as a straight line in
  `v` (`:642–712`); the share's drift `f/(f + (1 − f)u₀)` held in range (`:540–544`); the three-allele
  moments `E[v^a(1 − v)^b] = Σ_t C(M − k, t)R(a + t)/C(M, a + t)` (`:722–733`); the prior of spec §3.5
  including the inbred terms `F(1 − ū)` and `F·ū·E[s_b]` (`:774–789`). The major allele ties to the
  lower index. A share is never 0 (every share includes its seed), so no collapsed row loses its
  largest entry.
- **Inbreeding at one** cannot reach either computation: the parameters file refuses `F ≥ 1`
  (`validate.rs:1463`), so every genotype prior has mass where the likelihood is largest.
- **Contamination** does not reach the exact posterior: a contaminated locus has a table that moves
  with the loop, and `exact` requires `reassembly.is_none()` (`summarise_condition.rs:2748–2752`).
- **Determinism.** Groups, samples and points are taken in order; every `ln`, `exp`, `lgamma` and
  incomplete Beta goes through `crate::float` or `genetics.rs`. The end rules are cached per seed and
  recomputed when the seed changes.

## Out of scope

The two-allele core (`exact_posterior.rs`) beyond what the extensions call; the loop's group prior
(`genotype_prior/group_cohort.rs`); the groups fit itself (`genetic_groups/admixture.rs`, axes,
k-means).
