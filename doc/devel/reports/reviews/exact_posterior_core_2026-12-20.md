# Code review: the exact leave-one-out posterior at two-allele sites, 2026-12-20

*First correctness review of the computation merged into `principled` by c3863a51 (the
`exact-posterior` branch). In scope: the core, `src/calling/inference/exact_posterior.rs` (not its
submodules `groups.rs` and `minor_alleles.rs`, which another review covers); how calling reaches it
(`summarise_condition.rs:916–1070` and the branch at `:2733–2758`, `calling/scratch.rs:1435–1550`);
the merge's test-only changes to `run/callers.rs` and `run/psp_caller.rs`; and the spec
`doc/devel/ng/spec/calling_exact_posterior.md`, read against the two reports behind it
(`gauss_quadrature_2026-12-11.md`, `freq_loop_2026-12-10.md`). Line numbers are at HEAD of
`review-principled` (0da0db6a). Nothing was built or run: every finding is reasoned from the code,
and each test below is written to be run, not yet run. The tests are in
`tmp/review/tests_exact/core_*.rs`; `core_helpers.rs` holds the helpers the first two need.*

## Terms used below

- **The exact posterior.** For each sample, its genotype probabilities computed against a prior
  built from *the other samples' reads* and the site's seed (the Beta distribution of the allele
  frequency the run assumes before any read), averaged over every possible allele frequency `p`.
  "Leave-one-out" means the sample's own reads are left out of its own prior.
- **The integral, and its points.** The average over `p` is computed as a weighted sum at chosen
  frequencies, the *points*. The module places them per site: 4 near `p = 0` and 4 near `p = 1`
  (the *end pieces*, of width `p_e = 0.01 / (ploidy × samples)`), 24 around the most probable
  frequency given every sample's reads (the *peak*, found by Newton's method), and 3 in each of
  the 12 equal slices (*cells*) of the rest that some sample's prior reaches.
- **`m_j(p)`**: how probable sample `j`'s reads are if the population frequency is `p`.

## Summary

**I found no defect that changes a call on the default path.** The arithmetic is done in logs
where it can underflow, the leave-one-out is a subtraction of one sample's term from a sum shared by
all, the end pieces' weights and the change of variable to `logit p` are right to the constant, and
Newton's derivatives match the formula term for term. What is missing is evidence across the range
the caller commits to: every test of the module, and every measurement in the quadrature report, is
**diploid and at ten reads or fewer**, while the run accepts ploidy 1 to 16 and real samples reach
hundreds of reads. Two guard tests below cover those. The spec has fallen behind the code in three
places, and its cost section counts about half of the exponentials the code takes.

| severity | finding | where | shown by |
|---|---|---|---|
| Minor | No test or measurement at a ploidy other than two, though the run accepts 1 to 16 and the module has code only those ploidies reach | `exact_posterior.rs:508–559`, `:340–352`; `exact_posterior/tests.rs` | test A (guard) |
| Minor | No test or measurement above ten reads a sample; at hundreds of reads a sample's likelihood row holds exact zeros, a case no test reaches | `exact_posterior.rs:297–313`, `:617–620` | test B (guard) |
| Minor | The spec contradicts the code and itself: §5 says split cohorts are refused and three-allele sites go to the loop, §7 says three alleles have "no design yet" | `calling_exact_posterior.md:7`, `:117–118`, `:149` | — |
| Minor | Cost: about 2 exponentials a sample a point, not 1 as §6 says; the per-sample loops read a point-major table with a stride of the cohort size | `exact_posterior.rs:417–437`, `:575–583`; spec `:137–140` | reasoned |
| Nit | At the floor seed (`α_alt` = 10⁻¹², a cohort with no diversity) the middle of the frequency range is dropped from the integral | `exact_posterior.rs:438–448` | test D (fails) |
| Nit | Newton reports the curvature of its second-to-last point when it stops at the step cap, and `signum(0.0)` is `+1` | `exact_posterior.rs:513–558` | reasoned |
| Nit | `END_WIDTH_MAX` = 0.25 can never apply: the widest end piece is 0.01 | `exact_posterior.rs:53`, `:367`; spec `:72` | — |
| Nit | "Nothing allocates once the scratch has grown" is true only while the seed stays the same | `exact_posterior.rs:42`, `:634–645`, `:710` | — |
| guard | A worker's scratch carries nothing from one site to the next; a genotype table in another order gives the same answer | `exact_posterior.rs:278–318`, `:561–632` | test C (guards) |

## Findings

### Minor

- `src/calling/inference/exact_posterior.rs:508–559`, `:340–352`, and the module's tests —
  **[Minor] Nothing checks the computation at a ploidy other than two.**
  - **Problem:** `Ploidy::try_new` rejects only zero and calling accepts up to
    `MAX_PLOIDY_COPIES` = 16 (`calling/likelihood/mod.rs:157`); at an unsplit cohort the two-allele
    exact posterior runs at any of them (`summarise_condition.rs:2748–2753` gates on ploidy only at
    four alleles or more). The module is written for any ploidy `m`, and some of its code runs only
    away from two: at `m = 1` Newton has no second derivative (`d2` is `0.0`, `:528–536`); at
    `m ≥ 3` the Bernstein derivatives run over more than one term (`:527–533`); the inbred term
    always lands on copy `m` (`:350`, `:600`). But both reference functions in
    `exact_posterior/tests.rs` (`polynomial_reference`, `gauss_jacobi_reference`) hard-code three
    genotypes, and every cohort in the report's §5 measurement is diploid.
  - **Input:** none found that fails. I checked the formulas by hand at `m = 1, 3, 4`; they agree.
    The risk is the untested claim, not a known error.
  - **Test A** (`core_ploidy_reference.rs`, with `core_helpers.rs`; a guard, expected to pass): a
    Gauss–Jacobi reference over the whole of `[0, 1]` with enough points to be exact at any ploidy
    (the binomial computed from its definition, not with the module's `bernstein`), against the
    module at ploidy 1, 3, 4 and 6, for cohorts of 1, 5 and 12 samples, outbred and inbred, two
    seeds; bound 1 in 10,000 on any probability. A second test checks the new reference equals the
    module's diploid one at ploidy 2, so a failure means the ploidy and not the helper.
  - **Fix cost:** the two tests. **Risk:** none.

- `src/calling/inference/exact_posterior.rs:297–313`, `:617–620` — **[Minor] Nothing checks the
  computation above ten reads a sample.**
  - **Problem:** the module's tests use 0 to 10 reads, and the report measured 1 to 10. Depth does
    not narrow the frequency posterior (that is set by the number of chromosomes), so I expect the
    points to hold. But depth does change the likelihood rows: `load` divides each row by its
    largest entry (`:307`, `float::exp(l.get() - largest)`), and at a heterozygote with 300 reads
    of each base the two homozygotes come out about `e^(−1,300)` below it, which is exactly `0.0`.
    The read probability, Newton's derivatives and the posterior's total
    (`assert!(total > 0.0 && total.is_finite(), …)`, `:617`) then run on rows with exact zeros,
    which no test reaches. The assertion would stop the whole run if it fired.
  - **Input:** none found that fails. I checked by hand that the total stays positive: the genotype
    with the largest likelihood always has a positive prior at the point where the sample's
    leave-one-out weight is largest, because no point lies at `p = 0` or `1` exactly. In
    the worst case, a sample at ploidy 16 that carries only alternative copies, the prior is about
    `p^16` ≈ 10⁻¹⁶³ at the smallest left-end point for 10,000 samples, still above the smallest
    `f64`.
  - **Test B** (`core_high_depth.rs`; a guard, expected to pass): a heterozygote at 600 reads
    alone, outbred and at `F = 0.99`; 30 samples at 300 reads (20 reference, 6 heterozygous, 4
    alternative); 201 samples mixing no reads, 3, 100 and 500 reads around a lone 400-read
    heterozygote, half at `F = 0.5`. Each against the reference, bound 1 in 10,000; and the
    600-read heterozygote must stay heterozygous at `F = 0.99`.
  - **Fix cost:** the test. **Risk:** none.

- `doc/devel/ng/spec/calling_exact_posterior.md:7`, `:117–118`, `:149` — **[Minor] The spec says
  things the code no longer does.**
  - **Problem:**
    - §5's table, row 3: "a split cohort … not built — until then such a run is refused". The
      paragraph under the same table (`:124–133`) says the split cohort is built and called by
      the same rule, and the code does so (`summarise_condition.rs:1015–1048`).
    - §5's table, row 2: "exactly two candidate alleles … with three or more, the frequency is a
      vector of proportions" — and §7: "Sites with three or more alleles: no design yet." The code
      calls three-allele sites, and four or more at ploidy ≤ 2, by the major allele against the
      rest (`summarise_condition.rs:2740–2753`, `calling_multiallelic_posterior.md`), under a
      second switch, `minor_alleles_together_at_multi_allele_sites`, that §5 does not name.
    - The status line still says "built on branch `exact-posterior`".
  - **Fix cost:** a few lines of spec: one table row, one §7 bullet, the status line, and a
    pointer to the multi-allele spec. **Risk:** none.

- `src/calling/inference/exact_posterior.rs:417–437`, `:575–583`; spec `:137–140` — **[Minor] What
  a site costs at thousands of samples is about twice what §6 says, and the memory access pattern
  gets worse as the cohort grows.**
  - **Problem 1, the count:** §6 says "about 44 evaluations of every sample's `m_j(p)` … then one
    exponential per sample per point for the posterior". The code takes one logarithm per sample
    per evaluated point (`add_point`, `:329`), as stated; then, **before** the posterior, it
    takes one exponential per sample for each of the 44 points evaluated so far, to find each
    sample's leave-one-out total for the cell test (`:428–436`, `sum += float::exp(v - largest)`);
    then one more per sample per weighted point in `fill_posteriors` (`:591`). Newton's up to 10
    passes over the samples (`:513–557`) are not counted either. So about 44 logarithms and 70
    exponentials a sample a site, against the 44 and about 28 §6 implies.
  - **Problem 2, the stride:** `log_read_probability` is stored point by point
    (`[t * self.rows + row]`, written in that order by `add_point`), but the three loops that read
    it back walk sample by sample, points inside (`:419–437`, `:442–447`, `:575–583`). Each step
    of the inner loop jumps `rows × 8` bytes: 8 KB at 1,000 samples, 40 KB at 5,000, so each read
    touches a new cache line. At 5,000 samples and about 50 points the table is 2 MB, read three
    times a site.
  - **Size:** not measured. At 1,000 samples, 44 logarithms and 70 exponentials at a few
    nanoseconds each is roughly 0.5 ms a site before memory effects.
  - **Fix cost:** correct §6 (a sentence). For the stride: store the table sample-major, or
    transpose it once after the points are placed. Neither changes any arithmetic or its order, so
    the output stays bit-identical; measure on the 1,000-sample simulated cohort before deciding.
    **Risk:** low.

### Nits

- `src/calling/inference/exact_posterior.rs:438–448` — **[Nit] At the floor seed the middle of the
  frequency range is left out.**
  - **Problem:** a cell is kept where some sample's density at its midpoint reaches 1 in 10¹⁰ of
    that sample's total. The left end piece's mass is `p_e^α_alt / α_alt` (`:375`). At the floor
    the run allows, `α_alt` = `MIN_ALT_CONCENTRATION` = 10⁻¹² (`genetics.rs:216`, reached when the
    fitted diversity is zero or the user passes `--diversity 0`), that is about 10¹², while a middle
    cell holds about 1. So no cell is kept. When, in addition, no read in the cohort shows the
    alternative, Newton runs to the lower edge and returns no peak (`:558`), and the integral is the
    two end pieces alone. The prior's mean frequency is then computed over `[0, p_e]` only: about
    `α_alt × p_e` instead of about `α_alt`.
  - **Input:** one sample, three reference reads, seed `[1, 10⁻¹²]`: heterozygote probability about
    1.3 × 10⁻¹⁵, exact about 1.3 × 10⁻¹³, a hundred times too small (the mean frequency itself is 200 times too small,
    `1/p_e` at one diploid sample). The factor grows roughly as `1/p_e`, so by orders of
    magnitude more at a thousand samples (not computed).
  - **Why only a Nit:** it happens only at seeds below about 10⁻¹⁰, where the prior is meant to be
    "effectively-certain hom-ref" anyway; the probabilities involved are below 10⁻¹², so no call
    changes and a genotype quality above the output cap stays capped. A sample whose reads
    do show the alternative creates a peak, and the peak's points cover the middle.
  - **Test D** (`core_floor_seed.rs`, second test; **expected to fail** today): the relative error of
    that heterozygote probability against `polynomial_reference`, bound 1 in 1,000. The first test
    in the file is a guard, expected to pass: the end rule's nodes stay strictly inside `(0, 1)`
    and its moments hold to 1 in a million at `α_alt` = 10⁻¹² (the module's own test stops at 10⁻³).
  - **Fix cost:** test each cell against the sample's total *excluding the end pieces*, or always
    keep the cell next to each end. Either changes the points at every site, so the bits of every
    output; not worth it for this case alone. Recording the limit in the module note is enough.

- `src/calling/inference/exact_posterior.rs:513–558` — **[Nit] When Newton stops at its step cap,
  the width it reports belongs to the point before.**
  - **Problem:** each pass computes `curvature` at `z`, then moves `z` (`:553`). If the 10 passes
    run out without a step below 10⁻⁶, the function returns the moved `z` with the curvature of the
    previous one (`:558`), so the peak's width `σ` and the 24 points' span are off by that step.
    Separately, where `curvature ≥ 0` the step is `gradient.signum()` (`:551`), and
    `f64::signum(0.0)` is `+1.0`, so a flat start steps right rather than staying.
  - **Input:** none found. Near the cohort's mode the log posterior in `logit p` is close to
    quadratic, and for a diploid with this read model each `m_j` is log-concave (`l₁² ≥ l₀ l₂`
    holds for any read counts), so Newton from the best cell midpoint converges in a few steps. The
    cells catch what a misplaced peak misses.
  - **Fix cost:** return `None`, or re-evaluate the curvature, when the loop ends without
    converging; one line. It changes nothing where Newton converges. **Risk:** none.

- `src/calling/inference/exact_posterior.rs:53`, `:367`; spec `:72` — **[Nit] The 0.25 cap on the
  end pieces' width never applies.** `p_e = 0.01 / (ploidy × samples)` is at most 0.01, at one
  haploid sample. The constant and the spec's "at most 0.25" suggest a case that does not exist.
  Remove both, or keep the constant with a comment saying it is a guard only.

- `src/calling/inference/exact_posterior.rs:42`, `:634–645`, `:710` — **[Nit] "Nothing allocates
  once the scratch has grown" holds only while the seed stays the same.** `end_rules_for` rebuilds
  the Gauss–Jacobi rule, with four `Vec`s (`jacobi_rule`, `:712–734`), whenever the seed differs
  from the last one. At two-allele ordinary sites the seed is the same at every site today
  (`fill_locus_concentration` ignores the variant class, `seed_generic.rs:404`), but that function
  says a per-class seed is planned, at which point a worker alternating SNPs and indels would
  rebuild at every switch. Cheap (a 4 × 4 eigenproblem) but not what the note says; either qualify
  the note or keep one rule per seed seen.

### Guards

- **Test C** (`core_scratch_reuse.rs`; two guards, expected to pass). (1) One scratch serves every
  site a worker calls and caches the end rules by seed; a 1,000-sample site under one seed, then a
  3-sample site under another, then the first again, must give the bits a fresh scratch gives. I
  found no stale state: every per-site buffer is cleared or resized at `:286–317`, `:354–361`,
  `:418`, `:565–571`. (2) The genotype table's order belongs to the caller; a table listed as
  `[2, 0, 1]` alternative copies must give the same probabilities in that order (`:305–308` map in,
  `:622–624` map out).

## Across the range

- **One sample.** Leaving the only sample out leaves the seed alone: `cohort − own` is `0.0`
  exactly at every point (`:423–425`, one row, the same value subtracted from itself), and the
  posterior is the Beta-binomial prior times the reads, as the spec says.
- **Thousands of samples.** The points follow the peak's width, which shrinks as `1/√samples`;
  the module's 1,000-sample test and the report cover this up to 1,000. Above that, the spec's
  §7 lists it as untested, and nothing in the code depends on the cohort size except the end
  width (`0.01 / (ploidy × n)`, fine to well past 10¹² samples before `1 − p_e` rounds to 1) and
  the cost above. Summation error in `Σ_j ln m_j` is about `n × 10⁻¹⁶` times its size, below 10⁻⁷
  in log terms at 10,000 samples.
- **Three reads to hundreds.** Depth changes the likelihood rows, not the shape of the integral;
  test B covers the high end.
- **No sample informative.** Every `m_j` is 1 at every `p`, the cohort term is zero, and the
  integral is the seed's alone; expected copies are held at zero for those samples (`:625`).

## What I checked and found sound

- **The formula.** `read_probability_at` (`:340–352`) is the spec's `m_j(p)` with the inbred term
  `F · (l₀ (1 − p) + l_m p)`; `fill_posteriors` (`:587–601`) accumulates the spec's `P(k | p, F)`
  per point, multiplies by the sample's own likelihood after the sum (`:613–616`), and maps copies
  back to the table's genotypes (`:622–624`). The random-mating prior's normaliser relies on the
  binomial row summing to one, which de Casteljau's recurrence keeps to rounding (`:650–660`).
- **The end pieces.** `∫₀^{p_e} p^{a−1} g dp = (p_e^a / a) Σ w_j g(p_e t_j)` with the Gauss–Jacobi
  weights normalised to one, `∫₀¹ t^{a−1} dt = 1/a`; the remaining `(1 − p)^{b−1}` goes into `g`
  (`:375–376`); the right end mirrors it (`:382–383`). The middle uses `p^a (1 − p)^b` per unit of
  `z = logit p`, which is the Beta density times `dp/dz = p(1 − p)`. The two share one
  normalising constant, so nothing is weighted twice. The left Jacobi rule is built for
  `t^{α_alt − 1}` and the right for `s^{α_ref − 1}` (`:640–641`). Nodes stay strictly inside
  `(0, 1)`, so no point has `p` exactly 0 or 1 — including at `α_alt` = 10⁻¹² (test D, first test).
- **The Golub–Welsch recurrence** (`:714–724`): the diagonal and off-diagonal are the Jacobi
  matrix's, and the `k = 1` cancellation of `(1 + α + β)` is handled so `α + β = −1` does not
  divide by zero.
- **Newton's derivatives** (`:522–550`): the first and second derivatives of the Bernstein form
  (`m Σ Δl_k B_{k,m−1}` and `m(m − 1) Σ Δ²l_k B_{k,m−2}`), the inbred term's linear part, and the
  chain rule into `z`, `gradient = a(1 − p) − b p + q Σ m′/m` and
  `curvature = −(a + b) q + q[(1 − 2p) Σ m′/m + q Σ (m″m − m′²)/m²]` with `q = p(1 − p)`. Within
  `[z_low, z_high]` every `m_j` is at least about `p_e^m`, so the floor of 10⁻³⁰⁰ and the
  `value × value` in the second derivative do not underflow for any ploidy up to 16 and cohort
  up to 10⁵.
- **Point bookkeeping.** The end pieces, the peak's interval (clamped to `[z_low, z_high]`,
  `:407–408`) and the kept cells never overlap: a kept cell that meets the peak contributes only
  its parts outside it (`:460–467`), and a scan midpoint that does not become a weighted point
  keeps weight `−∞` and is skipped (`:588`). The cell totals used for the keep test count the peak
  region twice (scan rectangle and peak points), which moves the threshold by at most a factor of
  two — harmless.
- **No `−∞ − (−∞)`.** Every subtraction of a largest value is over points with finite weight
  (`:422`, `:588`), and at least the eight end points always have one.
- **Zero rows** cannot reach the module: `prepare_for_locus` refuses them and the caller asks
  `callable_sample_count` first (`summarise_condition.rs:2530–2541`, `scratch.rs:387`).
- **F = 1** cannot reach it either: `InbreedingF::try_new` refuses 1 (`types.rs:1113`), so the
  heterozygote's prior `(1 − F) · 2p(1 − p)` never vanishes and the posterior's total stays
  positive.
- **The row map.** The exact posterior reads the same rows, with the same local inbreeding
  coefficient (`inbreeding_at`, `summarise_condition.rs:2547–2558`), that the final pass checks
  sample by sample (`:1543–1576`) before loading each row (`scratch.rs:1526–1550`).
- **Where it runs.** Only at ordinary sites with no table rebuilt per pass (no fitted
  contamination), as §5 says (`summarise_condition.rs:2748–2753`). The two-allele branch asserts its
  allele count (`:997–1001`) and ploidy at a split cohort (`:1021–1024`); the run refuses a split
  cohort that is not diploid before calling (`callers.rs:2339`).
- **Determinism.** Every `ln` and `exp` goes through `crate::float`; sums over samples run in row
  order; the Gauss–Legendre tables are constants checked by the module's own test. The merge's
  changes to `callers.rs` and `psp_caller.rs` are test-only: they pin the loop where a test is about
  the loop, and compare a sample swap to rounding (1 part in 10¹²) rather than bitwise, which the
  spec's §3 explains.

## Out of scope

`exact_posterior/groups.rs` and `minor_alleles.rs`, including `compute_from_copies`'s use of this
module (`:203–250`), which another review covers.

## Overall view

The core is careful and, as far as reading can tell, right. The gap is evidence: it was measured on
diploids at one to ten reads, and the caller is asked to run from haploid to ploidy 16 and from
three reads to hundreds. Tests A and B close that cheaply. The spec's §5 and §7 need a few
lines to match the code, and §6 should count the exponentials the cell test takes. The rest are
small.
