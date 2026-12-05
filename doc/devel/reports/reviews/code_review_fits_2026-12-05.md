# Code review, area `fits` — main ab1ccee6..fa13b81c, 2026-12-05

Scope: `src/parameter_estimation/joint/contamination.rs` and what feeds it (commits 1d16001e,
88298900, d0a0267c, 980440a3: the Krylov shape check, markers weighted by the fit's segregating
posterior, the two likelihood-ratio tests, and contamination by declared sequencing batch);
`src/cli/estimate_parameters/sequencing_batches_file.rs` and the `--sequencing-batches` wiring;
the duplication filter's per-bin rate by bisection (520f5cd8, `src/paralog/windowed_prior.rs`) and
`src/run/paralog_filter/pass_one.rs`; refinement at 32 templates and nine rounds (f1d57a26) and its
peak estimate (89a84fa8); `src/cli/estimate_parameters/tests.rs`. Line numbers are at fa13b81c.

## Summary

One blocker. **A small sequencing batch makes the contamination fit report every sample in it as
contaminated, up to the 0.5 ceiling.** The cause is that a sample's contaminant frequency is the
mean dosage of its batch *with the sample itself included*. In a batch of two, half of the
"contaminant" frequency is the sample's own reads, read back. At 2 to 3 reads a position every clean
sample in batches of two to four came back at 0.5. The CLI accepts any batch of two or more samples.
I measured this with a test in my review worktree; the numbers are below.

The rest of the area is in good shape:

- The bisection that finds the duplication filter's per-bin rate is correct, and its argument holds:
  the window's log-likelihood is concave, so the sign of `g(p) − p` changes once.
- The segregating posterior is taken from the right terms.
- Refinement's burn-in arithmetic is consistent everywhere the number of averaged rounds is used.

The other findings are minor.

## Blocker

- `src/parameter_estimation/joint/contamination.rs:1229` — **[Blocker]** A small batch's contaminant
  frequency is mostly the sample's own reads, so every clean sample in it reads as contaminated
- **Confidence:** High (measured; see the test below).
- **Problem:** `BatchDosage::frequency` returns `sum of the batch's dosages / (2 × batch size)`, and
  that sum includes the sample being fitted (doc at 1183–1194: "The sample itself is kept in"). In a
  batch of `k` samples, the sample supplies `1/k` of its own contaminant frequency, and its dosage
  is computed from the same reads the fraction is then fitted from. At `k = 2` the mixture
  "`α` of reads drawn at a frequency half made of my own dosage" fits the sample's read noise better
  than no contamination at any `α`. The module's own doc describes this failure, a sample's
  frequency being "mostly its own echo" (lines 89–99), but `MAX_LEVERAGE` guards only the panel
  line, not the batch frequency. Neither likelihood-ratio test catches it, because the overfit is
  large. 2(score(α) − score(0)) easily exceeds 10.83.
- **Measured.** Worktree `/Users/jose/devel/pop_var_caller-review-fits`, test
  `review_fits_a_batch_of_two` added to `contamination.rs`'s tests (it prints and asserts nothing).
  Panel: 40 samples of one population, 12,000 markers, every position segregating. Sample 0 is
  contaminated with 5% of sample 1's reads. Batches are consecutive runs of `k` samples. The fit is
  `fit_contamination_in_batches`, so markers are chosen without the segregating posterior. That
  choice does not touch the mechanism, which lives in `fit_alpha`'s contaminant frequency.

  | reads a position | batch size | contaminated sample | clean samples: median / max | clean above 0.01 |
  |---:|---:|---:|---:|---:|
  | 2 | 2, 3, 4, 5 | 0.500 | 0.500 / 0.500 | all |
  | 2 | 8 | 0.135 | 0.060 / 0.103 | 37 of 38 |
  | 2 | 10 | 0.106 | 0.040 / 0.074 | 33 of 38 |
  | 2 | 20 | 0.064 | — / 0.037 | — |
  | 3 | 2, 3 | 0.500 | 0.500 / 0.500 | all |
  | 3 | 4 | 0.500 | 0.147 / 0.500 | 38 of 38 |
  | 3 | 5 | 0.187 | 0.067 / 0.087 | 38 of 38 |
  | 3 | 10 | 0.084 | 0.020 / 0.032 | 27 of 38 |
  | 8 | 2 | 0.500 | 0.500 / 0.500 | all |
  | 8 | 3 | 0.139 | 0.008 / 0.012 | 6 of 37 |
  | 8 | 4 and up | 0.07–0.10 | 0.000–0.005 / ≤ 0.007 | 0 |
  | 15 | 2 | 0.111 | 0.000 / 0.002 | 0 |
  | 15 | 3 and up | 0.056–0.081 | 0.000 | 0 |
  | 2, 3, 8, 15 | everyone (40) | 0.047–0.056 | — / 0.000 | 0 |

  So the fit can be trusted only for large batches or deep reads. At 3 reads a position even ten to
  a batch puts two clean samples in three above 1%. This is the all-shallow corner the change was
  meant to fix (88298900), now reopened by batches. The contaminated sample's own fraction is
  inflated too: 0.11 for 5% in a pair at 15×.
- **Why it matters:** contamination is on whenever `--sequencing-batches` is given, and a plate
  layout with a few samples a batch is a natural thing to declare. Each falsely contaminated sample
  then has its heterozygotes' minority reads explained away at every calling step, which is the
  harm 88298900 measured and removed. Calling also disagrees with estimation about what the
  contaminant frequency is: calling leaves the sample out of its own batch
  (`src/calling/inference/summarise_condition.rs:2148`). So the fitted `α` is applied against a
  different frequency from the one it was fitted against.
- **Suggested fix:** two steps. Neither is a one-line change, because the doc at 1183–1194 records
  that leaving the sample out cost most of the signal at 2× in a batch of 40.
  1. Stop the damage now. Do not fit a sample whose batch frequency it dominates. Refuse with a
     reason (for example a new `NotIdentifiedReason::BatchTooSmall`) when `1 / batch size` exceeds a
     bound set from the table above. Reject such batches in `DeclaredSampleBatches::parse`
     (`sequencing_batches_file.rs:108`), or at least warn there. The current rule, "a batch needs two
     or more", lets through the shape that fails worst.
  2. Fix the cause. Use the leave-one-out batch frequency (sum minus own dosage, over `2(k − 1)`)
     that calling uses. Measure whether the 2× loss recorded in the doc still holds now that markers
     are weighted by the segregating posterior. If it does, the leave-one-out frequency could be
     shrunk towards the panel line by `k`, rather than putting the sample back in.

  Add a test that pins clean samples at 0 in batches of 2 and 5 at 3×, alongside
  `a_plant_contaminated_within_its_declared_batch_is_found`. That test uses batches of 20, the only
  batch size the suite exercises.

## Minor

- `src/parameter_estimation/joint/contamination.rs:1349` — **[Minor]** The likelihood-ratio bar
  is per library and does not grow with the number of libraries tested
- **Confidence:** Medium. Needs verification.
- **Problem:** `MIN_LIKELIHOOD_RATIO = 10.83` is a one-in-a-thousand chi-square bar applied to each
  library on its own. Its evidence is 360 clean fits, the largest at 8.4. A 2,000-library archive
  (tomato25 is 2,176 samples) runs about six times as many tests. If the null's tail is even close
  to chi-square, one or two clean libraries are expected over the bar. The second test (2.71)
  removes some of those, but the two tests are correlated on clean data.
- **Why it matters:** a falsely kept fraction is not small. A clean library's noise maximum reached
  0.20 in the commit's own panels, and calling then treats that library's minority reads as
  contamination.
- **Suggested fix:** measure the clean ratio's tail over a few thousand fits on the drawn panels at
  2× and 3×. If it is chi-square-like, raise the bar with the library count (for example a bar at
  `0.001 / libraries`), or state in the constant's doc why per-library is intended.

- `src/parameter_estimation/joint/contamination.rs:849` — **[Minor]** A segregating-posterior list
  shorter than the positions falls back to the old weighting position by position, without a word
- **Confidence:** High (by reading).
- **Problem:** `marker_weight` reads `segregating_posterior.get(index)` and, on `None`, weights by
  `1 − noisy`. An empty slice is the documented "never asked" case. A slice that is non-empty but
  shorter, for example after an indexing slip in the E step, would mix the two rules across the
  genome and change which positions are markers without anything failing. The same holds for
  `noisy_posterior`, which predates this change.
- **Suggested fix:** in `fit_contamination_over`, `assert!(segregating_posterior.is_empty() ||
  segregating_posterior.len() == positions_in(samples))`, and the same for `noisy_posterior`.

- `src/neighbour_evidence/peak.rs:57` — **[Minor]** The walk's bytes a record do not follow the
  alleles a record carries, so a cohort with more alleles than tomato25 is under-estimated
- **Confidence:** High (stated in the commit's report, §4).
- **Problem:** `WALK_BYTES_A_RECORD_A_THREAD = 1,350` was measured on tomato25. The drawn cohort, at
  2.8 alleles a record, held about 1,630 bytes, so the walk term is about 17% low there. The doc
  comment says this. The estimate's cushion (4 to 7% above tomato25's peaks, with 16% slack against
  8 to 13% measured) may or may not absorb it, depending on the walk term's share of the peak.
- **Suggested fix:** scale the constant by the window's mean alleles a record (about 264 bytes an
  allele, as the doc says), or name in the warning text the cohort it was calibrated on.

## Nits

- `src/neighbour_evidence/refine.rs:13`: the module doc still says the written result is "the mean
  of rounds 2 to `PHASING_ROUNDS`". Since f1d57a26 it is rounds `BURN_IN_ROUNDS + 1` (6) to 9. The
  doc on `Phasing::new` ("8 rounds at most with 8 extra paths a round") describes only
  `with_burn_in(rounds, 1, …)`; worth saying so.
- `src/cli/estimate_parameters/sequencing_batches_file.rs`: a comment line is recognised only when
  `#` is the first character, so an indented `  # note` line is parsed as a two-field line and
  refused with a confusing message. Trim the line before the `#` check.
- `src/parameter_estimation/joint/contamination.rs:1323`: the second test's null is
  `best_own(0.0)`, but the alternative is floored at `score(alpha, hom_excess)` and not at
  `score(free_alpha, own)` against the same `own`. That is fine, but a one-line comment saying the
  null's own heterozygosity is maximised separately would save the next reader the derivation.

## Checked and found sound

- **Segregating posterior** (`fit/expectation.rs:965`): `class_ln[0] − within_ln[0] + branch_ln[2]`
  is `ln(class share) + ln(ordinary × segregating branch)`, the joint posterior over the ordinary
  class's segregating branch. It is pushed on the underflow path too, so positions stay aligned. It
  is merged chunk by chunk in position order (`absorb`), the same as `noisy_posterior`. It is
  collected only on the final pass, which the winner always has (`fit.rs:2105` assert).
- **Bisection** (`windowed_prior.rs` `local_rate`): the bracket `logit(1e−9)..logit(1 − 1e−9)`
  (41.4 wide) needs 26 halvings to fall below 1e−6. Only the sign of the excess is used, which is
  monotone because of concavity. An empty window with a pull returns `π` within 5 in 10 million. The
  code is deterministic and uses `float::exp`/`float::ln` through `sigmoid`/`logit`.
- **Flank records in the windowed verdicts**: kept out of the bins and the cut, and given their
  window record's bin rate afterwards. The `HashMap` is only looked up, never iterated, so output
  does not depend on its order.
- **`pass_one::entries_for`**: the offsets are `window index − flank index`, positive before the
  window record and negative after, matching `window_record_of` in pass two. Flank records carry no
  fragments. (The flank logic itself is another reviewer's.)
- **Krylov shape** (1d16001e): the new `depth × block ≥ kept` condition holds for every shape
  `leading_eigenvectors` derives, including `--components` above 8 (`block = wanted`,
  `kept = max(16, block)`, depth 6).
- **Cohort range for contamination:**
  - One sample: refused as `NoPanel` before markers are chosen. A `--sequencing-batches` file for
    such a run cannot name a second sample, so it is refused.
  - Two to seven samples: `TooFewMarkers`.
  - Thousands of samples: `BatchDosage` is at most half the size of the dosage array already held
    (batches ≤ samples / 2), and its fill is one pass over markers × samples. The second
    likelihood-ratio test adds about 150 score evaluations, but only for libraries that pass the
    first.
  - All-shallow: correct with one batch of everyone. With small batches, see the blocker.
- **Refinement burn-in**: `averages`, `averaged_rounds`, `paths` and `PHASED_PATHS` all use
  `rounds − burn_in`, so the link test's paths stay at 36. Round 1 still fits the walk parameters
  once. The compile-time asserts cover `1 ≤ BURN_IN_ROUNDS < PHASING_ROUNDS` and the path bound.
- **`--sequencing-batches` wiring**: the file is read before any psp is opened. Names are resolved
  by name against the cohort (`of_each_sample`). Unlisted samples are put in one extra batch for
  calling and carry no fraction. `--skip-contamination` is refused, naming the replacement. The
  tests in `cli/estimate_parameters/tests.rs` cover each of these.

## Out of scope

None found that rises to a blocker.
