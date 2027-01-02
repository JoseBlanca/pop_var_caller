# Code review: windowed inbreeding (local autozygosity), 2026-12-20

*First correctness review of the windowed inbreeding step since it became the default in
`call-from-psps` (2026-12-13). The step makes a first pass over the cohort's psps that writes each
sample's genotype likelihoods at the two-allele SNP sites to a file (the **emission file**); fits,
per sample, a hidden Markov model whose hidden state at each site is **autozygous** (both copies
from one ancestor, coefficient 0.99), **non-autozygous** (two independent copies, coefficient 0) or
a short **heterozygous cluster** inside autozygous genome; cuts each sample's per-site coefficient
into constant pieces (the **segments**); writes them beside the parameters file; and calls with
them. Code: `src/calling/local_inbreeding/` (`mod.rs`, `model.rs`, `segments.rs`,
`emission_file.rs`, `first_pass.rs`), `src/cli/call_from_psps/autozygosity.rs`,
`run_call_from_psps` and `run_one_pass` in `src/cli/call_from_psps.rs`, the walk in
`src/run/callers/two_allele_sites.rs`, and the two places calling reads the coefficient
(`src/calling/inference/summarise_condition.rs:1542–1548` and `:2548–2556`). Spec:
`doc/devel/ng/spec/local_autozygosity.md`. Line numbers are at HEAD of `review-principled`
(0540efe3). Nothing was built or run: every finding is reasoned from the code, and each test below
is written to be run, not yet run.*

## Summary

**The model's arithmetic is sound: the forward-backward pass is scaled at every site, no emission
can reach zero, the leave-one-out probability is the one the spec defines, and a sample with no
sites, a contig with one site and the ends of a contig all come out as the spec says. Two defects
matter in practice.** First, the user guide's recipe for a large cohort runs one `call-from-psps`
per chromosome at the same time, all with one `--parameters` file; with the step on by default,
every one of those jobs writes the same emission file, the same segments file and the same
parameters file, and a job can call its chromosome with another job's segments without any check
noticing. Second, the fit's memory is about 110 bytes a site for every sample being fitted at
once, one per thread, and nothing bounds it: on a whole tomato genome at tomato2's site density
(about 7 million sites a sample) and 48 threads that is about 40 GB, against the 2 GB the batch
size is chosen for.

The model has one error of its own: across a gap longer than both segment lengths the chain does
not forget its state, as the spec says it does, but swaps it, so a site isolated between two long
gaps inside autozygous genome comes out non-autozygous with near certainty.

| severity | finding | where | shown by |
|---|---|---|---|
| Major | Concurrent per-chromosome jobs (the documented recipe) share the emission, segments and parameters files; the fingerprint cannot tell one job's segments from another's | `call_from_psps.rs:466–469`, `:479`, `:496–506`; `autozygosity.rs:171–178`, `:235–264`, `:424–430`, `:455–469` | reasoned; `doc/user/recipes.md:123–131` |
| Major | The fit's working set, about 110 bytes a site per sample in flight, is not bounded by the 2 GB batch budget | `autozygosity.rs:302–303`, `:327–417`; `model.rs:668–708`, `:1170–1199` | arithmetic below |
| Minor | Across a gap longer than both segment lengths the chain swaps state instead of forgetting it | `model.rs:305–307`, `:326–340` | test A |
| Minor | Switches a megabase: counted across gaps up to 100 kb, divided by a span that counts at most 10 kb a gap | `model.rs:753–771`, `:801–809`, `:841` | test B |
| Minor | The segments file's genome-wide mixture is not range-checked (NaN panics calling), the last block's count is not checked, an unknown outcome is read as `segments` | `segments.rs:339–354`, `:386–388`; `mod.rs:46–50` | test C |
| Minor | The fingerprint leaves out the run options that change the first pass's sites and likelihoods | `autozygosity.rs:235–264` | reasoned |
| Minor | Below five samples no outcome but `not_inbred` is possible, yet the first pass and six-start fit run | `call_from_psps.rs:466–469`; `model.rs:921–926` | report's measurement |
| Minor | Spec and code disagree in four places | spec §2 amendment, §3.5, §4.3, §4.4; `autozygosity.rs:1–9` | — |
| Nit | The emission file sits beside the parameters file, not in `--tmp-dir`, and is left there when the fit fails | `call_from_psps.rs:479`, `:507–510` | — |
| Nit | `read_samples` panics on a repeated sample index; one to three trailing bytes read as a clean end | `emission_file.rs:292–297`, `:326–331` | test D |
| Nit | A fit that stops at 60 iterations without converging is used without a word | `model.rs:959–983`; `AutozygosityRow` | — |
| Nit | The false-heterozygote rate is found by 40 bisection passes over three entries a site, every iteration | `model.rs:592–603`, `:1007–1010` | reasoned |

## Findings

### Major

- `src/cli/call_from_psps.rs:466–469`, `:479`, `:496–506`;
  `src/cli/call_from_psps/autozygosity.rs:171–178`, `:235–264`, `:424–430`, `:455–469` —
  **[Major] Jobs split by chromosome and run at the same time write over each other's files, and a
  job can call with another job's segments**
- **Confidence:** High that the files collide and that the fingerprint accepts the other job's
  segments; what a given collision does to the calls depends on timing and was not reproduced.
- **Problem:** `doc/user/recipes.md:123–131` ("A large cohort on a cluster") tells the user to run
  one `call-from-psps --regions beds/chrNN.bed` per chromosome, every job with the same
  `--parameters cohort.parameters.toml`. With `PVC_AUTOZYGOSITY` unset, each job becomes
  `EstimateAndCall` (`call_from_psps.rs:466–469`), and each one:
  1. creates `cohort.parameters.toml.autozygosity_emissions.bin` (`autozygosity.rs:171–178`,
     `File::create` truncates it, `emission_file.rs:124`), writes its chromosome's sites into it,
     reads it back batch by batch, opening it by name each time (`emission_file.rs:262`), and
     deletes it (`call_from_psps.rs:509`);
  2. writes the first pass's `[misplacement]` rows into the parameters file (`:496`), then rewrites
     it again with its own `[autozygosity]` rows (`autozygosity.rs:429–430`);
  3. writes `cohort.parameters.toml.autozygosity_segments.tsv` through the temporary name
     `…segments.tsv.partial` (`autozygosity.rs:455–469`), the same temporary name in every job;
  4. reads the segments file back by name for its calling pass (`autozygosity.rs:532–537`).

  Two jobs overlapping in step 1 write into one file at their own offsets, or read the other's
  chunks, or find the file deleted under them. In steps 2 and 3 the later rename wins, and a job
  can read a parameters file another job is half-way through writing. In step 4, **the check that
  should catch a foreign segments file passes**: the parameters digest leaves out `[autozygosity]`
  and the first pass's `[misplacement]` rows (`autozygosity.rs:203–212`), and the psp digest is of
  the psps (`:240–263`), which all jobs share. Nothing in the fingerprint records the regions.
- **Concrete input:** jobs `chr01` and `chr02` start together. `chr02` finishes its fit first and
  writes segments holding only `SL4.0ch02` contigs. `chr01` finishes its first pass, its fit
  overwrites the segments file, and its calling pass reads it, unless `chr02`'s rename lands in
  between — then `chr01`'s calling pass reads `chr02`'s file, which matches its fingerprint. Every
  `chr01` locus of a `segments` sample then falls on a contig with no segment and takes that
  sample's genome-wide mixture from chromosome 2 (`segments.rs:163–166`), and every sample's
  outcome is the one judged on chromosome 2. Nothing is logged.
- **Also, when the jobs run one after another:** each job refits every sample on its own
  chromosome only, so a sample can be `segments` on one chromosome and `not_inbred` on the next; the
  parameters file ends with the last job's `[autozygosity]` rows only; and its md5, which each VCF
  header records, differs from job to job.
- **Fix:** three parts. (a) Put the emission file in the run's own scratch directory (as the
  duplication filter's spill is), and give the segments file and every `.partial` a name unique
  to the run, or write the segments next to `--output` rather than next to `--parameters`.
  (b) Add the called regions to the fingerprint, and refuse a segments file whose regions do not
  cover the run's. (c) Decide what a split run should do: the simplest correct recipe is one
  `PVC_AUTOZYGOSITY=estimate` over the whole genome, then `PVC_AUTOZYGOSITY=use` in each
  chromosome job — the same "one fit per genome, call per chromosome" the recipe already follows
  for `estimate-parameters`. Until then the recipe should say `PVC_AUTOZYGOSITY=off` or show those
  two steps. **Cost:** (a) and (b) about a day; (c) is a decision and a doc change. **Risk:**
  (a) changes where files appear; none of it changes calls in a single whole-genome run.

- `src/cli/call_from_psps/autozygosity.rs:302–303`, `:327–417`;
  `src/calling/local_inbreeding/model.rs:668–708`, `:1170–1199` — **[Major] The fit's memory grows
  with threads × sites and is not bounded by the 2 GB batch budget**
- **Confidence:** High for the per-site sizes, read off the types; the totals are arithmetic, not
  measured.
- **Problem:** the batch size is `FIT_BATCH_BYTES / (sites × 3)` (`autozygosity.rs:303`): it bounds
  only the likelihood bytes read from the file, 3 bytes a site a sample. Each sample in the batch
  is then fitted on the rayon pool (`:327–329`), one per thread at a time, and each expands its
  bytes into, per site:
  - `ChromosomeSites`: position 8 + frequency 8 + three likelihoods 24 = 40 bytes (`:331–362`);
  - in `fit_sample`, `SiteTerms` 16 bytes and the leave-one-out probability 8 (`model.rs:668–689`,
    `:741–751`), plus the forward-backward scratch, 104 bytes a site of the longest chromosome
    (`model.rs:345–356`);
  - in `fit_not_inbred`, which runs while the chromosomes and the leave-one-out probabilities are
    still held, every site again as `(SiteTerms, [f64; 3])`, 40 bytes, and `rate_sites`, 24 bytes,
    rebuilt each iteration (`model.rs:1170–1199`). This one is not thinned: it reads every site.

  The peak is in `fit_not_inbred`: 40 + 8 + 40 + 24 ≈ 110 bytes a site.
- **Concrete input:** a whole tomato genome at tomato2's density (8 sites a kilobase over about
  900 Mb, about 7 million sites a sample), on 48 threads: 7 × 10⁶ × 110 bytes = 0.8 GB per sample
  being fitted, 48 at once = about 37 GB, plus the 2 GB batch. A cohort of thousands has more
  candidate sites than tomato2's 59 samples; at 20 million sites the same arithmetic gives about
  105 GB.
- **Fix:** bound how many samples are fitted at once by the working set — fit
  `FIT_BATCH_BYTES / (sites × 113)` samples at a time (3 bytes read + 110 expanded), or run the
  batch's `par_iter` in chunks of that size — and thin `fit_not_inbred` the way `fit_sample` is
  thinned (only its log-likelihood over every site is needed, which one pass gives). **Cost:**
  an hour. **Risk:** none to output; fewer samples run at once on small machines.

### Minor

- `src/calling/local_inbreeding/model.rs:305–307`, `:326–340` — **[Minor] Across a long gap the
  chain swaps state instead of forgetting it**
- **Confidence:** High for the transition matrix (test A, first test); the effect on real data was
  not measured.
- **Problem:** the chance of leaving a state across a gap of `d` bases is `1 − exp(−d/ℓ)`
  (`ends_across`), and a state can be left at most once per gap. As `d` grows past both segment
  lengths, leaving becomes certain from *either* state, so the chain swaps: autozygous becomes
  non-autozygous and back. The spec (§3.5, "a window with no sites") and the comment at
  `model.rs:936–939` both say the probability moves "towards the long-run share" — a chain with
  those segment lengths, as a continuous-time process, would give
  `P(stay) = π + (1 − π)·exp(−d·(1/ℓ_az + 1/ℓ_naz))`, which tends to the long-run share `π`.
- **Concrete input:** both lengths 300 kb (a hybrid), a gap of 5 Mb: P(autozygous → autozygous) is
  6 in 100 million, where it should be 0.5. Fifty confidently homozygous sites, a 3 Mb gap, one
  site, a 3 Mb gap, fifty more homozygous sites: the lone site's leave-one-out probability of
  autozygous genome is about 2 in a billion (the flips on its two sides agree), so it is called at
  coefficient 0 between two stretches called at 0.99. Gaps of megabases arise between the regions of
  a region-restricted run (tomato1: 80 regions of 100 kb) and in a cohort's SNP deserts. Only gaps
  longer than the *shorter* segment length matter: with ℓ_az = 1 Gb (a fully inbred line) the
  autozygous state is never left, and the effect vanishes.
- **Fix:** use the continuous-time two-state transition above, with the cluster state as now (it
  is short, so a gap that long always ends it). The M-step for the lengths then loses its
  one-dimensional closed form; a cheaper fix is to restart the chain at the long-run share across
  any gap longer than `LONGEST_COUNTED_GAP_BP` (100 kb), which is already treated as "the chain
  forgets" for the switch count. **Cost:** the cheap fix an hour; the exact one a day.
  **Risk:** changes segments wherever gaps exceed the shorter length; needs the accuracy run.
- **Test:** A, `tmp/review/tests_autozyg/long_gap_forgets_the_state.rs`, for `model.rs`'s tests;
  both tests fail today.

- `src/calling/local_inbreeding/model.rs:753–771`, `:801–809`, `:841` — **[Minor] The switch
  count and the span it is divided by measure different stretches**
- **Confidence:** High.
- **Problem:** `expected_switches_per_mb` counts the expected moves between autozygous and
  non-autozygous genome across every gap of at most 100 kb (`:753–771`), and divides by
  `weight_total`, in which each site stands for half of each neighbouring gap *capped at 10 kb*
  (`:801–809`, `:841`). Where sites are more than 20 kb apart, the numerator counts the whole gap
  and the denominator a fraction of it.
- **Concrete input:** an inbred line with one heterozygous block, 1,000 sites 50 kb apart over
  50 Mb: one switch is 0.02 a megabase; the code divides it by 10 Mb and reports 0.1. A sample with
  one switch a megabase at that spacing reads 5, the trust bar (`MOST_SWITCHES_PER_MB`), and is
  judged `untrustworthy`. The error is in the safe direction — an untrustworthy sample is called at
  its genome-wide coefficient — but it throws away segments where sites are sparse: small cohorts,
  low-diversity crops. `sites_per_mb` is overstated the same way, though only reported.
- **Fix:** accumulate the length of the counted gaps (those ≤ 100 kb) separately and divide by
  that. **Cost:** minutes. **Risk:** changes outcomes on sparse data only; tomato and the
  simulation have about 8 to 20 sites a kilobase, where no gap reaches 20 kb often.
- **Test:** B, `tmp/review/tests_autozyg/switches_per_mb_span.rs`, for `model.rs`'s tests; fails
  today.

- `src/calling/local_inbreeding/segments.rs:339–354`, `:386–388`;
  `src/calling/local_inbreeding/mod.rs:46–50` — **[Minor] The segments reader accepts three
  things it should refuse**
- **Confidence:** High.
- **Problem:** (1) a segment's coefficient is held to `[0, 1)` (`:376–378`) but the sample line's
  genome-wide mixture is not (`:345–347`); `"NaN".parse::<f64>()` succeeds, and the first locus on a
  contig with no segment for that sample panics in `InbreedingF::try_new(..).expect(..)`
  (`mod.rs:50`), mid-calling. (2) A block's segment count is checked when the next sample line
  arrives (`:331–336`) but not for the last block (`:386–388`). (3) The outcome word is not
  checked: `not-inbred` is not `not_inbred`, so the sample is treated as having segments, has
  none, and is called at its mixture everywhere. The writer is atomic, so these arise only from an
  edited or damaged file; design principle 3 asks that they be refused, and the spec (§4.3) lists
  "a coefficient outside `[0, 1)`" among the refusals.
- **Fix:** check the mixture's range, the last block's count, and the outcome against the four
  words. **Cost:** minutes. **Risk:** none.
- **Test:** C, `tmp/review/tests_autozyg/segments_file_refusals.rs`, for `segments.rs`'s tests;
  all three fail today.

- `src/cli/call_from_psps/autozygosity.rs:235–264` — **[Minor] The fingerprint leaves out the
  options that change what the first pass reads**
- **Confidence:** Medium: each option below is applied to the caller before the walk
  (`call_from_psps.rs:859–879`), but which of them change a site's likelihoods was not traced.
- **Problem:** the fingerprint is the parameters file and the psps. `--max-depth`, the reads-per-
  position cap, `--max-generic-alleles` (candidate selection decides which loci are two-allele
  SNPs), and the low-base-quality weight all shape the sites and likelihoods the segments were
  fitted from. Under `PVC_AUTOZYGOSITY=use`, segments estimated under one setting are accepted by a
  run under another. Under the default (`estimate-and-call`) the two passes share one command line,
  so it cannot happen.
- **Fix:** add those settings (and the regions, see the first Major) to the fingerprint.
  **Cost:** an hour. **Risk:** none.

- `src/cli/call_from_psps.rs:466–469`; `src/calling/local_inbreeding/model.rs:921–926` —
  **[Minor] Below five samples the step cannot change a call but still costs a pass**
- **Confidence:** High.
- **Problem:** with fewer than five samples the model reads the sample's own genotype frequencies,
  and `judge_sample` then answers `not_inbred` whatever the fit says (spec §3.6) — every sample is
  called at its genome-wide coefficient, as with the step off. The default still runs the first
  pass and the six-start fit. Measured in `windowed_inbreeding_2026-12-06.md` §8.1: HG002
  chromosome 20, one sample, 14 s calling alone against 29 s with the step. Under the read-stray
  model the first pass also fits the shallow samples' misplacement tables, so there the walk is
  needed; elsewhere it is wasted.
- **Fix:** where the run has fewer than five samples and does not score under the read-stray
  model, skip the step and write every sample `not_inbred` (the spec says the segments "are still
  fitted and recorded"; that is the owner's call). **Cost:** an hour. **Risk:** none to calls.

- **[Minor] The spec and the code disagree in four places**
  - Spec §2, amendment of 2026-12-13: "Its own likelihoods use every table absent". The code scores
    the deep samples with the tables `estimate-parameters` fitted
    (`call_from_psps.rs:777–815`, `Pass::First` takes `fitted_by_estimate_parameters()`), as
    commit be986714 says. The same paragraph says the pass "runs … also with
    `PVC_AUTOZYGOSITY=off`"; the code returns before any first pass when it is `off`
    (`call_from_psps.rs:465`), so the shallow samples' tables are not fitted.
  - Spec §3.5 and `model.rs:936–939`: a long gap carries the probability "towards the long-run
    share" — it does not (finding above).
  - Spec §4.3: the parameters digest is the file "without its `[autozygosity]` section"; the code
    also drops the first pass's `[misplacement]` rows and pins the format version
    (`autozygosity.rs:203–212`). Spec §4.4 still lists "one coefficient" among the fitted
    parameters, removed on 2026-12-07.
  - `autozygosity.rs:1–9`, the module comment: "built, not adopted, and run only when
    `PVC_AUTOZYGOSITY` is set", and "unset | calls as before". It is on by default.
- **Fix:** bring the spec to the code, and decide whether `off` should still run the misplacement
  fit. **Cost:** minutes for the text.

### Nit

- `src/cli/call_from_psps.rs:479`, `:507–510` — the emission file goes beside the parameters file,
  not in `--tmp-dir`, and is removed only after a successful fit: a fit that fails leaves it. The
  2026-12-06 report extrapolates about 100 GB of it for 5,000 samples on a tomato genome. Part of the
  fix for the first Major.
- `src/calling/local_inbreeding/emission_file.rs:326–331` — `read_samples` sorts the requested
  samples and skips `lengths[at_sample..sample]`; a sample asked for twice slices `lengths[2..1]`
  and panics. No caller does this today. `:292–297`: a file ending one to three bytes into a chunk's
  first word reads as a clean end of file, not as a truncated one. Test D,
  `tmp/review/tests_autozyg/emission_duplicate_sample.rs`, for `emission_file.rs`'s tests; fails
  today (panics).
- `src/calling/local_inbreeding/model.rs:959–983` — a start that reaches 60 iterations without its
  gain falling below 0.01 is kept like any other; `AutozygosityFit::iterations` records it, but the
  `[autozygosity]` row does not, so a fit that did not converge cannot be found afterwards.
- `src/calling/local_inbreeding/model.rs:592–603`, `:1007–1010` — the false-heterozygote rate is
  found by 40 bisection steps, each a pass over three entries a site. At the 300,000-site cap that is
  up to 6 starts × 60 iterations × 40 × 900,000 ≈ 13 billion evaluations a sample, more than the
  forward-backward passes themselves. Newton's method on this concave function would need about five.

## Across the range

- **One sample, and up to four.** Every sample comes out `not_inbred` and is called at its
  genome-wide coefficient (which at one sample is 0, `doc/user/recipes.md:74–75`). No confident wrong
  coefficient can come from the step here; it only costs time (Minor above).
- **About 3 reads a site.** The model reads genotype likelihoods, not calls, so a site read once
  pulls the state little, and low depth makes the leave-one-out probabilities less decided rather
  than confidently wrong; a sample whose decided share falls under 0.75 is `untrustworthy` and is
  called at its genome-wide coefficient. The one route to a confident wrong coefficient found here
  does not depend on depth: the swap across long gaps (Minor above).
- **Hundreds of reads.** Likelihood bytes are capped at Phred 255, so no emission reaches zero and no
  site can veto a state; the false-heterozygote rate (at most 0.01) and the cluster state absorb
  sharp heterozygous piles.
- **Thousands of samples.** The fit's memory (Major above), the emission file's disk (Nit), and the
  segments held during calling — read whole with `read_to_string` (`segments.rs:270`) and kept as
  16 bytes a segment; the 2026-12-06 report extrapolates 2.9 GB at 5,000 samples, plus the text,
  which is held at the same time while it is parsed.

## What I checked and found sound

- **Forward-backward numerics** (`model.rs:384–441`). Each site's joint is normalised by its sum and
  the log-likelihood is the sum of the logs of those normalisers; the backward pass divides by the
  next site's normaliser, so both stay of order one along any chromosome. Emissions are bounded
  below: a likelihood byte of 255 is 10^-25.5, and the frequency is held inside `[1/(4N), 1 − 1/(4N)]`
  (`leave_one_out.rs:11–15`), so `scale.max(f64::MIN_POSITIVE)` never binds on real input.
- **The leave-one-out probability** (`model.rs:772–784`) is the predicted probability before the
  site's emission times the backward probability after it, as spec §3.4 defines; the site's own
  reads do not enter (test `a_sites_own_reads_do_not_enter_its_prior`).
- **A sample with no emitted sites.** `fit_sample` returns the first start with log-likelihood 0;
  `fit_not_inbred` returns 0; the evidence is `2·0 − 4·ln 1 = 0`, at or under the bar, so the sample
  is `not_inbred` and called at its genome-wide coefficient. `decided_share` and the per-megabase
  measures divide by guarded denominators (`:840–842`).
- **A contig with one site**: the site's weight is 0, its probability is the long-run share, and it
  makes one segment starting at position 1. **Contig ends**: the first segment starts at 1
  (`segments.rs:114`), the last runs to the contig's end, and a contig without sites takes the
  mixture (`:165`); the lookup is a `partition_point` (`:167–168`).
- **Each chromosome is its own chain** (`autozygosity.rs:337–345`), in the walk's genome order;
  repeated or out-of-order positions are skipped (`:347–352`).
- **The M-step.** `best_length`'s derivative in `ln ℓ` falls monotonically (both terms decrease in
  `ℓ`), so the bisection is right; with no recorded leave it returns the longest length. The rate's
  objective is concave in `r`. `fit_from` keeps the best iteration and stops on any gain under 0.01,
  including a fall.
- **Thinning** keeps all three vectors in step (test `thinning_keeps_every_kth_site_in_step`), fits
  on the thinned sites and computes every site's probability from a full pass.
- **The decision** (`judge_sample`) follows spec §3.6 in order, and counts 4 extra parameters with
  clusters (2 without), as the spec says.
- **The emission file round trip** (`emission_file.rs`): header, per-chunk site table and per-sample
  slices, selective seeking, the sample-count check; the existing test crosses a chunk boundary and
  reads samples out of order. `site_row_of` cannot divide by zero: only sites with
  `copies_scored > 0` reach it (`two_allele_sites.rs:147`, `first_pass.rs:40–42`).
- **The parameters digest** is stable across the format-12 → 13 raise and across the first pass's
  own misplacement rows, and changes with `estimate-parameters`' rows (tests in `autozygosity.rs`).
- **Calling reads the coefficient in both places** (`summarise_condition.rs:1542–1548`,
  `:2548–2556`) through `inbreeding_at`, which replaces the genome-wide value and never combines with
  it; declared, `not_inbred` and `untrustworthy` samples take the genome-wide value (`mod.rs:46–48`,
  tested). Segments are matched to the run's samples by name, so the psps' order does not matter.

## What was done with each finding (2026-12-20, branch `review-principled`)

| finding | decision | commit |
|---|---|---|
| Concurrent per-chromosome jobs | **fixed in part**: a run that estimates holds an advisory lock on `<parameters>.autozygosity.lock` until its calls are written, and a second one is refused, naming the two-step way. The recipe in `doc/user/recipes.md` is the owner's to change; regions in the fingerprint left with the next row | 6943a575 |
| The fit's memory | **reduced, not bounded**: the not-inbred fit no longer copies every site, about 110 → 73 bytes a site per sample in flight. Bounding it means fitting fewer samples at once, which is slower on a large machine: left to the owner | a856e1aa |
| Long gaps swap the state | **not fixed**: a model change (the exact two-state chain loses the lengths' one-dimensional M-step; restarting the chain over 100 kb throws away what shorter gaps keep). Spec §3.5 corrected and the choice recorded in §7 | 8a50d0e8 (text) |
| Switches a megabase | **fixed**: divided by the length of the gaps they were counted across. Test B fails before (0.103 a megabase for one switch over 50 Mb) | e9ef9f59 |
| Segments reader | **fixed**: a mixture outside `[0, 1)`, a short last block and an unknown outcome are refused. Test C | 77fc9d8e |
| Fingerprint and run options | **not fixed**: only matters under `use`; recorded in spec §7 | — |
| Below five samples | **not fixed**: the spec says the segments are still fitted; owner's call, spec §7 | — |
| Spec and code disagree | **fixed**: §2, §3.5, §4.3, §4.4 and the module comment | 8a50d0e8 |
| Emission file outside `--tmp-dir` | not changed | — |
| `read_samples` | **fixed**: a repeated sample is read twice, a file cut inside a chunk's first word is refused. Test D, plus one for the truncation | ad67adad |
| Unconverged fit not recorded; bisection for the rate | not changed | — |

**Measured after the fixes**: the 63-sample tomato cohort (four 25 kb regions, psps from
`tmp/review/out_inv_t63`), `call-from-psps` with the step on by default, the binary at 0540efe3
against the one with every fix above: the same 747 VCF records, the same segments file and the same
parameters file, byte for byte. At about 8 to 20 sites a kilobase no gap between sites there
reaches 10 kb, so the switch-count fix cannot move it; sparse data is where it would.
