# Code review: reads, regions and the command line, ab1ccee6..fa13b81c (2026-12-05)

**Area.** `reads_regions_cli`, one of five areas in the 2026-12-05 review round
(`tmp/review_2026-12-05/BRIEF.md`). It covers read preparation (the repeat-shift check), the pileup
walker's read order, how STR ground is widened over its flank window and what that does to the
requested regions, the census's second walk over those flanks, the alignment-index refusal, the
command-line changes, the CRAM prefetcher's stop flag, the invariance tests, and the AD/selection
handling of spellings with unknown bases. Line numbers are at fa13b81c (`src/` is the same at main
874dfdba).

**Overall.** The area is in good shape. Nothing found produces wrong genotypes. I found one portability
defect that the project's own lint gate exists to refuse, one silent loss of requested ground at BED
edges beside repeats, and one test that cannot fail for the defect it says it guards. The rest are
small.

## Findings, ranked

| # | Severity | Where | One line |
|---|---|---|---|
| 1 | Major | `src/read/shift_check.rs:246` | std `powf`/`log10` in the quality cap, which `clippy.toml` refuses |
| 2 | Major | `src/run/segments.rs:250-258` | requested bases in an STR's flank window are dropped from the analysed ground and called by no one |
| 3 | Minor | `src/cli/mode_equivalence/tests/invariance.rs:371` | the read-order test passes with the bug in place too |
| 4 | Minor | `src/read/shift_check.rs:216-241` | a true SNP on a read's first or last base is capped to Q20 in about 1 read in 9, in unique sequence (measured) |
| 5 | Minor | `src/run/gatherer.rs:529` | the census's flank walk opens every file a second time; cost measured on BAM only |
| 6 | Nit | `src/bam/errors.rs:18` | the refusal tells you to run `samtools index`, which builds a `.bai` and fails on contigs over 512 Mbp |
| 7 | Nit | `src/bam/index_preflight.rs:221-230`, `:242` | doc comments of deleted tests now attach to `modified_at`; a test still named `preflight_…` |
| 8 | Nit | `src/region_typing/mod.rs:885` | `ssr_bundle_bp` now counts the flank window too; segments count their tract only |

Confirmed with a test: finding 4 (a probe in `/Users/jose/devel/pop_var_caller-review-reads_regions_cli`,
`read::shift_check::review_probe`, output quoted below). Finding 2's behaviour is pinned by the
commit's own test (`run::segments::tests::the_analysed_ground_grows_over_str_regions_that_cross_its_edges`,
the `span(0, 60, 95)` → `span(0, 60, 85)` case); what is open is whether it is wanted. Finding 1 is
confirmed by `cargo clippy --lib` in the same worktree.

## Major

- `src/read/shift_check.rs:246` — **[Major]** The quality cap is computed with std's `powf` and `log10`
- **Confidence:** High
- **Problem:** `let cap_phred = 10.0 * (1.0 + 10f64.powf(-x)).log10();` calls the operating system's
  maths library. `clippy.toml` lists both `f64::powf` and `f64::log10` as disallowed methods.
  Confirmed: `cargo clippy --lib` at fa13b81c reports "use of a disallowed method `f64::log10`" and
  "… `f64::powf`" at `src/read/shift_check.rs:246` — but as **warnings**, so the build and any gate
  that does not deny clippy warnings let it through.
- **Why it matters:** the cap is rounded to an integer, so macOS and Linux disagree only where
  `cap_phred` lies within a unit in the last place of a half (x.5) — rare, but the project rule is
  that no std transcendental reaches output, and the cross-platform checksums for this commit were
  re-recorded on macOS only (commit message of 642389dd). The same base would get quality 20 on one
  machine and 21 on another.
- **Suggested fix:**
  ```rust
  let cap_phred = 10.0 * crate::float::log10(1.0 + crate::float::powf(10.0, -x));
  ```
  then re-record the checksums the commit moved. Consider making `clippy::disallowed_methods` deny
  (`#![deny(clippy::disallowed_methods)]` in `src/lib.rs`, or `-D` in the gate), since a warning
  among others is what let this through.

- `src/run/segments.rs:250-258` — **[Major]** A requested region that reaches only an STR's flank
  window gives those bases up, and no run calls them
- **Confidence:** High (behaviour); the intent is the open question.
- **Problem:** `grown_over_str_ground` grows a region over a whole STR region when it overlaps the
  repeat, but when it overlaps only the flank window (up to `STR_WINDOW_FLANK_BP` = 6 bases each side)
  it cuts those bases off (`region.start = after` at :252, `region.end = ground.start - 1` at :258).
  The STR itself is not called either, because its repeat lies outside the request. Concrete case:
  BED `chr1:1000-2000`, a repeat at 2003-2030, window 1997-2002. A SNP at 1999 sits inside the
  request; before fix A the generic path called it; now the analysed ground ends at 1996, and the
  STR locus whose flank record would carry it starts outside the ground. The doc comment says the
  region "gives up the part it covered", but not that the user's requested bases go uncalled.
- **Why it matters:** silent loss of requested positions, at exactly the edges a repeat-centred
  panel (GIAB's TR regions) has: 1 to 6 bases per affected edge, at any depth and cohort size.
- **Suggested fix (owner's call):** either (a) grow over the STR region whenever the request
  overlaps the *STR region* (window included), accepting that two runs whose regions meet within
  six bases of a repeat both call it — the same trade the commit already accepts for runs that split
  a repeat; or (b) keep the rule and say it: count the bases given up and print them in the run log,
  and add the case to `doc/user/` beside `--regions`.

## Minor

- `src/cli/mode_equivalence/tests/invariance.rs:371` — **[Minor]** The read-order test cannot fail for
  the defect it names
- **Confidence:** High
- **Problem:** the doc says it holds the calls equal "at fifty [reads a position], where the phase cap
  of 32 … binds". The report it cites
  (`doc/devel/reports/reviews/invariance_checks_2026-11-30.md`, Pair 4) says the fixture "passes at
  both depths, without the fix too": every read agrees with its haplotype, so whichever 32 reads the
  cap keeps give the same phase. Only the walker unit test
  (`reads_that_start_together_get_the_same_chain_ids_in_either_order`) catches the bug. The CLI test
  also never checks that the two files differ in order or that any record is phased (`records >= 2`
  is its only precondition, :382).
- **Why it matters:** a reader takes the CLI test as end-to-end cover for read-order invariance of
  phase; it is not.
- **Suggested fix:** give one sample a read whose allele disagrees with its haplotype at one start
  (a sequencing error at a phased site), so the cap's choice changes the phase, and show the test
  fails at 70a20d5e^; or rewrite the doc to say the test guards calls only and points to the walker
  test for phase. Either way assert that the deep fixture writes at least one `|` genotype.

- `src/read/shift_check.rs:216-241` — **[Minor]** True SNPs on a read's last bases are capped in unique
  sequence
- **Confidence:** High (measured)
- **Problem:** a prefix or suffix of one base can be "shifted" on its own. Any of the 120 shifts that
  lands on the same letter, and whose neighbourhood passes the cheap pre-test, explains the mismatch
  with a gain of about 40 Phred, and the cap at prior 60 is 20. Probe (150-base reads, random
  sequence with no repeat, quality 35, production prior; 4,000 reads per row, SNP at the given
  distance from either end):

  ```
  offset 0: 457 of 4000 true SNPs capped; caps {20: 457}
  offset 1: 134 of 4000 true SNPs capped; caps {20: 134}
  offset 2: 25 of 4000 true SNPs capped; caps {20: 25}
  offset 3: 8 of 4000 true SNPs capped; caps {20: 8}
  offset 5: 1 of 4000 true SNPs capped; caps {20: 1}
  offset 8: 0 of 4000 true SNPs capped; caps {}
  offset 75: 0 of 4000 true SNPs capped; caps {}
  ```

  So about 1 read in 9 whose SNP is on its first or last base, and 1 in 30 on the second. Across a
  site's reads that is roughly 2 in 1,000 of its alt reads at 150-base reads — small, but it is not
  the misalignment the check models, and in low-complexity sequence it will be more.
- **Why it matters:** at three reads a site, one alt read losing 15 Phred matters more than at 30×.
- **Suggested fix:** require the shifted part to hold at least a few aligned bases (for example
  `to - from >= LOCAL_REACH`) or at least one matching base beyond the explained mismatch, and rerun
  the HG002 TR measurement; or leave it, documented as a known cost.

- `src/run/gatherer.rs:529` — **[Minor]** The census flank walk doubles opened files, and its cost was
  measured on BAM only
- **Confidence:** Medium
- **Problem:** with a census, every sample's files are opened twice (a second `SampleReads::open`),
  and the second walk reads every alignment overlapping any STR flank — nearly every container. The
  report (`fit_pass_count_regression_2026-12-03.md` §7.4) measured +5% time on the simulated cohort
  and +18% on HG002 TR regions, both BAM. For CRAM the second reader starts its own prefetch thread
  and decodes containers through its own cache, so the extra decode may be close to a second full
  pass. Needs verification.
- **Suggested fix:** time `generate-psps` on one tomato CRAM with and without a census before this is
  the default for CRAM cohorts; if the cost is large, share the decoded-container cache between the
  two readers of one file.

## Nits

- `src/bam/errors.rs:18`: `samtools index` writes a `.bai`, which refuses contigs longer than 512 Mbp
  — the case `BAM_INDEX_READ_PREFERENCE` names for plant references. Suggest
  ``build one with `samtools index -c {path}` `` for BAM (CSI works on every contig); CRAM is fine.
- `src/bam/index_preflight.rs:221-230`: two doc comments of deleted tests ("Building an index refuses
  a record…", "A build that fails while writing…") now run into `modified_at`'s doc; delete them.
  `preflight_prefers_csi_over_bai_when_both_present` (:242) keeps the removed function's name.
- `src/region_typing/mod.rs:885`: `ssr_bundle_bp` now includes up to 12 window bases per bundle (the
  test was changed to `widened_len`), while `charge_region` charges a segment's tract only. If the
  counter is meant as repeat ground, charge the members' hull.
- `src/locus_generation/mod.rs:1640-1642`: the read-ahead `lookahead` is now unused, as its own doc
  says; removing it is a small simplification.

## Checked and found sound

- **Fix 2 in `src/run/records.rs`** (45aab8a4, 90b16d1a, 4a35db75): the net change makes a
  substitution spelling against a deletion always re-read; the code (:334-346) does that, and the
  doc at :243 matches. AD counting for dropped spellings with unknown bases
  (`the_one_written_allele_it_agrees_with`, :624) subtracts exactly the reads it adds back from the
  leftover, which selection computes from the merge's own rows (`admit_promoted_sequences_on`), so
  nothing is counted twice.
- **`deciding_partial_reads.rs`** (cda14209): moved rows are merged field by field, and every field of
  `AlleleSupport` is summed; appended sequences extend `allele_flank_deletions` to the table's length;
  segments pass `(0, 0)` window flanks, and segments never carry masked bases, so the
  reference-filled fallback does not arise there.
- **Walker read order** (70a20d5e): the key covers every field a read is told apart by; a batch out of
  coordinate order is left for `admit_read` to refuse; the sort runs only for batches of two or more.
- **`widen_str_ground`**: the features passed are the whole contig's on both routes (resident
  typing and the catalog's `repeat_features_of_contig`, whose `wanted` changes only the tally), so a
  repeat is widened the same way whatever regions were requested.
- **CRAM prefetcher** (5bdce6f4): the stop is now set under the lock the thread checks it under; the
  cache's claims are released by a drop guard, so a panicking reader cannot strand the prefetch
  thread either.
- **CLI**: direct mode's run reads `args.parameters.is_none()`, not `args.defaults`, so a
  programmatically built `CallFromAlignmentsArgs` with both unset still calls with the built-in
  numbers; `call-from-psps` refuses before reading anything. `--refine-genotypes` as a bool maps to
  `On`/`Off` directly.
- **CIGAR `=`/`X` (7419897c) and rule 1 (003c2fc9)**: both changed `src/locus_generation/tract_edge.rs`,
  which 536381df deleted later in the same range; nothing to review. The shift check treats `=`/`X`
  as `M`.
- **Observation cache test** (93e3fd10): it fails if the pass-over closes windows unconditionally, as
  the commit says. Window coverage 3094ce2d is before ab1ccee6, outside this range.

## Files in the range that neither this area nor the STR/flank or fits reviewers name

Listed for the coordinator; I read only the diffs marked *, and found nothing in them:

- `src/calling/genotype_prior/seed_ssr.rs`, `src/calling/likelihood/ssr_emission.rs`,
  `src/calling/scratch.rs`, `src/calling/inference/summarise_condition.rs`* (+ `tests/frequency_loop.rs`)
- `src/locus_generation/ssr/bundle.rs`, `src/locus_generation/ssr/classify.rs`
- `src/misread_context.rs`* (unknown base scores nothing)
- `src/parameter_estimation/joint/census.rs`, `census/writer.rs`, `fit.rs`, `fit/expectation.rs`,
  `fit/information.rs`, `linear_algebra.rs`, `loci.rs`
- `src/psp/header.rs`* (format 1.2), `src/psp/walk.rs`*
- `src/run/census_cohort.rs`, `src/run/census_fit.rs`*, `src/run/explain.rs`, `src/run/mod.rs`,
  `src/run/tract_junction_ownership.rs`, `src/run/tract_edge_length_changes.rs` (deleted)
- `src/run/paralog_filter/finish.rs`, `pass_two.rs`, `pass_three.rs`, `spill.rs` (and their tests)
- `src/vcf/assemble.rs`, `encode.rs`, `header.rs`, `mod.rs`, `read_phase_stage.rs`, `writer.rs`
- `src/cli/cross_platform_digests.rs`, `src/cli/inspect_psp.rs`, `src/cli/estimate_contamination.rs`*
  (now refuses an unindexed input where it used to build the index silently)

## Cross-category observations

- `src/locus_generation/mod.rs:832-839`: `UNKNOWN_BASE` is `N`, so a sequencer's `N` at a *generic*
  locus now counts as a reference read in the keep threshold, where it used to count as
  non-reference. Probably right, but the change reaches the generic path, not only the STR window.
