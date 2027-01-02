# Code review: base-quality recalibration, 2026-12-21

*First correctness review of base-quality recalibration as a whole since it became the default on
both calling routes. Before a sample is walked, a **first pass** reads its alignments over 100
blocks of 100 kb and counts, for each read group and each stated base quality, how many bases
disagree with the reference at positions where the sample shows no variant of its own. Those
counts become a **recalibration table** per read group: the error each stated quality is charged
in place of the one it states. A base that repeats the base read just before it (it *extends a
run*) is also given the error measured for its **run class** — the length of that run: 1, 2, 3, 4
to 5, or 6 or more. The *walk* (the pass that builds a sample's loci) then charges every base its
table's error; `generate-psps` writes the result into the psp, `call-from-alignments` uses it
directly. Code: `src/base_quality_recalibration/` (`mod.rs`, `position.rs`, `read_differences.rs`,
`first_pass.rs`, `table.rs`), `src/read/quality_errors.rs`, `src/run/recalibration.rs`, the call
sites in `src/run/gatherer.rs:489` and `src/run/callers.rs:477–496`, the read preparer
(`src/read/left_align.rs:262–282`) and the one conversion of a quality into an error
(`minted_ln_read_error`, `src/locus_generation/pileup/open_record.rs:4198–4203`). Spec:
`doc/devel/ng/spec/base_quality_recalibration.md`. Line numbers are at `ddf10291` on
`review-principled`, which holds the same code as `principled`. Two tests were written and run;
their files are in `tmp/review/tests_bqrecal/`, and `src/` was restored afterwards.*

*Earlier reviews settled, and this one does not repeat: the all-soft-clipped read, blocks across
target lists, the eviction margin (`base_quality_recalibration_first_pass_2026-12-09.md`, Review);
mates in one read group, the cap keyed by read-group name, the ¾ cap never raising a lowered
error, pooled monotone errors (commit `d3fbefd9`); the overlapping-mate rule, the parameters
file's `recalibrated` multiplier, `estimate-contamination` running the same pass (commit
`c547042b`); a read group with no read on the blocks getting the fallback shape
(`principled_2026-12-20_evaluation.md`, finding 9).*

## Summary

**The recalibration is sound. The counting follows the spec rule for rule, the arithmetic that
turns counts into a table holds on every input I could construct, and the two calling routes
build the same table for the same sample and regions, whatever the thread count, the file order
or the read-group numbering.** A test over 3,000 random samples — 1 to 6 read groups, 1 to 40
counted qualities each, misread rates from 1 in 100,000 to 1 in 1, mean depth 3 to 40 reads —
produced 7,379 measured tables and 52,535 measured run-class corrections, and every table charged
quality 0 an error of exactly 1, never charged a higher quality more than a lower one, never went
above ¾ (unless the stated error was higher), and gave every run-class base a quality from 1 to
255 (test B, passes).

There is no Major finding. **One Minor one changes calls:** the run-class correction is applied by
rewriting a read's base qualities in place before the walk, so three rules elsewhere that compare
a base quality with a fixed threshold of 20 (at seven places in the code), a threshold chosen on
stated qualities, now see the rewritten value. With the correction measured on HG002 for a base extending a run of 4 or 5 (4.7 times the
read group's error at stated qualities 20 to 24, spec §3.5), every such base is given quality 13
to 17 (test A, fails today). It then counts as a low-quality base for the low-base-quality test,
which lowers a variant's QUAL when its reads hold more such bases than the reference reads do; and
the misplacement comparison stops looking at it. Where a variant's base extends a run and the
reference base does not, the variant's reads alone are rewritten, so the variant is charged
twice for one cause: once by the larger error, once by the low-base-quality penalty. The regional
re-call that justified the run class (`81cb6f59`) ran with both in place, so its numbers include
this; what is missing is a decision on which quality the thresholds should read.

| severity | finding | where | shown by |
|---|---|---|---|
| Minor | The run-class correction rewrites read qualities in place, so the rules that compare a quality with 20 read the rewritten value | `read/quality_errors.rs:160–169`; `read/left_align.rs:270–280`; `locus_generation/mod.rs:494–496`; `pileup/open_record.rs:1351`, `:2800`; `pileup/fast_column.rs:376`; `pileup/clipped_snp_evidence.rs:393`; `read/misplacement.rs:690`, `:777`; `read/indel_read_end.rs:413` | test A (fails) |
| Nit | The repeat-shift check's cap, a probability the caller computes, is then charged through the sequencer's table and the run-class rewrite | `read/left_align.rs:257`, `:262–280`; `read/shift_check.rs:271–277` | reasoned |
| Nit | On the direct route each sample's lookup vectors are as long as the run's read-group count: about 8·N² bytes for N one-read-group samples | `read/quality_errors.rs:235–250`, `:254–266`; `base_quality_recalibration/position.rs:193–207`; `run/callers.rs:477–496` | arithmetic |
| Nit | The psp header and a `call-from-psps` run report do not carry the run-class corrections; the module text misstates the read-end rule | `run/recalibration.rs:153–156`; `base_quality_recalibration/mod.rs:19–21` | — |

## Findings

### Minor

- `src/read/quality_errors.rs:160–169`, `src/read/left_align.rs:270–280` — **[Minor] The run-class
  correction rewrites read qualities in place, so the rules that compare a quality with 20 read
  the rewritten value**
- **Confidence:** High for the mechanism (test A). The effect on calls was not measured apart from
  the run class's own effect.
- **Problem:** spec §3.5 applies the run-class correction by giving each base that extends a run
  "the highest quality whose error, in its read group's table, is at least that product, so every
  place that converts a quality charges it". The read preparer does this by overwriting the read's
  qualities (`apply_run_extension`, called at `left_align.rs:276` before anything else reads
  them). Converting a quality into an error is not the only thing the walk does with a quality.
  Three rules compare it with a fixed threshold of 20, set and measured on stated qualities:
  1. **The low-base-quality test.** `is_low_base_quality` (`locus_generation/mod.rs:494–496`, below
     20, `LOW_BASE_QUALITY_BELOW`, `:464`) marks a read low quality at a locus
     (`open_record.rs:1351`, `:2800`; `fast_column.rs:376`; `clipped_snp_evidence.rs:393`). Calling
     lowers a variant's QUAL when its reads hold more such bases than the reference reads at the
     same site (`low_base_quality_penalty`, `calling/quality/artifact_correction.rs:811`). The
     threshold and its weight of 1 were chosen on HG002's stated qualities
     (`doc/devel/ng/spec/low_base_quality.md` §1, §8).
  2. **The misplacement comparison** (`read/misplacement.rs:690`, `:777`): a base is compared with
     the reference only at quality 20 or more (`MIN_COUNTED_QUALITY`, `:109`).
  3. **The indel read-end rule** (`read/indel_read_end.rs:413`), with the same threshold.

  A base extending a run of 4 or 5 on HG002 at stated quality 20 to 24 errs 4.7 times as often as
  its read group's bases at the same quality (spec §3.5). Multiplying an error by 4.7 is 6.7 Phred
  units, so these bases are given 13 to 17: all cross 20. On the 1000 Genomes NovaSeq reads, whose
  qualities are binned to 2, 12, 23 and 37, the same class's correction is 3.9 (spec §3.5), which
  takes every quality-23 base of the class to 17. The run class was introduced to catch false SNPs
  beside runs, and those are the bases rewritten; the low-base-quality test was introduced for the
  same false SNPs (`low_base_quality.md` §1: "false SNPs beside G/C runs"). A variant whose base
  extends a run, at a site whose reference base does not, has its own reads rewritten and the
  reference reads not, so it is penalised twice for one cause — a larger error in the likelihood,
  then a QUAL penalty — and so is a true variant of that shape. The context-errors report lists
  the low-base-quality test as "what pvc already has" (`context_errors_2026-12-11.md` §4.1) but
  does not say that the run class feeds it.
- **Concrete input:** a shallow sample (identity table) whose run-of-4-or-5 class has a correction
  of 4.7. The forward read `AAAAACGT` at quality 22 everywhere comes out of the preparer as
  `[22, 22, 22, 22, 15, 22, 22, 22]`: the fifth `A` extends a run of 4. Over stated qualities 20 to
  24 the given qualities are 13, 14, 15, 16 and 17, each on the other side of 20 (test A output).
- **Fix:** a decision, then one of two changes. (a) The thresholds read the stated quality: keep
  the stated qualities on the prepared read beside the rewritten ones (one byte a base, the size of
  `bq_baq` again) and point the three rules at them; or carry each base's run class (a byte a base)
  and apply the rewrite inside the conversion, `minted_ln_read_error` and the mate-overlap rule,
  instead of on the read. (b) The thresholds read the charged quality, by design: say so in spec
  §3.5 and in `low_base_quality.md`, and re-check the low-base-quality weight with the run class
  on. **Cost:** (a) half a day plus a regional re-call on HG002 to see what moves; (b) a
  paragraph and the same re-call. **Risk:** (a) changes calls at variants beside runs — fewer
  penalised twice, possibly a few more false SNPs kept; it changes nothing where no class was
  measured.
- **Test:** `tmp/review/tests_bqrecal/a_run_class_remap_crosses_quality_20.rs` (module
  `src/read/quality_errors.rs`). Fails today: "stated → given quality across the threshold of 20:
  [(20, 13), (21, 14), (22, 15), (23, 16), (24, 17)]".

### Nit

- `src/read/left_align.rs:257`, `:262–280`; `src/read/shift_check.rs:271–277` — **[Nit] The
  repeat-shift cap is charged as if a sequencer had stated it.** The repeat-shift check lowers a
  mismatching base's quality to a *cap*: the Phred value of the chance that the read is shifted by
  one repeat unit there, worked out by the caller from the read and the reference (`shift_check.rs:
  268–277`). It runs before the read is prepared (`left_align.rs:257`), so the cap then goes
  through the read group's table, which corrects what the *sequencer* states, and, if the base
  extends a run — likely, since the check works inside repeats — through the run-class rewrite as
  well. A cap of 20 in a read group whose table charges stated 20 at twice its error is charged 1
  in 50, not the 1 in 100 the check computed; a base also in a run class of correction 4.7 is
  charged about 1 in 11. The check's prior (60) was chosen on 2026-12-03 to 2026-12-05, before the
  recalibration and the run class reached `principled` (`shift_check.rs:65–71`). **Fix:** charge
  a capped base its cap's error directly (mark it, as quality 0 marks a base charged nothing), or
  re-measure the prior with the recalibration on. **Cost:** an hour, or a re-run of the 10x and 30x
  HG002 tandem-repeat measurement. **Risk:** small; it moves only capped bases.
- `src/read/quality_errors.rs:235–250`, `:254–266`; `src/base_quality_recalibration/position.rs:
  193–207`; `src/run/callers.rs:477–496` — **[Nit] On the direct route each sample's lookups grow
  with the whole run's read groups.** Read-group numbers are counted over the run, and each
  sample's `SampleQualityErrors` holds a table handle (8 bytes) and a shape (8 bytes) for every
  number up to its own highest. With N samples of one read group each, sample *k* holds *k* empty
  slots: 16 × N²/2 = 8·N² bytes in all, kept for the whole walk — 8 MB at 1,000 samples, 200 MB at
  5,000. The first pass's `slot_by_read_group` (4 bytes a number) adds 2·N² while every sample's
  tally is held at once (`callers.rs:477–496`). `generate-psps` numbers each sample's read groups
  from 0 and is not affected. **Fix:** index by the sample's own read-group order, or keep a
  sorted list of the sample's few numbers. **Cost:** an hour. **Risk:** none to output.
- `src/run/recalibration.rs:153–156`; `src/base_quality_recalibration/mod.rs:19–21` — **[Nit] Two
  gaps in what is written.** The run-class corrections go to the log only ("not yet in the psp
  header", `recalibration.rs:156`), so a psp does not record what its run-class bases were charged
  and a `call-from-psps` run report cannot show it; spec §3.4 says the table is visible in the
  psp header and the report. And the module text says "a read with any of those differences in the
  last 10 bases it was read is not counted at all", where the rule (spec §3.2 step 4, and
  `position.rs:250–255`) leaves out the counted base itself: a read whose one difference is a
  misread in its last 10 bases still has that misread counted.

## Across the range

- **One sample.** The table uses only the sample's own reads and the drop rule only its own
  reads, so one sample is recalibrated exactly as a sample in a cohort.
- **About 3 reads a position.** The sample keeps its stated qualities (mean depth below 15 over
  the blocks, `table.rs:173–174`), and its run classes are still corrected from its own counts
  where a class has 100 mismatches. At 3 reads the blocks hold about 30 million bases, enough for
  every class in the spec's measurements. A position where a run-extension misread recurs in two
  of three reads is dropped as the sample's variant, so the correction at a long homopolymer is
  measured on the positions where the misread is rarer; spec §3.5 measured the result at 3 reads
  within 10% of 30 on HG002.
- **Hundreds of reads.** The 30-read cap makes the count behave as at 30. Each position's reads are
  sorted once for the mate rule, so the pass's work grows with depth: at 300 reads, about 3 billion
  base entries over the 10 Mb. I did not time it.
- **Hundreds of read groups in one sample.** Each read group with fewer than 100 counted
  mismatches keeps its stated qualities and takes the run-class corrections of the sample's read
  groups pooled (the existing test at 960 read groups covers it). The tallies cost about 24 kB a
  read group (one 256-entry table of counts for the read group and five for its classes), 23 MB at
  960.
- **A read group with no reads**, or none on the blocks: the identity table, and the pooled
  run-class corrections.
- **Thousands of samples.** `generate-psps` runs one sample, so nothing grows with the cohort. The
  direct route holds every sample's tally until its walkers are built and the lookups of the Nit
  above.
- **Regions with no reads.** Positions without reads count toward the mean depth (spec §3.2). An
  exome or panel run without `--regions` therefore places its blocks mostly off target, measures a
  mean depth near 1 and keeps its stated qualities; the run report says so. With the targets as
  `--regions`, blocks follow them.
- **Long reads.** A read with more than two high-quality differences is not counted. A 15-kb human
  read crosses 10 to 15 heterozygous sites, so almost no long read is counted and its read group
  keeps its stated qualities for too few mismatches: the safe outcome.
- **Binned qualities.** With 3 counted qualities or fewer the curve passes through every point and
  each keeps its own rate; with 4 (NovaSeq's 2, 12, 23, 37) the parabola has one degree of freedom
  for the scatter. Test B draws 1 to 40 counted qualities.

## What I checked and found sound

- **What a position adds** (`position.rs:216–267`). A read showing `N` leaves before the mate rule
  and keeps its mate in; the second mate of a pair whose first mate covers the position leaves
  (`:274–288`), keyed by read name and read group; the depth is counted after both and before the
  cap; the cap keeps the 30 reads with the lowest hash of name, mate and position
  (`select_nth_unstable_by_key` then `truncate`, `:231–236`), so the kept set does not depend on
  arrival order (existing test with 300 reads reversed) or on the run's read-group numbering
  (existing test). The drop rule counts each non-reference base among the kept reads and needs 2
  and a quarter (`:292–304`). "Other differences" subtract the base's own difference only when the
  base is one (quality 30 or more), and subtract its read-end mark only then (`:245–255`).
- **A read's differences** (`read_differences.rs:78–131`). Mismatches at quality 30 or more
  against A, C, G or T; each insertion and deletion once; soft clips, `N` in the read, other
  reference letters and `N` operations (introns) not counted; the reference advances over
  deletions and skips. The read's end is computed on the stored sequence, soft clips excluded, at
  the right end of a forward read and the left of a reverse one (`:138–167`); an insertion is
  there if any of its bases is, a deletion if either neighbouring base is.
- **The pass over a block** (`first_pass.rs:209–323`). Positions are tallied only once no later read
  can cover them (reads arrive by start); a read starting before the block contributes only its
  bases inside it; positions with no reads count toward the depth; a read hanging past its
  contig's end is compared against `N` there (`fetch_padded`). Reads whose qualities are missing
  are removed by the read filter first (`filtering.rs:358–363`).
- **Block placement** (`first_pass.rs:62–105`): 100 non-overlapping blocks of exactly 100 kb,
  every analysed position equally likely, fixed seed; regions of 10 Mb or less are read whole.
- **From counts to table** (`table.rs:474–569`). The measured quality, its counting noise, the
  Paule–Mandel scatter (bisection after doubling, `:437–470`), the pull toward the curve, the
  curve not extended past the counted qualities, the pool-adjacent-violators step weighted by
  mismatches + ½, quality 0 at error 1 and the ¾ cap all match spec §3.3; test B (3,000 random
  samples, passes) found no table whose error rose with quality, left the cap, or was not finite.
- **Run classes** (`table.rs:164–292`, `quality_errors.rs:45–70`, `:116–169`). The class is read
  in the direction the read was sequenced, in the first pass and in the walk from the same
  uppercased sequence; the correction is the class's error over all bases' error from the same
  counts; the rewritten quality is the highest whose error, in the read group's own table, is at
  least the class's, and never 0 except for 0.
- **The two routes agree.** Both call `recalibrate_sample` with the segmentation's analysed regions
  (`gatherer.rs:489–495`, `callers.rs:487–493`); the cap is keyed by read-group *name*, so
  `generate-psps` (read groups numbered from 0) and `call-from-alignments` (numbered over the run)
  keep the same reads; pooled counts are integer sums; each sample's pass runs on one thread, and
  the samples' passes run in parallel only with one another. Nothing depends on thread count or
  file order.
- **Only one place converts a quality into an error on the SNP and indel path**
  (`open_record.rs:4198–4203`), the larger of the table's error and the mapping error. The STR path
  reads stated qualities (`ssr/classify.rs:1018`), but its likelihood uses no base quality
  (`calling/likelihood/ssr_emission.rs:127`), so it needs no table. Phasing from reads takes its
  error from the observations' summed errors, which are the table's.
- **`estimate-contamination`** builds its tables without the read groups' shapes
  (`estimate_contamination.rs:774`, against `recalibration.rs:51`), so its reads are classed against
  the fallback shape; its census reads no read class (no use in
  `parameter_estimation/joint/census.rs` outside its tests), so this changes nothing today.
- **Odd input.** A sample with no reads, regions with no A, C, G or T, a read group never met, a
  read of soft clips only and quality-0 bases give an identity table or are skipped; qualities above
  93 are counted and charged but left out of the psp record (`RECORDED_QUALITIES`); none panics.
  The psp section's checks (`psp/recalibration_section.rs:208–300`) refuse
  out-of-order or out-of-range rows.

## What was done with each finding (2026-12-21, branch `review-principled`)

| finding | decision | commit |
|---|---|---|
| The quality-20 rules read the run-class-rewritten quality | **kept as it is, owner 2026-12-21**: the thresholds read the quality at hand where they are applied, here the recalibrated one; the difference is expected to be small. `doc/devel/todo.md` topic 16 | — |
| The repeat-shift cap charged through the tables | not changed; goes with the decision above | — |
| Lookup vectors as long as the run's read-group count | **fixed**: indexed from the sample's lowest read-group number; no output change | 4af24fbb |
| Run-class corrections not in the psp header or run report | not changed | — |
| Module text misstating the read-end rule | **fixed** | bcfff32d |
