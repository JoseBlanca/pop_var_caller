# Base-quality recalibration — implementation plan

**Status:** draft, 2026-12-09, for the owner's review. Nothing is built.

**What this replaces.** Today each read group gets one number, the error-rate scale: the
parameter fit's error rate for that read group divided by the average error its reads' qualities
claim (`src/parameter_estimation/calibration.rs`; spec
[`read_likelihoods.md`](../spec/read_likelihoods.md) §3.2). Every read in the group has its error
multiplied by that one number, whatever its base quality. This plan replaces it with a
**recalibration table per read group**: for each stated base quality, the misread rate actually
measured on that read group's reads. A read's error is then taken from the table at its own quality.

**Where the decisions come from.** The design was settled with the owner on 2026-12-08 and
2026-12-09 by measurements on the tomato cohort. The prototype scripts and their results are in
`tmp/en2_judge/` (`rf_measure.py`, `rf_score.py`, results `rates/rf2hq.tsv`); `doc/devel/todo.md`
topic 2 records each step. §2 summarises what was measured, because the plan's choices rest on it.

---

## 1. What the recalibration does

For each read group, the caller counts how often a base of each stated quality disagrees with the
reference, at positions where the sample has no variant. The count divided by the number of bases
read at that quality is the measured misread rate. The table maps each stated quality to that rate,
and the read likelihood charges a base the table's rate instead of the rate its quality states.

Three choices keep the count from mistaking something else for a misread.

- **Positions with a variant of the sample's own are left out.** A position is dropped when the
  sample shows the same non-reference base in two or more reads.
- **Reads that probably do not belong at that position are left out.** Besides the caller's usual
  read filter, a base is counted only if its read has **at most 2 other differences** from the
  reference. Each insertion or deletion counts as one difference, and a mismatch counts only if its
  base quality is 30 or more. A read with many high-quality differences is most likely a paralogous
  copy mapped here or contamination; its mismatches are not misreads.
- **Shallow samples are not recalibrated.** Below an average of 15 reads a position, a sample's
  own heterozygous variants are too often seen in a single read, where the two-read rule cannot
  catch them; the sample's read groups keep their stated qualities.

**Vocabulary.**

- *Stated quality*: the base quality written in the alignment file.
- *Other differences* of a read, for one of its bases: the read's mismatches at quality 30 or more
  and its insertions and deletions (one each), not counting that base itself.
- *Counted base*: a base that passes the caller's read filter and the other-differences limit, at
  a position not dropped.
- *Recalibrated error*: for a stated quality, its stated error times its group's ratio of counted
  mismatches to the mismatches the stated qualities predict (§3.3). For a group of one quality, that
  is the mismatches among counted bases of that quality divided by their number.

## 2. What was measured (tomato, 2026-12-09)

All on the 10 deepest tomato samples (14 to 29 reads a position with the caller's reads), every
40th base of the benchmark's 80 regions (8 Mb). The reference for each sample's true rate is its
full-depth count with the read filter and all 62 other samples also dropping positions. Error is in
Phred units: 1 unit is a rate 26% too high or too low.

| | quality 36 | 32 | 27 | 21 | 14 |
|---|---:|---:|---:|---:|---:|
| stated quality, not recalibrated | 0.76 | 1.08 | 1.48 | 0.76 | 0.86 |
| recalibrated alone, thinned to 15 reads | 0.25 | 0.47 | 0.55 | 0.29 | 0.25 |
| recalibrated alone, thinned to 10 reads | 0.51 | 0.66 | 0.74 | 0.42 | 0.37 |
| recalibrated alone, thinned to 5 reads | 1.41 | 1.36 | 1.00 | 0.60 | 0.52 |
| recalibrated alone, full depth | 0.25 | 0.37 | 0.41 | 0.21 | 0.16 |

- **At 15 reads a sample alone beats its stated qualities at every quality**, on average over the
  10 samples. Quality 36 is as close at 15 reads as at full depth. That is the reason for the
  15-read cut-off.
- **Other samples help little once the read filter is in.** With 5 to 10 members of the sample's
  genetic group also dropping positions, quality 36's error at 15 reads falls by 0.04 to 0.22 units. So the
  recalibration is built per sample, with no cohort input (§3, decision 1).
- **The read filter matters.** Without it (`rates/rf_all.tsv`), quality 36 alone at 15 reads is 0.63
  off against 0.77 for the stated quality. Counting only high-quality mismatches toward the limit
  keeps the measured rates of qualities 14 to 27 within 0.03 times the stated rate of the unfiltered
  count; counting every mismatch (`rates/rf2.tsv`) biased them low by up to 0.8 times.
- **The measured rates are close to the stated ones.** At quality 36 the 10 samples range from 0.67
  to 1.27 times the stated rate. The present fitted rate, measured with no read filter, sits about 5
  times above what the stated qualities claim on tomato (`calibration.rs`, module comment), so the
  present scale multiplies errors by about 5. **So this change lowers the error charged to
  most reads by several times.** More heterozygous calls from reads that do not belong where they
  map are the expected consequence; the owner has ruled that those are for other modules to handle
  (2026-12-08).
- **One group is worse off.** SP, the two *S. pimpinellifolium* samples, has stated quality 36
  already right (0.99 and 1.01 times); recalibrated alone at 15 reads they land 0.42 units off, a
  rate about 10% wrong.

**What this range does not cover.** Tomato has 5 stated quality values (14, 21, 27, 32, 36) and
14 to 29 reads a position. Nothing above 30 reads, and no data with unbinned qualities (40 values),
has been measured. §4 milestone F measures both before the change is used.

## 3. Design

### 3.1 When the table is measured: a short walk before the psp is written

The psp, the per-sample file the calling step reads, stores for each allele and read group only the
**sum of its reads' log errors** (`q_sum`), already combined from base and mapping quality when the
psp is written (`minted_ln_read_error`, `src/locus_generation/pileup/open_record.rs:4017`). Once
written, the base quality of each read is gone. So a per-quality table has to be applied **while the
psp is being written**, and therefore has to be measured **before**.

**Recommended: a short measuring walk at the start of each sample's `generate-psps`** (and of
`call-from-alignments`, which runs the same walk).

- It reads the sample's alignments over **100 blocks of 100 kb**, placed at random in the analysed
  regions with a fixed seed (spec §3.2); all the regions if they total less than 10 Mb.
- It uses the caller's own read filter (`src/read/filtering.rs`) through the same reader the main
  walk uses (`SampleReads`).
- It produces the table, and the main walk then charges each base the table's error.

Its cost is reading about 10 Mb of alignments once more per sample, against a whole genome: about
0.3% of a human genome. The prototype's 8 Mb, sampled every 40th base, already gave the errors in
§2; counting every base of 10 Mb gives roughly 40 times more bases.

**Rejected alternative:** keep the walk as it is and store, in each psp observation, how many of its
reads fall in each quality bin, so calling can apply the table later. That changes the psp record
format, enlarges every record, and still needs the table measured somewhere. The measuring walk
changes no record.

### 3.2 What the measuring walk counts, and the table it makes

The exact rules are in the spec, [`base_quality_recalibration.md`](../spec/base_quality_recalibration.md)
§3.2 (the count) and §3.3 (tally to table); the implementation follows them. In outline:

- At each position of the blocks, the sample's caller-filtered reads; of two overlapping mates, the
  first mate only; at most 30 reads, the 30 with the lowest hash of read name and position.
- The position is dropped if one non-reference base is in two of those reads.
- Each remaining read with at most 2 other differences adds its base to its read group's tally at
  its stated quality.
- The table is the identity if the sample averages fewer than 15 reads a position over the blocks,
  or if the read group has fewer than 100 counted mismatches. Otherwise adjacent qualities are
  grouped until each group has 100 mismatches, each group's ratio multiplies its stated errors, the
  errors are made non-increasing in quality, quality 0 stays at error 1, and no error is raised
  above ¾.

A read's other differences need its mismatches with their qualities and its CIGAR (the alignment's
description of matches, insertions and deletions). The walk already compares each read with the
reference: `MisplacementLookahead::compare` (`src/read/misplacement.rs`) fills the read's
`differences` field (`src/read/prepared_read.rs:345`). **That comparison is not the same rule**: it
keeps mismatches at quality 20 or more and leaves insertions and deletions out on purpose, for the
misplacement test. The recalibration needs quality 30 or more and each insertion or deletion as one,
because that is what was measured (§2). So the count is a second, separately named function over the
same read, and its doc comment says why it differs.

### 3.4 How calling uses it

- **Turning a quality into an error.** The walk converts each read's base quality into an error
  probability once, when it writes the psp (`minted_ln_read_error`,
  `src/locus_generation/pileup/open_record.rs:4017`). There, `phred_to_ln_perr(bq)` becomes a lookup
  in the read group's table. The call sites are `open_record.rs:1296` and `:2636`,
  `fast_column.rs:319` and `clipped_snp_evidence.rs:382`; the test helper at
  `src/calling/likelihood/mod.rs:3039` and the tests at `open_record.rs:4158` and `:4202` follow.
  The combination with mapping quality (the worse of the two) is unchanged.
  - **Quality 0 stays at error 1** (spec §3.3, step 5).
  - **The table must not make a lower quality less wrong than a higher one.** `open_record.rs:1296`
    takes the lowest quality over several bases and converts that one. After grouping (§3.3), the
    table's errors are made non-increasing in stated quality (a group whose rate falls below the
    next-higher group's takes that group's rate), so the lowest quality still gives the largest
    error.
- **The error-rate scale becomes 1.** With the table applied when the quality is converted, multiplying again by the
  fitted scale would undo it: the fit's rate includes the mismatches the read filter excludes. When
  a psp carries a table, the scale for its read groups is 1.0, and the parameters file records it as
  coming from the recalibration rather than from the fit.
- **The parameter fit is unchanged.** It still fits its error rates for its own purposes (the
  error-prone class, contamination, the allele-frequency spectrum); they stop setting the scale.
- **The table travels in the psp header** so every run that reads the psp knows what was applied,
  and the run report prints it per read group. The psp format version moves from 1.3 to 1.4
  (`src/psp/header.rs:511`); a 1.3 psp is refused, as for earlier bumps. `call-from-alignments`
  writes no psp: there the table goes straight to the walk and into the run report.
- **Indel errors** stay as they are: the scale never applied to them (`read_likelihoods.md` §3.5).

### 3.5 Decisions in this plan, with recommendations

1. **No cohort input.** Other samples do not drop positions. §2: they improve quality 36 by 0.04 to
   0.22 units, and using them would need every sample's counts at the same positions, which only the parameter fit sees, at fit time, after the psp
   is written, where the table can no longer be applied. *Recommended.*
2. **The 15-read rule looks at the sample's depth, not the read group's.** The two-read rule
   separates the sample's variants from misreads, and that depends on how many reads the sample has
   at a position, from all its read groups. A read group too small to fill its table still gets one
   through the grouping in §3.3; a read group with fewer than 100 counted mismatches in total keeps
   its stated qualities. *Recommended.* This refines the rule as agreed on 2026-12-08, which was
   worded per read group; for a sample with one read group the two are the same.
3. **The cap of 30 reads a position.** At 300 reads, the two-read rule would drop nearly every
   position, because ordinary misreads at low qualities would put the same wrong base in two reads,
   and the positions kept would be those with unusually few misreads, biasing the rate low. Capping
   at 30 keeps the rule as measured (14 to 29 reads) at every depth above it, so the result does not
   depend on coverage, as the owner requires. Milestone F measures it.
4. **The quality the table is indexed by** is the walk's `bq_baq`, which holds the quality written in
   the alignment file (`prepared_read.rs:89`; quality-capped input is not supported).
5. **Shallow samples lose the present scale.** Below 15 reads a sample keeps its stated qualities
   (owner, 2026-12-08), and the scale is 1 wherever a table exists, identity or not. Today such a
   sample's errors are multiplied by about 5 (the fitted rate, §2). Most of the tomato cohort is
   below 15 reads (2.5 to 28.6 a position), so for those samples the error charged falls about 5
   times, with nothing measured at that depth to say which is right. **Recommended: keep the stated
   qualities, as decided.** At 14 to 29 reads the measured quality-36 rate is 0.67 to 1.27 times
   the stated one; the factor 5 comes from mismatches on reads the filter excludes, which are present
   at every depth. The alternative is to keep the fitted scale for samples below 15 reads.
   **Owner (2026-12-09): stated qualities kept below 15 reads.**

## 4. Milestones

Each milestone ends with its tests passing and a pause for the owner.

### Milestone A — spec

- New spec `doc/devel/ng/spec/base_quality_recalibration.md`: §1 to §3 of this plan as settled
  design, with the measurements.
- Amend [`read_likelihoods.md`](../spec/read_likelihoods.md) §3.2: the scale is 1 when the table is
  present; the fitted scale remains only for psps without one (none, once 1.4 is required).
- Amend `parameters_file.md` for the new provenance of the scale.

### Milestone B — the counting, as plain functions

- Types first: the per-read-group tally (counted bases and mismatches per stated quality), the table
  (stated quality to recalibrated ln error), and the reasons a read group keeps its stated
  qualities.
- The other-differences count for one read, from its reference comparison.
- The position rule (cap, two-read drop) and the tally update.
- Tally to table (§3.3).
- Tests: hand-built reads for each rule; a read with 3 high-quality mismatches is excluded, one with
  5 low-quality mismatches is not; a 3-base deletion counts as one difference.

### Milestone C — the measuring walk

- Block selection: random placement with a fixed seed (spec §3.2).
- The walk itself, reusing `SampleReads` and the read comparison.
- **Oracle check:** on the 9 tomato samples with 15 reads or more (the tenth, at 14.2, gets the identity table), the table must reproduce the prototype's full-depth,
  sample-alone rates (`tmp/en2_judge/rates/rf2hq.tsv`, pool `alone`, depth `full`) within the
  difference expected from 10 Mb of blocks against every 40th base of 8 Mb. A small script compares
  the two; its output goes in the milestone's report.

### Milestone D — applying the table

- A new warrant for the parameters file's multiplier, saying it is 1 because a recalibration table
  was applied (`parameters_file.md` §3.3, amended).
- The lookup at the four places a quality is converted; the scale set to 1 where a table is present.
- The table in the psp header, format 1.4; the run report's per-read-group table.
- Tests: a read group with the identity table gives byte-identical psps to today's conversion with the
  scale at 1; a doubled table doubles the converted error at every call site.

### Milestone E — oracle and invariance tests in the dev loop

- Run the code-quality oracle, the fixed set of small runs whose outputs are recorded and compared
  after every change (baseline commit 95cf64b7), and record which outputs change, by how much, and
  why: the change is expected to alter calls.

### Milestone F — measurements before use

On the laptop unless the owner approves rick:

- **Depth invariance:** HG002 at 30x, and the trio's 300x thinned to 15, 30, 60, 300 reads a
  position: the table must agree across depths within 0.1 Phred units at every quality with more
  than 1,000 counted mismatches.
- **Unbinned qualities:** the same on a sample with 40 quality values, checking the grouping of
  §3.3.

### Milestone G — the accuracy checks

The same checks the unmerged branch `em-next2` ran (whole genome 30x and 10x, simulated STRs, the depth series, tomato's
heterozygous calls inside homozygous stretches), against main. On rick, launched only with the
owner's approval. The report states which calls changed and why; more tomato heterozygous calls are
expected (§2).

## 5. Out of scope

- **`em-next2`**, the unmerged branch with the first corrections to the read-error model. It also changes the scale. Whichever of the two merges second
  reconciles: with this plan the multiplier is 1 wherever a table exists.
- **Per-cycle or per-context recalibration** (position in the read, neighbouring bases): one
  covariate, the stated quality, only.
- **Using the cohort** to drop positions (decision 1).
- **What happens to the extra heterozygous calls** from reads that do not belong where they map:
  other modules (owner, 2026-12-08).
