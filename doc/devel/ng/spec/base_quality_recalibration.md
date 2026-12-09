# Base-quality recalibration

**Status:** settled design, 2026-12-09, not built. Implementation plan:
[`../impl_plan/base_quality_recalibration.md`](../impl_plan/base_quality_recalibration.md).
Amends [`read_likelihoods.md`](read_likelihoods.md) §3.2 (the error-rate scale) and
[`parameters_file.md`](parameters_file.md) §3.3.

## 1. What this is

Every read carries a base quality for each base: the sequencer's statement of how likely that base
is to be wrong. The caller turns it into an error probability and uses it in the read likelihood.
Sequencers' statements are not exact, so the caller corrects them with a measurement made on the
same data. This document specifies that correction.

**What the caller does today.** One number per read group, the *error-rate scale*, multiplies the
error probability of every read in the group, whatever its base quality
([`read_likelihoods.md`](read_likelihoods.md) §3.2). The scale is the parameter fit's error rate for
the read group divided by the average error the group's reads state. On the tomato cohort it is
about 5 (`src/parameter_estimation/calibration.rs`, module comment): the fit finds about five times
more disagreement with the reference than the qualities claim.

**What replaces it.** A *recalibration table* per read group: for each stated base quality, the
rate at which bases of that quality actually disagree with the reference, counted on the read
group's own reads. A base is charged the table's error at its own quality. The error-rate scale
becomes 1 wherever a table exists.

**Why.** Measured on tomato (§2), most of the disagreement the fit finds is not misreads. It comes
from reads that probably do not belong where they map: reads with mapping quality below 20, which
the caller never uses, and reads with many other differences from the reference. Counted on the
reads the caller uses, without those, the measured rates are close to the stated ones: at quality
36, 0.67 to 1.27 times the stated rate across the 10 deepest samples.

### 1.1 Vocabulary

- **Stated quality.** The base quality written in the alignment file, in Phred units: quality *q*
  states an error probability of 10^(−*q*/10). Quality 30 states 1 error in 1,000.
- **Misread.** A base the sequencer read wrongly. Not a variant, not a base from a read mapped to
  the wrong place, not contamination.
- **The caller's reads.** Reads that pass the caller's read filter (`src/read/filtering.rs`):
  mapping quality 20 or more; not unmapped, secondary, supplementary, duplicate or failing quality
  checks; mismatches at most 10 in 100 of the aligned bases.
- **Other differences** of a read, for one of its bases: the number of positions where the read
  differs from the reference, not counting that base. A mismatch counts only if its stated quality
  is 30 or more. Each insertion and each deletion counts as one, whatever its length. Soft-clipped
  bases, N in the read and positions where the reference is not A, C, G or T do not count.
- **Counted base.** A base of one of the caller's reads whose other differences number 2 or fewer,
  at a position that was not dropped (§3.2).
- **Phred units, for an error.** |10·log₁₀(estimate / true value)|. 1 unit means a rate 26% too
  high or too low; 0.25 units, 6%.

## 2. What was measured

All measurements are on the tomato cohort (63 accessions; the analysed regions are 80 regions
totalling 8 Mb), using its 10 deepest samples: 14 to 29 of the caller's reads a position. Tomato's
qualities take 5 values: 14, 21, 27, 32, 36. The scripts and their results are in
`tmp/en2_judge/` (`rf_measure.py`, `rf_score.py`; results `rates/rf2hq.tsv`, and for comparison
`rates/rf_all.tsv` without the read filter and `rates/rf2.tsv` with its first version).
`doc/devel/todo.md`, topic 2, records each step with its date.

**The benchmark rate.** No truth exists for a misread rate. For each sample, the benchmark rate is its count
at full depth, with the read filter, every 40th base of the 8 Mb, and all 62 other samples also
dropping positions where they show a non-reference base in two reads. Errors are measured from it
in Phred units. One of the 10 samples has 14.2 reads a position, below the 15-read rule; it is kept
in the measurement but would get the identity table (§3.3).

### 2.1 Depth

Mean error over the 10 samples, each recalibrated alone, every sample thinned to the depth shown:

| quality | stated, not recalibrated | 3 reads | 5 | 10 | 15 | full depth |
|---|---:|---:|---:|---:|---:|---:|
| 36 | 0.76 | 2.88 | 1.41 | 0.51 | 0.25 | 0.25 |
| 32 | 1.08 | 2.01 | 1.36 | 0.66 | 0.47 | 0.37 |
| 27 | 1.48 | 1.21 | 1.00 | 0.74 | 0.55 | 0.41 |
| 21 | 0.76 | 0.66 | 0.60 | 0.42 | 0.29 | 0.21 |
| 14 | 0.86 | 0.59 | 0.52 | 0.37 | 0.25 | 0.16 |

- **From 15 reads a position, the recalibrated rate beats the stated quality at every quality**, on
  average. Quality 36 is as close at 15 reads as at full depth.
- **At 5 reads, qualities 36 and 32 are worse than the stated ones.** At low depth a sample's own
  heterozygous variant is often seen in one read only, where the two-read rule (§3.2) cannot drop
  it, and it is counted as a misread. At 3 reads the owner's judgement (2026-12-08) is that true
  heterozygous positions cannot be told from misreads at all.

### 2.2 Other samples

With 5 to 10 other members of the sample's genetic group also dropping positions, quality 36's
error at 15 reads falls by 0.04 to 0.22 units against the sample alone. That is the whole benefit
of a cohort once the read filter is in. Before the read filter, at least 10 group members were
needed for quality 36 to beat its stated value; that measurement was made on reads the caller does
not use, and is superseded.

### 2.3 The reads that are not misreads

Two findings fixed the counting rules.

- **Mapping quality below 20.** With mapping quality 0 allowed, reads below 20 held 3 to 9 in 100
  of the quality-36 bases but 37 to 77 in 100 of the quality-36 mismatches, at 400 to 1,300 per
  100,000 bases against a stated 25. The caller drops these reads, so the count must too.
These two figures come from a first look (`nm/nm.tsv`, script `nm_check.py`) that counted other
differences from the read's NM tag: every mismatch at any quality and every inserted or deleted
base. The final measurement (§2.1) uses the definition of §1.1.

- **Reads with many other differences.** Among the caller's reads, quality-36 mismatches per 100,000
  bases are 17 to 26 on reads with 0 to 2 other differences and 95 to 161 on reads with 5 or more,
  in every one of the 10 samples. The samples with the most bases on such reads had the highest
  rates. Such a read shows a mismatch where no sample in the cohort shows that base twice; it is
  most likely a paralogous copy or contamination. The two *S. pimpinellifolium* samples' quality 36
  had looked 1.65 and 1.72 times too high when counted with samtools at mapping quality 0
  (`sp/sp.dist.tsv`: 41 and 43 per 100,000 against 25); with the caller's reads it is 1.10 and 1.08
  (`rates/rf_all.tsv`), and with the read filter 0.99 and 1.01.
- **Only high-quality mismatches count as other differences.** A first version counted every
  mismatch. Reads with several low-quality bases have several real misreads, so it dropped them
  with their errors: the measured rate as a multiple of the stated one fell by up to 0.8 (one
  sample's quality 27: 1.55 without the filter, 0.74 with it). Counting only mismatches at quality
  30 or more keeps qualities 14 to 27 within 0.03 of the multiple measured without the filter.

### 2.4 The cost in one group

The two *S. pimpinellifolium* samples have stated quality 36 already right. Recalibrated alone at 15
reads, it lands 0.42 units off, a rate about 10% wrong. This is the price of recalibrating a sample
whose stated quality was correct, and the design accepts it (§5).

### 2.5 What has not been measured

- Depths above 29 reads a position, and below 15 with the read filter.
- Data with unbinned qualities (about 40 values).
- Calls: whether genotypes improve. The implementation plan's last milestone measures that.

## 3. The design

### 3.1 When it runs: a first pass before the psp is written

The psp, the per-sample file the calling step reads, stores for each allele in each read group at a
locus the sum of its reads' log error probabilities. The error of each read is fixed when the psp
is written, from its base quality and mapping quality, and the base qualities are not kept. So the
table has to exist before the psp is written.

**Each sample's walk starts with a first pass** over part of its alignments, which produces the
table. The pass that writes the psp then charges each base the table's error. The same holds for
`call-from-alignments`, which runs the same walk without writing a psp.

The first pass is a much lighter version of the pileup. It reads the reads with the same reader and
read filter, lines up their bases at each position, and counts. It builds no loci, alleles,
candidate variants or psp records.

### 3.2 What the first pass counts

**Where.** 100 blocks of 100 kb (10 Mb in all), placed at random in the analysed regions (owner,
2026-12-09). Each block's start is drawn uniformly over the analysed regions' total length, so a
region's chance of holding a block is proportional to its length; a block is cut at the end of its
region; a draw that overlaps an earlier block is drawn again. The draws use a fixed seed, so the
same regions always give the same blocks and the same table. The blocks are read in reference
order, one index lookup each. If the regions total less than 10 Mb, all of them are used. Positions
whose reference base is not A, C, G or T are skipped.

Random blocks, rather than blocks at fixed spacing, keep the sample from lining up with anything
regular in the genome, such as starting every block at a chromosome's repeat-rich end. Many small
blocks rather than a few large ones spread the count over more of the genome, so no single region
(a GC-rich stretch, a repeat cluster) weighs much in it.

**At each position:**

1. Take the caller's reads that cover it with an aligned base (not a deletion) that is `A`, `C`, `G`
   or `T`. A read showing `N` there is treated as not covering the position: an `N` says nothing
   about misreads, so it takes no place under the cap, counts toward no depth, and does not remove
   its mate (owner, 2026-12-09; the prototype did the same). **Where both mates
   of a pair cover the position, keep the first mate only**; the second leaves the position
   entirely: it is not tallied and counts toward neither the two-read rule nor the depth. The main
   walk keeps the higher-quality mate instead (`genome_walk.rs`); choosing by quality would discard
   low-quality misreads and bias the rate low, so the first pass chooses by mate order. (The
   prototype counted both mates; about 1 pair in 100 overlaps in tomato.)
2. If more than 30 reads remain, keep the 30 with the lowest hash of read name and position, so the
   same input always gives the same table, whatever the order the reads arrive in.
3. **Drop the position** if one non-reference base appears in two or more of those reads. All read
   groups of the sample count together: the rule is about the sample's own variants.
4. Otherwise, for each read whose other differences number 2 or fewer, add its base to its read
   group's tally at the base's stated quality: one counted base, and one mismatch if it differs
   from the reference.

**Also counted, for the mean depth:** at every position of the blocks whose reference base is A,
C, G or T, the number of reads after step 1 and before the cap. Positions with no reads and dropped
positions count; the mean is that total divided by the number of those positions.

**Why 30.** At 300 reads a position, ordinary misreads at low qualities put the same wrong base in
two reads at most positions, so the two-read rule would drop nearly every position, and the ones it
kept would be those with unusually few misreads: the rate would come out low. With at most 30 reads
the rule works as it was measured (14 to 29 reads) at every depth above.

**Other differences** need each read's mismatches with their qualities and its CIGAR (the alignment's
list of matched, inserted and deleted stretches). The walk already compares reads with the reference
for the misplacement test (`MisplacementLookahead::compare`, `src/read/misplacement.rs`), but with a
different rule: mismatches at quality 20 or more, insertions and deletions left out. The
recalibration uses its own function, named for what it counts, because its rule is the one that was
measured.

### 3.3 From tally to table

For each read group of the sample:

1. **If the sample's mean depth over the blocks (§3.2) is below 15 reads a position**, the table
   is the identity: every quality keeps its stated error.
2. **If the read group has fewer than 100 counted mismatches in total**, the table is the identity.
3. Otherwise, **group adjacent stated qualities**, starting from the highest, until each group has
   at least 100 counted mismatches; a remainder at the low end joins the group above it. A group's
   ratio is its mismatches divided by the mismatches its stated qualities predict (the sum, over its
   counted bases, of each base's stated error). Every quality in the group is charged its stated
   error times the ratio. A quality with no counted bases joins the group of the nearest quality
   that has some.
4. **Make the errors non-increasing in quality**: each quality's error becomes the largest error of
   any quality at or above it. Some places in the walk take the lowest quality over several bases
   and convert that one; the lowest quality must then give the largest error.
5. **Quality 0 keeps error 1.** The walk sets a read's quality to 0 to charge it nothing (a mate
   that lost an overlap, the indel-only fallback); the table maps 0 to itself.
6. **No error goes above ¾ by the table** (a base that is pure noise is wrong 3 times in 4): where
   the ratio raises an error above ¾, it becomes ¾, or the stated error if that is higher. An
   identity table therefore leaves every quality exactly as stated.

With tomato's 5 values each group is a single quality: each has thousands of counted mismatches.
With 40 values, grouping keeps a rare quality from being set by a few counts.

### 3.4 How calling uses the table

- **Where a quality becomes an error.** The walk converts a base quality into an error once, when
  it writes the psp (`minted_ln_read_error`, `src/locus_generation/pileup/open_record.rs`). The
  conversion becomes a lookup in the read group's table. Combining it with the mapping quality, the
  worse of the two, is unchanged.
- **The error-rate scale is 1** for every read group of a sample whose walk produced a table,
  identity tables included. Multiplying again by the fitted scale would undo the correction: the
  fitted rate includes the mismatches the read filter excludes.
- **The parameter fit is unchanged.** It still fits its rates, which it uses for the error-prone
  class, contamination and the allele-frequency spectrum. They no longer set the scale.
- **Errors that only an indel could have made** stay as they are; the scale never applied to them
  ([`read_likelihoods.md`](read_likelihoods.md) §3.5).
- **Visible in output.** The table, with each read group's counted bases, mismatches, mean depth
  and the reason for an identity table where there is one, is written in the psp header and printed
  in the run report. The psp format version moves from 1.3 to 1.4; a 1.3 psp is refused, as with
  earlier bumps. `call-from-alignments` writes no psp: its table goes to the walk and the run report.

## 4. Across the range of inputs

- **One sample.** The table needs nothing but the sample's own reads, so one sample is recalibrated
  exactly as a sample in a cohort.
- **Thousands of samples.** Each sample's first pass is independent and costs the same; nothing
  grows with the cohort.
- **3 reads a position.** Below 15 reads the stated qualities are kept. Nothing was measured below
  15 with the read filter; the decision (§5) rests on the fact that the old scale's factor of about
  5 comes from reads the filter removes, which are present at every depth.
- **300 reads a position.** The cap of 30 makes the count behave as it does at 30. To be measured
  (§6).
- **Small region sets** (a panel, the tomato benchmark's 8 Mb). The first pass covers all the
  regions, so the reads are read twice; the extra pass is the cheap one. A read group with too few
  counted mismatches keeps its stated qualities (§3.3, step 2).
- **Several read groups in one sample.** The drop rule uses all the sample's reads; each read group
  gets its own tally and table.

## 5. Decisions

All by the owner.

- **Count on the caller's reads, with the other-differences limit of 2** (2026-12-09). Replaces a
  rule that skipped positions within 20 bp of a sample's difference from the reference: that rule
  worked through positions near low-fraction mismatches, not near real variants, and was withdrawn.
- **No rule on the number of samples** (2026-12-09). An earlier rule recalibrated quality 36 only
  with 10 or more members of the sample's genetic group; with the caller's reads and the read filter
  a sample alone does better than its stated qualities (§2.1, §2.2).
- **Recalibrate only from 15 reads a position; below, keep the stated qualities** (2026-12-08;
  confirmed 2026-12-09 for the loss of the old scale's factor of 5).
- **A first pass before the psp is written** (2026-12-09), rather than storing per-quality read
  counts in every psp observation for calling to apply later.
- **Recalibration is independent of the contamination module and of knowing sequencing batches;
  if a correct recalibration creates more false heterozygous calls, those are for other modules to
  handle** (2026-12-08).

## 6. Rejected alternatives

- **Applying the table at calling from per-quality read counts in each psp observation.** It needs
  a larger psp record, and it cannot apply the table exactly where a read's error comes from its
  mapping quality rather than its base quality.
- **Other samples dropping positions.** Their counts at a position are available only after every
  psp is written, too late to apply the table, and they improve quality 36 by 0.04 to 0.22 units
  (§2.2).
- **Overlapping mates as a measure of misreads** (two reads of the same molecule disagree only by
  misreads). Only about 1 pair in 100 overlaps in tomato, overlaps sit at read ends, and the measured
  disagreement was 3 to 6 times the counted rate. Dropped by the owner, 2026-12-08.
- **Fitting misreads and the sample's own variants together** (a likelihood over heterozygous and
  homozygous classes, with or without the dropped positions). At full depth it equalled counting
  within 0.06; at low depth it could not separate the two either; it was not built.

## 7. Open questions

- **Is a read with many other differences always foreign?** A genuinely bad read with several
  high-quality misreads is excluded too, and would make the rate slightly low. On reads with 0 to 2
  other differences the rate rises by 1 to 9 per 100,000 from 0 to 2, so the effect looks small,
  but it has not been separated.
- **The quality-30 threshold** for counting a mismatch as another difference was the only one
  measured.
- **Depth invariance above 30 reads and data with 40 quality values**: measured in the
  implementation plan before the change is used.

## 8. How we know it works

- **Unit tests** for each rule: the other-differences count (a 3-base deletion is one difference; a
  read with 5 low-quality mismatches is kept, one with 3 high-quality mismatches is not), the drop
  rule, the cap, the grouping, the non-increasing errors, quality 0.
- **Against the prototype.** On the 9 tomato samples at 15 reads or more (the tenth gets the
  identity table), the table agrees with the prototype's
  sample-alone, full-depth rates (`tmp/en2_judge/rates/rf2hq.tsv`) within the difference expected
  from 10 Mb of blocks against every 40th base of 8 Mb.
- **Depth invariance.** HG002 thinned to 15, 30, 60 and 300 reads a position: every quality with
  more than 1,000 counted mismatches agrees within 0.1 Phred units across depths.
- **Calls.** The accuracy checks of the implementation plan's last milestone.
