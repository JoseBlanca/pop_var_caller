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
- **The read's end.** The last 10 aligned bases the sequencer read, soft clips excluded: the right
  end of a forward-strand read, the left end of a reverse-strand one. A difference is there if its
  base is (an insertion, if any of its bases is; a deletion, if the read base on either side is).
- **Counted base.** A base of one of the caller's reads whose other differences number 2 or fewer
  and none of whose other differences is at the read's end, at a position that was not dropped (§3.2).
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

- Depths above 29 reads a position, and below 15 with the read filter: measured on HG002 since
  (§2.7).
- Data with unbinned qualities (about 40 values): HG002's reads carry 37 (§2.7).
- Calls: whether genotypes improve. The implementation plan's last milestone measures that.

### 2.6 Measured quality against stated quality

For each of the 10 samples, the measured quality (the Phred value of the measured rate) was fitted
against the stated quality over the 5 values, from the prototype's full-depth counts, each point
weighted by its counting noise (§3.3): ±0.03 to ±0.05 Phred units at quality 14, which has 8,000 to
22,000 mismatches a sample, and ±0.16 to ±0.38 at qualities 21 to 36, which have 130 to 750. Script:
`tmp/curve_fit/wfit.py` in the `bq-recal` worktree.

| largest miss, Phred units | 482 | 485 | 505 | 506 | 511 | 512 | 513 | 514 | 538 | 543 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| line (2 parameters) | 2.43 | 0.46 | 0.47 | 0.58 | 0.67 | 0.41 | 0.63 | 0.23 | 0.38 | 0.80 |
| parabola (3) | 1.05 | 0.24 | 0.35 | 0.51 | 0.39 | 0.37 | 0.52 | 0.20 | 0.31 | 0.14 |

(Samples are SRR7279 followed by the number.) The parabola's misses are within counting noise
(chi-square, 2 degrees of freedom, p above 0.05) in 5 samples and beyond it in 5: SRR7279482
(p = 0.003) and four samples, 505, 506, 512 and 513, which share one pattern, quality 21 below the
curve and 27 above it. A smooth curve with few parameters cannot follow that, while a rate measured
per quality has no such bias. Hence §3.3: per-quality rates, with the curve only where counts are
few. The scatter around the parabola, estimated as in §3.3 from the same counts, is 0.20 to 0.73
units in 6 samples and 0 in 4.

### 2.7 Depth on HG002, against its truth set

GIAB HG002 over the benchmark's 1,000 regions (5.1 Mb, about 300 reads a position, stated qualities
5 to 41), thinned with `samtools view -s` to 5, 10, 15, 30 and 60 reads. GIAB's truth set for these
regions (6,848 SNVs, 1,127 other variants) gives a rate no rule has to guess at: the *truth rate*
drops exactly the truth's variant positions (and the positions within one base of an insertion or
deletion) and counts everything else, under the same read rules. It does not depend on depth.
Report: `doc/devel/reports/implementations/base_quality_recalibration_depth_2026-12-09.md`.

**The sample's own variants are not what moved with depth.** With the drop rule of two reads alone,
52 of the 6,848 truth SNV positions were kept at 15 reads, adding 52 mismatches to 161,596.

**Misreads that recur at one spot were.** At positions with no truth variant, two or more reads
often show the same wrong base. Two reads alone dropped 6,853 such positions at 15 reads and 21,891
at 300, and their misreads left the count: 2.2 per 10,000 counted bases at 15, 4.2 at 300, against
about 21 counted. The measured rate came out too good, more so the deeper the sample.

Measured Phred, every base of stated quality 20 or more pooled:

| Drop a position when | 5 | 10 | 15 | 30 | 60 | 300 reads |
|---|---:|---:|---:|---:|---:|---:|
| it is a truth variant (the truth rate) | 36.55 | 36.57 | 36.55 | 36.56 | 36.48 | 36.49 |
| one base is in 2 reads | 35.88 | 36.64 | 36.76 | 36.88 | 36.85 | 36.88 |
| one base is in 2 reads and in a quarter of them (§3.2) | 35.85 | 36.45 | 36.52 | 36.56 | 36.49 | 36.50 |

Below quality 20 the rule of two reads alone was up to 0.7 units off; with the quarter, within 0.07
from 15 reads up. At 10 reads the quarter rule is 0.12 off, at 5 reads 0.7: there a heterozygous
position often shows its other base once. This is one sample from one sequencing run.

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
2026-12-09). The blocks are placed along the analysed regions laid end to end in reference order, as
one sequence of length *L*: 100 points are drawn uniformly in [0, *L* − 10 Mb] and sorted, and block
*i* starts at the *i*-th point plus *i* − 1 block lengths. So blocks never overlap, every position
of the regions has the same chance of being read, and 100 blocks always fit however little *L*
exceeds 10 Mb. A block that reaches the end of a region continues at the start of the next, so it
always holds 100 kb of analysed bases; with a target list such as an exome's it spans hundreds of
targets. (Revised 2026-12-09, at review, before use: the first version cut a block at the end of
its region, which with 150-base targets would have read about 15 kb in all, and redrew
overlapping blocks, which fits only about 75 blocks in regions just over 10 Mb.) The draws use a
fixed seed, so the same regions always give the same blocks and the same table. The blocks are
read in reference order. If the regions total 10 Mb or less, all of them are used. Positions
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
   of a pair (same name, same read group) cover the position, keep the first mate only**; the second leaves the position
   entirely: it is not tallied and counts toward neither the two-read rule nor the depth. The main
   walk keeps the higher-quality mate instead (`genome_walk.rs`); choosing by quality would discard
   low-quality misreads and bias the rate low, so the first pass chooses by mate order. (The
   prototype counted both mates; about 1 pair in 100 overlaps in tomato.)
2. If more than 30 reads remain, keep the 30 with the lowest hash of read name and position, so the
   same input always gives the same table, whatever the order the reads arrive in.
3. **Drop the position** if one non-reference base appears in two or more of those reads **and in
   at least a quarter of them** (the quarter: owner, 2026-12-10, from the HG002 measurement of
   §2.7). All read groups of the sample count together: the rule is about the sample's own
   variants. A heterozygous position shows its other base in about half its reads, so it clears a
   quarter at any depth. A misread that recurs at one spot, in 2 of 30 reads, is 7% of them; the
   rule without the quarter dropped such positions, and their misreads with them, more often the
   deeper the sample. **What this gives up:** a real variant present in less than a quarter of the
   sample's reads (contamination, a collapsed paralogous copy, one copy in a tetraploid) is counted
   as misreads. Not measured.
4. Otherwise, for each read whose other differences number 2 or fewer, and none of whose
   other differences is at the read's end (§1.1), add its base to its read group's tally at the base's
   stated quality: one counted base, and one mismatch if it differs from the reference. **The end
   rule** (owner, 2026-12-09) keeps out reads that run into the sequencing adapter, when the DNA
   fragment is shorter than the read and the aligner kept the adapter bases aligned. The walk drops
   those bases using the mate's position, which a read without a usable mate does not have; and the
   last cycles are where misreads pile up. As with the limit of 2, the base being counted is not
   one of its own other differences, so its being a misread never decides whether it is counted;
   a lone misread in the last bases of an otherwise clean read is counted at its own position.
   Deciding on the base itself would drop misreads selectively and bias the rate low.
   The prototype (§2) did not have this rule; Milestone C's comparison with it shows its effect.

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
   is the identity: every quality keeps its stated error. Its run classes are still corrected (§3.5).
2. **If the read group has fewer than 100 counted mismatches in total**, the table is the identity.
3. Otherwise, **each counted quality keeps its own measured rate, pulled toward a parabola by how
   few mismatches it has** (owner, 2026-12-09; the measurements are in §2.6). In detail:
   - **The measured quality.** For each stated quality *q* with counted bases, its *measured
     quality* is the Phred value of its measured rate, −10·log₁₀((*m* + ½) / (*n* + 1)) for *m*
     mismatches among *n* counted bases. The halves keep a quality with no mismatch finite. Its
     *counting noise*, the standard deviation that the count alone gives it, is
     (10 / ln 10) / √(*m* + ½) Phred units: ±0.43 at 100 mismatches, ±0.14 at 1,000.
   - **The curve.** Measured quality is fitted against stated quality by weighted least squares,
     each point weighted by 1 / (its counting noise² + *s*²). The curve is a parabola when 4 or more
     qualities are counted, and when fewer it has as many parameters as there are counted
     qualities, so it passes through each: a parabola through 3, a line through 2, a constant offset for 1.
   - **The scatter *s*** is how far the read group's true measured qualities lie from the parabola,
     beyond counting noise. It is estimated from the read group's own counts (the Paule–Mandel
     estimator): the smallest *s* ≥ 0 for which the sum of squared misses, each divided by its
     point's variance (counting noise² + *s*²), is no more than the number of counted qualities
     minus 3. With fewer than 4 counted qualities the curve passes through every point and *s* is
     not needed.
   - **The pull.** A counted quality's recalibrated quality is *w* × its measured quality +
     (1 − *w*) × the curve's value, with *w* = *s*² / (*s*² + its counting noise²). A quality with
     thousands of mismatches keeps nearly its own value; one with a handful takes the curve's. With
     *s* = 0 every counted quality takes the curve's value: the counts are then consistent with the
     curve, which is the more precise of the two.
   - **Uncounted qualities** between the lowest and highest counted quality take the curve's value.
     Below the lowest or above the highest, the curve is not extended: such a quality takes the
     correction of the nearest counted quality, its recalibrated quality minus its stated quality.
     (A parabola extended past its points can turn sharply: on tomato, predicting quality 14 from
     the other four missed by up to 2.6 units.)
   - The recalibrated error of a quality is 10^(−recalibrated quality / 10).
4. **Make the errors non-increasing in quality, by weighted averaging** (owner, 2026-12-09):
   where a higher quality has a larger error than a lower one, both take their weighted average
   recalibrated quality, each weighing its mismatches + ½, and this repeats until no such pair is
   left (the pool-adjacent-violators algorithm). A quality seen on a handful of bases then gives
   way to its well-counted neighbours. Copying the larger error down to every lower quality, the
   rule before, let 2 bases of quality 40 with no mismatch (a measured rate of 1 in 6) raise every
   quality below 40 to 1 in 6. Some places in the walk take the lowest quality over several bases
   and convert that one; the lowest quality must then give the largest error.
5. **Quality 0 keeps error 1.** The walk sets a read's quality to 0 to charge it nothing (a mate
   that lost an overlap, the indel-only fallback); the table maps 0 to itself.
6. **No error goes above ¾ by the table** (a base that is pure noise is wrong 3 times in 4): where
   the recalibration raises an error above ¾, it becomes ¾, or the stated error if that is higher. An
   identity table therefore leaves every quality exactly as stated.

With tomato's 5 values each quality has thousands of counted mismatches over the first pass's 10 Mb,
so each keeps nearly its own rate wherever the scatter is above 0. With 40 values, the pull keeps a
rare quality from being set by a few counts. This rule replaced, on 2026-12-09 before it was used,
one that grouped adjacent qualities until each group had 100 mismatches and gave an uncounted
quality the ratio of the nearest counted one.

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
- **Overlapping mates** (built 2026-12-09). Where two mates show the same base, the walk charges
  the keeper both mates' errors together, each from its own table, and gives it the stated quality
  its table charges that product (capped at 200); where they disagree, the winner keeps 0.8 of
  its charged error's Phred value. With identity tables this is the samtools integer rule as
  before. Summing the stated qualities and looking the sum up once would apply the correction to
  the pair once instead of to each mate. **Since 2026-12-20 the pair is one read**
  ([`locus_generation_pileup.md`](locus_generation_pileup.md) §5): the better mate stays, charged
  by its own table, and the rule above runs only under `PVC_MATE_OVERLAP=sum`.
- **The parameters file** moves to format 11 (12 on `principled`, where format 11 had already
  added `[population_structure]`): every run writes the multiplier as 1, `recalibrated`,
  and a file of an earlier format is refused, because its fitted multiplier would count the
  table's errors twice. A `supplied` multiplier is applied on top of the table. The file does not
  count a `recalibrated` multiplier as fitted from reads: the measurement is in the psp headers
  and the run report, and a shallow sample's table measured nothing.
- **`estimate-contamination`** runs the same first pass per sample and charges reads the same
  tables, so its census sees what the caller's does.
- **Errors that only an indel could have made** stay as they are; the scale never applied to them
  ([`read_likelihoods.md`](read_likelihoods.md) §3.5).
- **Visible in output.** The table, with each read group's counted bases, mismatches, mean depth
  and the reason for an identity table where there is one, is written in the psp header and printed
  in the run report. The psp format version moves from 1.3 to 1.4; a 1.3 psp is refused, as with
  earlier bumps. `call-from-alignments` writes no psp: its table goes to the walk and the run report.

### 3.5 Bases that extend a run

Added 2026-12-11 (`doc/devel/reports/implementations/context_errors_2026-12-11.md`, and for
shallow samples `runclass_shallow_2026-12-11.md`).

**What it corrects.** An Illumina read that has just been sequenced through a run of one base
misreads the next base as one more base of the run more often than its stated quality says. On
HG002 at 30 reads a position, a base of stated quality 20 to 24 that extends a run of 4 or 5 is
wrong about 5 times as often as the read group's bases of the same quality; one that extends a run
of 1, 0.9 times. Above quality 30 the difference disappears on HG002, but not on every instrument
(below).

**The classes.** A base *extends a run* when the base read just before it, in the direction the read
was sequenced, is the same base (left for a forward-strand read, right for a reverse-strand one).
Its *run class* is the length of the run of identical bases read just before it: 1, 2, 3, 4 to 5,
or 6 or more. A base that extends no run has no class. The first pass tallies each counted base
(§3.2) in its read group's tally and, if it has a class, again in that class's tally.

**The correction.** For each read group and class, at each stated quality: the error measured on
the class's bases divided by the error measured on all the read group's bases, each by steps 3 to
6 of §3.3. A base of the class is charged its read group's table times the correction, capped as
in step 6; quality 0 keeps 0. In practice the walk gives the base the highest quality whose error,
in its read group's table, is at least that product, so every place that converts a quality
charges it.

**Whose counts.** A correction is measured on:

1. the read group's own counts, when its class has 100 or more counted mismatches;
2. otherwise, all the sample's read groups pooled, when the pooled class has 100 or more;
3. otherwise there is none, and the class's bases are charged the read group's table.

**At every depth, the 15-read rule included.** A sample below 15 reads a position keeps its stated
qualities (§3.3, step 1), and its run classes are still corrected, on the stated qualities. The
rule exists because a shallow sample's own heterozygous sites, seen in one read, are counted as
misreads and make the measured rate too high. The correction is a ratio between two rates measured
on the same reads, so those sites raise both. On HG002 the correction measured at 3 reads a
position was within 10% of the one at 30 wherever a class had 50 mismatches in a quality band; on
tomato, libraries at 4 to 8 reads gave the same corrections as libraries at 14 to 29 (both in
`runclass_shallow_2026-12-11.md` §3).

**Why measured per sample, not a fixed default.** The corrections differ between instruments by
more than their spread within one. A base of stated quality 20 to 24 extending a run of 4 or 5 has
a correction of 4.7 on the GIAB trio's HiSeq 2500 reads, 1.2 on tomato's reads and 3.9 on the 1000
Genomes NovaSeq reads; above quality 30, a run of 6 or more is 1.1, 3.4 and 8.0. Within the 73
NovaSeq lanes the spread was a factor of 1.1 to 1.35. A fixed default would charge one instrument
another's errors (report §4).

**What it approximates.** A base that extends a run is more likely to be wrong *toward the run's
base*; charging it a larger error for every alternative also makes a correct run base slightly
cheaper to dismiss.

## 4. Across the range of inputs

- **One sample.** The table needs nothing but the sample's own reads, so one sample is recalibrated
  exactly as a sample in a cohort.
- **Thousands of samples.** Each sample's first pass is independent and costs the same; nothing
  grows with the cohort.
- **3 reads a position.** Below 15 reads the stated qualities are kept. Nothing was measured below
  15 with the read filter; the decision (§5) rests on the fact that the old scale's factor of about
  5 comes from reads the filter removes, which are present at every depth. The run classes are
  corrected at every depth (§3.5); at 3 reads over the first pass's 10 Mb, a read group has
  several hundred mismatches or more in each class. Below about 1 read a position, or on a small
  panel, a class may fall short of 100 and is then not corrected.
- **Many read groups in one sample** (hundreds of lanes). A read group too sparsely counted for a
  table of its own keeps its stated qualities (§3.3, step 2), and takes the run classes' corrections
  measured on all the sample's read groups pooled (§3.5).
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
- **The run class** (§3.5): merged into `principled` on 2026-12-11 (`a83f4491`).
  Its application below 15 reads, measured on the sample's own reads rather than from a fixed
  default, is this branch's proposal (`runclass_shallow_2026-12-11.md`), awaiting the owner.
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
- **Depth below 15 reads with the quarter rule**: 10 reads was 0.12 units off on HG002 (§2.7), one
  sample; whether the 15-read rule could move to 10 is open.

## 8. How we know it works

- **Unit tests** for each rule: the other-differences count (a 3-base deletion is one difference; a
  read with 5 low-quality mismatches is kept, one with 3 high-quality mismatches is not), the drop
  rule, the cap, the curve and the pull toward it, the non-increasing errors, quality 0.
- **Against the prototype.** On the 9 tomato samples at 15 reads or more (the tenth gets the
  identity table), the table agrees with the prototype's
  sample-alone, full-depth rates (`tmp/en2_judge/rates/rf2hq.tsv`) within the difference expected
  from 10 Mb of blocks against every 40th base of 8 Mb.
- **Depth invariance.** HG002 thinned to 15, 30 and 60 reads a position against its 300: over the
  qualities with more than 1,000 counted mismatches, the mean signed difference from the 300-read
  table is within 0.1 Phred units (owner, 2026-12-10). A depth effect pushes every quality the same
  way and shows in the mean; counting noise, about 0.14 units at 1,000 mismatches, goes both ways
  and cancels in it. A criterion on each quality alone failed at 60 reads with no depth effect.
- **Calls.** The accuracy checks of the implementation plan's last milestone.
