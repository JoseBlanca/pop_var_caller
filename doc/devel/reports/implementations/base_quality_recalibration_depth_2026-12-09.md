# Base-quality recalibration: the tables across read depths, and on unbinned qualities (2026-12-09)

Milestone F of `doc/devel/ng/impl_plan/base_quality_recalibration.md`, on branch `bq-recal`. Two
questions, both measured on the laptop:

- **Does a sample's table depend on its depth?** It should not: the table measures the sequencer,
  and the sequencer does not know how deeply the sample was sequenced. The specification's criterion
  (§8) is agreement within 0.1 Phred units across depths at every quality with more than 1,000
  counted mismatches.
- **Do the curve and the non-increasing rule behave on unbinned qualities?** Tomato reads carry 5
  quality values; these HG002 reads carry 37.

## 1. Data and method

GIAB HG002, the benchmark file `HG002_reads_selected_1000_rg.cram`: 1,000 regions, 5.1 Mb, about
300 reads a position, one read group, stated qualities 5 to 41. `samtools view -s` thinned it to 15,
30 and 60 reads a position, keeping or dropping whole pairs; a second 15× copy used another seed.
The first pass (`examples/bq_recal_first_pass.rs`) ran on each copy. The regions total less than
10 Mb, so it read all of them. Outputs: `tmp/bq_f/tables.tsv`; comparison scripts
`tmp/bq_f/compare.py` and `tmp/bq_f/bias.py`.

The plan also names HG002 sequenced at 30× and the other two members of the trio. Neither is on the
laptop; the thinned copies stand in for them.

| Copy | Mean reads a position | Positions dropped as the sample's own variants | Bases counted | Mismatches counted | First pass |
|---|---:|---:|---:|---:|---:|
| 15× | 14.96 | 13,648 | 75.1 M | 161,596 | 9 s |
| 15×, second seed | 14.94 | 13,729 | 75.0 M | 159,802 | 9 s |
| 30× | 29.87 | 24,389 | 135.3 M | 279,933 | 14 s |
| 60× | 59.73 | 28,711 | 149.7 M | 307,910 | 18 s |
| 300× | 298.35 | 28,884 | 150.0 M | 309,073 | 61 s |

Both 15× copies fall just below the 15-read rule, so their tables keep the stated qualities. For
them the comparison below uses the measured rates, which the table would have used one tenth of a
read deeper.

## 2. Depth

**The criterion of 0.1 units is smaller than the counting noise it is applied at.** A quality with
1,000 counted mismatches has a measured Phred value uncertain by about 4.34/√1,000 = 0.14 units
(one standard deviation), from counting alone. Two independent measurements at that count differ by
more than 0.1 about 6 times in 10, at any depth. So the comparison below separates the two things a
difference can be: noise, which goes either way, and a depth effect, which goes one way.

Each depth against 300×, over the qualities with more than 1,000 counted mismatches at both:

| Depth | Qualities compared | Mean difference in measured Phred | Lower at this depth | Beyond 2 standard deviations of noise | Largest table difference |
|---|---:|---:|---:|---:|---:|
| 60× | 30 | −0.02 | 15 of 30 | 0 | 0.24 (quality 32) |
| 30× | 26 | −0.08 | 21 of 26 | 6 | 0.39 (quality 20) |
| 15× | 16 | −0.28 | 14 of 16 | 10 | (stated qualities kept) |
| 15×, second seed | 16 | −0.29 | 14 of 16 | 10 | (stated qualities kept) |

A negative difference means more errors measured at the lower depth. The differences are of measured
rates, before pooling; "beyond 2 standard deviations" uses the noise of the difference, from both
counts. The thinned copies are subsets of the 300× file and share reads with it, so the true noise
of a difference is somewhat smaller than this assumes, and the counts beyond 2 standard deviations
are if anything too low.

**Against the criterion as written, even 60× fails**: its table is more than 0.1 units from 300×'s
at 8 of 30 qualities (largest 0.24), with no depth effect behind it. 30× is more than 0.1 off at 10
of 26. Over all 37 qualities, including those with fewer than 1,000 mismatches, 30×'s table is on
average 0.14 units from 300×'s and at most 0.39.

- **60× agrees with 300× within noise.** Half the qualities are higher, half lower, none beyond 2
  standard deviations. This is expected: the first pass keeps at most 30 reads a position, so at
  60× and 300× nearly every position contributes 30 reads.
- **At 30× the rates are 0.08 units too high on average**, 21 qualities in 26 the same way.
- **At 15× they are 0.28 units too high**, 14 in 16 the same way; the two seeds agree within 0.01.

**Cause: the two-read rule drops more positions that are not variants as depth rises** (§6). A
first version of this report blamed the opposite case, heterozygous positions seen in one read only;
the truth set rules that out. Positions dropped: 28,884 at 300×, 28,711 at 60×, 24,389 at 30×,
13,648 at 15×. Over all qualities, mismatches per 10,000 counted bases are 20.6 at 60× and 300×,
20.7 at 30×, and 21.5 at 15×.

**Against the size of the correction.** The 300× table moves HG002's stated qualities by up to 6
units: 10 is charged as 14.7, 20 as 26.2, 30 as 33.6, 40 as 39.3. A sample at 15 reads with a
measured table would be 0.28 units from that, and one keeping its stated qualities is up to 6 units
from it (0.7 at quality 40, 6.2 at quality 20).

## 3. Unbinned qualities

At 300×, every quality from 5 to 41 had at least 548 counted mismatches; 30 of the 37 had more than
1,000. With this much data the pull toward the curve is small: where the measured rates are already
in order, the table is within 0.05 units of them (quality 10: measured 14.68, table 14.66; quality
29: 33.08 and 33.08; quality 34: 38.40 and 38.38).

**The non-increasing rule decides most of the table's shape.** At eight places the measured rate of
a higher quality is worse than that of the quality below it, and the rule pools them:

| Pooled qualities | Measured Phred | Table |
|---|---|---|
| 5, 6 | 7.17, 6.63 | 7.03 |
| 10, 11 | 14.68, 14.61 | 14.66 |
| 15, 16 | 19.77, 18.06 | 18.91 |
| 20, 21 | 26.55, 25.39 | 26.15 |
| 23, 24 | 28.75, 28.05 | 28.37 |
| 26, 27 | 30.17, 28.92 | 29.37 |
| 31, 32 | 35.44, 34.68 | 35.03 |
| 35 to 39 | 39.44, 38.71, 38.66, 37.71, 38.83 | 38.96 |

The reversals at 15/16, 26/27 and 35 to 38 are 1.2 to 1.7 units, many times the counting noise, and
they appear at every depth (`compare.py`'s output). They are the sequencer's: its quality 38 is
wrong more often than its quality 35. The table charges such qualities alike, which is what the
owner decided (§3.3, step 5).

## 4. Result

- **Against each other, the tables agree at 60× and 300×**, and lean toward more error at 30× (0.08
  units) and 15× (0.28). **Against the truth (§6), it is the deeper tables that are wrong**: the
  current drop rule removes real misreads, more of them at higher depth. A rule that also asks for
  the base in a quarter of the reads matches the truth within 0.1 units from 15× up.
- **The specification's criterion cannot be met as written**: at 1,000 mismatches, counting noise
  alone puts two measurements more than 0.1 units apart about 6 times in 10.
- **Unbinned qualities work**: the table follows the measured rates within 0.05 units where they are
  in order, and pools the sequencer's reversals.

## 5. A criterion that can be met

Recommended in place of §8's: **the mean signed difference from the deepest copy, over the
qualities with more than 1,000 counted mismatches, is within 0.1 Phred units.** A depth effect, such
as the two-read rule missing heterozygous positions, pushes every quality the same way and shows in
the mean; counting noise goes both ways and cancels in it. Under it, 60× (−0.02) and 30× (−0.08)
pass, and 15× (−0.28) fails, which the 15-read rule already allows for.

## 6. Against the truth: which positions the two-read rule drops

GIAB's HG002 truth set for these regions
(`benchmarks/human_genome_bottle/results/HG002_bottle_reference_1000rg.vcf.gz`: 6,848 SNVs, 4,168 of
them heterozygous, and 1,127 other variants) tells which dropped positions are real variants. A
temporary probe in the first pass logged, at every position showing a non-reference base, the reads
counted, the largest number of reads showing one non-reference base, whether the position was
dropped, and what it would add to the count if kept. A position counts as a real variant if it is a
truth SNV or lies within one base of a truth insertion or deletion. Scripts: `tmp/bq_f/join.py`,
`tmp/bq_f/rules.py`; the probe was removed afterwards.

**The sample's own variants are almost all dropped at every depth.** At 15×, 52 of the 6,848 truth
SNV positions escape the rule, and they add 52 mismatches to the 161,596 counted. At 300×, 6 escape.
Missed heterozygous positions do not explain the depth effect.

**Most dropped positions are not variants.**

| Depth | Dropped at a truth variant | Dropped with no truth variant | Their non-reference bases, per 10,000 counted bases |
|---|---:|---:|---:|
| 15× | 6,795 | 6,853 | 2.2 |
| 30× | 6,923 | 17,466 | 3.5 |
| 60× | 6,967 | 21,744 | 4.2 |
| 300× | 6,993 | 21,891 | 4.2 |

At most of them the same wrong base is in 2 of the reads counted, and rarely more than a few: at
300×, 14,554 show it in 2 reads and 2,004 in 5 or more. These are real disagreements with the
reference at positions where the sample has no variant, the kind the caller meets in its own reads.
Dropping them removes them from the count, and the more reads a position has, the more likely two of
them share such an error. So the current rule measures too little error, and too little by an amount
that grows with depth.

**The rate each rule measures.** The *truth rate* drops exactly the truth's variant positions and
counts everything else, with the same read rules. It is the target: it does not depend on depth.

Measured Phred, qualities below 20:

| Rule: drop a position when | 5× | 10× | 15× | 30× | 60× | 300× |
|---|---:|---:|---:|---:|---:|---:|
| it is a truth variant (the target) | 11.57 | 11.56 | 11.54 | 11.53 | 11.53 | 11.52 |
| one base in 2 reads (current) | 11.73 | 11.85 | 11.93 | 12.12 | 12.23 | 12.22 |
| one base in 2 reads and in at least 10% of them | 11.73 | 11.85 | 11.90 | 11.83 | 11.87 | 11.86 |
| one base in 2 reads and in at least 20% of them | 11.73 | 11.74 | 11.67 | 11.60 | 11.61 | 11.60 |
| one base in 2 reads and in at least 25% of them | 11.71 | 11.68 | 11.62 | 11.56 | 11.56 | 11.55 |

Measured Phred, qualities 20 and up:

| Rule: drop a position when | 5× | 10× | 15× | 30× | 60× | 300× |
|---|---:|---:|---:|---:|---:|---:|
| it is a truth variant (the target) | 36.55 | 36.57 | 36.55 | 36.56 | 36.48 | 36.49 |
| one base in 2 reads (current) | 35.88 | 36.64 | 36.76 | 36.88 | 36.85 | 36.88 |
| one base in 2 reads and in at least 10% of them | 35.88 | 36.64 | 36.74 | 36.74 | 36.68 | 36.70 |
| one base in 2 reads and in at least 20% of them | 35.88 | 36.56 | 36.62 | 36.62 | 36.55 | 36.56 |
| one base in 2 reads and in at least 25% of them | 35.85 | 36.45 | 36.52 | 36.56 | 36.49 | 36.50 |

(The 5× and 10× copies were thinned like the others, keeping 1/60 and 1/30 of the 300× file's pairs.)

- **The current rule is 0.4 to 0.7 units off at 30× and above**, measuring too little error.
- **With the 25% condition the rule is within 0.07 units of the truth from 15× to 300×**, in both
  bands. At 10× it is 0.12 off at qualities 20 and up; at 5× it is 0.7 off, measuring too much
  error, because at 5 reads a heterozygous position often shows its other base once.
- **Why 25% works.** A heterozygous position shows its other base in about half its reads, so it
  passes a 25% bar at any depth; an error shared by 2 of 30 reads is 7% of them and is counted.
  At 15 reads the bar is 4 reads, and a heterozygous position shows fewer than 4 of 15 about 2 times
  in 100.

This is one sample, from one sequencing run, with a truth set. The tomato cohort has no truth set,
and its rule was chosen against the cohort-based rate of spec §2.

## 7. The quarter rule adopted (owner, 2026-12-10)

The drop rule now also asks for the base in at least a quarter of the reads
(`MIN_VARIANT_SHARE_OF_READS`, spec §3.2 step 3). The first pass's real tables, rebuilt on the same
copies (`tmp/bq_f/tables_quarter.tsv`), each against 300×, over the qualities with more than 1,000
counted mismatches at both, by the criterion the owner approved (spec §8: the mean signed difference
within 0.1 Phred units):

| Depth | Qualities compared | Mean difference | Lower at this depth | Positions dropped |
|---|---:|---:|---:|---:|
| 15× | 17 | +0.03 | 9 of 17 | 7,736 |
| 15×, second seed | 17 | +0.02 | 8 of 17 | 7,772 |
| 30× | 29 | +0.02 | 13 of 29 | 7,295 |
| 60× | 32 | +0.01 | 14 of 32 | 7,240 |
| 300× | | | | 7,190 |

Every depth passes, 15× included. The positions dropped no longer grow with depth, and they number
about what the truth set holds (6,848 SNVs and 1,127 other variants). The code-quality oracle,
rerun with the rule, still finds the two calling routes in agreement, and its calls move from
main's by about what Milestone E reported (tomato63: 5,218 records against main's 5,192, where E had
5,219).
