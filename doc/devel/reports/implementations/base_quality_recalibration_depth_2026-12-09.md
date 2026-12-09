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

**Cause: the two-read rule catches fewer of the sample's own variants at low depth.** A position is
dropped when one non-reference base appears in two reads. Where the sample is heterozygous and only
one read shows the other base, the position stays and that base is counted as a misread. Positions
dropped: 28,884 at 300×, 28,711 at 60×, 24,389 at 30×, 13,648 at 15×. Over all qualities, mismatches per 10,000
counted bases are 20.6 at 60× and 300×, 20.7 at 30×, and 21.5 at 15×. The specification's
tomato measurement found the same effect (§2.1) and set the 15-read rule because of it.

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

- **No depth effect from 60 reads up**, and at 30 reads a bias of 0.08 units, within the 0.1 the
  specification allows but measured as a lean rather than noise. At 15 reads, 0.28 units.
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
