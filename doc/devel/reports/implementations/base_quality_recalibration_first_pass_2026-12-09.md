# Base-quality recalibration, milestone C: the first pass

**Date:** 2026-12-09. **Branch:** `bq-recal`. Plan:
[`doc/devel/ng/impl_plan/base_quality_recalibration.md`](../../ng/impl_plan/base_quality_recalibration.md)
§4, milestone C. Spec: [`doc/devel/ng/spec/base_quality_recalibration.md`](../../ng/spec/base_quality_recalibration.md)
§3.1 and §3.2.

## What was built

`src/base_quality_recalibration/first_pass.rs`:

- `choose_blocks` places 100 blocks of 100 kb at random over the analysed regions, with a fixed
  seed; regions totalling 10 Mb or less are used whole.
- `measure_sample` walks the blocks with the sample's own cursor (the run's read filter), lines up
  each read's bases position by position, and hands each position to `tally_position`. Each read's
  differences from the reference are counted once, against the reference over its whole
  alignment.

Nothing in the caller calls it yet: applying the table is milestone D. The tool
`examples/bq_recal_first_pass.rs` runs it on alignment files and prints each read group's counts
and table.

## Review

A code review of the first pass found five defects, all fixed:

- A mapped read whose alignment covers no reference base (all soft clips) passes the read filter
  and crashed the pass in debug builds. It is now skipped; a test writes such a read to a BAM and
  fails without the fix.
- With a target list (an exome, a panel) totalling over 10 Mb, each block stopped at the end of
  its target, so 100 blocks held about 15 kb. Blocks are now laid along the regions placed end to
  end and continue into the next region, so they always hold 10 Mb (spec §3.2, revised).
- Regions just over 10 Mb fitted only about 75 randomly redrawn blocks. Blocks are now placed by
  random gaps between them, so 100 always fit.
- Each block evicted the reference bases its first reads needed; a 10 kb margin is now kept.
- The module text used *the walk* and *psp* undefined.

The tomato check below was rerun after the fixes: the output is byte-identical (the 8 Mb of
regions are read whole, and no tomato read covers no reference base).

## The check against the prototype

The 10 deepest tomato samples, over the benchmark's 80 regions (8 Mb, under 10 Mb, so every base
of them), with `tools/bq_recal/run_tomato_deep10.sh`; compared by
`tools/bq_recal/compare_first_pass.py` with the prototype's sample-alone, full-depth rates
(`tmp/en2_judge/rates/rf2hq.tsv` in the main checkout), which counted every 40th base.

- **Mean depth** agrees within 0.1 reads a position in every sample (14.2 to 28.8).
- **SRR7279513, at 14.2 reads**, gets the stated qualities, as the 15-read rule requires.
- **Per-quality rates** agree within 0.18 Phred units on average over the 50 sample-and-quality
  pairs (a rate about 4% apart), at most 0.61 units (SRR7279511, quality 36). The differences are
  about 1.3 times what the two counts' noise predicts (sum of squared z = 90 over 50 pairs; 6
  pairs beyond 2 standard deviations, against about 2.5 by chance). The first pass counts about
  37 times the prototype's bases, so the noise is almost all the prototype's.
- By quality, the mean difference is −0.03 to +0.03 units at qualities 14 to 27 and −0.11 to
  −0.12 at 32 and 36: there the first pass measures rates about 3% higher. The rules the
  prototype did not have (the read-end rule, first mate only, the caller's read filter in place of
  the prototype's NM-based one) are the candidates; none was measured separately.
- **The table** equals the measured rate within 0.01 units at every quality: with thousands of
  mismatches per quality, the pull toward the parabola moves nothing.
- **Time:** 3.1 to 7.2 s per sample for 8 Mb at 14 to 29 reads a position, one thread.

## The comparison

Phred values of the rates; difference = first pass minus prototype; z = difference divided by
the two counts' combined noise.

```
sample      kept   q  proto_phred  pass_phred  table_phred  diff(pass-proto)  z   pass/proto bases
SRR7279482   table  14       14.71       14.59       14.59        -0.12    -2.4      36.8
SRR7279482   table  21       22.94       23.14       23.14        +0.20    +0.7      37.1
SRR7279482   table  27       30.97       30.78       30.77        -0.19    -0.5      36.9
SRR7279482   table  32       34.35       34.52       34.52        +0.17    +0.6      36.8
SRR7279482   table  36       37.54       37.19       37.19        -0.35    -2.0      36.7
SRR7279485   table  14       13.49       13.55       13.55        +0.06    +1.4      39.0
SRR7279485   table  21       21.29       21.04       21.05        -0.25    -1.1      38.9
SRR7279485   table  27       27.61       28.00       28.00        +0.40    +1.3      38.9
SRR7279485   table  32       32.29       32.39       32.39        +0.09    +0.4      39.0
SRR7279485   table  36       36.45       36.09       36.09        -0.36    -2.0      39.0
SRR7279505   table  14       12.81       12.70       12.70        -0.11    -3.6      36.5
SRR7279505   table  21       20.26       20.14       20.14        -0.12    -0.8      36.3
SRR7279505   table  27       25.81       25.95       25.96        +0.14    +0.7      36.4
SRR7279505   table  32       31.22       31.21       31.21        -0.01    -0.1      36.4
SRR7279505   table  36       35.86       35.79       35.79        -0.07    -0.4      36.2
SRR7279506   table  14       12.58       12.59       12.59        +0.02    +0.5      38.2
SRR7279506   table  21       20.43       20.08       20.08        -0.35    -1.8      38.3
SRR7279506   table  27       25.69       25.84       25.84        +0.15    +0.7      38.4
SRR7279506   table  32       31.11       30.93       30.93        -0.18    -0.8      38.1
SRR7279506   table  36       35.48       35.50       35.50        +0.03    +0.1      38.0
SRR7279511   table  14       13.77       13.72       13.72        -0.05    -1.0      38.0
SRR7279511   table  21       21.19       21.45       21.45        +0.26    +1.0      38.3
SRR7279511   table  27       27.96       28.39       28.38        +0.43    +1.1      38.3
SRR7279511   table  32       32.48       32.50       32.50        +0.02    +0.1      38.1
SRR7279511   table  36       36.52       35.91       35.91        -0.61    -3.0      38.2
SRR7279512   table  14       12.70       12.65       12.65        -0.05    -1.4      38.8
SRR7279512   table  21       20.23       20.19       20.18        -0.04    -0.3      38.6
SRR7279512   table  27       25.78       26.10       26.11        +0.32    +1.4      38.7
SRR7279512   table  32       31.23       31.23       31.23        -0.01    -0.0      38.7
SRR7279512   table  36       35.67       35.71       35.71        +0.04    +0.2      38.7
SRR7279513 shallow  14       12.31       12.30       14.00        -0.01    -0.2      38.9
SRR7279513 shallow  21       19.52       19.37       21.00        -0.15    -0.9      38.8
SRR7279513 shallow  27       24.83       24.90       27.00        +0.07    +0.3      38.8
SRR7279513 shallow  32       30.79       30.23       32.00        -0.56    -2.4      38.7
SRR7279513 shallow  36       34.65       34.99       36.00        +0.34    +1.8      38.8
SRR7279514   table  14       12.97       13.01       13.01        +0.03    +1.0      39.1
SRR7279514   table  21       20.80       20.85       20.84        +0.05    +0.2      39.2
SRR7279514   table  27       27.13       27.03       27.04        -0.11    -0.5      39.3
SRR7279514   table  32       32.78       32.46       32.46        -0.32    -1.3      39.2
SRR7279514   table  36       36.71       36.62       36.62        -0.08    -0.4      39.1
SRR7279538   table  14       12.97       12.90       12.90        -0.08    -2.3      39.1
SRR7279538   table  21       20.15       20.52       20.51        +0.36    +2.0      39.3
SRR7279538   table  27       27.01       26.64       26.64        -0.38    -1.6      39.4
SRR7279538   table  32       32.70       32.39       32.39        -0.31    -1.2      39.3
SRR7279538   table  36       36.73       36.60       36.60        -0.13    -0.6      39.3
SRR7279543   table  14       13.40       13.37       13.37        -0.03    -1.0      36.1
SRR7279543   table  21       21.68       21.55       21.55        -0.13    -0.7      36.2
SRR7279543   table  27       28.54       27.98       27.99        -0.56    -2.5      36.1
SRR7279543   table  32       33.52       33.41       33.40        -0.12    -0.5      36.0
SRR7279543   table  36       37.16       37.28       37.28        +0.11    +0.7      35.9
```
