# Read misplacement term, second version (branch `dvgap-misplace-v2`), 2026-12-05

*Review fixes for the read-misplacement term ("fix 1" of the genome-wide DV-gap analysis), on top of
05942285. Review: `doc/devel/reports/reviews/code_review_fix1_misplace_2026-12-05.md` (main checkout).
Design and genome-wide measurements of the first version:
`doc/devel/reports/reviews/dv_gap_dvgap-misplace_2026-12-04.md`.*

## What changed, in one paragraph

The term is now always on and has one form. It gives each read a probability of having been placed
here from another copy of its sequence, and charges the read that probability instead of its mapping
error wherever it is the larger. Version 2 changes four things:

- A read that starts before a segment is now judged with the reads to its left, so it is charged the
  same wherever the genome is cut into segments or regions.
- The probability is computed in log space, so it can no longer overflow.
- A read that comes after a long stretch without reads no longer stretches the look-ahead's column
  table across that stretch. This is the likely cause of the extra half gigabyte measured on
  chromosome 1.
- The experiment's switches (`PVC_MISPLACE` and `PVC_MIN_MAPQ`) and every alternative form that only
  they reached are gone.

On chromosome 20 at 30x the calls are those of 05942285: the same sites, genotypes and error counts,
with small QUAL and PL changes at 161 records. The term costs 2 in 100 more instructions than in
05942285.

## The findings and what was done

| finding | status | test |
|---|---|---|
| 1 (Major) A read straddling a segment's start was charged from truncated columns | fixed | `a_read_straddling_a_segment_start_is_charged_as_in_the_whole_walk` (generator; fails with the left widening removed), `a_straddling_read_is_charged_the_same_whichever_segment_streams_it` (look-ahead) |
| 2 (Major) Several hundred unexplained differences overflowed to NaN, which `max` dropped | fixed | `a_long_misplaced_read_is_charged_not_forgiven`, `a_nan_misplacement_is_charged_as_certain_not_dropped` |
| 3 (Major) The look-ahead had no unit tests | fixed | release order, held-until-past-its-end, columns kept for the next read, the hold cap, `explained` |
| 4 (Major) Switches, unused forms, Linux checksums | switches and forms removed; checksums re-recorded on macOS; Linux not checked | — |
| 5 (Minor) MAPQ already accounts for the mismatches | assumption stated in the module doc; model unchanged | — |
| 6 (Minor) Diploid column test with θ = 1 in 1,000 | limit stated in the module doc; model unchanged | — |
| 7 (Minor) Spare buffers and queue never shrunk | fixed | `a_reset_gives_back_what_a_deep_pileup_grew` |
| 8 (Minor) `PVC_MIN_MAPQ` ignored a bad value | gone with the switch | — |
| 9 (Minor) `PLACED_ERROR` untied to `DEFAULT_ERROR_RATE` | tied by a test | `the_misplacement_terms_placed_read_error_is_the_default_error_rate` |
| Nits | duplicate binomial table, broken doc links, `BALANCED_SHARE` removed or fixed | — |
| New: the column table stretched across read-free stretches | fixed | `a_read_after_a_long_stretch_without_reads_does_not_stretch_the_columns` (fails with the fix removed) |

### Finding 1: reads to the left of a segment

**The problem.** The look-ahead judges a read's differences by the other reads covering the same
positions. The cursor used to be asked only for reads reaching the segment. So for a read that starts
before the segment, the positions left of the segment held only the few reads that also reached the
segment. In the review's example such a read was charged 1.22 in 1,000 instead of 1 in 1,000. This
happens at every generic segment that follows a repeat segment, and at every `--regions` start.

**The fix.** The cursor is now asked for `max_record_span` (5,000 bases) more on the left as well.
Reads that end before the segment are added to the look-ahead's columns and never reach the walk, so
the walk is given exactly the reads it was given before. Two more choices:

- **Only the left reads that matter are prepared.** The reads arrive in start order, so the first read
  that reaches into the segment fixes the leftmost position anything will be judged on. Left reads
  ending before that position are dropped without preparation, and the buffer of left reads never
  holds more than the depth at one position.
- **Why not carry the columns from one segment to the next instead.** That helps only when two
  generic segments are next to each other on one walk. It does not help after a repeat segment, whose
  reads the generic stream never sees, nor at a `--regions` start.

The result is exact for every straddling read that starts within 5,000 bases of the segment. A read
starting further out has its columns before that point filled only by the reads that reach them. Two
cases still depend on where the stream began:

- the hold cap, which only binds in pileups 20,000 reads deep;
- the right end of the halo, which the walk stops short of.

Cost: about 2 in 100 more instructions than 05942285 on chromosome 20 at 30x (table below).

### Finding 2: log space

`ln P(misplaced)` is now `−ln(1 + e^(−ln odds))` for positive log odds and
`ln odds − ln(1 + e^(ln odds))` otherwise. Neither exponential can overflow. A read with 450
unexplained differences over 15,000 bases is now charged one half, not nothing. As a second line of
defence, a NaN reaching the charge is treated as certain misplacement (`ln 1 = 0`, which the
likelihood caps at one half). A debug assertion also catches it.

### Finding 3: tests over a hand-built stream

The five tests the review asked for are in `read::misplacement::tests`. One of the review's suggested
cases was wrong: **a difference shown by 3 of 30 reads is not a call under the column test.** The
heterozygote's `0.5^30` loses to three errors at 1 in 3,000 each, by about 3.7 in natural log. 4 of 30
is a call, and the test uses that.

### Finding 4: one form, no switches

The following are removed:

- `PVC_MISPLACE`, `parse_model` and `Form::PerMismatch`;
- the rules `SecondRead`, `ColumnCall`, `WeightedColumnCall`, `BalancedColumnCall` and `Nothing`;
- the weighted tallies, `count_indels`, the balanced confirmation chance and `BALANCED_SHARE`;
- `PVC_MIN_MAPQ`: `src/read/filtering.rs` is back to ef721367.

The laziness test now asserts at most 3 reads pulled, with no environment check.

**No off arm was added.** A configuration value would need a CLI flag to be usable for measuring,
which is more than trivially cheap. The off arm is ef721367 itself. On chromosome 20 it is also
reproduced exactly by the 05942285 binary run with `PVC_MISPLACE=off`, which is what the table uses.

**Checksums.** `OF_21_SAMPLES_FITTED_PARAMETERS_MD5` and `OF_21_SAMPLES_CALLS_MD5` moved. They were
re-recorded on macOS arm64 only, and the old values are kept in the doc comment.
`WITH_ERRORS_*` did not move. **Linux has not been checked.**

### Findings 5 and 6: assumptions stated, model unchanged

The module doc now says two things:

- **MAPQ is treated as a prior that the mismatches update.** Strictly, the aligner's MAPQ already
  accounts for those mismatches. The term is built this way on purpose, because MAPQ is far too
  confident in segmental duplications. The alternative `10^(−MAPQ/10) + π·LR(k)` has not been
  measured.
- **The column test is diploid, with a heterozygosity of 1 in 1,000,** whatever the run declares.
  The module doc says which way that biases a tetraploid and a high-diversity species.

No test showed a defect, so neither was changed.

### Finding 7 and the source of `MAX_HELD_READS`

- **Spare buffers.** These are emptied buffers kept from released reads so the next read needs no
  allocation. There are now never more than 256 beyond the reads held.
- **Reset.** A reset shrinks the queue, the column table and the spare buffers back to that size.
- **`MAX_HELD_READS` = 20,000 now has a stated source: memory.** That is about 22 MB a sample at
  1.1 KB a 148-base read. A forced release in a pileup that deep decides from columns already
  thousands of reads deep, where a call does not depend on the reads still to come. It is below the
  walker's own ceiling of 32,768.

## The extra memory on chromosome 1

The coordinator measured, on rick with a CRAM at 8 threads, whole chromosome 1 at a peak of 557 MiB
with ef721367 and 1.0 GiB with 05942285. The 1.5 Mb around the deepest pileup alone differed by only
486 against 526 MiB.

**A likely cause is in the look-ahead, and it is not a pileup.** In 05942285 a new read was added to
the columns before the held reads ending before it were released. The column table is one entry per
position from the oldest held read on, 16 bytes each in that version. So a read arriving after a long
stretch without reads, inside one segment, resized the table across the whole stretch. The table's
capacity was never given back until the chromosome's walk ended.

An assembly gap of 18 Mb, such as chromosome 1's at 125–143 Mb if region typing leaves it inside one
generic segment, rounds up to 2^25 entries: 537 MB. That is the size measured. Chromosome 20 has no
stretch like it. **This is a prediction, not a measurement:** the chromosome 1 bisection on rick should
find the extra in the quarter that holds the gap.

**Version 2 cannot do this.** A read arriving past the oldest held read's end now waits until the held
reads ending before it have been released. With nothing held, columns before a new read are dropped
before its own are added. This changes no charge, because the waiting read covers none of the released
reads' positions. The 21-sample checksums did not move with this change. The test feeds a read 2
million bases after the last one and checks that the table never spans more than 1,000 positions.
Without the fix it spans 2,000,100.

## Chromosome 20 at 30x

HG002, the chr20 benchmark BAM (`HG002.30x.seed42.bam`), `--defaults --call-satellites
--refine-genotypes off`, scored by vcfeval with genotype matching on the confident regions. Run on the
laptop one after another, with other agents loading it (load average 10 to 27), so wall time is noisy.
Instructions retired and peak memory are the figures to compare. "ef721367" is the 05942285 binary
with `PVC_MISPLACE=off`, which runs ef721367's stream exactly. One sample on one chromosome uses about
one core, so 4 and 8 threads give the same work.

| arm | threads | SNP false | SNP missed | indel false | indel missed | instructions | user CPU | max RSS | peak footprint |
|---|---|---|---|---|---|---|---|---|---|
| ef721367 | 4 | 302 | 493 | 105 | 163 | 2,145 G | 153 s | 172 MB | 139 MB |
| 05942285 | 4 | 270 | 494 | 105 | 163 | 2,453 G (+14 in 100) | 132 s | 173 MB | 139 MB |
| v2 | 4 | 270 | 494 | 105 | 163 | 2,507 G (+17 in 100) | 159 s | 187 MB | 138 MB |
| ef721367 | 8 | 302 | 493 | 105 | 163 | 2,146 G | 137 s | 173 MB | 136 MB |
| 05942285 | 8 | 270 | 494 | 105 | 163 | 2,456 G (+14 in 100) | 155 s | 173 MB | 136 MB |
| v2 | 8 | 270 | 494 | 105 | 163 | 2,509 G (+17 in 100) | 125 s | 182 MB | 136 MB |

Changes are against ef721367 at the same thread count. User CPU time moves by up to 30 in 100 between
identical work on this loaded machine, so read cost from the instructions. v2's maximum resident set
is 10 to 15 MB above the others, while its peak footprint (the memory the process itself dirtied, as
macOS counts it) equals theirs to within 1 MB. The gap in resident memory is not explained; the
cursor now keeps 5,000 bases more of reads between segments, about 1,000 reads at 30x, which is
1 to 2 MB, not 15.

The SNP and indel counts of v2 equal 05942285's. Of 103,994 records, the same sites carry the same
genotypes; 161 differ in PL or GQ and some more in QUAL by a few units. That is the left-context fix
at segment starts, plus the last bits of the log-space formula. No large move.

Chromosome 20 shows no memory difference between the arms, at 4 or 8 threads, or with a CRAM made from
the same BAM (8 threads: 231 MB off, 235 MB with 05942285). Chromosome 20 holds no read-free stretch
long enough to show the defect above, so it cannot confirm or rule out that defect. The counting
allocator (`tools/counting_allocator`) was not used: with no difference to find on chromosome 20, it
has nothing to attribute.

## What the coordinator has to decide or check

- **Linux checksums** for the two re-recorded 21-sample digests.
- **Chromosome 1 on rick with v2**, to confirm the memory cause. Expected peak: near ef721367's
  557 MiB.
- Whether the left widening's 2 in 100 more instructions is acceptable. The alternative, carrying the
  columns across adjacent segments, is cheaper but leaves every segment after a repeat segment, and
  every `--regions` start, judged on truncated columns.

## Files

- `src/read/misplacement.rs`: the model, the column test and the look-ahead (incoming read, context
  reads, buffer bounds), with its tests.
- `src/locus_generation/pileup/generator.rs`: `LeftContext`, the left-widened query, the stream
  restructured into raw read, sort, prepare and hold, and the straddling-read test.
- `src/parameter_estimation/mod.rs`: the `PLACED_ERROR` test.
- `src/read/filtering.rs`: back to ef721367.
- `src/cli/cross_platform_digests.rs`: two checksums re-recorded.
- Scratch: `tmp/chr20/` in this worktree (`run.sh`, `series.sh`, `series.log`, the runs).
