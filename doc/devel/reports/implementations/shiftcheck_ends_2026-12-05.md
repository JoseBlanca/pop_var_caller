# The repeat-shift check no longer moves a read's end base alone

Branch `shiftcheck-ends`, from `main` ea0203c4. Fixes finding 4 of
`doc/devel/reports/reviews/code_review_reads_regions_cli_2026-12-05.md`.

## What was wrong, and what changed

The repeat-shift check (`src/read/shift_check.rs`, design in
`doc/devel/reports/reviews/dv_gap_dvgap-snp_2026-12-03.md`) caps the base quality of mismatches
that a read would not have if part of it were moved one or more repeat copies along the
reference. It searched every split of the read, so the "part" could be the read's last base
alone, or its first. Any one base matches the reference at a given shift one time in four, and
the check tries 120 shifts (up to 60 bases either way), so some shift nearly always explains a
mismatch on an end base. In random sequence with no repeat, a true SNP on a read's end base was
capped from 35 to 20 in 457 reads of 4,000.

**The moved part now has to span at least eight aligned bases** (`MIN_SHIFTED_SPAN`). Nothing
else changed. Inside a tandem array this costs little: the moved part can run back through the
array, which fits the shifted reference along its whole length, so it reaches eight bases even when
the read ends one base past the copy that differs.

## Why eight

A stretch of `n` bases matches one shifted copy by chance with probability 4⁻ⁿ, so some shift
among the 120 explains it with probability about 120 × 4⁻ⁿ. Each base added to the floor makes a
chance match four times rarer:

| floor (bases) | 4 | 6 | 7 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|
| chance a read end is explained, 120 × 4⁻ⁿ | 47 in 100 | 3 in 100 | 7 in 1,000 | 2 in 1,000 | 1 in 10,000 | 7 in 1,000,000 |

The floor's cost is on the other side: a read that really is placed a copy off but whose
differing copy lies within a few bases of the array's start has a short moved part, and a longer
floor misses it. Both sides were simulated in the module's tests (`span_tables`, which prints the
tables below; `cargo test --lib read::shift_check::tests::span_tables -- --ignored --nocapture`).

**True SNPs capped, of 4,000 reads of 150 bases from random sequence**, the SNP at the given
offset from one end (alternately the first and the last base), prior Phred 60. Floor 1 is the
check as merged; the counts at floor 1 reproduce the reviewer's (457 and 134).

| offset from the end | floor 1 | 4 | 6 | 7 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|---|
| 0 (end base) | 457 | 183 | 60 | 20 | 6 | 0 | 0 |
| 1 | 134 | 73 | 34 | 20 | 9 | 1 | 0 |
| 2 | 25 | 20 | 11 | 10 | 5 | 0 | 0 |
| 3 | 8 | 8 | 6 | 5 | 3 | 1 | 0 |
| 5 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 8 or 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The floor-8 count on the end base, 6 in 4,000, is what 120 × 4⁻⁸ predicts (7); at floor 6 the
prediction is lower than 120 × 4⁻⁶ because the check's cheap pre-test also rejects some.

**Reads placed a copy off, still caught.** 2,000 random arrays (unit of 2 to 30 bases, 3 to 8
copies, one copy differing at one base), a haplotype lacking the first copy, and a read of 150
bases written against the reference without the gap and ending the given number of bases past the
differing base. Count of reads with a base capped:

| read ends past the differing base | floor 1 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|
| 0 bases | 1,782 | 1,769 | 1,747 | 1,678 (94%) | 1,577 (88%) | 1,480 (83%) |
| 1 | 1,763 | 1,759 | 1,755 | 1,718 (97%) | 1,634 (93%) | 1,534 (87%) |
| 2 | 1,772 | 1,771 | 1,769 | 1,756 (99%) | 1,687 (95%) | 1,589 (90%) |
| 4 | 1,811 | 1,811 | 1,811 | 1,808 | 1,783 | 1,708 |
| 8 | 1,876 | 1,876 | 1,876 | 1,876 | 1,876 | 1,860 |

(Percentages are of floor 1.) Eight is where the two sides meet: true SNPs on the end base are
capped 6 times in 4,000, a seventy-fifth of before, while at least 94 in 100 of the misplaced read
ends the check caught are still caught. Ten removes the last few chance caps but loses up to 12 in
100 of the misplaced ends. The choice rests on this argument and simulation; the real data below
cannot separate 4, 6, 8 and 10.

## Measured on real data

All runs on the laptop, 4 threads, `call-from-alignments --defaults --call-satellites`, scored by
RTG vcfeval with the genotype required to match. "Off" is `main` with `PVC_SHIFT_PRIOR_PHRED=off`,
the check's experiment switch. Floors 4, 6 and 10 were run from one build with a temporary
override (`PVC_SHIFT_MIN_SPAN`, not committed); floor 1 from that build gave a VCF identical to
main's at 30x.

**HG002 tandem-repeat benchmark** (`tmp/dv_gap/`, 23,511 truth SNPs, 12,168 indels, inside the
TR regions). False / missed; tracts right, homopolymer and period 2+, of 4,074 and 3,510.

| run | 30x SNP | 30x indel | 10x SNP | 10x indel | tracts 30x | tracts 10x |
|---|---|---|---|---|---|---|
| off | 961 / 10,821 | 1,312 / 2,133 | 1,104 / 12,883 | 1,742 / 4,426 | 3,729, 3,069 | 3,064, 2,510 |
| main (floor 1) | 725 / 10,922 | 1,275 / 2,128 | 894 / 12,931 | 1,707 / 4,422 | 3,729, 3,070 | 3,064, 2,510 |
| floor 4 | 725 / 10,922 | 1,275 / 2,128 | 894 / 12,931 | 1,707 / 4,422 | 3,729, 3,070 | 3,064, 2,510 |
| floor 6 | 725 / 10,922 | 1,275 / 2,128 | 894 / 12,931 | 1,707 / 4,422 | 3,729, 3,070 | 3,064, 2,510 |
| **floor 8** | **727 / 10,922** | **1,275 / 2,128** | **894 / 12,931** | **1,707 / 4,422** | **3,729, 3,070** | **3,064, 2,510** |
| floor 10 | 727 / 10,922 | 1,275 / 2,128 | 894 / 12,931 | 1,707 / 4,422 | 3,729, 3,070 | 3,064, 2,510 |

The check removed 236 false SNPs at 30x and 210 at 10x; floor 8 keeps 234 and 210 of them.
Against main, floor 8 changes 71 records at 30x: 64 only in QUAL, which rises at 62 (the read-end
caps it no longer makes were on true variants' reads); 3 change phase; one record at QUAL 14 goes
and three at QUAL 7, 9 and 21 appear, two of them the extra false SNPs. At 10x it changes 25
records, all only in QUAL, 23 upward.

**Whole chr20, 30x** (`pop_var_caller-dvgap-longrep/tmp/rick/chr20/`, 71,333 truth SNPs, 11,256
indels in the confident regions):

| run | SNP false / missed | indel false / missed |
|---|---|---|
| off | 315 / 491 | 105 / 160 |
| main (floor 1) | 302 / 493 | 105 / 163 |
| floor 6 | 302 / 493 | 105 / 163 |
| **floor 8** | **302 / 493** | **105 / 163** |
| floor 10 | 302 / 493 | 105 / 163 |

On chr20 floor 8 changes 127 records against main: 122 only in QUAL, 118 of them upward; 3
change phase; one SNP at QUAL 5 goes (chr20:20,314,686 A>C) and one at QUAL 11 appears
(chr20:17,923,370 G>C). No scored count moves. So the chance caps the review found were real but,
at these depths, never decided a call alone; they lowered QUAL.

Run time and memory did not change measurably (the floor adds two integer comparisons per split;
timings on the shared laptop varied more between repeats of one run than between arms).

## Tests and checksums

- `read::shift_check`: three new tests. `a_true_snp_on_a_read_end_in_sequence_without_repeats_is_almost_never_capped`
  is the reviewer's probe turned into an assertion: at floor 1 more than 300 of 4,000 end-base SNPs
  are capped, at the floor at most 12 at offsets 0 to 3 and none at 75.
  `a_read_ending_on_the_other_copys_base_is_still_capped` and
  `read_ends_a_copy_off_in_arrays_are_capped_nearly_as_often_as_with_any_span` pin the intended
  case: a read ending on the differing base is capped, and over random arrays the floor keeps at
  least 90 in 100 of floor 1's catches at every overhang from 0 to 4. The four existing tests pass
  unchanged. `cap_shift_explained_bases` takes the floor as an argument so the tests can compare.
- `cargo test --lib --tests`: 5,454 pass, none fail. Clippy: no new warning; the three in
  `shift_check.rs` (too many arguments, `powf` and `log10`) were on main and are fixed on branch
  `review-fixes-2026-12-05`, whose line-246 edit this branch does not touch.
- **The six cross-platform checksums moved, back to the values they had before the check was
  merged** (`fa13b81c^1`), byte for byte. The fixture writes its shortened tract with the gap, so
  none of its reads is placed a copy off: every cap the check made there was a chance explanation
  of fewer than eight bases, the defect itself. (The check's own commit, 642389dd, attributed them
  to the shortened tract.) Re-recorded on macOS only, with a note on each constant.
  `scripts/promote_ng_oracle.sh` (the tomato cohort) has not been run, for this change or for the
  check itself.

## Range and risks

- The floor is a per-read rule with no depth or cohort input; it behaves the same from one sample
  to thousands. Its effect is largest where one capped read matters most, at low depth; neither
  benchmark here goes below 10x.
- Low-complexity sequence that is not a tandem array (for example a stretch rich in one base) makes
  chance matches commoner than 4⁻ⁿ; the random-sequence figures are a lower bound there.
- A real misplacement whose moved part is shorter than eight bases is no longer capped: an array
  whose differing copy sits within a few bases of its start, read by a read ending right there.
  The simulation puts this at 6 in 100 of the end-on-the-base cases and under 1 in 100 four bases
  further.
- Still to check on rick, as for the check itself: the tomato oracle, `stutter_sim`, the panel and
  the trio.
