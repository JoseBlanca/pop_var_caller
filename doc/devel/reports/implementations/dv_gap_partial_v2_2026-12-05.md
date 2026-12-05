# Soft-clipped bases at medium indels: the review's fixes (dvgap-partial-v2, 2026-12-05)

*Branch `dvgap-partial-v2` from 68f7fed0 (`dvgap-partial`). It answers the review
`doc/devel/reports/reviews/code_review_fix2_partial_2026-12-05.md`; the rule itself and its
measurements are in `doc/devel/reports/reviews/dv_gap_partial_2026-12-04.md` (variant 5 there).
Every number below was measured on the laptop with 4 threads. HG002 chromosome 20 at 30×,
one sample: a fact about high coverage and one sample, not about the range the caller is for.*

## 1. What changed

**The rule is the one 68f7fed0 measured as variant 5, now alone, switched by configuration,
and on by default on this branch.** At a generic locus where one allele is at least 10 bases
longer or shorter than the reference, and a read of this sample crossed the whole locus showing
that allele, the walk counts the soft-clipped bases of the reads that stop inside the locus, and
adds the reads whose soft clip alone reaches into it. Those reads stay *partial* observations,
and the existing partial-read rule judges them at calling. The module notes of
`src/locus_generation/pileup/partial_rescore.rs` describe the rule and its guards.

- **Deleted:** variants 1, 2, 3, 4 and 6, the pair-HMM (scoring each read against the
  candidate haplotypes), the counters and their log line. About 1,000 lines of source.
- **Switch:** `clipped_partials_min_indel_len: Option<u32>` on `WalkerConfig` and on
  `PileupGeneratorConfig`; `None` is off. The default is 10 bases. **`PVC_EXP_PARTIAL=0` turns
  it off** for the run; unset, or any other value, leaves it on. `PVC_EXP_PARTIAL_MIN_LEN` is
  gone. With the rule off the output is byte-identical to ef721367 on chromosome 20 (§3).
- **Tests** can turn the rule on and off through `WalkerConfig`, so the rule now has 12 tests
  through the walker (`src/locus_generation/pileup/clip_evidence_tests.rs`) besides the unit
  tests of its helpers.

## 2. The review's findings

Each fixed finding has a test, and each test was checked to fail with its fix removed.

| Finding | Status | Test |
|---|---|---|
| 1. The two mates of one fragment both extended | Fixed: of two mates folded as partial reads, only the one whose kept bases have the higher lowest quality is extended (the lower read id on a tie) | `of_two_mates_stopping_in_the_locus_only_one_is_extended` |
| 2. An extended read keeps the error of its aligned bases | Fixed: the error is the worse of the walk's and the one minted from the kept bases, clip included | `a_partial_read_extended_by_a_low_quality_clip_takes_the_clips_error` |
| 3. The rule has no test | Fixed: the 12 walker tests (§1) | — |
| 4. Results depend on where regions are cut | Fixed, both edges (below) | `a_locus_at_a_region_edge_is_judged_as_without_the_cut`, `a_read_ending_before_the_region_is_kept_for_its_clip_and_not_admitted`, `the_query_reaches_back_by_the_clip_limit_only_under_the_clip_rule` |
| 5. Needs a crossing read of the same sample | Not fixed, as asked: stated in the module notes as a limit at one shallow sample and for shallow carriers in a cohort | — |
| 6. A soft clip behind a hard clip misplaced | Fixed: hard clips are looked through | `a_leading_soft_clip_behind_a_hard_clip_is_laid_before_the_alignment` (the review's test) |
| 7. Clipped bases between alignment and locus unchecked | Fixed: they must equal the reference | `a_clip_wrong_before_the_locus_is_not_added` |
| 8. Kept reads pruned only from the front, for every open record | Fixed: only reads with a soft clip are kept, each pruned as soon as no held or open locus can use it | `a_kept_read_is_forgotten_once_no_locus_can_use_it` |
| 9. Clip-only reads bypass the read cap | Fixed: a locus where the cap set reads aside gets no read from its clip alone | `a_capped_locus_gets_no_clip_only_read` |
| 10. A new `Vec` per held locus | Fixed: the walk passes an iterator, and the per-locus working memory lives in a scratch kept across loci | — (no behaviour to test) |
| Nits | Fixed: the std `f64::ln` went with the pair-HMM tests; stale doc comments on `Anchor`, the chromosome flush and the two helpers no longer test-only rewritten; `GAP_OPEN` deleted with the pair-HMM | — |

**Finding 4, the two edges.** The reads a locus is judged with no longer depend on the cut, as
long as no clip reaches further than `CLIP_REACH_LIMIT`, 300 bases (longer than any short read):

- *A region's end.* A qualifying locus is held until the walk is 300 bases past its last base,
  and a region's walk does not stop while it holds one. The region's existing halo (5,000 bases
  past its end) supplies the reads.
- *A region's start.* Under the rule the read source is asked for reads from 300 bases before
  the region. A read ending before the region is not admitted to the walk: it takes the read id
  and fragment id it would have had, and is kept only for its clip. Reads that cannot reach the
  region, by alignment or by right soft clip, are dropped before they are prepared, so the
  widening costs nothing for the other reads.

The hold length was 68f7fed0's longest read admitted so far, which depended on what the walk had
seen before; it is now the fixed 300.

**One import moved.** 68f7fed0 had the walk import two sequence comparisons from the calling
module, which closed a cycle between modules and failed `tests/module_architecture.rs`. They now
live in `locus_generation`, and calling imports them from there.

## 3. Chromosome 20 at 30×

vcfeval with the genotype required to match, over the confident regions
(`scripts/research/dv_gap_longrep/score_chr20.sh` on branch `dvgap-longrep`). *False* are
records pvc wrote that the truth does not have; *missed* are truth records pvc did not reproduce.

| Build | SNP false | SNP missed | Indel false | Indel missed |
|---|---|---|---|---|
| ef721367 (baseline) | 302 | 493 | 105 | 163 |
| 68f7fed0, `PVC_EXP_PARTIAL=5` | 302 | 493 | 103 | 151 |
| v2, rule on (default) | 302 | 493 | 103 | 151 |
| v2, `PVC_EXP_PARTIAL=0` | 302 | 493 | 105 | 163 |

By indel length (false / missed), v2 and 68f7fed0 agree: 1 base 40/41 in all three; 2 to 9 bases
56/69 at the baseline and 54/68 with the rule; 10 bases or more 11/53 and 11/42.

**The fixes do not move these numbers.** Between 68f7fed0 and v2, 96 records of 104,337
differ in genotype or phase. 93 are phasing only: a phase block written 1|0 instead of 0|1, or a
genotype phased in one and unphased in the other. The fragment ids shift by one for every read
kept only for its clip, and phasing follows them. The other 3 are genotype changes inside
dinucleotide repeats (chr20:33,643,752, 35,086,531 and 56,281,795), none at a truth-scored
difference. Most other records differ only in the last digit of a fitted annotation such as
`PARALOG_POST`: the parameter fit reads every locus, so any change in the partial rows moves it
slightly.

**With the rule off, v2's VCF is byte-identical to the baseline's.**

## 4. Cost

Instructions retired and peak memory from `/usr/bin/time -l`. Two runs of the same binary agree
to 0.05% in instructions; CPU seconds varied by up to 40% between runs because other work shared
the laptop, so they are not used here.

| Build | Instructions (10¹²) | vs baseline | Peak memory |
|---|---|---|---|
| ef721367 | 2.145 | — | 172–174 MB |
| 68f7fed0, rule off | 2.192 | +2.2% | 172 MB |
| 68f7fed0, rule on | 2.196 | +2.4% | 171–172 MB |
| v2, rule off | 2.188 | +2.0% | 172–173 MB |
| v2, rule on | 2.244 | +4.6% | 172–173 MB |

**Two percent of the cost is there with the rule off, and it is 68f7fed0's, not v2's**: both
branches' off arms write the baseline's bytes and cost 2.2% more instructions. Where it comes
from was not looked for; the walk's closing of records was restructured in 68f7fed0 to route
every closed locus through the hold.

**The rule itself costs 2.6% in v2 against 0.2% in 68f7fed0** (each against its own off
arm), and peak memory does not change. Where the extra 2.4 points go was not profiled. The likely
cause is the region-start fix: every region now asks the read source for 300 more bases on its
left, about 60 reads at 30×, which the source hands out again for every region before they are
dropped as unable to reach it. Dropping them before preparation, and pruning kept reads only
when one has become useless, brought the rule's cost from 5.3% to 2.6%; the reads are still
decoded and copied out of the source. If the cost matters, the next step is to drop them inside
the source, or to widen only the regions that can need it.

## 5. For the coordinator

- **Turning it off:** `PVC_EXP_PARTIAL=0`. On is the default; the old `PVC_EXP_PARTIAL=5` also
  runs it on.
- **The 2% off-arm cost** inherited from 68f7fed0 is worth finding before the rule becomes main's
  default (§4).
- **Psps do not record that the rule was on.** Psps written with and without it can be mixed in
  one cohort without a warning (review, question 2). Recording the setting in the psp header, or
  bumping the format's minor version, is a decision for the merge.
- **The 10-base threshold was not swept.** The 2–9-base class improves too (errors 125 to 122 on
  chromosome 20), so a lower threshold may be worth measuring.
- **Clippy** reports three warnings, all in `src/read/shift_check.rs`, which this branch inherits
  from ef721367: two uses of std `powf`/`log10` that `clippy.toml` refuses (they can round
  differently on macOS and Linux) and one function with eight arguments.
