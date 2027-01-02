# Overlapping mates: one fragment, one observation

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `main` counts two overlapping mates as one read since 24fb193f (2026-12-20), written separately and with its own rule for mates that disagree. See [`todo.md`](../todo.md), topic 2.

*2026-12-07, branch `mate-overlap` from `lowdepth-gt` (007f8c1d). HG002 chromosome 20 at 3×, 10× and
30×, one sample, parameters fitted from each run; tomato, 63 accessions over 80 regions, thinned to
about 3× and at full depth. Scripts, tallies and runs under `tmp/` of the worktree.*

## Answer

**Two overlapping mates that read the same base are worth one read, at the better mate's quality,
and the walker now counts them so.** At true homozygous-reference positions of HG002 chromosome 20
at 30×, two overlapping mates both at Phred 30 or more read one same wrong base at **2,361 of 17.1
million pair-positions: 1.4 in 10,000, Phred 38.6**. Their summed quality claims Phred 72, and
independent errors would give 0.5 such positions in all. From both mates at Phred 13–19 up to both
at 30 or more, the pair's error is within about 1 Phred of the better mate's own quality (§1).

The walker used to keep both mates as reads, one with the summed quality and one at Phred 0. Calling
averages an observation's reads by the geometric mean of their errors, so a pair scored as two
independent reads at half the summed quality, and a library error copied into both mates counted
as two reads of evidence. Now the better mate stays and the other is dropped, for disagreeing pairs
too (§2).

**Effect, missed SNPs at candidate-main's false-SNP count** (vcfeval, genotype must match; the
`lowdepth-gt` column is the base this branch starts from):

| depth | candidate-main | `lowdepth-gt` | this branch |
|---:|---:|---:|---:|
| 3× (4,686 false) | 37,919 | 37,108 | 37,212 † |
| 10× (820 false) | 4,527 | 4,026 | **3,868** |
| 30× (138 false) | 547 | 582 | **566** |

† This branch makes only 4,465 false SNPs at 3×, so its whole curve sits below 4,686. At its own
4,465, `lowdepth-gt` misses 37,342: **130 more** than this branch.

Indels move by 2 to 33, all in this branch's favour: 6,770 / 1,472 / 144 missed against `lowdepth-gt`'s
6,803 / 1,475 / 146 at candidate-main's indel false counts (925 / 549 / 87).

At 10×, **all 130 of the false SNPs that were one fragment counted twice are gone**; 101 of the
other 106 in that list remain. Total false SNPs at 10× fall from 1,386 to 1,103.

**Tomato: no change at about 3×, a small rise at full depth that is not yet judged.** Heterozygous
calls inside the owner's homozygous blocks: 9,058 → 9,057 at about 3× (fitted), 17,964 → 18,039 at
full depth, where the calls used `lowdepth-gt`'s fitted parameters because the full-depth fit takes
over four hours here (§4). That fit was still running when this report was written.

**Cost: none measured.** Generating psps for 10 Mb of the 30× alignment, alternating the two
binaries three times each on a shared machine, took 52.6 and 52.2 CPU-seconds on average. psps are
0.4–2.6% smaller.

Commits: `5daa8a76` (the fix, tests, spec), and this report's commit.

## 1. What two agreeing mates are worth

**The question.** When two overlapping mates read the same base, how likely is that base to be
wrong? If their errors were independent, the chance would be the product of their two error
probabilities, which is what summing the Phred scores claims. A PCR or library error is made once,
in the molecule, and copied into both mates, so it is not independent.

**The measurement.** `tmp/bothwrong/bothwrong.py` walks the 30× (and 10×) alignment of HG002
chromosome 20. It keeps positions inside GIAB's confident regions and at least 10 bases from any
truth record, where the truth is the reference base. At every such position where both mates of a
pair (mapping quality 20 or more, primary, not duplicates) have an aligned base, it records both
qualities and whether each mate reads the reference. Pairs are binned by their two qualities.

| both mates at | pair-positions | both read one same wrong base | per 10,000 (Phred) | better mate's mean Phred | summed Phred | independence expects |
|---|---:|---:|---:|---:|---:|---:|
| Phred 30 or more | 17,116,417 | 2,361 | 1.4 (38.6) | 37.4 | 72.0 | 0.5 |
| one 20–29, one 30 or more | 1,086,376 | 296 | 2.7 (35.6) | 35.4 | 61.6 | 0.4 |
| both Phred 20–29 | 65,792 | 117 | 18 (27.5) | 27.5 | 52.1 | 0.2 |
| both Phred 13–19 | 3,644 | 52 | 143 (18.5) | 18.2 | 34.6 | 0.5 |

The 10× alignment gives the same rates to within a tenth of a Phred in the first three rows (784 of
5.7 million, Phred 38.6, in the first).

**These are errors of one fragment, not variants the truth set misses.** The wrong bases behind the
first three rows sit at 2,767 positions. At 2,541 of them (92 in 100) no read but the pair's own two
mates shows that base; 19 have six or more such reads, which are likely real.

**Against a single read.** Where a high-quality mate reads a wrong base, its mate nearly always
reads the same one: both mates at Phred 35–39, one wrong 48 times, both wrong and agreeing 1,007
times. The sequencing errors the qualities describe are rarer than claimed at high quality; what
remains is the error in the molecule, which both mates share. So a single read at Phred 37 and an
agreeing pair whose better mate is Phred 37 carry about the same evidence.

**The rule that follows.** The fragment counts once, at the better mate's quality. That needs no
new constant, and the quality is one a read arrived with, so the base-quality histogram and the
fit's calibration see an ordinary read (§3). A summed quality capped at a library ceiling of about
Phred 39 would fit the first row but overstate the second by 3 Phred, the third by 12 and the fourth
by 16.

**Disagreeing mates, for comparison** (from the same tally; one mate reads the reference, the other
not):

| qualities | disagreements (no ties) | better mate is the right one |
|---|---:|---:|
| one below Phred 13, other 30 or more | 37,480 | 998 in 1,000 |
| one 20–29, other 30 or more | 1,399 | 94 in 100 |
| both Phred 30 or more | 334 | 66 in 100 (219) |

The kept rule gives a disagreeing pair's better mate 0.8 of its quality: Phred 28–30 for a Phred 35
mate. That is right against a poor mate and far too confident when both mates are good, where
"quality of the better mate minus that of the other", the independent-errors answer, would be
closer (a disagreement is a sequencing error in one mate, so independence holds there). Disagreements
are rare, 48,766 in 18.9 million pair-positions, and this branch leaves the haircut as it was.

## 2. What changed

**In the walker** (`resolve_mate_overlap_at_pos`, `src/locus_generation/pileup/genome_walk.rs`):

| case | before | now |
|---|---|---|
| mates agree | both reads: one at the summed quality (cap 200), one at Phred 0 | the better mate, at its own quality; the other dropped |
| mates disagree | the better mate at 0.8 of its quality, the other kept at Phred 0 as an observation of its own base | the better mate at 0.8 of its quality; the other dropped |
| an indel at the position | the loser dropped | unchanged |

"Better" is the higher base quality; ties go to the first mate, then to the earlier start. A dropped
mate is barred from every record the position reaches, as an indel loser already was, because a
record several positions wide would otherwise fold it again at its next position. A record never
bars both mates of one pair: the better mate can change from position to position inside a wide
record, so the first mate barred stays barred and the other stands for the pair
(`bar_mate_overlap_loser`, `src/locus_generation/pileup/open_record.rs`).

**The defect, confirmed first.** `agreeing_overlapping_mates_count_as_one_read_at_the_better_quality`
failed on `lowdepth-gt` with `num_obs` 2 and a summed log error of −12.66 nats, Phred 55 for mates at
Phred 25 and 30: two reads at Phred 27.5. It now gives one read at Phred 30.
`disagreeing_overlapping_mates_leave_no_observation_of_the_losing_base` failed with a Phred-0
observation of the losing base. `a_pair_whose_better_mate_changes_inside_a_record_still_leaves_one_observation`
pins the bar rule.

**psp format 1.5.** The layout is unchanged, but a 1.4 psp counts an overlapping pair as two reads in
every count, so a run mixing old and new psps would mix two units. 1.4 psps are refused, as the
project refuses every earlier minor.

**Spec.** `locus_generation_pileup.md` §5 (the rule, and §5.1, why, with the table above) and §6's
note on read groups; `read_likelihoods.md` §3.2 (the histogram), amended 2026-12-07.

## 3. Every consumer of the counts

A dropped mate used to add one to `num_obs`, `num_fwd`, `placed_left` and the MAPQ moments, and
nothing to `q_sum` (Phred 0 is an error of one, whose logarithm is zero). `chain_ids` already named
the pair once. So at a position an overlapping pair covers, every count below falls by one per pair;
at the 30× SNP calls the mean `DP` falls from 28.67 to 28.40, at 10× from 10.08 to 9.98.

| consumer | what it reads | change |
|---|---|---|
| calling's likelihood (`calling/likelihood`) | `q_sum / num_obs` per observation, times `num_obs` | **the fix**: one read at the better quality, not two at half the sum |
| candidate selection and the merge's keep rule (`allele_candidates`, `MinAltReads`) | alternative reads against compared reads, floor of 2 | one fragment showing an allele is now 1 read, below the floor of 2 |
| VCF `AD` and `DP` | `num_obs` | count fragments, as `bcftools mpileup` does with overlap detection |
| allele-balance filter (`summarise_condition`, `artifact_correction`) | binomial on reads; its step gate on fragments (chain ids) | both now in fragments; before, the binomial counted mates beside a fragment gate |
| cohort merge (`cohort_merge/build.rs`) | one-record loci counted `num_obs`, multi-record loci chain ids | both now fragments; before, the two kinds of locus counted different units |
| parameter fit's census (`census/writer.rs`) | depth and errors from `num_obs`, quality from `q_sum` | fragments; the dropped mate's lone errors leave the census |
| base-quality histogram (`reported_base_qualities.rs`) | every read-position at its raw quality | **changed with it**: counted after the overlap rule, the kept mate only, at its raw quality, so numerator and denominator of the calibration count the same fragments |
| run misreads fit (`misread_after_runs.rs`) | reads through a run, split by strand | at overlapped positions one strand's mate is gone; an agreeing pair carries no misread, and a disagreeing one loses the worse mate's reading |
| walker column cap (`max_reads_per_position`) | contributors after the overlap rule | caps fragments, which its comment always claimed; the zeroed mate used to count |
| depth ceiling, calling-side read cap (`depth_ceiling.rs`, `read_cap.rs`) | `num_obs` | fragments; the read cap's share of chain ids is now exact |
| window coverage depth (`window_coverage`) | psp read counts | fragments on generic ground; measurement and yardstick come from the same counts, so their ratio holds |
| MAPQ multi-mapper test (`mapping_contrast.rs`) | MAPQ mean and variance over `num_obs` | each fragment one sample, not two equal ones |
| clipped-read SNP evidence, shared differences | already capped at chain ids | none |
| STR path (`locus_generation/ssr`) | its own reads, no mate handling | **none, and that is a remaining difference**: STR records still count mates |

**What the fit did with it.** At 10× and 30× the fitted calibration hardly moved: the base-quality
multiplier 0.6960 → 0.6960 and 0.6808 → 0.6803, the ordinary error rate 0.00261 → 0.00261 and
0.00256 → 0.00255. At 3× the fit changed shape: `lowdepth-gt` had a degenerate two-class fit (a
noisy share of 0.5, both classes at multiplier 1.40), and this branch fits one class at multiplier
0.71, which matches the 10× and 30× values.

**Two units remain mixed after this change, both small.**
- **STR records count mates, generic records fragments.** Window coverage, the depth ceiling and the
  census depth mix the two where a window holds STR records. Today both counted mates. Overlap
  touches about 1 read in 100 at 30× on HG002, so the difference is of that order there; on a
  library with short inserts it would be larger.
- **The disagreement haircut's calibration** (§1) is open.

## 4. Tomato

Heterozygous genotypes in PASS records, by the sample's state in the owner's introgression blocks
(`tomhet.py`; blocks from `tmp/introgressions/work/blocks.tsv`):

| run | records | het in het blocks | in mixed | **in hom blocks** | outside blocks | unlisted samples |
|---|---:|---:|---:|---:|---:|---:|
| about 3×, `lowdepth-gt` | 165,007 | 19,174 | 5,604 | 9,058 | 21,183 | 399 |
| about 3×, this branch | 164,942 | 19,177 | 5,613 | **9,057** | 21,200 | 401 |
| full depth, `lowdepth-gt` | 182,516 | 27,750 | 8,977 | 17,964 | 39,536 | 911 |
| full depth, this branch, `lowdepth-gt`'s parameters | 182,558 | 27,749 | 8,976 | **18,039** | 39,799 | 923 |

**At about 3× nothing moves**, as expected: at three reads a position an overlapping pair rarely
makes up the evidence for a call.

**At full depth heterozygous calls in homozygous blocks rise by 75 (0.4%)**, and outside every block
by 263. That run is not a fair test of the branch. Its parameters were fitted by `lowdepth-gt` from
psps that counted an overlapping pair as two reads, at an error multiplier calibrated on those
counts; calling now charges a pair as one read. On HG002 the refitted multiplier did not move
(§3), but tomato's libraries may overlap differently. The full-depth fit for this branch
(`tmp/tomato/t63f_mo/params.toml`, then `calls/`) was started and had not finished; it took 4.1
hours on `lowdepth-gt` uncontended. Mean `DP` at the SNP calls is 11.04 in both runs, so overlap is
rare in these libraries too, which bounds how much the change can do there.

## 5. Files

- `tmp/bothwrong/bothwrong.py`, `agg.py`: the tally; `hg30_all.tsv`, `hg10_all.tsv`: the tables by
  quality bin; `hg30_both_same.tsv`, `pile.txt`: the wrong-base positions and their pileup.
- `tmp/onefrag/onefrag.py`: which of the 236 high-quality false SNPs at 10× were one fragment, and
  which remain.
- `tmp/chr20/chain.sh`, `tmp/chr20/runs/hg{3,10,30}_mo/`: psps, parameters, calls, vcfeval.
- `tmp/tomato/run.sh`, `tmp/tomato/t63{x3f,f}_mo/`: tomato runs.
- `tmp/cost/`: the alternating timing.
- The binary measured is `tmp/chr20/bin/pvc_mo`, built natively from the commit's source.
- `tests/module_architecture.rs` fails on `lowdepth-gt` already (a `parameter_estimation → calling`
  import in `joint/fit/expectation.rs`); this branch does not touch it.
