# Code Review: finding the duplicated and inbred segments (`detect-segments`)

**Date:** 2026-12-31
**Reviewer:** Claude (one agent; how the segments are *used* is reviewed apart)
**Scope:** `git diff 28032e73..56fc292c`: `src/segment_detection/` (all but `file.rs`), `src/segment_summary/`, `src/cli/detect_segments.rs`, the two examples, and the changes in `src/window_coverage/`, `src/paralog/coverage_model.rs`, `src/genetic_groups/inbreeding.rs`, `src/calling/local_inbreeding/`, `src/psp/`, `src/run/{gatherer,psp_writer_line}.rs`, `src/cli/generate_psps.rs`
**Status:** Request-changes; corrected on 2026-12-31, but for M3 and what [Corrections](#corrections-2026-12-31) lists as open.

## Verdict

The program holds up over most of the range: nothing crashes on valid input, at least 0.967 of each planted duplication is found in made-up cohorts of 1 to 40 samples at 1 to 300 reads, and neither the order of the samples nor the number of threads changes a result. But **four formulas are wrong**, and together they are a large part of why duplications are missed in outbred cohorts: of 162 planted carriers at 3 reads, 121 are found now, and between 129 and 148 with any one of three of them corrected. Genomes in many short contigs are fitted on almost no data, a wrong reference is accepted without a word, and no test runs the code that reads the summaries.

**Corrected later:** the formulas are wrong, but they are not a large part of the missed duplications: see [where the lost carriers are](#a-mistake-of-this-review-where-the-lost-carriers-of-outlow-are).

## Words used

A **carrier** is a sample that has a place duplicated. A **window** is 500 bases. A window's **covered** bases are those with at least one read of the sample. A **difference** is a position where the copies of a duplication have different bases, so its reads look heterozygous. A **site** is a position where the cohort shows enough alternative reads to be listed and compared over all samples; an **unlisted position** has a few alternative reads in one sample and was not listed. A **patch** is a short place where some of another copy's reads are piled. *Reads* means mean depth.

## Execution status

| what | result |
|---|---|
| `cargo test --lib segment_` on the unmodified code | 139 passed, 0 failed |
| `rustfmt --check` on the files of `src/segment_detection/` | clean |
| tomato block: 63 accessions, 3 reads, SL4.0ch01 5–7 and 10.5–12 Mb | 159 s with 3 threads; both pieces still changing after 30 rounds |
| `cargo clippy`, x86_64, whole genomes, more than 63 samples | not run |

**How each correction was measured.** Every finding with a letter was tried as a switch in a copy of the program, one at a time, on the same data. The simulated cohorts are the 30-sample ones of `segment_detection_2026-12-26.md` §17 and §3 (`outlow`, `outhigh`: outbred; `new`: inbred), 162 carriers each. The F2 is 30 of its samples at 1 read, with nothing planted, so all it finds is false. In the tomato, "found" are the windows at 3 reads that are also called with all the reads (71,885), and "others" those that are not. SRS3394598 is the outbred accession.

| program | outbred `outlow`, 3 reads: carriers; false bases | same, 10 reads | inbred `new`, 3 reads: carriers; false bases | F2: false windows | tomato: found; others | SRS3394598: windows; others |
|---|---:|---:|---:|---:|---:|---:|
| now | 121; 102,504 | 136; 132,162 | 162; 11,002 | 184 | 60,682; 3,943 | 1,325; 88 |
| B (M1) | 131; 99,344 | 137; 131,662 | 162; 11,002 | 188 | 60,758; 4,074 | 1,366; 137 |
| F (M2) | 129; 98,344 | 137; 135,162 | 162; 11,284 | 191 | 61,497; 4,428 | 1,360; 122 |
| B and F together | 132; 101,844 | 138; 134,662 | 162; 11,284 | 191 | 61,572; 4,417 | 1,358; 123 |
| C (M3) | **148**; 398,626 | **156**; 211,675 | 162; **1,013,630** | 197 | 62,399; 4,254 | 1,507; 119 |
| D (M6) | 119; 103,004 | 137; 132,162 | 162; 11,002 | 164 | 60,837; 4,718 | 1,411; 170 |
| E (Mi1) | 140; 150,536 | 141; 132,502 | 162; 15,732 | **503** | 60,761; 4,117 | 1,343; 133 |
| A (Mi2) | 114; 99,004 | 136; 130,162 | 162; 10,002 | 201 | 60,549; 4,033 | 1,326; 91 |

False bases are out of 120 Mb. In the other outbred cohort, `outhigh` at 3 reads, 99 of 162 carriers are found now, 101 with B and 101 with F.

## Open questions

1. **M3 is a trade the owner has to know about.** The missing probability is what keeps homozygous introgressed blocks from being called duplicated (1.0 Mb false when it is restored). Is it wanted as it is until a proper way to tell the two apart is found?
2. Which contig sizes must work? M4 matters for draft assemblies, not for the tomato or the human.

## Top 3 priorities

1. M1 and M2: two wrong formulas. Corrected together they find 132 carriers for 121 with no more false bases, and 890 more tomato windows for 474 more that all the reads do not confirm.
2. M5 and M4: refuse a wrong reference; fit the rates on the megabases asked for.
3. M8: a test that goes through `detect_segments` from summaries on disk.

## Findings

### Blocker

None. The wrong results below are missed or misjudged segments, not corrupt output.

### Major

#### M1. How often the copies differ at a place is divided by the wrong number of bases
- [`fit.rs:565`](../../../../src/segment_detection/fit.rs#L565) (commit 6960d741). **Confidence: high. Changes output.**
- **Wrong:** `differ_here = (1 + seen·others_differ) / (1/divergence + seen·reads.covered[window])`. `others_differ` counts the differences that the *other* carriers show in the whole window. `reads.covered[window]` is how many bases *this* sample covers. The comment says "as far as their reads reach", which is not what is divided by.
- **Example:** the other carriers show 4 differences in 500 covered bases, and this sample covers 60. With the cohort's mean at 1 in 100 the code expects 5/(100+60), more than 3 in 100; the others show 5/(100+500), 8 in 1,000. The sample then pays for differences it "should" have shown.
- **Evidence:** row B, which divides by the largest covered count of any sample: 121 → 131 carriers at 3 reads outbred, with fewer false bases. This is part of the cause of the known limit "outbred cohorts at 3 reads lose 20 carriers".
- **Fix:** add to `WindowSums` the covered (or revealing) bases of the carriers, weighted by their probability of carrying, and divide by the bases that at least one of the others covers. Row B is an approximation of that, not the fix itself.

#### M2. The evidence of unlisted positions is scaled as if it were a straight line
- [`fit.rs:488`](../../../../src/segment_detection/fit.rs#L488) with [`evidence.rs:297`](../../../../src/segment_detection/evidence.rs#L297). **Confidence: high. Changes output.**
- **Wrong:** when the evidence is read, each position adds `ln(1 + 0.01·h)`, `h` being how many times better its reads fit a heterozygote. Later the sum is multiplied by `rate / 0.01`. The right value is `ln(1 + rate·h)`, which is proportional to the rate only while `rate·h` is small. With `h` = 10⁶ and a rate of 0.074, the code gives 68 and the right value is 11.2.
- **Example:** tomato block, sample 29, window 5040, rate 0.0742: the code claims a log-likelihood of 171.6 and the right value is 47.3. Two others: 129.6 for 39.8 and 96.5 for 40.0. Of 57,629 sample windows above 10, 1,053 are overstated by more than 5. Most of the rest are understated, because the rate is usually below 0.01.
- **Evidence:** row F: 121 → 129 carriers, 815 more tomato windows found, but also 485 more of the others.
- **Same cause:** `unlisted_for_varying` is computed with the starting diversity, 1 in 1,000, and never again, though the tomato's fit gives 3.5 in 1,000. And these positions are not given less weight when they share reads, as listed sites are.
- **Fix:** keep `h` for each unlisted position (or a short histogram of ln `h` by window) and compute the sum at the rate of the round.

#### M3. The probabilities of a site do not add up to 1 where the copies differ
- [`cohort.rs:675`](../../../../src/segment_detection/cohort.rs#L675) and [`cohort.rs:719`](../../../../src/segment_detection/cohort.rs#L719). **Confidence: high that it is so; the right correction is open. Changes output.**
- **Wrong:** where all the extra copies have one allele, the code multiplies by the chance that the sample's own copy has the other one, and drops the rest instead of adding the case where both have the same allele. So reads that say nothing still speak against a duplication.
- **Evidence:** with every read likelihood set to 1, all states should give 1. One copy gives 1.0. Duplicated gives 0.875 (inbred around) and 0.816 (not inbred) at a site with 10 samples of each allele, and **0.547 and 0.331 with 5 known carriers**. That is up to 1.1 log units against a duplication at each common variant. Patches and distant chromosomes have the same loss.
- **What it costs:** row C adds the dropped case. Carriers go from 121 to 148 at 3 reads and from 136 to 156 at 10: **the largest single cause found of missed duplications in outbred cohorts**.
- **Why it cannot just be added:** false bases in homozygous introgressed blocks of the inbred cohort go from 0 to 1,003,500 of 5.9 Mb, one non-carrier is called in `outlow`, and false bases elsewhere there triple. The comment at `cohort.rs:712` says this is on purpose, but the penalty is the same at sites that have nothing to do with such a block.
- **Fix:** none ready. First write the penalty down as what it is, with this table. Then model what it stands for: a haplotype that several samples share homozygous, as a state of the place, not a loss at every site.

#### M4. A genome in many short contigs is fitted on almost no data
- [`mod.rs:320`](../../../../src/segment_detection/mod.rs#L320), [`pieces.rs`](../../../../src/segment_detection/pieces.rs) `spread`. **Confidence: high. Changes output only for such genomes.**
- **Wrong:** `rates_mb: 40` promises 40 Mb for the first pass. The code takes 20 *pieces* of at most 2 Mb, and a contig is at least one piece.
- **Evidence:** 20,000 contigs of 10 kb: 200,000 bases used of 200 Mb. 200,000 contigs of 1 kb: 20,000 bases. A made-up inbred cohort of 0.8 Mb was then cut in contigs:

  | contig | F of an inbred sample, first pass on 20 pieces | on all pieces |
  |---|---:|---:|
  | 800 kb (whole) | 0.990 | 0.990 |
  | 10 kb | 0.958 | 0.968 |
  | 4 kb | 0.784 | 0.827 |
  | 1 kb | 0.578 | 0.595 |

  Contigs shorter than 10 windows also never measure how the depth of neighbouring windows goes together: the default stays (2.0; measured in the whole contig, 3.69).
- **Second cause:** the last column shows that more data is not enough. Every contig starts again from a prior, and very short contigs hold too little to move it. A confident 0.6 for an inbred sample should not be given out.
- **Fix:** take pieces evenly until their bases add up to `rates_mb`. Apart, fit the share of inbred genome from the contigs' starts too, and leave contigs under some length without inbreeding.

#### M5. `detect-segments` accepts a wrong reference
- [`mod.rs:299`](../../../../src/segment_detection/mod.rs#L299), [`cli/detect_segments.rs:197`](../../../../src/cli/detect_segments.rs#L197). **Confidence: high. No change for correct input.**
- **Wrong:** contigs are looked up by name only. The psps store the reference's checksum, and calling from psps compares it (`run/psp_caller.rs`, "it was walked against the assembly whose checksum is…").
- **Evidence:** the 30 `outlow` psps with a FASTA of the same name and length but another sequence (`ACCCA` repeated): the command ends normally with 258 duplicated segments, for 284 with the right one, and the two files differ in 5,114 lines.
- **Also:** without a `.fai`, the message is `I/O failure on contig SL4.0ch01_5000001_9000000: No such file or directory`, although the FASTA is there.
- **Fix:** compare the reference with the headers as calling does, before any work; name the missing index.

#### M6. At shallow depth, uncovered bases count as bases where the carriers show no difference
- [`cohort.rs:312`](../../../../src/segment_detection/cohort.rs#L312), `unseen`. **Confidence: high for the formula, medium for its benefit. Changes output.**
- **Wrong:** it uses `mean_reads × ln 2`, where `mean_reads` is reads per *covered* base, as though all 500 bases were covered. Commit 74269fd4 corrected this same confusion for depth. At 1 read the chance that a base hides a difference comes out as 0.33; averaged over covered and uncovered bases it is 0.61. A window with 60 covered bases counts as seen whole.
- **Evidence:** row D: false windows in the F2 184 → 164, but 775 more tomato windows that all the reads do not confirm. Not a clear gain by itself.
- **Fix:** use `revealing_bases / 500`, which is already computed for each window; try it together with M1, which has the same root.

#### M7. Samples without reads hide the places that other samples lack
- [`cohort.rs:208`](../../../../src/segment_detection/cohort.rs#L208), `chance_empty`. **Confidence: high for a sample without reads; inferred for very shallow ones. Changes output only with such samples.**
- **Wrong:** a sample with no reads at all counts as "empty here" in every window, so an empty window looks normal for everybody.
- **Evidence:** 15 made-up samples at 20 reads, three of which lack a 30 kb place except for a piece of it that has reads from copies elsewhere. The three are found (0.92, 1.0 and 1.0 of the place). With 1 or 5 more samples without reads they still are. **With 15 more, none is found.**
- **Fix:** a sample counts in `empty` with the probability that its own depth would have given reads there, `1 − exp(−reads)`; one without reads or without a depth of one copy counts for nothing.

#### M8. No test goes through the code that turns summaries into evidence
- `detect_segments`, `read_piece`, `add_block`, `run_detect_segments`. **Confidence: high.**
- **Wrong:** only the command and the example call them. The tests of the model build its input by hand.
- **Evidence:** see [Missing tests](#missing-tests): giving calling 1 − F in place of F, a wrong GC content, or depth from the wrong bases leaves all 143 tests passing.
- **Fix:** one test that writes three or four small psps, one with a planted duplication on the *second* contig and beyond the first piece, runs the command, and checks the segment's position, copies and relative depth and the sample's coefficient.

### Minor

- **Mi1. What is left of the depth's scatter still holds sampling noise.** [`depth.rs:279`](../../../../src/segment_detection/depth.rs#L279). The comment says that the fitted spread has the noise in it twice, and it is subtracted once. With reads placed at random and no bias, the mean squared deviation should be 1 and is 0.53 at 10 reads, 0.41 at 30 and 0.32 at 300. `variance_factor` makes up for it in one-copy windows only. Row E subtracts it twice: 140 carriers, but false windows in the F2 go from 184 to 503. High confidence in the measure; **do not apply E alone**. Changes output.
- **Mi2. Halfway steps never reach zero.** [`track.rs:45`](../../../../src/segment_detection/track.rs#L45). Half of 1/255 rounds back to 1/255, so any state with some probability in round 11 keeps 1/255 for ever. In a probe, 30 steps towards certainty leave 25/255 of duplication and a total of 280/255. These remains add up over samples as if they were carriers: over the 63 tomato accessions 0.087 of a carrier per window where nobody is called, 0.058 of it entries of exactly 1/255. The median window has 0 and the worst 6.8. Row A rounds towards the new value: small changes both ways here. The sum grows with the number of samples, so it matters more at a thousand (inferred). Changes output.
- **Mi3. Copies of one sample hide its duplication.** [`fit.rs:987`](../../../../src/segment_detection/fit.rs#L987). With the same sample given 5 times (a technical replicate, or the same reads under two names), all the scatter of depth looks shared by the cohort, `own_over_shared_depth` comes out as 0, and a planted duplication is found in only 0.2 of its length; given twice, not at all. Five different carriers find all of it. In a window where no other sample has one copy, [`cohort.rs:226`](../../../../src/segment_detection/cohort.rs#L226) could then divide 0 by 0, but that never happened in the probe, and a floor of 1 on the ratio does not cure the five copies (0.13). No fix is proposed; a warning about samples that are nearly identical would do.
- **Mi4. Deep samples, few false windows.** Nothing planted, 40 samples at 300 reads: 22 false windows of 192,000, relative depth 1.11 to 1.24, called three copies; none at 1 to 100 reads. The cause was not found.
- **Mi5. Segments end beyond the contig.** [`mod.rs:612`](../../../../src/segment_detection/mod.rs#L612). `last` is always a multiple of 500: a contig of 900 bases gives a segment that ends at 1,000. Fix: `.min(length)`. By reading. Changes output.
- **Mi6. The diversity counts all 500 bases of a window**, covered or not ([`fit.rs:725`](../../../../src/segment_detection/fit.rs#L725)), so it comes out low for shallow samples. By reading; not measured.
- **Mi7. States that cannot be reached.** Two of the four kinds of dense clusters and two of the four patch genomes (those around `DIVERGED` and `FIXED`), 10 of the 51 states: [`chain.rs:269`](../../../../src/segment_detection/chain.rs#L269) gives them no way in. They take time and memory in every window. No change of output if removed.
- **Mi8. Out-of-date text.** `segment_detection/mod.rs` lines 5 ("*Not used by any command*") and 32 ("Nothing depends on it"); the header of `examples/segment_detection.rs` ("no command uses it"); `spec/segment_summary.md` lines 5 and 290 ("does not exist"). In `depth.rs`, the text of `UNINFORMATIVE_RANGE` says "those windows'", but two other constants now stand between it and the one it speaks of.
- **Mi9. A sample without reads gets F = 0** and some inbred segments in the library's result. The file marks it untrustworthy, so calling is safe; `inbreeding_coefficient` should be absent.

### Nits

- `FEWEST_READS` is defined twice, in `depth.rs` and `covered_depth.rs`.
- `identity.length as u32` cuts a contig longer than 4.29 Gb short without an error.
- The test fixture's depth is reads per base in one place and reads per covered base in another (6% apart at 3 reads).
- A site where a sample shows two alternative alleles counts its reference reads twice (by reading).

## Constants without a justification from the data

"Measured" is what is known of how much the result depends on it. Report §7 halved and doubled those marked §7, before the four newest commits.

| constant | value | what it does | measured |
|---|---|---|---|
| `duplication_start_beforehand` | 0.0005 | duplications that start, a window; fitted from there | §7: 99–100% of the tomato kept |
| `copy_divergence_beforehand` | 0.01 | how often copies differ; fitted from there | §7: 98%; 66,500 false bases if halved, 39,000 now. Through M2 it also sets the scale of the unlisted evidence |
| `duplication_windows_beforehand` | 20 | length; fitted from there | §7: 99% |
| `prior_samples` | 1 | weight of the above at each window | §7: 98–99% |
| `own_copy_share` | 0.05 | chance that a carrier's copy is not the others' | §7: 95–97% |
| `depth_stretch_windows` | 20 | windows over which the depth's scatter is measured | §7: 96–99%; **130,500 false bases if doubled** |
| `MISREAD_SHARE` | 0.01 | wrong reads. The data could give it | §7: **72,500 false bases if halved** |
| `UNINFORMATIVE_SHARE` | 0.01 | limits what one window's depth can say | §7: little |
| `UNEXPLAINED` | 1e-6 | least likelihood of a site | §7: little, one direction only |
| cluster length and gap | 2 kb, 500 kb | taken from the model of inbred segments | §7: little |
| `LEAST_SHARED_DEPTH` | 0.4 | the least a window is said to give all samples | not measured |
| `EMPTY_WITHOUT_A_COPY`, `DEEPEST_OTHERS` | 0.5, 3 | reads a place shows when the sample lacks it | not measured |
| `DEEPEST_PATCH`, `PATCH_READ_SHARES` | 2; 4, 6, 8, 12 | depth and read share of patches | not measured |
| `CARRIER_SHARES` | 0.02 to 0.9 | shares of carriers tried together. In 1,000 samples nothing below 20 carriers is tried | not measured |
| `GC_EFFECT` | 0.2 | how far a rare GC content may move the depth | not measured |
| `.min(0.1)`, `.min(0.5)` in `fit.rs` 638–660 | | ceilings of chances of starting or ending | not measured |
| ±3 sd ([`fit.rs:843`](../../../../src/segment_detection/fit.rs#L843), [`depth.rs:468`](../../../../src/segment_detection/depth.rs#L468)); `MOST_ALIKE` | 3; 0.9 | keep outliers from deciding the scatter and the likeness of neighbours | not measured |
| rounds, `SETTLED` | 3, 2, 11, 30; 0.001 | how long the fit goes on | **the tomato block does not settle in 30 rounds**, in either piece |
| `SHORTEST_SEGMENT`, `EXPECTED_BEFOREHAND` | 50 kb; 1 Mb, 200 kb, 10 Mb | from the model of inbred segments; each worth one event | not measured |

The ones to replace first are `MISREAD_SHARE` and `depth_stretch_windows`: the result depends on them most, and both could be estimated from each sample.

## Missing tests

Each row is one deliberate wrong change; the 143 tests whose name has `segment` (without those of the summary's encoding) were run with it.

**16 of 22 wrong changes were not noticed by any test:**

| letter | wrong change | noticed |
|---|---|---|
| k | **the coefficient given for each place is that of the opposite: 1 − F** (`add_coefficients`, whose result is what calling uses) | **no** |
| j | the coefficients' positions forget where the piece starts, so they are right only in a contig's first piece | **no** |
| l | open segments are not closed at the end of a contig | **no** |
| n | unlisted positions are not read (`read_piece`) | **no** |
| o | every window has a GC content of 90% (`read_piece`) | **no** |
| p | depth is taken from the next window (`read_piece`) | **no** |
| a | every carrier pays the whole price of a place without differences: undoes e9bad67c | **no** |
| b | no carrier pays it: brings back the 6.8 Mb falsely duplicated in SRS3394598 that e9bad67c corrected | **no** |
| w | the differences expected at a place are halved (6960d741) | **no** |
| c | samples called and joint evidence are added, not the larger taken: undoes part of 74269fd4 | **no** |
| d | the extra copy can only have its own chromosome's allele: undoes part of 74269fd4 | **no** |
| e | the median depth is taken for the mean number of reads (74269fd4) | **no** |
| g | neighbouring windows' depths count as independent | **no** |
| m | no halfway steps | **no** |
| r | the share of patches among known clusters is halved | **no** |
| f | depth per covered base not turned into depth per base (74269fd4) | yes |
| u | only one bin of the pile at depth 1 is left out: undoes 3c70e1c8 | yes, in `coverage_model` |
| h | chance of an empty window always 1 in 2 | yes |
| i | sites that share reads count whole | yes |
| q | patches do not learn from the other samples | yes |
| s | the depth all samples share is always 1 | yes |
| x | moves outside the piece's own part are counted | **no** |

Of the four newest commits, only 3c70e1c8 and the depth part of 74269fd4 are held by a test. The corrections c, a and b were found on real or simulated cohorts and can be lost without notice. Removing `scale_not_below_median` was not noticed either, by the segment tests or those of the coverage model.

In order of value: (1) the test from disk of M8, with two contigs and more than one piece, which would catch k, j, l, n, o and p; (2) a made-up cohort at 1 read, 100 outbred samples and nothing planted, for c and d; (3) one outbred sample among 60 inbred ones, for a, b and w.

## Checked and found right

- The same results with the 30 `outlow` samples reversed, or shuffled with 1 thread instead of 3 (tables compared after sorting their lines).
- Planted duplications with 1, 2, 3, 5 and 40 samples at 1, 3, 30 and 300 reads: at least 0.967 of each is found. Samples of 1 and 30 reads together, or 3 and 30, either way round: all carriers found, at most 6 false windows.
- Five and six samples from disk: settled in 18 rounds, 4 s.
- Forward and backward passes, the density of depth, the change between reads per base and per covered base, the cut between blocks, the summary's encoding, and the sums that leave each sample out: read and found consistent.

## What was not checked

Whole genomes; more than 63 real or 40 made-up samples; humans; corrections in combination, but for B with F; the effect of any correction on the genotypes; other platforms than arm64 macOS; `cargo clippy`.

## Commands to re-verify

The switches and the probes are beside this report: [`experiments.patch`](segments_detection_2026-12-31/experiments.patch) adds the switches, read from the environment variable `REV`, and [`review_probe.rs`](segments_detection_2026-12-31/review_probe.rs) holds the probes, tests that print what they measure. Apply the patch on 56fc292c and copy `review_probe.rs` to `src/segment_detection/tests/`; neither is meant for a later commit.

```
REV=B <example segment_detection> --reference ref.fa --output out --threads 3 <psps>   # A..F; several letters combine
cargo test --lib review_probe -- --test-threads 1 --nocapture                          # p1: M3, p2: Mi2, p3: Mi1, p4 and p5: M4, q1: M7, q2: Mi4
REV=o cargo test --lib segment -- --skip review_probe                                  # a wrong change
```

A test for M3, which fails today: give `SiteExpectation::judge` read likelihoods that are all 1 and assert that every value in `duplicated` and `patch` is 1 within 1e-5. For M4: `spread(cut(20,000 contigs of 10 kb, 2, 0), …)` must hold 40 Mb. For M7: the cohort of the example, with 15 samples without reads added, must still find the three.

## Corrections (2026-12-31)

Applied on branch `review-seg-detect`, one commit per finding or pair of findings. M3 stays out of this round.

| finding | status | commit | effect |
|---|---|---|---|
| M8 | done | 6cde78da | tests from psps on disk and of the newest corrections: 14 of the 16 wrong changes nobody noticed now fail a test. Not caught: `r` (share of patches halved); `m` (no halfway steps) was not tried again after Mi2's test |
| M5 | done | f6aa2f3f | a reference with another checksum is refused before any work, and a missing `.fai` is named |
| M1, M6 | done | bdfe0f06 | table below |
| M2 | done; its other half is open | d54f9301 | table below |
| M7 | done | 1d430516 | false windows of the F2 at 1 read, 158 → 57; with 15 of 30 samples without reads, the missing place is found again |
| M4 | done; short contigs remain a limit | 301f3bc9 | none on genomes of long contigs |
| Mi2 | done | 5541c798 | table below; it is not why the tomato does not settle |
| Mi6 | done | 2b650487 | table below |
| M3 | comment and `doc/devel/todo.md` topic 20 only | c6ec6157 | none |
| Mi8, nits | done, but for one nit | 386a4057 | none. Open: a site with two alternative alleles counts its reference reads twice |
| Mi9 | documented only | 386a4057 | making the coefficient absent changes a type that `file.rs` reads |
| Mi7 | done | ea2d6e1d | 41 states for 51; 21 tables of 7 cohorts identical byte for byte |
| Mi5 | on branch `review-seg-use` | 3ddb17b3 | |
| Mi1, Mi3, Mi4 | recorded, not touched | | |

Each row has the corrections of the rows above it. Columns as in [Execution status](#execution-status); `outhigh` is the other outbred cohort. No sample without a duplication is called at a planted place in any row.

| version | `outlow` 3 reads | `outhigh` 3 reads | `outlow` 10 reads | `outhigh` 10 reads | `new` 3 reads | F2: false windows | tomato: found; others | SRS3394598: windows; others |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 56fc292c | 121; 102,504 | 99; 24,972 | 136; 132,162 | 143; 372,462 | 162; 11,002 | 184 | 60,682; 3,943 | 1,325; 88 |
| M1 and M6 | 123; 99,344 | 98; 24,145 | 137; 130,791 | 143; 370,000 | 162; 9,502 | 155 | 61,063; 5,227 | 1,427; 202 |
| M2 | 123; 102,844 | 101; 30,145 | 137; 131,791 | 143; 375,000 | 162; 10,002 | 158 | 61,557; 5,629 | 1,452; 229 |
| M7 (and M4) | 123; 103,344 | 101; 30,145 | 137; 131,791 | 143; 375,000 | 162; 10,002 | 57 | 61,555; 5,629 | 1,451; 228 |
| Mi2 | 112; 96,844 | 101; 30,145 | 137; 126,291 | 143; 374,500 | 162; 10,002 | 57 | 61,457; 5,616 | 1,434; 222 |
| Mi6 (final) | 113; 104,844 | 102; 36,145 | 137; 128,291 | 143; 376,000 | 162; 10,002 | 56 | 61,396; 5,594 | 1,432; 217 |

M4 was checked on `outlow` at 3 reads only, where the tables are identical.

**Final version on other data.** The inbred cohort `old`: 360 of 360 carriers at 3 and at 10 reads, as before, with 2,863 false bases for 3,865 and 3,010 for 5,013. The whole F2, 102 samples: 0.43 Mb falsely duplicated for 0.75, in 47 s for 37 and 141 MB for 175. `outlow` at 3 reads gives the same tables with 1 and 3 threads and with the samples shuffled. The tomato takes 165 s for 159.

**Effect on the genotypes.** The 30 samples of `outlow` and `new` at 3 reads, with the segments of each version; fitted and called with one binary (56fc292c), without refinement, SNPs and indels against the simulated truth:

| | | variant genotypes right | wrong | of these, false heterozygotes | `./.` |
|---|---|---:|---:|---:|---:|
| `outlow` | segments of 56fc292c | 204,685 | 54,838 | 4,195 | 56,906 |
| | segments now | 204,429 | 54,991 | 4,055 | 56,523 |
| `new` | segments of 56fc292c | 92,463 | 6,416 | 53 | 40,580 |
| | segments now | 92,467 | 6,418 | 55 | 40,577 |

In `outlow`, 256 fewer right genotypes (1 in 800), 349 more variants missed and 140 fewer false heterozygotes. 44 sites are no longer in the calls and 5 are new, of 19,386; 24 of the changed ones are in the two places that lost carriers: most likely because, with no carrier known there, the final filter drops the site for all samples (not traced). In `new` nothing changes but a handful of genotypes.

### A mistake of this review: where the lost carriers of `outlow` are

The review said that the wrong formulas are a large part of why duplications are missed in outbred cohorts. **They are not.** The carriers that change from one correction to another in `outlow` at 3 reads are all in two places: 5 kb with 20 carriers, copies that differ at 1 position in 100 (6 found before, 8 after M1 and M6, none after Mi2), and 20 kb (14 → 11). Every other place gives the same number in every version. In the 5 kb place, 40% of the differences are homozygous for the other allele in the samples with one copy, so little sets carriers apart; its result had not settled after 30 rounds in any version. The rows B (+10) and F (+8) of the first table were this one place. Row C (M3) is not: of the 28 carriers it changes, 12 are there and the rest in five others.

### Decisions

- **Unlisted positions are not given less weight when they share reads.** Listed sites are, because each is compared over all samples and counts for and against. Unlisted positions only add. Weighting them down while the bases that show nothing keep their full price makes a place with many differences speak against a second copy. Tried: tomato windows confirmed by all the reads fall from 61,557 to 58,187.
- **M1 and M6 go together**, since both ask over which bases a difference could have been seen. They add 1,284 tomato windows that all the reads do not confirm, mostly single windows called patches of another copy's reads. Kept because the formulas are right. The cause is an older error that they expose, the next point.
- **The other half of M2 is not applied.** A window is judged at any density of differences, but its unlisted positions keep the worth they have at the cohort's mean density. The exact form takes the tomato's unconfirmed windows from 5,629 to 3,046, but confirmed ones from 61,557 to 55,902, and a 200 kb duplication of 29 accessions at 6.0 Mb from 4,491 windows to 1,341. **This error pays for part of what M3 loses**: with M3's missing chance counted too, that duplication is back at 4,140. The two have to be corrected together (`doc/devel/todo.md`, topic 20).

### Why the tomato does not settle

Not because of Mi2. With 80 rounds, about 45 of its 504,000 sample windows still change each round, back and forth between inbred genome and patches of another copy's reads at the same few places; the totals barely move (61,359 found and 5,598 others, for 61,396 and 5,594). Halving the steps of two more quantities the samples pass each other did not help and was undone. `outlow` at 3 reads does settle, after 32 rounds and 44 more in the second pass: the ends of its segments move a few windows a round. It then has 111 carriers for 113. Left open.

### Short contigs

Contigs of any length are now used until their bases add up to the 40 Mb. What is left was measured on 12 inbred made-up samples of 0.8 Mb, cut in contigs, five of them with a 30 kb duplication (300 sample windows in all):

| contigs of | coefficient, 30 reads | windows decided | duplicated windows found | coefficient, 3 reads | windows decided | duplicated windows found |
|---:|---:|---:|---:|---:|---:|---:|
| 100 kb | 0.99 | 1.00 | 300 | 0.99 | 1.00 | 300 |
| 20 kb | 0.99 | 1.00 | 300 | 0.95–0.97 | 0.90 | 295 |
| 10 kb | 0.96–0.97 | 0.99 | 300 | 0.87–0.89 | 0.60 | 290 |
| 4 kb | 0.82–0.84 | 0.32 | 300 | 0.70–0.72 | 0.09 | 282 |
| 1 kb | 0.59–0.60 | 0.01 | 293 | 0.53–0.56 | 0.01 | 76 |

Under 75 of 100 windows decided, the file marks the sample `untrustworthy` and calling uses its genome-wide coefficient, so the low values are not used. No false duplication was found at any length. Written as a limit in `spec/segments_file.md` §6.

### Checks

`cargo test --lib --tests`: 6,261 passed, 0 failed, 16 ignored. `cargo clippy`: nothing in the lines changed here; what it reports (standard-library float functions in test code, and warnings) is older. `rustfmt` clean on every file touched.
