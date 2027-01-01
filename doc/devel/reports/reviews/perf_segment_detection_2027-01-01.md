# Performance Review: segment_detection
**Date:** 2027-01-01
**Reviewer:** rust-performance-review skill (orchestrator)
**Scope:** the search for each sample's duplicated and inbred segments, and the reading of its summaries
**Verdict:** Run experiments. Nothing is implemented: the owner chooses from §5
**Hot-path evidence:** sampling profiles of two cohorts, counters in a temporary copy of the code, timed runs from 8 to 1,020 samples

---

## 1. Scope and constraints

- **Reviewed:** `src/segment_detection/` and `src/segment_summary/` at b9b74b06, on branch `segments-perf`. Sections 2 to 5 describe that code; section 6 what was changed afterwards.
- **Out of scope:** the parameter fit, the calling and the final hidden-duplication filter.
- **Target:** whole genomes, 5 to several thousand samples, 3 to several hundred reads a position. No time limit was given.
- **Machines:** an Apple M5 Pro with at most 6 threads, where everything new here was run; and the logs on rick (Xeon E5-2667 v4) of the runs of 2027-01-01.
- **How the review was done:** by one reviewer. The skill asks for parallel reviewers by category; they would have shared the six fast cores and spoiled each other's timings.

**The search in brief.** The genome is cut in windows of 500 bases. A *round* adds up what all the samples show at each window and site, and then judges each sample against the sum of the others. A *site* is a position and allele that some sample is likely to carry. The first pass goes round on up to 40 Mb to fit the cohort's rates; the second takes the genome in pieces and repeats the rounds in each.

**Data**

| name here | what it is |
|---|---|
| tomato, 5 Mb | 63 accessions, chromosome 1, 0–5 Mb, with all reads or at 3 reads. From rick's psps: only their indexes and summaries were copied |
| tomato, 2 Mb | the same, 0–2 Mb |
| tomato block | 63 accessions, the 4 Mb block already on the Mac. Large parts of the stretch its pieces span have no reads, so it is used for time and not for how the rounds settle |
| F2 | 102 simulated samples at 1 read, four chromosomes of 1 Mb, no duplication planted |
| simulated cohorts | `outlow`, `outhigh` (outbred) and `new` (inbred): 30 samples, 4 Mb, with planted duplications |

## 2. Verdict

**At 1,000 samples and 800 Mb the search would take about 490 to 620 processor hours on rick**: 120 to 160 hours at 4 threads, 30 to 40 at 16. Extrapolated (§3.5). Time grows in proportion to the samples; no part of it grows faster.

**What limits it is the number of rounds, and the work per window in each.** In the tomato the rounds always run out, so every window of every sample is judged 31 times. Reading the summaries is under 1% of the time.

**The largest gain measured is a limit of 16 rounds in place of 30**: 45% less time, and in the simulated cohorts as many planted duplications found, or more. It changes the output (§4).

**Memory would be about 10 GB at 1,000 samples**, extrapolated, most of it held by the first pass (§3.6).

## 3. Where time and memory go

### 3.1 By pass

Tomato, 5 Mb, all reads, 3 threads, 30 rounds: 119 s.

| | adding up the samples | judging the samples | reading |
|---|---:|---:|---:|
| first pass (6 Mb) | 3.7 s | 52.9 s | 0.3 s |
| second pass (one piece, 6 Mb read) | 3.7 s | 55.5 s | 0.3 s |

Both passes do the same work per window. On a 30 Mb region the first pass is 42% of the time. On 800 Mb it would be about 3%.

### 3.2 By function

Share of processor time, 6 threads, from a sampling profile. Times of `exp`, `ln` and `pow` are counted in the function that calls them.

| | tomato block | F2 |
|---|---:|---:|
| likelihood of a window's depth (`OneCopyDepth::fit_of`) | 23.5% | 62.2% |
| probabilities along the genome (`forward_backward`) | 17.9% | 19.1% |
| judging sites and the rest of `judge_sample` | 48.5% | 15.6% |
| adding up the samples (`sum_the_samples`) | 8.5% | 2.3% |
| reading and choosing sites | 1% | 1% |

- **The two cohorts differ in sites.** The tomato has 29,000 a megabase and the F2 has 300. Judging sites costs in proportion to them; the first two rows do not depend on them.
- **Mathematical functions take 32% of the tomato's time and 47% of the F2's**, nearly all in `exp`, `ln` and `pow`.
- **The threads were busy 86% of the time.**
- **`pvc` spends 9.3 of 102 processor seconds in the system on the F2, and 11.2 of 349 on the tomato block.** The likely cause is the working space that each round allocates and frees (`fit.rs:395`).

### 3.3 With samples, sites, depth and threads

8 rounds in each pass, tomato 2 Mb with all reads, 6 threads. The rows of 126 and 252 repeat the 63 accessions.

| samples | sites | processor time | per sample | largest memory |
|---:|---:|---:|---:|---:|
| 8 | 22,284 | 3.7 s | 0.47 s | 340 MB |
| 16 | 27,153 | 7.9 s | 0.50 s | 318 MB |
| 32 | 45,388 | 19.3 s | 0.60 s | 399 MB |
| 63 | 53,573 | 42.7 s | 0.68 s | 485 MB |
| 126 (copies) | 57,848 | 93.5 s | 0.74 s | 617 MB |
| 252 (copies) | 60,686 | 199.8 s | 0.79 s | 808 MB |

**The time a sample takes grows only because more samples bring more sites.** Two numbers describe it on the Mac: in each round, a sample costs 3.69 µs a window and 0.313 µs a site. They come from the rows of 8 and 63 samples. They predict the other tomato runs, of 16 to 252 samples and at both depths, to between 3% above and 14% below what was measured.

**1,020 samples were run**: the F2 cohort repeated ten times, 3 rounds. It took 258 s of processor time against 25.0 s for 102 samples, 10.3 times as much, and 1.4 GB. It has few sites, so it checks the cost of windows and not that of sites.

**Depth costs nothing by itself.** The `outlow` cohort takes 20.0, 19.4 and 19.4 s at 3, 10 and 30 reads. Above 30 reads nothing was run; each allele's reads are capped at 127, so the cost of a site cannot grow with them.

**Threads:** 39.6 s with 1, 14.5 with 3 and 8.4 with 6, which is 4.7 times faster with 6. Judging alone is 5.3 times faster. The segments are byte-identical at 4 and 6 threads.

### 3.4 With the length of the genome

Time grows in proportion to the sequence read. The second pass reads 7 Mb for each 5 Mb it answers for, so 800 Mb cost as 1,120.

### 3.5 Projection

**Extrapolated.** It uses the two costs of §3.3, and the ratio between rick and the Mac: 3.0 times slower a thread, the same in both passes of rick's 30 Mb run with all reads. That ratio includes the other jobs rick had, and takes the sites of 0–5 Mb for the whole region.

Sites at 1,000 samples are not known. The first figure of each pair keeps the tomato's 29,000 a megabase. The second has 1.5 times as many, the growth from 63 to 1,000 samples in a population of constant size.

| 800 Mb | processor hours on rick | hours at 4 threads | hours at 16 threads |
|---|---:|---:|---:|
| 1,000 samples, now | 490 – 620 | 122 – 156 | 30 – 39 |
| with pieces of 10 Mb | 420 – 540 | 105 – 135 | 26 – 34 |
| and 16 rounds | 230 – 300 | 58 – 74 | 14 – 18 |
| 3,000 samples, now | 1,460 – 2,040 | 366 – 509 | 91 – 127 |
| with both | 690 – 960 | 173 – 240 | 43 – 60 |

- The linear extrapolation of 115 hours at 4 threads agrees with the first row, which adds the first pass and, in its second figure, more sites.
- The hours at 16 threads assume perfect sharing among threads. On the Mac, 6 threads gave 4.7.
- Of the 252-sample run the model predicts 9% less than was measured. At 1,000 samples it may fall short by as much or more.

### 3.6 Memory

Measured peaks, 63 tomato accessions, 4 threads, 30 Mb, from rick's logs: 625 and 799 MB (0–30 Mb, all reads and 3 reads), 552 and 715 MB (60 Mb to the end). `pvc` on the Mac, 6 threads: 749 MB on the tomato block, 340 MB on the F2.

| what | size | grows with |
|---|---|---|
| evidence and states of a piece | 0.2 MB a sample and megabase | samples; held for all 40 Mb in the first pass |
| decoded summary blocks while a piece is read (`evidence.rs:425`) | up to 1.5 MB a sample | samples |
| working space | 56 MB a thread for a 3 Mb piece, five times what it has to hold | threads and length of a piece |

**Extrapolated to 1,000 samples: about 10 GB.** 8 are the first pass's 40 Mb, 1.5 the decoded blocks, and the rest working space. The first pass's 4 GB limit applies to the evidence and not to the states.

## 4. Why the tomato does not settle

**A whole stretch changes in many samples at once.** In the first 5 Mb at 3 reads, the largest movements after round 20 are all around 680–740 kb, in 39 of the 63 accessions. With all reads they are around 3.88–3.90 and 4.01–4.04 Mb. Each sample is judged by what the others show, so a duplication that several may share appears in all of them slowly, or leaves them slowly.

- After round 20, 4 in 100 combinations of window and sample move noticeably (by more than 0.05 in all). They are in 27 to 30% of the windows.
- 85 to 97% of the stretches of 64 windows have one. Skipping the stretches that have settled would therefore save little.

**They do affect the segments.** Duplicated windows, added over the samples, that differ from those of round 31 (tomato, 5 Mb):

| round | all reads, of 67,600 | 3 reads, of 51,059 |
|---:|---:|---:|
| 12 | 3,633 | 5,378 |
| 16 | 2,336 | 3,961 |
| 20 | 1,541 | 3,031 |
| 25 | 743 | 1,694 |
| 28 | 433 | 620 |

**Round 31 is not the end either.** On 2 Mb at 3 reads, all the samples were under the limit of 1 in 1,000 at round 31, and 2,461 of 19,996 windows still changed by round 56. With all reads the rounds had not settled after 91. So the limit of 1 in 1,000 does not say that the segments are final.

**With more samples the rounds will run out more often**, because the rule waits for the sample that changes most. A piece of the second pass cannot stop early either: it repeats all the rounds of the first pass and needs one more (`mod.rs:576`).

### More rounds do not find more planted duplications

Simulated cohorts. Carriers found, of 162 (200 in `new`), and false duplicated bases, of 114 Mb (124 in `new`).

| limit of rounds | `outlow` 3 reads | `outhigh` 3 reads | `new` 3 reads | `outlow` 10 reads | `outhigh` 10 reads |
|---:|---:|---:|---:|---:|---:|
| 12 | 118; 114,504 | 110; 45,299 | 200; 8,066 | 154; 162,791 | 143; 383,645 |
| **16** | **117; 106,504** | **107; 36,145** | **200; 7,741** | **151; 137,791** | **144; 350,645** |
| 20 | 117; 107,504 | 105; 35,645 | 200; 7,741 | 138; 126,291 | 143; 349,000 |
| 30 (now) | 113; 104,844 | 102; 36,145 | 200; 7,959 | 137; 128,291 | 143; 345,500 |
| 60 | 111; 105,344 | 102; 36,145 | 200; 8,459 | 136; 126,791 | 143; 350,500 |

- **16 rounds find 0 to 14 more carriers than 30.** False bases go from 3% fewer to 7% more.
- **12 are too few**: false bases rise by 25% and 27% in two of the five.
- Why `outlow` at 10 reads loses 13 carriers between rounds 16 and 20 was not traced.

**Tomato, 5 Mb, 16 rounds against 30.** There is no truth; the check is how far 3 reads agree with all the reads.

| duplicated windows at 3 reads | 30 rounds | 16 rounds |
|---|---:|---:|
| also found with all the reads | 42,199 | 40,942 |
| not found with all the reads | 8,860 | 7,966 |

With all the reads, 16 and 30 rounds share 66,712 windows; 888 are only in 30 and 1,240 only in 16. In the F2 the false duplications are 0.43 Mb with both.

## 5. Proposals, ranked

Gains are of the whole search. *Measured* means the program was run that way. *Estimated* comes from the profile and the counters.

| | proposal | gain in time | output | added complexity |
|---|---|---|---|---|
| H1 | at most 16 rounds | 45%, measured | changes (§4) | one number |
| H2 | do not repeat depth calculations | 12% tomato, 25% F2, estimated | identical | small |
| H3 | pieces of 10 Mb | 14% at 800 Mb, calculated | identical in the one test | one number |
| H4 | keep the working space between rounds | 3 to 10% on the Mac, estimated; less memory | identical | small |
| L1 | split the second pass among processes | none in processor hours; hours divided by the processes | identical if built as described | medium |
| L2 | compute each boundary once, not twice | 3 to 4%, estimated | identical | small |
| L3 | hold less memory in the first pass | none; 1.5 to 4 GB less at 1,000 samples, estimated | see below | small |
| S1 | `exp` and `ln` for several values at once | not known | changes once, the same on every machine | large |

### Hot-path

**H1: `src/segment_detection/mod.rs:151` — At most 16 rounds**
- **Confidence:** High for the time, medium for the accuracy.
- **Evidence:** tomato 5 Mb, 3 threads: 119.1 to 65.4 s with all reads, 104.9 to 57.7 s at 3 reads.
- **Mechanism:** the tomato uses every round it is given.
- **Risk:** 16 was compared in simulated cohorts of 30 samples and in 5 Mb of tomato. Larger cohorts may need more rounds for a shared duplication to reach all its carriers. And the number would be chosen by looking at simulated truth, which the owner has to accept.
- **How to verify:** the five simulated cohorts, the F2, and the tomato regions 0–30 Mb and 60 Mb to the end at both depths, 16 rounds against 30; then the genotypes of `outlow` and `new` at 3 reads, as in §21 of the detection's report.

**H2: `src/segment_detection/depth.rs:388-460` — Do not repeat depth calculations**
- **Confidence:** High that the work repeats, medium for the gain.
- **Evidence:** `fit_of` is 23.5% of the tomato's time and 62.2% of the F2's.
- **Mechanism:** a window's depth is judged once for each of the 7 depths the window before may have. Only 4.4 of the 7 give different numbers with all reads, and 5.8 at 3 reads and in the F2. One of those is always "nothing known of the window before", which is already computed above. The value for one copy is computed again each time, and a power that depends only on the sample is computed at every window.
- **Effect on output:** none, if each result is reused and no sum is reordered.
- **How to verify:** byte-identical segments on the F2, the tomato block and a simulated cohort; instructions counted with `/usr/bin/time -l`.

**H3: `src/segment_detection/mod.rs:153` — Pieces of 10 Mb**
- **Confidence:** High.
- **Mechanism:** the megabase read on each side is shared by more sequence: 12 Mb read for 10, and not 14.
- **Evidence:** 24 accessions, 0–10 Mb, 16 rounds: the three output tables are byte-identical with pieces of 5 and 10 Mb, with one boundary between pieces.
- **Effect on output:** not guaranteed identical. A piece that settles may stop at another round.
- **Cost:** a piece takes 1.7 times the memory, still less than the first pass. The working space grows too, so H4 should go with it.
- **How to verify:** the 30 Mb tomato region, which has five boundaries.

**H4: `src/segment_detection/fit.rs:395` — Keep the working space between rounds**
- **Confidence:** Medium.
- **Evidence:** 9.3 of 102 processor seconds in the system on the F2 and 11.2 of 349 on the tomato block; another 1 to 2% copying vectors as they grow. Each thread holds 56 MB for a 3 Mb piece, whose data take 11.
- **Mechanism:** one space per thread for the whole run, sized to the longest piece.
- **Effect on output:** none.
- **How to verify:** system time and largest memory, and byte-identical segments. Measure it on rick too: the cost of allocating differs between systems.

### Likely

**L1: `src/segment_detection/mod.rs:510` — Split the second pass among processes**
- **Mechanism:** once the rates are fitted, pieces do not depend on each other. One run would fit the rates and write those of every round; others would each take some pieces; a last step would join the segments that cross from one piece to the next.
- **Gain:** none in processor time. It is the only proposal that lets several machines share one cohort.
- **Cost:** a file of rates, a joining step and two more options.
- **How to verify:** the joined file is byte-identical to that of one process.

**L2: `src/segment_detection/chain.rs:490` — Compute each boundary once**
- **Evidence:** the forward pass calls `step` twice a window, with the depth and without it; `step` is 8 to 9% of the time.
- **Mechanism:** both results come from the same products, which one call can share.
- **How to verify:** byte-identical segments; instructions counted.

**L3: `src/segment_detection/evidence.rs:425` and `mod.rs:150` — Hold less memory in the first pass**
- **Decoded blocks:** decode a few samples at a time, and twice in all. About 1.1 GB less at 1,000 samples. Output identical; reading is under 1% of the time.
- **Fit the rates on 20 Mb and not 40:** about 4 GB less. It changes the rates, and its effect on accuracy is not measured.

### Speculative

**S1: `src/float.rs` — `exp` and `ln` for several values at once**
- Mathematical functions take 32 to 47% of the time, and `ln` is taken of some 30 states at every site. A version for several values, written in Rust, would give the same bits on every machine, but other bits than today. The gain is not known: a benchmark of that function alone should come first.

### Considered and not proposed

- **Skipping the stretches that have settled:** 85 to 97% of the stretches of 64 windows still have a sample that moves (§4).
- **Computing once for all the samples with the same states and reads at a site:** at round 31, 68% of the combinations are different with all reads and 42% at 3 reads. What could be shared is 6% of the time, and finding the equal ones also costs.
- **Keeping each sample's site weights between rounds** (`share_of_own_reads`, 5.4% of the tomato's time): it takes 4 bytes a site and sample, about 2 GB at 1,000 samples with pieces of 10 Mb.
- **32-bit numbers:** the output would change, and the sums that leave one sample out depend on exact arithmetic.

## 6. What was implemented, and what it gained

The owner chose H2 and H4, and asked for H3 to be checked. **The segments file did not change**, so the figures of section 3 are those of the code before. All times here are on the Mac.

| `pvc`, 6 threads | Seconds | User processor seconds | System processor seconds | Largest memory |
|---|---|---|---|---|
| F2, before | 19.9 | 92.1 | 11.9 | 386 MB |
| F2, with H2 and H4 | 11.6 | 55.2 | 0.2 | 191 MB |
| tomato block, before | 66.4 | 338 | 11.2 | 749 MB |
| tomato block, with H2 and H4 | 53.8 | 274.1 | 0.7 | 621 MB |

- **H2 alone:** instructions fell from 2,103 to 1,393 thousand million on the F2 and from 1,494 to 1,238 on 16 tomatoes. Besides the repeated rows, the depth of a patch was computed once more for the case "no copy here", and then thrown away.
- **H4 alone** was not timed separately with `pvc`.
- **Identical output:** the segments files of the F2 and the tomato block, and the three tables of the five simulated cohorts, which took 32 to 46% less time at one thread. The 231 tests whose names contain `segment` pass.
- **Not measured on rick.**

**H3, checked and not adopted yet.** 63 accessions, 0 to 30 Mb, 30 rounds: the tables of duplicated and inbred segments and of samples are byte-identical with pieces of 5 and 10 Mb, with all reads and at 3 reads a position. The run has five boundaries with the smaller pieces and two with the larger. The second pass took 12% less time with all reads (157 to 139 s) and at 3 reads (145 to 127 s). Memory, with the example program, rose from 808 to 934 MB and from 978 to 1,118 MB. Nothing guarantees that the output stays identical in a cohort whose pieces settle before the last round: here none did.

### What 10 Mb pieces and 16 rounds do to accuracy

**Pieces.** `outhigh` at 3 reads settles before the limit of rounds, which the tomato never did. Cut into pieces of 1 and 2 Mb, it gives the same segments as whole (4 Mb), although the small pieces stop at different rounds.

**Rounds.** The simulated cohorts of section 4 were fitted and called with the segments of 30 and of 16 rounds, without refinement. Both fits of a cohort started from the same earlier fit, and all ten converged. SNPs and indels that the final filter keeps, against the simulated truth. "Wrong" adds variants missed, wrong genotypes of a variant, and false heterozygotes and homozygotes; `./.` is counted apart, at true variants.

| | Right, 30 and 16 | Wrong, 30 and 16 | Of these, false heterozygotes | `./.` |
|---|---|---|---|---|
| `new`, 3 reads (inbred) | 107,320; 107,315 | 8,189; 8,198 | 55; 57 | 8,202; 8,203 |
| `outlow`, 3 reads | 204,615; 204,848 | 55,119; 54,706 | 4,399; 4,329 | 21,189; 21,297 |
| `outhigh`, 3 reads | 744,377; 746,881 | 215,087; 209,543 | 17,023; 16,596 | 73,779; 76,369 |
| `outlow`, 10 reads | 262,161; 262,333 | 7,707; 7,483 | 1,249; **1,337** | 7,706; 7,846 |
| `outhigh`, 10 reads | 956,556; 956,578 | 29,448; 29,237 | 2,500; 2,391 | 32,473; 32,553 |

With 16 rounds, four cohorts have fewer wrong genotypes, by 0.7 to 2.9%, and the fifth 9 more of 8,189. The one number clearly worse is the false heterozygotes of `outlow` at 10 reads, 88 more (7%).

**Not covered:** these cohorts have 30 to 33 samples and one simulation each. A duplication spreads from carrier to carrier over the rounds, so 16 may be too few for a cohort of hundreds.

### Memory at 2,500 samples

**Extrapolated: 16 to 19 GB, reached in the first pass, with pieces of 5 or of 10 Mb.** The split between states and evidence was measured on 63 tomatoes, 0 to 30 Mb, by running once with the evidence kept and once without. Evidence takes 105 kB a sample and megabase with all reads and 155 at 3 reads; states take about 75 in both. The evidence grows by some 40 kB with the sites that more samples bring.

| | First pass, 40 Mb | Second pass, pieces of 5 Mb | Second pass, pieces of 10 Mb |
|---|---|---|---|
| Evidence | 4.7 – 4.9 GB (4 kept, and the piece in use) | 2.5 – 3.2 GB | 4.4 – 5.6 GB |
| States | 7.7 GB | 1.3 GB | 2.3 GB |
| Decoded blocks, while reading | up to 3.8 GB | up to 3.8 GB | up to 3.8 GB |
| Together, without the allocator's own | about 16 – 17 GB | at most 7 GB | at most 10 GB |

The second pass reads before it has states, so its blocks and states do not add up. Working space adds about 46 MB a thread with pieces of 10 Mb: 2.2 GB at 48 threads. The fit that follows the search is not included.

**Two changes lower that peak to an estimated 10 GB**, and the owner chose both. The blocks of 128 samples at most are decoded at once, where there was one a sample, and each twice in a larger cohort; and the first pass keeps 1 GB of evidence and not 4, reading the rest again in every round.

Measured with the example program on 504 samples, the tomato block eight times, in two rounds and the same piece size: the largest memory fell from 2,321 to 1,664 MB, the processor time was the same (313 and 315 s), and the three tables are byte-identical. That cohort's evidence fits in 1 GB, so the run does not measure the second change; its effect at 2,500 samples is an estimate. A test checks that the evidence is the same however many samples are read at once.

### Pieces of 10 Mb, adopted

**Not byte-identical everywhere.** The psps of the tomato block have reads only at 5 to 7 and 10 to 12 Mb, and the larger pieces take in the megabases without reads around them. There 3 of 67,906 duplicated windows change, 2 of 494,926 inbred ones, and the last decimals of some probabilities; and inbred segments are drawn out over the sequence without reads. On 30 Mb with reads throughout, nothing changed.

### At most 16 rounds, adopted

**Cohorts of 150 samples.** The owner asked for this check before adopting the limit. Two cohorts were simulated at 3 reads a position with the settings of `outlow` (outbred) and `new` (inbred), other seeds and 150 samples. 19 duplications have 810 carriers in all; "false" is sequence wrongly called duplicated, of 600 Mb.

| Limit | Outbred: carriers found | Outbred: false | Inbred: carriers found | Inbred: false |
|---|---|---|---|---|
| 16 rounds | 567 | 653 kb | 791 | 22 kb |
| 30 rounds | 520 | 628 kb | 790 | 23 kb |
| 60 rounds | 494 | 636 kb | 791 (settled at 35) | 23 kb |

So 16 rounds are not too few for a duplication to reach its carriers at this size. With 16, false sequence rises by 4% in the outbred cohort and carriers by 9%.

**A common duplication is lost as the rounds go on.** Nearly all the difference is one of 20 kb that 90 of the 150 samples carry, with copies that differ at 1 base in 200: 75, 32 and 8 carriers found at 16, 30 and 60 rounds. The same happens in `outlow` at 10 reads to one of 5 kb that 18 of 30 samples carry, with 1 difference in 100: 15 carriers at 16 rounds and 2 at 30. In both the samples without the duplication often have the other copy's bases. This is an error of the model, which an early stop only hides. It is traced below.

**Why it is lost.** A throwaway program recorded the evidence of every round in the 41 windows of that duplication. The figures are natural logarithms of the likelihood of four copies over that of one, summed over the 41 windows, for a mean carrier of four copies.

| Round | Evidence of the sites | Evidence of the depth | Depth taken as shared by all | Carriers, all samples' probabilities added |
|---|---|---|---|---|
| 8 | -2.4 | 51.2 | 1.018 | 70 |
| 16 | -3.3 | 44.7 | 1.050 | 63 |
| 30 | -13.8 | 25.0 | 1.150 | 35 |
| 40 | -22.0 | 19.1 | 1.183 | 27 |
| 40, with the left-out chance counted | +14.1 | 53.5 | 1.007 | 85 |

1. **It starts at the sites.** Where copies differ, the chance that the sample's own copy has the same base as the extra one is left out on purpose (`cohort.rs`, `judge`; M3 of the review). It costs a duplication more the more common the base is among the other samples. Here it takes 17 from a carrier of four copies at round 8, and 22 from one of three, whose depth says less: those go first.
2. **Each carrier lost makes the rest lose more.** It counts as a sample with one copy. Its extra depth passes for a depth that the place gives everybody, which is taken out of the others'; and its differences pass for a common variant.

The shared depth alone is not the cause: without that correction the duplication is lost too, 17 carriers at round 40 for 13. With the left-out chance counted, all 90 are found.

**Counting it everywhere is no fix.**

| | Carriers found | Wrongly called duplicated |
|---|---|---|
| 150 outbred, 3 reads, 40 rounds | 500 → 783 of 810 | 0.6 → 4.9 Mb of 600 |
| `outlow`, 10 reads, 30 rounds | 137 → 155 of 162 | 0.13 → 0.28 Mb of 120 |
| `new`, 3 reads, 30 rounds | 200 → 200 of 200 | 0.01 → 1.6 Mb of 132 |

In the 150 samples, 94% of the wrong windows are where some samples have an introgressed block, mostly in samples that do not have it. In `new`, all but 11 kb are inside the blocks of those that do.

**Time and memory with everything**, `pvc` at 6 threads: the tomato block takes 34.5 s, for 66.4 at the start, and 846 MB, for 749; the F2, which settles sooner, 11.1 s for 19.9, and 196 MB for 386. The tomato's memory rises because pieces are longer: each thread's working space grows with them. At 3 threads it is 584 MB, and the segments file is the same.

**Not tested:** cohorts of more than 150 samples.

## 7. Measurement plan

1. H2, H4 and L2, one at a time: byte-identical segments, then instructions and system time.
2. H3 on the 30 Mb tomato region at 6 threads.
3. H1 on the two tomato regions and the simulated cohorts, and then its effect on the genotypes. The summaries of 0–30 Mb are already on the Mac; those of the other region need the same copy.
4. One run on rick with all that was accepted, to measure its gain there.

**Not measured:** a cohort of 1,000 different samples; more than 6 threads; more than 30 reads; a whole genome; a genome of many short contigs.

## 8. What's already good

- The sums over samples are of whole numbers (`cohort.rs`), so order and threads cannot change the output, and one sample can be taken out exactly.
- The summaries are read a block at a time without touching the records, which keeps reading under 1% of the time.

## Files

Scripts, logs and profiles are in `tmp/perf/` of this worktree: `model.py` (projection), `simrun.sh` (simulated cohorts), `cmp.py` (comparisons), `probe.diff` and `probe.rs` (the temporary counters).
