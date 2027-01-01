# A haplotype that several samples share, against a duplication: first tests

**2027-01-01, branch `shared-haplotype`, from `segments-perf` at d237e718. Nothing is changed in the program.** The tests were switches in a throwaway copy (`tmp/probe_2027-01-01.diff`, and `tmp/probe_trace_2027-01-01.diff` with the trace).

## The question

A common duplication loses its carriers because the chance that a sample's own copy has the same base as the extra one is left out (`perf_segment_detection_2027-01-01.md`, section 6). That loss stands in for what the model lacks: a block from a distant population that several samples share. The plan was a new state for it. But the model already has two: a distant chromosome on one side (`DIVERGED`) and on both (`FIXED`).

## What was tried

- **s**: duplications count the chance left out.
- **d**: a distant chromosome counts it too. It leaves the same chance out today.
- **f**: samples with a distant chromosome are left out of the allele frequency that the one-copy states are judged at. Today they are in, so the block's bases pass for common variants and every sample without the block pays at each of them.
- **h**: as `f`, but the ordinary chromosome beside the distant one stays in, with the distant one's base taken as either.

## Results, at most 16 rounds

Carriers found; kilobases wrongly called duplicated, all samples added.

| Cohort | Now | s | sd | f | df | dh |
|---|---|---|---|---|---|---|
| `new`, 3 reads, of 200 | 200; 8 | 200; 1,348 | 200; 1,195 | 200; 10 | 200; 10 | 200; 10 |
| `outlow`, 3 reads, of 162 | 117; 108 | 148; 1,337 | 148; 436 | 147; 87 | **141; 11** | 141; 10 |
| `outlow`, 10 reads, of 162 | 151; 138 | 156; 286 | 156; 196 | 155; 159 | 154; 132 | 151; 150 |
| `outhigh`, 3 reads, of 162 | 107; 36 | | | 110; 1,021 | 98; **661** | 98; 626 |
| `outhigh`, 10 reads, of 162 | 144; 384 | | | 140; 4,405 | 138; **3,887** | 138; 1,345 |
| 150 outbred, 3 reads, of 810 | 567; 653 | | | 636; 2,240 | 615; 318 | 614; 279 |
| 150 inbred, 3 reads, of 810 | 791; 22 | | | 810; 65 | 810; 64 | 810; 54 |
| F2, 1 read, nothing planted | 430 | | | 430 | 430 | |
| tomato, 3 reads: windows all the reads confirm; others | 62,473; 6,237 | | | 60,524; 5,732 | 55,280; 5,399 | 56,463; 5,614 |

`h` alone: `outlow` 147; 87 and 155; 161, `outhigh` 106; 956 and 141; 2,089, 150 outbred 635; 2,150, 150 inbred 810; 66, tomato 60,680; 5,945.

**The duplication that was lost is kept**: of its 90 carriers, 85 are found with `dh` after 40 rounds and 71 with `df`, for 13 now. Another, of 5 kb in 45 samples, goes from 10 to 45. One of 5 kb in 90 samples is still missed.

## What it says

1. **No new state is needed for the block.** With its carriers out of the frequency, the same-base chance (`s`) adds no false calls in the inbred cohort: 10 kb with `sdf`, for 1,348 with `s` alone. In the outbred `outlow`, `sdf` still calls 2.0 of 5.9 Mb of the blocks duplicated.
2. **Not adopted: it fails in the most diverse cohort**, which has 4.5 heterozygous sites a kilobase, and loses 10 to 12% of the confirmed tomato windows with `d`.
3. **The new false calls of `outhigh` are whole duplications of 3 copies at one copy's depth**, 1.05 to 1.07 times it on average. An earlier version of this report took them for patches of another copy's reads; the trace below says they are not.

## Why the false calls of the diverse cohort appear

Traced at 10 reads with `dh`, round by round, in windows of 500 bases. There are two causes.

**1. Two copies of a shared haplotype in a genome that is not inbred.** Beside the planted duplication D9, 8 samples without it are called: the 8 that carry the haplotype it sits on. The state for a distant chromosome on both sides (`FIXED`) fits them, but it allows no ordinary variants, and this cohort has about 6 in a window. Three copies explain those variants and gain about 4 log units a window over that state; the depth of one copy takes back only 1.5 to 1.9.

Switch **r** lets `FIXED` have ordinary variants. With `dhr` at 10 reads, the false calls outside the block of cause 2 fall from 1,590 to 84 sample windows.

**2. In a block that many samples share, the roles swap.** What is left is nearly all inside one planted block, I3 (500 kb, carried by 11 of the 33 samples). Mean false windows per sample inside it:

| `outhigh` | block on no chromosome (22 samples) | on one (5) | on both (6) | share of all the false calls |
|---|---|---|---|---|
| 10 reads, `dh` | 44 | 28 | 0 | 41% |
| 10 reads, `dhr` | 120 | 72 | 0 | 97% |
| 3 reads, `dhr` | 185 | 135 | 0 | 99% |

The samples called are the ones *without* the block. Samples judged duplicated, and with `f` or `h` distant, leave the allele frequency. Once the ordinary samples have left, the frequency is the block's, and they stay out: in windows 5460-5514 they are called from round 4 on. That the swap is what keeps them out is read from the code and from who is called; no run has tested it. `outlow` at 3 reads with `dhr` has the same pattern of place: 694 of its 698 false sample windows are in its own I3.

Carriers found; kilobases wrongly called duplicated, at most 16 rounds:

| Cohort | Now | dh | r | dhr |
|---|---|---|---|---|
| `new`, 3 reads, of 200 | 200; 8 | 200; 10 | 200; 8 | 200; 10 |
| `outlow`, 3 reads, of 162 | 117; 108 | 141; 10 | 117; 2,227 | 135; 355 |
| `outlow`, 10 reads, of 162 | 151; 138 | 151; 150 | 154; 93 | 151; **9** |
| `outhigh`, 3 reads, of 162 | 107; 36 | 98; 626 | 112; 2,190 | 100; 2,402 |
| `outhigh`, 10 reads, of 162 | 144; 384 | 138; 1,345 | 140; 366 | 140; 1,538 |

`r` was not run on the tomato, the F2 or the cohorts of 150.

## Stopping the swap

Tried the same day, on top of `dhr` (`tmp/probe_back_2027-01-01.diff`). In a window where more samples have left the allele frequency than stayed, those who left come back:

- **weight**: until they weigh as much as those who stayed. Coming back in full was worse in `outlow`: 981 kb false at 3 reads and 71 at 10, for 562 and 10.
- **depth**: samples judged duplicated come back only as far as their depth, averaged over them all, is no more than that of those who stayed. Without this, a 5 kb duplication that 18 of 30 samples carry keeps 5 of them in `outlow` at 10 reads.
- **teaching**: a sample that is back no longer teaches the others where the copies differ. Without this, `outhigh` at 3 reads has 8.7 Mb false, in places where all 30 samples are called.

That last failure shows something of today's model. In `outhigh` at 3 reads it has 44 Mb false after 4 rounds and 0.2 Mb after 8. It recovers because the samples called leave the frequency, which falls to almost nothing, and the duplications then stop fitting.

Carriers found; kilobases wrongly called duplicated, at most 16 rounds:

| Cohort | Now | dhr | dhr and the rule |
|---|---|---|---|
| `new`, 3 reads, of 200 | 200; 8 | 200; 10 | 200; 10 |
| `outlow`, 3 reads, of 162 | 117; 108 | 135; 355 | 133; 562 |
| `outlow`, 10 reads, of 162 | 151; 138 | 151; 9 | 143; 10 |
| `outhigh`, 3 reads, of 162 | 107; 36 | 100; 2,402 | 100; **2** |
| `outhigh`, 10 reads, of 162 | 144; 384 | 140; 1,538 | 140; **9** |
| 150 outbred, 3 reads, of 810 | 567; 653 | | 584; **2,067** |
| 150 inbred, 3 reads, of 810 | 791; 22 | | 810; 60 |
| F2, 1 read, nothing planted | 430 | | 430 |
| tomato, 3 reads: windows all the reads confirm; others | 62,473; 6,237 | | **49,900**; 3,927 |

1. **The swap was the cause in `outhigh`**: with the rule, its false calls are gone at both depths.
2. **The rule is not enough elsewhere.** In `outlow` at 3 reads and in the 150 outbred samples the false calls are still inside the block that 30% of the samples carry, nearly all in samples without it (checked in `outlow`).
3. **The tomato loses 20% of its confirmed windows**, 10% with `dh` alone. Most of the loss is in windows that 16 to 31 of the 63 samples carry now: more than half of those are lost. "Confirmed" means called by today's model with all the reads, so the comparison favours today's model; part of the loss could be false calls that both depths share.

**Conclusion: not adopted.** No combination tried is better than today's model in all the cohorts.

## Not known

- How much of what the tomato loses is real duplications.
- The effect on the genotypes: nothing was called.
