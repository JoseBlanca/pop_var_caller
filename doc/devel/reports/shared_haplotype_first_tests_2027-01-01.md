# A haplotype that several samples share, against a duplication: first tests

**2027-01-01, branch `shared-haplotype`, from `segments-perf` at d237e718. Nothing is changed in the program.** The tests were switches in a throwaway copy (`tmp/probe_2027-01-01.diff`).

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
3. **The new false calls of `outhigh` at 10 reads are at one copy's depth**: 1.05 to 1.07 times it on average, nearly all written as 3 copies, which is what a patch of another copy's reads is written as. Half are beside planted duplications (within 5 kb), the rest mostly where other samples have a block. So the competitor to look at next is the patch, not the duplication.

## Not known

- Why a patch wins there. A guess, not checked: in a diverse cohort many ordinary samples look as if they had a distant chromosome, so the frequency is left to the few that do not.
- The effect on the genotypes: nothing was called.
