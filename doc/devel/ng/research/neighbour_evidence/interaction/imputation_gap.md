# Why refinement trails Beagle and STITCH on outbred and F2 cohorts

*Research note, 2026-12-02, branch `imputation` (worktree `../pop_var_caller-imputation`). The
cohorts, call sets and scoring are those of [results.md](results.md) §5: 100 simulated samples a
cohort on a 4-Mb genome of four 1-Mb contigs, pvc at main c72e8e66, Beagle 4.1 given pvc's own
refinement-off `PL`, STITCH at pvc's SNP sites. Every count below is over all 100 samples at the
truth's biallelic SNPs unless it says otherwise.*

**The answer.** Refinement copied from too few haplotypes, and averaged rounds whose haplotypes
had not settled. Each sample copied 16 other samples' haplotypes, chosen once per window; and the
genotype written was the mean of rounds 2 to 5, the first of which copy haplotypes guessed from
the calls alone. With 32 templates and nine rounds, the first five left out of the mean, pvc makes
fewer wrong SNP genotypes than main in 22 of the grid's 24 clean cohorts and as many in the other
2, leaves fewer uncalled wherever main left more than one, and is ahead of Beagle and STITCH
at matched confidence in the four cohorts where it trailed: outbred at 2× 7,196 wrong → 4,467 (STITCH 5,798), outbred at 5×
1,471 → 831 (Beagle 840), F2 at 1× 1,399 → 569 (STITCH 611). The cost is about three times the
refinement's time and half as much again of each thread's working memory (§6).

## 1. The question, and what counts as a gap

Refinement (`call-from-psps --refine-genotypes on`) re-calls each genotype from the sample's own
likelihoods and the haplotypes other samples carry. On the grid it makes the fewest wrong genotypes
in inbred cohorts, and more than Beagle or STITCH in some outbred and F2 cohorts.

**A genotype left uncalled is not an error.** Where the evidence is not there, `./.` is the right
answer, and a tool that fills it with a wrong genotype has done worse (owner, 2026-12-02). So a
cohort shows a gap only where the other tool is better on both counts — fewer wrong calls and no
more left uncalled. From results.md §5 those are:

| cohort | pvc wrong / uncalled | better tool | its wrong / uncalled |
|---|---|---|---|
| outbred 2× | 7,196 / 6,464 | STITCH | 5,798 / 4,029 |
| outbred 5× | 1,471 / 256 | Beagle | 840 / 7 |
| F2 2× | 568 / 2,746 | STITCH | 294 / 859 |
| F2 1× | 1,399 / 12,495 | STITCH | 611 / 2,706 |

Where the tools trade wrong calls against uncalled ones, they are compared at **matched operating
points**: each tool's genotypes are ranked by its own confidence (pvc's `GQ`; for Beagle and STITCH
the `GQ` their `GP` implies), and for each of pvc's `GQ` floors we ask how many right calls the
other tool makes when it is allowed as many wrong ones. A change that makes more right calls at the
same number of wrong ones is the target; one that buys calls with wrong ones is not.

## 2. How the three methods differ

All three model a sample's two chromosome copies as mosaics of other haplotypes (the copying model
of Li and Stephens). They differ in which haplotypes a copy may copy from, and in how often they
re-estimate them.

| | haplotypes a sample copies from | how they are refined |
|---|---|---|
| pvc | **16 other samples, one haplotype each, chosen once per window** (2-Mb core, 1-Mb margins; here, a whole 1-Mb contig), plus one "none of them" haplotype carrying the cohort's frequencies | 5 rounds; the genotype written is the mean of rounds 2 to 5 |
| Beagle 4.1 | every haplotype of every other sample, merged into a graph of shared haplotype clusters | 5 burn-in rounds, then 5 more whose results are kept, then imputation |
| STITCH | *K* ancestral haplotypes estimated from all samples' reads at once (here 20; 2 for the F2) | expectation–maximisation to convergence (40 rounds by default) |

So the 100-sample grid gives pvc 16 of the 198 haplotypes of the other samples, fixed over the
window, while Beagle uses all 198 and STITCH pools all of them into its *K*. In an inbred cohort
16 haplotypes cover the few lineages; in an outbred cohort a sample's copy changes its closest
relative many times along a megabase, and the best one at a given place may not be among the 16.
In an F2 the 16 are noisy estimates of the same two parental haplotypes, which STITCH estimates
once from every plant's reads.

## 3. Which genotypes pvc gets wrong

The errors are true heterozygotes called homozygous, at sites where the sample has reads, across
every sample and every allele frequency. Outbred at 5× ([`gap_tables.py`](gap_tables.py) on
[`gap_join.py`](gap_join.py)'s table):

- Of pvc's 1,471 wrong SNP genotypes, 1,237 are true heterozygotes, against Beagle's 627. The
  surplus is in common variants: at minor-allele frequency 20–50%, 636 heterozygotes wrong
  against Beagle's 242.
- 999 genotypes pvc gets wrong and Beagle right, 332 the other way. Of the 999, 842 are true
  heterozygotes; pvc called 542 of the 999 homozygous reference, 301 homozygous alternative and
  155 heterozygous. They spread over all depths: 252 of the heterozygotes had five reads or more.
- They are not a few bad samples or sites: no sample holds more than 13 of the 999, and 24 of the
  475 sites hold three or more.
- Refinement does not make them: calling alone (refinement off) had them wrong too. Of the
  heterozygotes with three reads or more that pvc gets wrong, calling had 577 as homozygous
  reference and 286 as homozygous alternative.
  Refinement corrects 4,786 of calling's wrong genotypes and spoils 165; Beagle corrects more.

In the F2 at 2× the picture is the same at a smaller scale: 479 heterozygotes wrong with reads,
against STITCH's 155.

So the question is why the haplotypes pvc copies from say "heterozygote" less often, or less
firmly, than Beagle's and STITCH's do.

**At matched operating points the gap sits in pvc's least confident calls.** Outbred at 5×,
genotypes with reads ([`gap_curve.py`](gap_curve.py)):

| pvc `GQ` floor | pvc right / wrong | Beagle right, allowed pvc's wrong |
|---|---|---|
| 0 (every call) | 233,338 / 1,466 | 234,006 (all its calls; 798 wrong) |
| 9 | 228,031 / 299 | 232,823 |
| 20 | 209,259 / 71 | 84,603 |

Beagle makes about 4,800 more right calls at the 299 wrong ones pvc makes from `GQ` 9; above `GQ`
20 pvc is the better calibrated, because Beagle's posteriors near 1 are often wrong. Outbred at 2×
and the F2 at 1× read the same way against Beagle and STITCH.

## 4. The hypotheses, tested one at a time

Each was tested by changing one of refinement's constants through an environment variable (a
research build, branch `imputation-research`, commits 88558733 and 24ea2f08; nothing of it is for
merging) and calling six cohorts again from their psps and their default parameters:
outbred at 2× and 5×, F2 at 1× and 2×, inbred lines at 2×, partly selfing (F 0.5) at 5×. One
call takes about one to two minutes at four threads. The unchanged build reproduces the grid's
refined call sets exactly. [`gap_run.sh`](gap_run.sh), [`gap_queue.sh`](gap_queue.sh),
[`gap_summary.py`](gap_summary.py).

Wrong SNP genotypes (with and without reads) / true variant genotypes left uncalled where the
sample has no read:

| change | outbred 2× | outbred 5× | F2 1× | F2 2× | lines 2× | selfing 0.5, 5× |
|---|---|---|---|---|---|---|
| none (as on main) | 7,196 / 6,187 | 1,471 / 249 | 1,399 / 10,785 | 568 / 2,074 | 323 / 400 | 510 / 55 |
| **templates: 32** | 6,493 / 5,958 | 1,101 / 174 | 1,007 / 8,825 | 287 / 681 | 226 / 393 | 372 / 40 |
| templates: 48 | 6,266 / 5,943 | 1,037 / 134 | 995 / 9,060 | 284 / 570 | 207 / 407 | 309 / 26 |
| templates: 64 | 6,044 / 5,892 | 1,011 / 147 | 965 / 8,930 | 293 / 544 | 199 / 366 | 298 / 25 |
| templates: all 99 | — | 952 / 124 | — | — | — | — |
| **rounds: 10, the first 5 not averaged** | 5,282 / 4,574 | 1,135 / 181 | 827 / 5,534 | 546 / 1,810 | 313 / 293 | 494 / 44 |
| mismatch rate 0.003 (from 0.01) | 7,089 / 5,988 | 1,396 / 246 | 1,264 / 10,467 | 600 / 1,982 | 333 / 428 | 495 / 69 |
| mismatch rate 0.001 | 7,156 / 5,997 | 1,372 / 233 | 1,266 / 10,246 | 578 / 1,997 | 323 / 420 | 507 / 62 |
| mismatch rate 0.03 | 7,429 / 6,484 | 1,851 / 255 | 1,528 / 11,657 | 746 / 2,033 | 309 / 452 | 568 / 48 |
| landing in proportion to stretches won (power 1, from 4) | 7,354 / 6,246 | 1,493 / 228 | 1,665 / 11,765 | 630 / 1,873 | 310 / 468 | 462 / 48 |
| **templates 32, rounds 10, first 5 not averaged** | 4,162 / 3,908 | 791 / 93 | 546 / 3,001 | 320 / 567 | 227 / 247 | 362 / 26 |
| templates 32, rounds 9, first 5 not averaged (4 averaged, as before) | 4,467 / 3,872 | 831 / 94 | 569 / 3,059 | 328 / 526 | 228 / 249 | 379 / 24 |
| templates 32, rounds 7, first 3 not averaged | 5,096 / 4,644 | 848 / 103 | 670 / 4,509 | 298 / 488 | 231 / 267 | 375 / 24 |
| *Beagle* | *7,320 / 0* | *840 / 0* | *5,320 / 0* | *709 / 0* | *1,886 / 0* | *482 / 0* |
| *STITCH* | *5,798 / 3,750* | *1,420 / 188* | *611 / 996* | *294 / 187* | *569 / 223* | *839 / 73* |

The uncalled counts here are genotypes written `./.` at true variants (`score.py`'s `missing`);
results.md's pivot also counts records not written at all, so its figures are higher.

**Two causes, and they add up.**

1. **Too few templates.** A walk copies from 16 haplotypes, one from each of 16 other samples,
   chosen once for the whole window. Doubling them cut the wrong genotypes by 10% to 50% in every
   cohort, the inbred lines included (323 → 226), at twice the walk's time. Beyond 32 the gain
   shrinks: 64 takes outbred 5× from 1,101 to 1,011 at five times the time of 16, and all 99 other
   samples to 952.
2. **The haplotypes copied from are not settled after five rounds.** Each round copies the
   haplotypes the round before drew; the first round's are the samples' `GP`, which at 1× and 2×
   say little. The written genotype was the mean of rounds 2 to 5, early rounds included. Ten
   rounds averaged from the sixth cut outbred 2× from 7,196 to 5,282 and F2 1× from 1,399 to 827,
   with 16 templates; at 5× and in the inbred cohorts it changed little.

**The oracle that separates them.** A third build replaces, from round 2, every template's
haplotype at a biallelic SNP by the other sample's true haplotype (`PVC_GAP_TRUTH`,
[`gap_truth_haplotypes.py`](gap_truth_haplotypes.py)). It gives the best refinement can do with
perfect templates:

| | outbred 2× | outbred 5× | F2 1× | F2 2× | lines 2× | selfing 0.5, 5× |
|---|---|---|---|---|---|---|
| 16 true templates | 4,740 / 4,467 | 1,421 / 233 | 960 / 4,663 | 488 / 1,344 | 334 / 209 | 546 / 58 |
| 64 true templates | 3,266 / 3,616 | 682 / 85 | 611 / 1,861 | 245 / 235 | — | — |

- At 5×, perfect templates do not help while there are 16 of them (1,471 → 1,421); 64 halve the
  errors (682, below Beagle's 840). The limit there is the number of templates alone.
- At 1× and 2×, both limits bind: 16 perfect templates take outbred 2× from 7,196 to 4,740, and 64
  to 3,266.
- In the inbred cohorts the estimated templates are as good as the true ones (lines 2×: 323
  wrong with 16 estimated, 334 with 16 true); only their number binds (199 with 64 estimated).

**Ruled out:**

- *The mismatch rate* — the chance a template's allele differs from the copy's. A tenth of it
  (0.001) moved every cohort by a tenth or less, better in four and worse in one; three times it
  (0.03) was worse in five of six. Not the cause; left at 0.01.
- *How steeply a copy that changes template favours the templates that won the most stretches.*
  Landing in proportion to stretches won (power 1) was worse in the outbred and F2 cohorts by up
  to a fifth, and better by up to a tenth in the two inbred ones. Left at 4.
- *A wrong F.* results.md §4: replacing each fitted F by the truth changed no cohort by more than
  a tenth, in either direction.
- *The no-read fill cutoff.* It decides only which genotypes are left uncalled, not which are
  wrong, and leaving a genotype uncalled is not a gap (§1). Not changed.
- *`GP` counting calling's prior twice.* The prior enters only the first round's templates, which
  the burn-in now leaves out of the written genotype; a sample's own evidence is its `PL`.

## 5. The change, and the whole grid

**Two constants and a burn-in** (branch `imputation`, commit f1d57a26 on main 202e22ef):

- 32 templates a sample, from 16 (`MAX_TEMPLATES`);
- nine rounds, from five, of which the first five are not averaged (`PHASING_ROUNDS`,
  `BURN_IN_ROUNDS`). Rounds 6 to 9 are averaged: four rounds, as before, so the phase's 36 drawn
  paths, its link test and its memory are unchanged. Ten rounds averaged from the sixth were a
  little better (outbred 2×: 4,162 wrong against 4,467) for 45 paths, which the phase's memory
  would have to grow for; seven averaged from the fourth were worse (5,096).

Main's refinement code is the same as c72e8e66's, but main reads only psps of format 1.2 and the
grid's psps are 1.1. The change was therefore measured as the same commit on c72e8e66 (branch
`imputation-measure`, 988a5a89, on rick in `~/pop_var_caller-imputation-measure`), whose output on
outbred 5× is byte for byte the research build's with the same settings.

**Every clean cohort of the grid**, called from its psps with its default parameters at four
threads, main's refinement against the branch's, on rick while another job loaded it (for 18 of
the cohorts the two runs went side by side; the six of §4 were run earlier, alone), so the times
are rough. Wrong SNP genotypes / true variant genotypes left uncalled where the sample has no read
([`gap_grid.py`](gap_grid.py)):

| cohort | main | branch | Beagle | STITCH | refinement s, main → branch | whole call s | peak MiB |
|---|---|---|---|---|---|---|---|
| out_1x | 10,923 / 18,460 | 9,391 / 16,777 | 24,374 / 0 | 12,129 / 10,784 | 11 → 31 | 63 → 91 | 135 → 123 |
| out_2x | 7,196 / 6,187 | 4,467 / 3,872 | 7,320 / 0 | 5,798 / 3,750 | 14 → 41 | 85 → 125 | 143 → 141 |
| out_5x | 1,471 / 249 | 831 / 94 | 840 / 0 | 1,420 / 188 | 17 → 49 | 101 → 119 | 166 → 169 |
| out_15x | 67 / 5 | 53 / 3 | 51 / 0 | 110 / 5 | 19 → 54 | 156 → 181 | 205 → 202 |
| self50_1x | 2,586 / 8,948 | 1,796 / 4,855 | 13,428 / 0 | 6,788 / 3,591 | 11 → 33 | 51 → 81 | 119 → 131 |
| self50_2x | 1,312 / 1,233 | 972 / 611 | 2,515 / 0 | 2,703 / 968 | 14 → 42 | 75 → 111 | 143 → 142 |
| self50_5x | 510 / 55 | 379 / 24 | 482 / 0 | 839 / 73 | 16 → 49 | 106 → 162 | 163 → 165 |
| self50_15x | 14 / 0 | 11 / 0 | 29 / 0 | 43 / 0 | 18 → 50 | 156 → 180 | 207 → 200 |
| self90_1x | 861 / 4,245 | 654 / 1,845 | 7,975 / 0 | 2,661 / 844 | 12 → 34 | 59 → 88 | 122 → 121 |
| self90_2x | 458 / 506 | 336 / 252 | 1,789 / 0 | 1,415 / 315 | 14 → 45 | 83 → 130 | 145 → 146 |
| self90_5x | 210 / 23 | 128 / 9 | 341 / 0 | 469 / 27 | 17 → 48 | 138 → 131 | 165 → 164 |
| self90_15x | 4 / 0 | 3 / 0 | 9 / 0 | 14 / 0 | 16 → 49 | 147 → 177 | 191 → 199 |
| lines_1x | 488 / 2,694 | 415 / 1,161 | 6,992 / 0 | 930 / 565 | 12 → 36 | 75 → 84 | 122 → 120 |
| lines_2x | 323 / 400 | 228 / 249 | 1,886 / 0 | 569 / 223 | 13 → 40 | 70 → 127 | 143 → 139 |
| lines_5x | 76 / 22 | 62 / 17 | 329 / 0 | 488 / 9 | 16 → 43 | 99 → 120 | 166 → 165 |
| lines_15x | 4 / 1 | 4 / 1 | 11 / 0 | 18 / 0 | 19 → 44 | 147 → 146 | 198 → 194 |
| lines_hyb_1x | 650 / 3,309 | 514 / 1,353 | 7,712 / 0 | 2,640 / 807 | 11 → 30 | 63 → 69 | 125 → 125 |
| lines_hyb_2x | 384 / 445 | 282 / 278 | 1,851 / 0 | 1,212 / 275 | 13 → 38 | 82 → 98 | 140 → 144 |
| lines_hyb_5x | 80 / 20 | 67 / 14 | 318 / 0 | 478 / 22 | 15 → 45 | 110 → 114 | 167 → 170 |
| lines_hyb_15x | 6 / 1 | 5 / 1 | 5 / 0 | 18 / 0 | 19 → 44 | 137 → 141 | 198 → 195 |
| f2_1x | 1,399 / 10,785 | 569 / 3,059 | 5,320 / 0 | 611 / 996 | 5 → 17 | 44 → 55 | 116 → 129 |
| f2_2x | 568 / 2,074 | 328 / 526 | 709 / 0 | 294 / 187 | 7 → 19 | 71 → 72 | 134 → 147 |
| f2_5x | 292 / 101 | 225 / 57 | 235 / 0 | 219 / 9 | 8 → 20 | 103 → 81 | 161 → 152 |
| f2_15x | 29 / 0 | 29 / 0 | 14 / 0 | 65 / 0 | 8 → 20 | 123 → 111 | 183 → 191 |

- **Wrong genotypes fall in 22 of 24 cohorts and stay equal in 2** (lines 15×, F2 15×); the
  genotypes left uncalled fall in every cohort where main left more than one. The inbred cohorts, where pvc led, lead
  by more: lines at 2× 323 → 228, against Beagle's 1,886 and STITCH's 569.
- **The F1 hybrids among lines** (10 of the 100 samples): at 1× 232 wrong / 779 uncalled → 130 /
  306; at 2× 63 / 68 → 60 / 47; at 5× 24 / 2 → 24 / 0.
- **Indels** (not in the table): wrong indel genotypes equal or fewer in 22 cohorts, one or two
  more in self50 15× (0 → 1) and F2 5× (163 → 165); outbred 2× 198 → 139, self50 1× 103 → 73.
- **The four gaps of §1.** Outbred 2× and 5× and F2 1× now make fewer wrong calls than the better
  tool; F2 2× makes 328 against STITCH's 294 and leaves 526 uncalled against 187. At matched
  operating points (below) pvc is ahead in all four.

**Matched operating points after the change**, genotypes with reads:

| cohort | pvc `GQ` floor | pvc right / wrong | other tool | its right, allowed pvc's wrong |
|---|---|---|---|---|
| outbred 2× | 9 | 151,772 / 865 | Beagle | 142,984 |
| outbred 2× | 0 | 166,384 / 4,253 | Beagle | 163,865 (all its calls: 165,277 right, 5,360 wrong) |
| outbred 5× | 9 | 230,624 / 167 | Beagle | 174,116 |
| outbred 5× | 0 | 233,988 / 816 | Beagle | all its calls: 234,006 right, 798 wrong |
| F2 2× | 5 | 90,196 / 167 | STITCH | 89,395 |
| F2 1× | 5 | 65,042 / 255 | STITCH | 63,230 |

Without reads the branch is ahead too: outbred 2× at `GQ` 9, 20,342 fills right and 216 wrong,
where Beagle allowed 216 wrong makes 17,041 right. Only outbred 5× at its least confident calls is
level with Beagle: over every call, 816 wrong against Beagle's 787 for the same right ones.

**Phase** ([`../phase_vcf_score.py`](../phase_vcf_score.py)): more heterozygotes phased in every
cohort scored. Wrong links inside phase sets are at or below main's rate in the outbred and inbred
cohorts, and higher in the F2 and the partly selfing cohort, where they stay below 1 in 3,000.

| cohort | true heterozygotes phased, main → branch | wrong links inside phase sets |
|---|---|---|
| outbred 2× | 29% → 59% | 17 of 5,561 → 15 of 14,784 |
| outbred 5× | 77% → 90% | 14 of 20,787 → 11 of 30,238 |
| outbred 15× | 91% → 95% | 7 of 32,752 → 7 of 37,549 |
| F2 2× | 83% → 96% | 4 of 22,553 → 8 of 30,145 |
| lines 2× | 43% → 68% | 0 of 245 → 0 of 475 |
| selfing 0.5, 5× | 92% → 96% | 3 of 16,600 → 6 of 18,133 |

## 6. Cost

**Time: the refinement takes about three times as long.** On the grid's 100-sample cohorts (4
threads, a loaded machine) it went from 5–19 s to 17–54 s a cohort. The whole call, calling
included, went from 44–156 s to 55–181 s: up to four fifths longer, and in a few cohorts not
measurably (the runs shared a machine another job was loading). On the memory probe's drawn
cohort (300 samples, 2 to 6 alleles a record, 90 in 100 samples inbred; laptop, 6 threads) the run
took 694 s against 239 s, 2.9 times. The two causes are near equal: 32 templates double a walk
(its cost grows with the square of the templates), and nine rounds are 1.8 times five. Since the
walks are about 85% of the refinement's time on tomato25 (`neighbour_evidence_pass.md` §6), a
whole-genome tomato25 refinement would take roughly three times as long.

**Memory: the window is unchanged; each thread's walk arrays grow by about half.** What
`--refine-window-bytes` counts does not depend on the templates or the rounds. The per-thread
arrays do: on the memory probe (`examples/refine_mem_probe.rs 300 750 150 3 200 250 5`, window
2, mimalloc), they grew 44.1 MB a thread with 16 templates and 68.5 MB with 32 (requested peak at
2 and 6 threads: 2,353 and 2,530 MB on main, 2,402 and 2,676 MB on the branch), 1.55 times: about
1.63 kB a walked record a thread against 1.05. At tomato25's 48 threads and about 190,000 walked
records that is 14.8 GB of arrays instead of 9.5 GB. The grid's 100-sample peaks did not move
(116–207 MiB either way): there the arrays are a few megabytes.

**Not done:** `peak.rs`'s `WALK_BYTES_A_RECORD_A_THREAD` still says 1,050, so the memory warning
underestimates a large run's peak by about 6 GB in 100 (tomato25 at 48 threads). Its tests pin peaks measured on tomato25 with 16
templates; changing the constant needs those measured again, on kimura.

## 7. Recommendation

**Adopt both changes (32 templates; nine rounds, the first five not averaged).** They close the
gaps of §1 at matched operating points and make no cohort of the grid worse in wrong calls — the
inbred cohorts included — at about three times the refinement's time and half as much again of
its per-thread memory. If that time is too much for the tomato cohort, 32 templates alone is the
cheaper half: twice the time, and most of the gain in the F2 and the inbred cohorts (F2 2×
568 → 287, lines 2× 323 → 226), but less in outbred cohorts at 1× and 2× (outbred 2× 7,196 →
6,493, against 4,467 with both).

**Not recommended:** more than 32 templates (64 gained a tenth more in outbred cohorts, at two and
a half times the walk's time again; §4); changing the mismatch rate or the landing weights (§4).

**What is left:**

- The remaining distance to the oracle with perfect templates is largest in outbred cohorts at
  1–2× (outbred 2×: 4,467 wrong on the branch, 3,266 with 64 true templates). Choosing templates
  locally — a different set for each stretch of the window, as Beagle's haplotype clusters do in
  effect — rather than once per window would let 32 templates do the work of more. That is a
  model change and is not prototyped here.
- The memory estimate's constant and its tomato25 calibration (§6).
- The user pages' outbred measurements (`doc/user/neighbour_evidence.md`, `accuracy.md`) are from
  main's refinement; `methods.md` §11 is updated for the template count and the rounds only.
- Run on the 400-sample mixed-depth `refine_sim` cohorts and on tomato, which this grid does not
  cover: 400 samples and a long window are where the time and memory matter.

## 8. Reproducing

On rick, under `~/pvc_interaction/gap/`:

- `runs/<cohort>/<tag>/` — every call of §4 and §5 (`on.vcf.gz`, `run.log`, `score.tsv`,
  `knobs.txt` with the settings); `base` is main's refinement, `prod` the branch's.
- `q1.txt`, `q2.txt`, `q3.txt` — the settings tried, one line each, run by
  [`gap_queue.sh`](gap_queue.sh); `chain4.sh` the whole-grid runs.
- `truth_hap.<population>.tsv` — the oracle's haplotypes.
- `*.rows.tsv.gz` — per-genotype tables of [`gap_join.py`](gap_join.py) for
  [`gap_tables.py`](gap_tables.py) and [`gap_curve.py`](gap_curve.py).

Builds: the research build with the environment switches in `~/pop_var_caller-imputation`
(branch `imputation-research`), the change on c72e8e66 in `~/pop_var_caller-imputation-measure`.
The switches (`PVC_GAP_K`, `PVC_GAP_ROUNDS`, `PVC_GAP_BURN_IN`, `PVC_GAP_MISMATCH`,
`PVC_GAP_LANDING_POWER`, `PVC_GAP_TRUTH`, ...) are in `src/neighbour_evidence/knobs.rs` of that
branch only.
