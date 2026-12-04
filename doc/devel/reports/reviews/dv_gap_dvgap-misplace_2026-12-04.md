# Reads placed from another copy: a misplacement term in the SNP/indel read likelihood (2026-12-04)

*Fixes 1 and 4 of `tmp/dv_gap/genome/REPORT.md` §6. Branch `dvgap-misplace`, from `ef721367`. Measured on
the laptop: HG002 chromosome 20 at 30x, 10x and 3x (the chr20 benchmark's BAM, thinned for 10x and 3x),
the report's read slices, the HG002 tandem-repeat benchmark at 10x and 30x, and the tomato cohort. All
runs use the default arm (`--defaults --call-satellites --refine-genotypes off`) unless marked fitted.*

## 1. Answer

**Fix 1 is built and on by default on this branch. It removes a modest share of the SNP errors at 30x and
10x, changes nothing measurable at 3x, and costs 7 to 14 in 100 more CPU.**

- **Whole chromosome 20, SNP errors (false plus missed):** 795 → 764 at 30x (−31, 4 in 100);
  5,785 → 5,602 at 10x (−183, 3 in 100); 42,464 → 42,448 at 3x (−16). Indels move by at most 2.
- **Where:** most of the 30x gain is false SNPs in segmental duplications and low-mappability
  sequence (224 → 201); at 10x most is false SNPs in unique sequence (898 → 747).
- **Missed SNPs** rise by 1 at 30x, 4 at 10x and 9 at 3x.
- **The tandem-repeat benchmark** is level at 30x (SNP +5, indel −4 errors) and better at 10x
  (SNP −49, indel −5). Repeat lengths called right are unchanged.
- **Tomato:** heterozygous genotype calls fall by 3 in 100 in the 63-accession cohort, and the ones
  removed are mostly calls whose variant reads were a tenth to a third of the reads.

Scaled from chromosome 20, which holds about 2.2 in 100 of the confident genome (57 of 2,542 Mb), that
is roughly 1,400 fewer SNP errors genome-wide at 30x. The report's toy estimated 2,400.

**The other half of the toy's estimate needs pvc's own final calls, which a one-pass walk does not
have.** Every rule I tried that reaches those errors in one pass also breaks true calls (§4).

**Fix 4, admitting reads of mapping quality 1 to 19, is close to neutral** with fix 1 on: chromosome 20
SNP errors change by −1 at 30x, −4 at 10x and −9 at 3x, and indel errors by +4, −2 and −2. I do not
recommend it.

**To run on rick:** branch `dvgap-misplace`, commit given at the end of this report, no environment
switch needed. `PVC_MISPLACE=off` gives the baseline from the same build, and `PVC_MIN_MAPQ=1` adds fix 4.

## 2. What was built

### 2.1 The model, in words

In a segmental duplication, a read from the other copy can be placed here. Wherever the two copies
differ it shows a mismatch, and three or four such reads make a false heterozygote. pvc already charges
each read the worse of its base error and the aligner's mapping error. But the aligner's mapping quality is
too confident in duplications, and it says nothing about a copy the reference lacks.

The change gives each read a probability `m` that it came from another copy, and charges the read
`max(base error, m)` where it charged `max(base error, mapping error)`. The probability comes from two
pieces of evidence:

- **what the aligner said**, its mapping quality;
- **how many of the read's mismatches its own sample's reads do not support** — mismatches no variant of
  the sample explains. A correctly placed read has about one such mismatch per 1,000 bases. A read from a
  copy 3 in 100 different has about 30.

In symbols, with `k` the unexplained mismatches over `L` compared bases (base quality 20 or more):

    odds(m) = (10^(−MAPQ/10) + π) · ((X + e)/e)^k · ((1 − X − e)/(1 − e))^(L − k)

- `X = 0.03` is the divergence of the other copy. Segmental duplications are copies at least 90 in 100
  identical by definition, and the ones that lend reads at mapping quality 20 or more are the close
  ones, 95 to 99 in 100.
- `e = 0.001` is the per-base error of a placed read, pvc's own default error rate.
- `π = 1e-4` is the prior that a read came from a copy the aligner could not see. This is the report's
  value. GIAB's strata bound it from above: the collapsed-duplication and population-CNV regions, which
  GRCh38 holds once and genomes hold more than once, are 19 Mb, about 6 in 1,000 of the genome. So at
  most about 3 reads in 1,000 come from such a copy.

The second factor is the likelihood ratio of the read's mismatches under "from a copy `X` divergent"
against "placed right". It includes the bases that agree: a 148-base read with no mismatch is evidence
*against* misplacement. The report's toy left that term out, and §4.3 shows what that costs at low depth.

### 2.2 Which mismatches are explained

A mismatch is explained when **the sample's own reads at that position call a variant there**. A simple
one-position genotyper decides this:

- hom-ref, het and hom-alt, with priors `1 − 1.5θ`, `θ` and `θ/2`, where `θ = 1e-3`;
- a wrong read at `e`, spread over three bases.

That is the report's toy column test. At 30 reads it calls a mismatch shown by 3 or more reads.

**At low depth a column cannot confirm a real variant, so each unexplained mismatch counts by the chance
that its column could have confirmed one.** That chance is the binomial chance that a heterozygote at
that depth shows enough reads to be called. It is one half at 3 reads and over 0.999 from 30. Compared
bases are weighted the same way. Without this weighting, a real heterozygote seen by one read in three
counted against that read (§4.3).

**Only substitutions count.** An insertion or deletion inside a tandem repeat is a common sequencing
error (stutter) of a correctly placed read, so it says little about where the read came from. Counting
indels cost the tandem-repeat benchmark 26 more SNP errors at 30x (§4.4).

### 2.3 How it fits a one-pass walk and the psp format

- **One read length of look-ahead.** The column test needs every read covering a position, and the walk
  sees a column whole only once the stream has passed it. So the prepared-read stream holds each read
  until the next read starts past its last base, then releases it with its charge set. Reads keep their
  order. Memory is bounded by depth times two read lengths, capped at 20,000 held reads.
  `src/read/misplacement.rs` holds this; `src/locus_generation/pileup/generator.rs` wires it in.
- **No psp format change.** The charge goes into the read's mapping-error field, which the mint
  already folds into each observation's summed log error. So psps, the fit's calibration and the calling
  likelihood all see it through the numbers they already carry. Only the generic path's mint reads that
  field, so the repeat path is untouched.
- **What the rule sees.** psps are built one sample at a time, so the rule sees only this sample's reads.
  In a cohort, a variant other samples carry does not explain a mismatch here. That is what limits it at
  3x, and why the column weighting in §2.2 exists.

### 2.4 At one sample and at 3x

- **One sample and thousands of samples are the same case:** the term is per read and needs no cohort.
- **At 3x a column of 3 reads confirms a real heterozygote one time in two.** So the term is weaker
  there by design: chromosome 20 at 3x moves by 31 false and 9 missed SNPs out of 42,464 errors.
- **On tomato at 3x** (one accession over 8 Mb), heterozygous calls fall from 2,899 to 2,821 and records
  from 17,552 to 17,482. The accession is an inbred line, so most heterozygous calls there are likely
  errors, but no truth set says so.

## 3. Measurements

### 3.1 Chromosome 20 (HG002, confident regions, vcfeval genotype match)

Each cell is false / missed records. Contexts: segdup = GIAB `alllowmapandsegdupregions`; repeat =
GIAB `AllTandemRepeatsandHomopolymers_slop5` outside it; other = the rest.

| depth | run | SNP segdup | SNP repeat | SNP other | SNP total errors | indel total errors |
|---|---|---|---|---|---|---|
| 30x | baseline | 224 / 393 | 38 / 33 | 38 / 67 | 795 | 268 |
| 30x | **fix 1 (default)** | 201 / 392 | 34 / 34 | 34 / 68 | **764** | 268 |
| 30x | fix 1 + fix 4 | 203 / 389 | 34 / 34 | 34 / 67 | 763 | 272 |
| 30x | fix 4 alone | 218 / 391 | 38 / 33 | 38 / 66 | 786 | 272 |
| 10x | baseline | 295 / 695 | 155 / 299 | 898 / 3,443 | 5,785 | 2,090 |
| 10x | **fix 1 (default)** | 266 / 695 | 148 / 300 | 747 / 3,446 | **5,602** | 2,089 |
| 10x | fix 1 + fix 4 | 276 / 681 | 149 / 300 | 747 / 3,445 | 5,598 | 2,087 |
| 3x | baseline | 298 / 2,395 | 290 / 2,016 | 4,200 / 33,264 | 42,464 | 7,712 |
| 3x | **fix 1 (default)** | 292 / 2,395 | 288 / 2,017 | 4,183 / 33,272 | **42,448** | 7,712 |
| 3x | fix 1 + fix 4 | 297 / 2,385 | 288 / 2,016 | 4,183 / 33,269 | 42,439 | 7,710 |

**Fitted arm, 30x** (generate-psps, estimate-parameters, call-from-psps): SNP 228 / 592 → 210 / 589
(820 → 799 errors), indel unchanged at 92 / 163.

### 3.2 Sensitivity to the constants (chromosome 20, SNP false / missed)

| setting | 30x | 10x | 3x |
|---|---|---|---|
| baseline | 302 / 493 | 1,348 / 4,437 | 4,789 / 37,675 |
| X 0.03, π 1e-4 (**default**) | 270 / 494 | 1,161 / 4,441 | 4,764 / 37,684 |
| X 0.01, π 1e-4 | 265 / 496 | 1,052 / 4,471 | — |
| X 0.05, π 1e-4 | 293 / 493 | 1,304 / 4,431 | — |
| X 0.03, π 1e-5 | 286 / 492 | 1,311 / 4,433 | — |
| X 0.03, π 1e-3 | 262 / 496 | 1,029 / 4,502 | — |
| X 0.03, π 3e-3 (GIAB-strata bound) | 245 / 495 | 982 / 4,580 | 4,526 / 37,874 |

**Every setting moves the same way, and none has a cliff.** A smaller `X` or a larger `π` removes more
false SNPs and loses more true ones; the loss shows mainly at 10x and 3x.

At the strata bound `π = 3e-3`, 30x gains 55 errors instead of 31. But against the baseline, 10x misses 143 more true SNPs
and 3x misses 199 more. At 3x every read is then charged at least `π` times the clean-read ratio, about 3 in 10,000,
which weakens all evidence. The default sits at the low end because a missed variant at low depth is the
range end the caller must not trade away.

### 3.3 The tandem-repeat benchmark (SNP and indel false / missed; repeat lengths right of truth-variant tracts)

| depth | run | SNP | indel | homopolymer tracts | period 2+ tracts |
|---|---|---|---|---|---|
| 30x | baseline | 725 / 10,922 | 1,275 / 2,128 | 3,601 / 3,836 | 2,945 / 3,313 |
| 30x | **fix 1 (default)** | 701 / 10,951 | 1,269 / 2,130 | 3,601 | 2,945 |
| 30x | fix 1 counting indels | 682 / 10,996 | 1,260 / 2,129 | 3,601 | 2,945 |
| 30x | fix 1 + fix 4 | 679 / 10,959 | 1,271 / 2,136 | 3,600 | 2,946 |
| 10x | baseline | 894 / 12,931 | 1,707 / 4,422 | 2,962 / 3,438 | 2,412 / 3,003 |
| 10x | **fix 1 (default)** | 838 / 12,938 | 1,702 / 4,422 | 2,962 | 2,412 |
| 10x | fix 1 counting indels | 825 / 12,941 | 1,696 / 4,422 | 2,962 | 2,412 |
| 10x | fix 1 + fix 4 | 840 / 12,938 | 1,703 / 4,418 | 2,963 | 2,413 |

### 3.4 The report's read slices (the toy's 9,978 sites, ±300 bases, pvc run on them)

Each cell is sites right, then (fixed / broken) against the baseline at the same depth. "Net" scales each
class to its genome-wide size, as the report's §4.1 did. True calls in unique sequence weigh 823 each in
that scaling, so one broken call there moves the net by 823 and the net is noisy.

| depth | run | false het, segdup (1,500) | hom called het, segdup (1,500) | false het, unique (794) | hom called het, unique (183) | true, segdup (3,000) | true, unique (3,000) | net |
|---|---|---|---|---|---|---|---|---|
| 30x | **fix 1 (default)** | 92 (66/1) | 142 (142/0) | 94 (65/1) | 31 (31/0) | 3,000 (0/0) | 3,000 (0/0) | +966 |
| 10x | **fix 1 (default)** | 609 (22/0) | 401 (53/0) | 377 (26/0) | 66 (12/0) | 2,718 (1/3) | 2,867 (0/1) | −1,529 |
| 3x | **fix 1 (default)** | 1,166 (11/0) | 363 (13/0) | 660 (2/0) | 51 (5/0) | 1,331 (0/0) | 1,536 (0/0) | +114 |
| 30x | fix 1 + fix 4 | 127 (100/0) | 142 (142/0) | 96 (66/0) | 31 (31/0) | 2,991 (0/9) | 3,000 (0/0) | −109 |

The negative net at 10x is one broken true call in unique sequence (823) and three in segdups. On
chromosome 20, where truth decides rather than a scaling, 10x is the depth that gains most.

### 3.5 Tomato (no truth; behaviour only)

| case | records | heterozygous genotypes | records with a heterozygote | records with one carrier |
|---|---|---|---|---|
| 63 accessions × 2 regions (2.4x to 30x, mean 10.5x) | 5,241 → 5,230 | 7,231 → 7,023 | 3,185 → 3,147 | 1,386 → 1,385 |
| one accession at 3x × 80 regions (8 Mb) | 17,552 → 17,482 | 2,899 → 2,821 | 2,899 → 2,821 | — |
| 315 samples at about 3x × 30 kb | 774 → 773 | 14,202 → 14,063 | 773 → 772 | 1 → 1 |

**What the 233 heterozygous genotypes removed in the 63-accession cohort look like:**

- variant reads were a tenth to three tenths of the reads at 151 of them;
- mean depth was 10.5 reads, against 4.9 at the heterozygotes kept.

That is the signature of reads from a paralogous copy. Heterozygous genotypes at a share of 0.8 or more
(59 of the 233) are mostly calls that became homozygous for the variant.

### 3.6 Cost (instructions retired, the same laptop; peak memory)

| case | baseline | fix 1 | change |
|---|---|---|---|
| chr20 30x | 2,144 G | 2,453 G | +14 in 100 |
| chr20 10x | 807 G | 906 G | +12 in 100 |
| chr20 3x | 398 G | 428 G | +7 in 100 |
| tandem-repeat benchmark 30x / 10x | 652 G / 345 G | 724 G / 369 G | +11 / +7 in 100 |
| tomato 63 / 3x / 315 | 253 G / 95 G / 90 G | 275 G / 98 G / 98 G | +9 / +4 / +8 in 100 |

Peak memory is unchanged: chr20 30x 172 → 173 MB; tomato 315 samples 489 → 505 MB. Fix 4 adds 13 in 100
to peak memory at 30x (172 → 194 MB), because more reads are admitted.

The cost is in the look-ahead: each read's span is fetched from the reference and compared, and every
compared base updates a depth column. Nothing has been optimised beyond reusing buffers.

## 4. What was tried and abandoned

### 4.1 Reproducing the toy

`scripts/toy_genotyper2.py` reproduces §4.1 exactly. Of 1,500 sampled segdup false hets it fixes 200, of
1,500 homozygotes called het 328, and of the unique classes 110 and 50. It breaks 3 of 3,000 true segdup
calls.

The toy's "explained" set is **the positions where pvc's genome run wrote a variant**, so it needs pvc's
final calls. My versions of it are in `tmp/dv_gap/genome/misplace/toy3.py` to `toy8.py`. They add the ±300
read windows, fetched from rick read-only, and score the way pvc's likelihood does (charge
`max(base error, m)`, pool reads per allele, spread a wrong read over three bases).

### 4.2 The explained-set rules, at 30x

The toy uses `X = 0.03`, `π = 1e-4` without the length term. Real pvc uses the binomial form.

| rule | toy: fixed (4 error classes) | toy: true calls broken (segdup / unique) | real pvc on the slices: fixed | real pvc: broken |
|---|---|---|---|---|
| pvc's final calls (the report's toy; needs a second pass) | 170 / 306 / 99 / 46 | 3 / 0 | not buildable in one pass | — |
| a second read shows it (pvc's own locus rule, ≥ max(2, 2 in 100) reads) | 5 / 149 / 10 / 31 | 0 / 0 | 24 / 90 / 50 / 32 | 0 / 0 |
| the column calls it (unweighted) | 41 / 241 / 25 / 41 | 0 / 0 | 73 / 147 / 76 / 35 | 0 / 0 |
| the column calls it, each read weighted by its own `1 − m` | 659 / 317 / 391 / 64 | 91 / 16 | 757 / 372 / 483 / 77 (toy form) | 123 / 21 |
| the column calls it and its share favours a het (½) over one extra copy (⅓) | 421 / 154 / 294 / 41 (binomial) | 27 / 3 | 648 / 200 / 404 / 51 | 45 / 7 |
| two rounds: the weights from the safe column rule | 13 / 108 / 14 / 24 (binomial) | 0 / 0 | not built | — |
| every mismatch counts | 1,023 / 352 / 522 / 67 | 262 / 67 | not built | — |

**"A second read supports it" fails for the reason the brief suspected.** Reads from the same other copy
carry the same differences, so they support each other. It is the weakest rule that breaks nothing.

**The rules that reach the false heterozygotes break true calls**, and for one reason: real heterozygous
haplotypes with several variants in a read look, read by read, like a copy 3 in 100 divergent.

- Weighting each read by its own misplacement discounts such haplotypes until their columns stop calling.
  That breaks 91 to 123 of 3,000 segdup true calls.
- Asking the share to favour a heterozygote rejects a real heterozygote whenever chance gives it a low
  share. That is about 1 time in 5 at 30 reads (12 or fewer of 30).

**Starting the weighting from the safe rule changes almost nothing.** The paralog reads' mismatches are
already explained in the first round, so their weights stay near one.

**The unweighted column rule is the one adopted.** Real pvc fixes more with it than the toy predicts
(73 against 9 segdup false hets with the binomial form). The artifact correction does the rest once the
variant reads' quality falls.

### 4.3 The toy's form without the length term

The per-mismatch ratio `(X/e)^k` without the agreeing-bases term removes more errors at 30x: 63 fewer
SNP errors on chromosome 20, against 31. But it breaks true calls at lower depth:

- chromosome 20 at 10x: 178 more missed SNPs;
- slices at 10x: 20 segdup and 11 unique true calls broken.

A read with two unexplained mismatches in 148 bases is ordinary for a correctly placed read: about 1 in
100 reads at `e = 1e-3`. Without the length term it is charged 30 × 30 as if it were not. At 3x, where a
single variant read decides a heterozygote, that flips calls.

### 4.4 Counting indels

Counting reads' indels as differences removed 19 more false SNPs on the tandem-repeat benchmark at 30x.
It also missed 45 more true SNPs, most in dense heterozygous haplotypes inside repeats. Examples: 10 SNPs
within 36 bases at chr15:98,489,333; 4 adjacent ones at chr4:186,924,865.

Chromosome 20 moved by 4 either way. So the default counts substitutions only.

### 4.5 The earlier rejected rule on branch `dvgap-snp`

That report rejected "a mapping error rising with the read's mismatches and soft clips". Its best form
was 2 or more mismatches or a clip, error 0.05, and it fixed 140 genotypes and broke 51 at 30x on the
tandem-repeat benchmark. This change differs in three ways:

- **It counts only mismatches the sample's own reads do not call.** The old rule counted every mismatch,
  so reads carrying the sample's real nearby variants were charged as misplaced. "Every mismatch counts"
  in §4.2 is that rule's shape, and it breaks 262 of 3,000 segdup true calls in the toy.
- **It starts from the mapping quality.** A read the aligner placed at MAPQ 60 needs many unexplained
  mismatches before it is doubted; one at MAPQ 25 needs few.
- **Its constants have stated sources** (`X`, `e`, `π` in §2.1) instead of a step at 2 mismatches and a
  flat 0.05. They were measured over a range (§3.2) rather than chosen by it.

On the tandem-repeat benchmark this change is level at 30x. Misplacement there is along the repeat array,
which the shift check from `dvgap-snp` handles.

### 4.6 Fix 4: reads of mapping quality 1 to 19

The switch is `PVC_MIN_MAPQ`; pvc otherwise drops reads below 20.

- **Alone at 30x on chromosome 20:** it finds 2 missed segdup SNPs and removes 6 false ones, and adds
  3 false indels. On the slices it breaks 11 of 3,000 segdup true calls.
- **With fix 1:** chromosome 20 SNP errors move by −1, −4 and −9 at 30x, 10x and 3x, and indel errors by
  +4, −2 and −2.

The report estimated 570 genome-wide, about 14 on chromosome 20, and the measured 3 to 14 fewer missed
segdup SNPs agree. That is small, and it costs 13 in 100 more peak memory at 30x. Not recommended.

## 5. Risks

- **True SNPs in dense heterozygous haplotypes.** Every rule that reaches more false hets loses these first
  (§4.2), and the adopted one still loses a few: 1 to 9 missed SNPs on chromosome 20, 29 on the
  tandem-repeat benchmark at 30x. A sample more diverse than HG002 (an outcrossing plant, a wild
  accession, HLA-like regions) has more of them.
- **Cohorts do not help it.** The rule sees one sample's reads. A variant common in the cohort but seen in
  one read of this sample is unexplained here.
- **CPU, +7 to +14 in 100.** It falls on every read.
- **The cross-platform checksums were re-recorded on macOS only.** `src/cli/cross_platform_digests.rs`,
  two tests, because the fit's and the calls' bytes change. They must be checked on Linux. The functions
  used are `crate::float`'s portable ones.
- **Not measured:** the trio, the panel, `stutter_sim`, `refine_sim`, and the whole genome.

## 6. My view

**This is a principled, safe and modest improvement.** It never made 3x worse, it helps most at 10x,
where false SNPs in unique sequence fall by a sixth, and it needs no cohort and no format change.

**It does not reach the larger part of the segdup false heterozygotes.** Those need to know which columns
are real variants without being told by the misplaced reads themselves. The report's toy got that from
pvc's own final calls.

The honest next step, if the genome run shows the 30x gain holds, is a second pass after calling: re-read
the reads of loci in segmental duplications and charge them against the called variants. The calling run
already re-reads reads for one purpose (`run::records::reread_spellings_cut_short`). The toy says that
version would roughly double the gain without breaking true calls. That is a different design, though,
and it should be costed before it is built.

**Commit to run on rick:** branch `dvgap-misplace` at the commit that adds this report. No environment
switch is needed; `PVC_MISPLACE=off` gives the baseline from the same build. Worth checking there: the
whole HG002 genome at 30x and 10x, the trio, the panel, the tomato suite, and the Linux checksums.

## 7. Files

- Code: `src/read/misplacement.rs` (the model, the column test, the look-ahead);
  `src/locus_generation/pileup/generator.rs` (wiring into the prepared-read stream; one laziness test
  allows the look-ahead's extra pull); `src/read/filtering.rs` (`PVC_MIN_MAPQ`);
  `src/cli/cross_platform_digests.rs` (re-recorded checksums).
- Scratch: `tmp/dv_gap/genome/misplace/` in the main checkout.
  - Toys: `toy3.py` to `toy8.py`, scored by `toy3_summary.py`.
  - The ±300-base slices around the toy's sites: `sites2_w300*.bam`, thinned to 10x and 3x by read name.
  - Runners: `run_slice.sh`, `depth_sweep.sh`, `run_chr20.sh`, `run_fitted.sh`, `run_tr.sh`,
    `run_tomato.sh`, `batch.sh`.
  - Scorers: `score_sites2.py`, `chr20_classes.py`.
  - Outputs: `runs/`, `chr20/`, `tr/`, `tomato/`.
