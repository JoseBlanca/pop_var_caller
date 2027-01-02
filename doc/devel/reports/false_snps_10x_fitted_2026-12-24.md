# The extra false SNPs of `principled` at 10 reads a position, with fitted parameters

2026-12-24. Branch `false-snps-10x`. Nothing in pvc was changed for this report. Every figure is
from `principled` at 9b47eaa5 (the commit the suite ran, and the binary of every run here) and
`main` at 165dbe91; `principled` has since moved to 91dd06d7, which was not measured.

## The question

The benchmark suite on rick, HG002 thinned to 10 reads a position, chromosomes 1 to 22, scored
against GIAB v4.2.1 by genotype match, with parameters fitted by `estimate-parameters`:

| | `main` (165dbe91) | `principled` (9b47eaa5) |
|---|---:|---:|
| false SNPs | 34,092 | 43,540 |
| missed SNPs | 185,928 | 165,642 |

Where do the 9,448 extra false SNPs come from, and is there a principled correction?

## The answer

**They come from one number that `main` fitted and `principled` no longer applies: the
error-probability multiplier.** On `main`, `estimate-parameters` multiplied the error probability
of every read base by about 6 (5.87 on chromosome 20 at 10 reads, 6.13 on the genome). Since the
base-quality recalibration was merged, `principled` writes that multiplier as 1. A variant seen in
two or three reads is believed much sooner when each of those reads is taken to be six times less
likely to be a misread. That is how `principled` finds 20,286 more true SNPs, and it is also how
it writes the 9,448 more false ones.

Putting `main`'s multiplier back into `principled`'s parameters file, and changing nothing else,
removes the whole difference and more. On chromosome 20 at 10 reads:

| | false SNPs | missed SNPs |
|---|---:|---:|
| `main`, fitted | 819 | 4,144 |
| `principled`, fitted (multiplier 1) | 993 | 3,757 |
| `principled`, the same file with `main`'s multiplier of 5.87 | 716 | 4,186 |

The same on the genome at 10 reads: with `main`'s multiplier of 6.13, `principled` has 33,215
false SNPs and 186,503 missed, against `main`'s 34,092 and 185,928.

**It is not a loss of accuracy.** Read at the same number of false SNPs, `principled` misses fewer
than `main`: keeping only its calls of QUAL 10.4 or more on the genome gives 34,037 false and
174,817 missed, against `main`'s 34,092 and 185,928. That is 11,111 fewer missed at `main`'s own
false count. §5 has the same comparison at the other depths.

**It is a loss of honesty in QUAL.** A QUAL of 10 claims one call in ten is wrong. On the genome at
10 reads, of `principled`'s SNP calls with QUAL 10 to 15, 22 in 100 are at no truth variant; on
`main` it was 3 in 100 (§5). Between QUAL 10 and 30 `principled`'s QUAL now says 6 to 10 Phred more
than the calls deserve.

**No correction was built.** The cause of the overconfidence is identified (§4): the same wrong
base in several reads at one position is far commoner than independent misreads predict, and
the multiplier was hiding that. The term that would model it is not small and cannot be measured
on one shallow sample alone (§6).

## What was run

All figures in this report were measured on rick on 2026-12-24 for this report, except the
figures quoted from the benchmark suite's own results, marked *suite*. Every run of mine used the `principled`
binary of the suite (9b47eaa5, copied to `~/dv-gap-day/false-snps-10x/bin/`), the psp files the
suite stored, and one parameters file per run: the suite's fitted file, edited where the table
says so. Scoring is the suite's: RTG vcfeval with `--ref-overlap`, once by genotype and once by
allele (`--squash-ploidy`), SNP rows. My rerun of the suite's own chromosome-20 run gives the
suite's 993 false and 3,757 missed exactly.

Two words used throughout:

- **Alt reads**: the reads at a site that show the variant base.
- **Multiplier**: `error_probability_multiplier` in the `[base_quality_calibration]` section of
  the parameters file. The caller multiplies the error probability of each read base by it. At 6,
  a base the sequencer stated at quality 30 (one error in 1,000) is treated as one error in 170.

Files are in `~/dv-gap-day/false-snps-10x/` on rick; the scripts are also in
`tmp/false-snps-10x/` of the `principled` worktree on the laptop.

## 1. Which records are the extra false SNPs

### 1.1 Real sites

Chromosome 20 at 10 reads. Each of these is a false SNP in `principled` (the allele is not in the
truth set) for which `main` wrote no record. *60 reads* is the same sample's 60-read alignment at
the site, bases of quality 20 or more.

| position | change | QUAL | ref, alt reads | alt reads: base quality | alt reads: strand | alt reads: other mismatches in the read | at 60 reads: ref, alt |
|---|---|---:|---|---|---|---|---|
| 1,276,973 | A>G | 4.3 | 9, 2 | 20, 34 | both forward | 3, 0 | 59, 2 |
| 2,036,603 | A>G | 4.5 | 3, 3 | 7, 10, 18 | all forward | 5, 4, 12 | 29, 0 |
| 2,499,571 | T>G | 5.4 | 8, 3 | 27, 27, 13 | all forward | 21, 20, 4 | 33, 4 |
| 3,471,548 | T>G | 5.4 | 8, 3 | 24, 22, 20 | all forward | 10, 20, 18 | 39, 4 |
| 3,484,322 | G>T | 5.4 | 13, 4 | 24, 30, 24, 24 | all forward | 0, 1, 0, 1 | 63, 5 |
| 3,790,667 | T>G | 3.8 | 3, 3 | 7, 7, 30 | all forward | 6, 7, 5 | 40, 1 |
| 5,869,647 | A>C | 3.3 | 3, 3 | 15, 13, 8 | all reverse | 6, 2, 2 | 23, 1 |
| 11,536,834 | C>A | 9.2 | 6, 4 | 7, 25, 29, 10 | all forward | 7, 13, 18, 9 | 17, 2 |

At every one of the eight the alt reads are all on one strand, and at five of them most of the alt
reads have 4 or more other mismatches with the reference. chr20:3,484,322 is the other kind: four
clean reads of one strand showing a base that 5 of 68 reads show at 60 reads.

**chr20:3,790,667, read by read.** Six reads cover it. Three show the reference T at base
qualities 37, 25 and 35. Three show G, all on the forward strand, at qualities 7, 7 and 30. Those
three reads start within 8 bases of each other, and in each the base qualities fall from about 35
to between 5 and 10 some 30 bases into the read and stay there; each has 6 to 8 mismatches with
the reference, most of them a G. The reference just before the site is `...CTCGTAGG[T]TCAG`: the
three reads read `GGG` where the reference has `GGT`. At 60 reads the site shows 40 reference
bases and one G at quality 20 or more, and 6 G at any quality. `principled` calls it 0/1 at QUAL
3.8. With the multiplier at 2 or at 5.87 no record is written, as on `main`.

**A true site of the same weight, chr20:3,454,780 G>A.** Six reads: four show G, two show A, one
on each strand, at qualities 24 and 19, in reads with 2 and 0 other mismatches. At 60 reads: 33 G,
21 A. It is a true heterozygote. `principled` calls it at QUAL 7.3; with the multiplier at 2, at
QUAL 3.2; with 5.87, and on `main`, there is no record.

These two sites are the trade in small: one multiplier decides both.

### 1.2 Counts

The net change hides an exchange. On the genome, 13,035 SNP records are false in `principled` and
not in `main`, and 3,585 are false in `main` and not in `principled`; on chromosome 20, 280 and
106. The truth SNPs missed by `main` and found by `principled` number 22,203 on the genome (421 on
chromosome 20), and 1,917 go the other way (34).

**The 13,035 records false in `principled` only**, genome:

| | records | share |
|---|---:|---:|
| the allele is not in the truth set (the rest: right allele, wrong genotype) | 11,503 | 88% |
| called heterozygous | 12,239 | 94% |
| 2 or 3 alt reads | 10,661 | 82% |
| QUAL below 10 | 8,242 | 63% |
| QUAL below 20 | 10,816 | 83% |
| `main` wrote no record at the site | 11,612 | 89% |
| `main` called the site with another genotype | 1,423 | 11% |
| `principled` with built-in parameters (`--defaults`) also calls the site | 11,808 | 91% |
| in a segmental duplication or low-mappability region | 3,258 | 25% |
| in a homopolymer or tandem repeat, outside those | 1,296 | 10% |
| elsewhere | 8,481 | 65% |

`main` wrote a reference call at none of them: where it did not call, it wrote nothing. Region
kinds are GIAB's stratification files, as the DeepVariant-gap harness holds them. Chromosome 20
gives the same shares within a few points, except that it has fewer segmental duplications (16%).

**The 3,585 records false in `main` only** are a different kind: 1,993 are sites `main` called
homozygous for the variant and `principled` calls, correctly, heterozygous.

## 2. The two parameters files

Chromosome 20 at 10 reads, every fitted quantity:

| quantity | `main` | `principled` |
|---|---:|---:|
| **error-probability multiplier** | **5.865, fitted** | **1.0, marked `recalibrated`** |
| site prior: weight on the reference allele | 1.7020 | 1.6988 |
| site prior: weight shared by the other alleles | 0.002114 | 0.002103 |
| expected heterozygosity | 0.001562 | 0.001555 |
| share of positions taken as duplicated | 0.000767 | 0.000764 |
| error rate of a read, from the joint fit | 0.001836 | 0.001845 |
| share of reads the joint fit takes as mismapped | 0.01431 | 0.01434 |
| inbreeding coefficient of the sample | 0, not fitted | 0, not fitted |
| misreads after a run of one base, 19 rows | | within 6% of `main`'s, row by row |

`principled`'s file has three sections `main`'s lacks:

- `[misplacement]`, the table of how often a read of each mapping-quality class is misplaced. **At
  10 reads it is empty**: `fitted_from = "shallow_alone"`, `sites = 0`, `classes = []`. A shallow
  sample alone is given no table and the aligner's own mapping quality is used, as
  `read_stray.md` §8 specifies.
- `[autozygosity]`, the inbreeding segments. The run found none for this sample (`0 segments`,
  `not_inbred`), so it changes no call.
- `[population_structure]`: one group.

So at 10 reads the fitted file of `principled` differs from its built-in parameters in almost
nothing that reaches a SNP call, which is why its fitted and `--defaults` results are close (993
and 943 false on chromosome 20). On `main` the fitted file carried the multiplier of 5.87 where
the built-in value was 2, which is why `main`'s fitted run had so many fewer false SNPs than its
`--defaults` run (819 against 1,120).

The multiplier is 1 by design, not by a failed fit. `base_quality_recalibration.md` §3.4 sets it
to 1 wherever the walk recalibrates base qualities, and §3.3 keeps the stated qualities for a
sample below 15 reads a position. The owner's decision of 2026-12-08, recorded in §5 there: *if a
correct recalibration creates more false heterozygous calls, those are for other modules to
handle.*

## 3. Attribution

Chromosome 20 at 10 reads, SNPs, genotype match. Each row is `principled`'s binary and its fitted
file with one thing changed.

| run | false | missed |
|---|---:|---:|
| `main`, fitted (*suite*) | 819 | 4,144 |
| `main`, built-in parameters, multiplier 2 (*suite*) | 1,120 | 3,863 |
| **`principled`, fitted** | **993** | **3,757** |
| multiplier 5.87, `main`'s fitted value | 716 | 4,186 |
| multiplier 2, the built-in value before recalibration | 814 | 3,870 |
| built-in parameters on the same psp (`--defaults`) | 943 | 3,767 |
| inbreeding segments off (`PVC_AUTOZYGOSITY=off`) | 993 | 3,757 |
| misplaced-read model off, psp rewritten (`PVC_READ_STRAY=off`) | 974 | 3,758 |
| per-read weight off, psp rewritten (`PVC_READ_WEIGHT=off`) | 1,017 | 3,759 |
| overlapping mates summed as on `main`, psp rewritten (`PVC_MATE_OVERLAP=sum`) | 1,263 | 3,744 |
| the three artifact penalties off (`PVC_ARTIFACT_PENALTIES=off`) | 1,245 | 3,754 |
| artifact tests as odds (`PVC_ARTIFACT_ODDS=on`) | 1,012 | 3,839 |

- **The multiplier accounts for all of it.** With `main`'s value `principled` has 103 fewer false
  SNPs than `main` and 42 more missed.
- **Every other new term of `principled` that could be switched removes false SNPs or changes
  nothing.** Treating an overlapping pair as one read removes 270. The per-read weight removes 24.
  The misplaced-read model adds 19. The site prior, the inbreeding and the misplacement table are
  equal or empty in the two files (§2), so there was nothing to swap.
- The exact posterior and the run-length recalibration have no switch and were not separated. The
  rows above leave them no part of the excess to explain.

The psp files of the three rewritten runs were regenerated from the 10-read alignment with the
switch set and called with `principled`'s fitted file, unchanged.

**The same swap at the other depths**, chromosome 20, false / missed:

| reads a position | `main`, fitted (*suite*) | `principled`, fitted (*suite*) | multiplier 2 | `main`'s multiplier |
|---|---:|---:|---:|---:|
| 5 | 3,220 / 19,593 | 3,149 / 19,252 | 2,995 / 19,354 | 2,921 / 19,723 (5.32) |
| 10 | 819 / 4,144 | 993 / 3,757 | 814 / 3,870 | 716 / 4,186 (5.87) |
| 30 | 145 / 516 | 166 / 444 | 131 / 458 | 118 / 521 (6.04) |
| 60 | 92 / 397 | 113 / 387 | 98 / 391 | 81 / 409 (6.01) |

The multiplier explains the extra false SNPs at 30 and 60 reads as well, where the recalibration
table and the misplacement table are both fitted.

**On the genome and in the tandem-repeat regions**, false / missed:

| benchmark | `main`, fitted (*suite*) | `principled`, fitted (*suite*) | `principled` with `main`'s multiplier |
|---|---:|---:|---:|
| genome, 10 reads | 34,092 / 185,928 | 43,540 / 165,642 | 33,215 / 186,503 (6.13) |
| tandem-repeat regions (`hg002_tr`), 300 reads | 389 / 10,522 | 578 / 10,385 | 338 / 10,509 (13.86) |

In the tandem-repeat regions at 300 reads `main`'s multiplier was 13.9, and putting it back gives
fewer false and fewer missed SNPs than `main`. The same swap in those regions at 10 reads, and
the genome with a multiplier of 2, were started and their results were not read: rick stopped
answering (connection refused) before they finished. If they completed they are in
`arms/tr.10x.multmain`, `arms/tr.10x.mult2`, `arms/tr.300x.mult2` and `arms/genome.10x.mult2`.

## 4. Why these sites are called

**The fitted multiplier was not at a bound and not short of data.** It was 5.3 to 6.3 at every
depth and on the genome, with a standard error of 0.01 to 0.15. It is the joint fit's error rate
for the read group (0.0018 a base) divided by the geometric mean of the error probabilities the
reads state (`src/parameter_estimation/calibration.rs`; its module comment gives 0.00029 for
HG002).

**It did not measure that bases are misread six times as often as stated.** Counted on 6 Mb of
chromosome 20 at 10 reads, at positions with no truth variant, on the caller's reads that have no
insertion or deletion:

| stated quality | bases | mismatches | measured quality |
|---|---:|---:|---:|
| below 10 | 572,015 | 88,346 | 8.1 |
| 10 to 19 | 912,027 | 16,736 | 17.4 |
| 20 to 29 | 2,939,744 | 4,405 | 28.2 |
| 30 or more | 56,284,806 | 9,284 | 37.8 |
| all | 60,708,592 | 118,771 | 27.1 |

No band is misread six times as often as it states: each band's measured quality lies inside
the band. Over all bases the rate is 0.0020, which is the
joint fit's 0.0018: the fit was right. But 74 in 100 of the mismatches are at bases stated below
quality 10, which are 1 base in 100. A geometric mean hardly sees that 1 in 100, so the ratio came
out near 6, and the multiplier then charged it to every base, the 93 in 100 stated at 30 or more
included. A base stated at 30 or more is wrong once in 6,000; multiplying its error by 6 is not a
better estimate of that base. So the recalibration's reading stands: as a statement about a base,
the multiplier was wrong.

**What the multiplier was standing in for is that misreads are not independent between reads.**
The caller multiplies the reads' error probabilities: two alt reads that are both misreads cost
the product of two small numbers. Counted on 3 Mb of chromosome 20 at 60 reads, at positions with
no truth variant and 20 reads or more, where the base is in fewer than a quarter of the reads,
bases of quality 20 or more:

| the same wrong base in | seen | predicted by independent misreads at the stated qualities |
|---|---:|---:|
| 2 or more reads | 824 positions | 290 |
| 3 or more reads | 224 positions | 0.9 |

And the stated qualities overstate the misreads there (39,375 seen against 69,631 predicted), so
against the measured rate the excess is about three times larger still. Whatever puts the same
wrong base in several reads, it is not a coincidence of separate misreads, and a model that
charges it as one writes a variant.

**What was measured about the reads that do it**, on the alt reads of the 257 sites of chromosome
20 that are false in `principled` only and whose allele is not in the truth set, against the alt
reads of the 421 truth SNPs that `principled` found and `main` missed:

| | newly false, 257 sites | newly found true, 421 sites |
|---|---:|---:|
| alt reads with 3 or more other mismatches in the read | 60% | 29% |
| alt reads with 6 or more | 38% | 14% |
| alt reads in a read with a soft clip | 34% | 14% |
| sites where every alt read has 3 or more other mismatches | 95 (37%) | 26 (6%) |
| sites with 3 alt reads: all on one strand | 69 of 82 (84%) | 12 of 53 (23%) |
| sites with 2 alt reads: both on one strand | 83 of 129 (64%) | 151 of 267 (57%) |
| sites whose alt reads are on one strand and show the base the read had just read | 99 (39%) | 27 (6%) |
| at 60 reads the alt base is in under 5% of the reads | 146 (57%) | 0 |
| at 60 reads, in 5% to 25% | 97 (38%) | 7 (2%) |
| at 60 reads, in 25% or more | 14 (5%) | 414 (98%) |
| alt reads with base quality below 20 | 41% | 34% |

So the typical new false SNP is the site of chr20:3,790,667: reads of one strand whose quality
collapsed part-way, misreading the same base the same way (A>C and T>G are 28% of the newly false
SNPs and 7% of the newly found).
Their low base qualities are stated honestly, and base quality alone does not separate them from
the true sites (41% against 34% of alt reads below quality 20; a true heterozygote at 10 reads is
often found with one good alt read and one poor one). What separates them is that the alt reads are
on one strand and carry many other mismatches.

**The tests that look at strand are switched off at this depth.** Among `principled`'s SNP calls
of QUAL below 20 on chromosome 20 at 10 reads, those with 3 or more alt reads all on one strand
are 119 false and 18 true; those where every alt read has 3 or more other mismatches are 126 false
and 45 true. The strand test of the site quality charges nothing at 3 alt reads or fewer and
ramps up to 7 (`BIAS_RAMP_NO_POWER_BELOW`, `src/calling/quality/artifact_correction.rs`). Its
comment says why: three reads land on one strand by chance often enough that the test removed
true heterozygotes at 5 reads. The allele-balance test has a like exemption at 3 alt reads or
fewer, and its comment gives its measurement as made *with the fitted base-quality multiplier*.
Both exemptions were set while the multiplier was doing this work.

## 5. QUAL of the extra false calls against the newly found true ones

Genome, 10 reads. *Newly false*: the 13,035 SNP records false in `principled` and not in `main`.
*Newly found*: the truth SNPs `main` missed and `principled` found, with `principled`'s QUAL at
the site (22,005 of the 22,203; the rest have no record at the truth position).

| QUAL | newly false | newly found |
|---|---:|---:|
| below 5 | 4,224 | 2,068 |
| below 7 | 6,265 | 3,669 |
| below 10 | 8,242 | 7,333 |
| below 20 | 10,816 | 17,612 |
| below 30 | 11,213 | 19,042 |
| all | 13,035 | 22,005 |

**No threshold separates them, and a low one is still worth having.** Below QUAL 5 the newly false
outnumber the newly found two to one. From 5 to 10 they are 4,018 against 5,265. From 10 to 20,
2,574 against 10,279.

**The whole call set at a QUAL threshold**, genome, 10 reads, false / missed:

| | false | missed |
|---|---:|---:|
| `main`, fitted, all calls | 34,092 | 185,928 |
| `principled`, fitted, all calls | 43,540 | 165,642 |
| `principled`, QUAL 5 or more | 39,035 | 168,195 |
| `principled`, QUAL 7 or more | 36,696 | 170,279 |
| `principled`, QUAL 10 or more | 34,279 | 174,628 |
| `principled`, QUAL 10.4 or more (`main`'s false count) | 34,037 | 174,817 |
| `principled`, QUAL 12.2 or more (DeepVariant's false count) | 33,019 | 177,752 |
| DeepVariant (*suite*) | 33,035 | 171,321 |

**At `main`'s false count, by depth**, chromosome 20, missed SNPs:

| reads a position | `main`, fitted | `principled` cut to the same false count | QUAL cut |
|---|---:|---:|---:|
| 5 | 19,593 at 3,220 false | 19,252 at 3,149 (all calls) | none |
| 10 | 4,144 at 819 | 3,873 at 819 | 7.1 |
| 30 | 516 at 145 | 465 at 144 | 4.8 |
| 60 | 397 at 92 | 408 at 92 | 16.2 |

At 60 reads `principled` is 11 missed SNPs behind at `main`'s false count. There the multiplier
does something a QUAL cut does not: with a multiplier of 2, `principled` has 98 false and 391
missed, and cutting the multiplier-1 calls to 98 false leaves 401 missed.

**What QUAL claims against what is found.** SNP calls by QUAL, allele match: of the calls in each
band, how many in 100 are at no truth variant. A QUAL of 10 claims 10 in 100; 20 claims 1.

| QUAL band | claims at most | `main`, genome | `principled`, genome | `principled`, chr20, multiplier 2 | `principled`, chr20, multiplier 5.87 |
|---|---:|---:|---:|---:|---:|
| 3 to 5 | 50 | 17 | 63 | 31 | 10 |
| 5 to 7 | 32 | 9 | 52 | 30 | 9 |
| 7 to 10 | 20 | 7 | 35 | 21 | 5 |
| 10 to 15 | 10 | 3 | 22 | 8 | 1 |
| 15 to 20 | 3 | 2 | 11 | 4 | 1 |
| 20 to 30 | 1 | 1 | 4 | 1.5 | 1 |
| 30 to 50 | 0.1 | 0.6 | 1.4 | 1.4 | 0.9 |

`main` was too modest below QUAL 15 and about right from 15 to 30. `principled` is too confident
in every band. Both are too confident from 30 to 50.

## 6. What a principled correction would be

Not built. Three things were considered.

**A term for the same wrong base recurring in several reads (recommended as the lead).** Instead
of multiplying the reads' error probabilities, the chance that no sample carries the variant
would allow a site its own misread rate, shared by the reads of one strand there. Two alt reads
then cost less than the square of one, by an amount measured on the data and not chosen: the
first pass of the recalibration already walks 10 Mb per sample and could count, as §4 does, how
often two reads share a wrong base against what its own table predicts. It changes nothing for a
variant with good support, because the evidence for the variant grows with every read and the
allowance does not.
*What it costs and where it fails:* it changes the read likelihood itself and adds a measured
rate to the parameters file; it is a design of its own, not a switch. **One shallow sample cannot measure it**: at 8 reads, two reads sharing a base is
exactly what a heterozygote looks like, which is why the count in §4 needs 20 reads and the
quarter rule. A sample at 30 reads or more measures its own; a cohort of shallow samples of one
sequencing run could pool; a single sample at 10 reads would have to borrow a stated value or go
without.

**Putting a multiplier back.** A multiplier of 2 gives `principled` fewer false and fewer missed
SNPs than `main` at 5, 10 and 30 reads (§3) and brings QUAL close to what it claims (§5). It is not
recommended: nothing measures the 2, the per-base measurement of §4 contradicts it, and choosing
it because it scores well against GIAB is tuning on the truth set.

**The strand test at three alt reads or fewer.** The exemptions of §4 are the place where the
separating signal is thrown away, and they were set under the multiplier. The existing odds form
of the tests (`PVC_ARTIFACT_ODDS=on`) does not recover it at 10 reads: 1,012 false and 3,839
missed, worse on both counts. A strand term belongs inside the recurrence term above (reads of
one strand sharing a misread rate), where strong evidence for a variant can outweigh it, and not
in a penalty subtracted afterwards.

## 7. Across the range

- **One sample at 3 to 10 reads** is where this shows most, and where nothing fitted protects the
  call: no recalibration table (below 15 reads), no misplacement table (a shallow sample alone),
  no strand or allele-balance test (3 alt reads or fewer). The calls are still better ranked than
  `main`'s (§5).
- **One sample at 30 to 60 reads**: the tables are fitted, and the multiplier still explains the
  extra false SNPs (21 at 30 reads, 21 at 60 on chromosome 20). At 60 reads a QUAL cut does not
  recover `main`'s result, so the recurrence matters there for more than QUAL.
- **300 reads**, tandem-repeat regions: the multiplier explains the extra false SNPs there too
  (578, and 338 with `main`'s 13.9 put back, against `main`'s 389; §3). The count of §4 says why
  it does not fade with depth: 224 positions with the same wrong base in three reads at 60 reads,
  in 3 Mb.
- **A cohort**: not measured. A misread that recurs at a site recurs in every sample sequenced the
  same way, so a cohort pools it: one alt read in each of many samples. `main`'s multiplier
  charged each of those reads; `principled` at multiplier 1 does not. The tomato benchmark would
  show whether false singletons and low-frequency sites rose between the two; that comparison is
  the next measurement worth making, before any design.

## Files

On rick, `~/dv-gap-day/false-snps-10x/`:

- `arms/<run>/`: each run of §3 (`calls.vcf.gz`, `parameters.toml`, `env.txt`, vcfeval output).
- `chr20.10x.main_vs_princ.tsv`, `genome.10x.main_vs_princ.tsv`: every SNP record false in one of
  the two callers only, with QUAL, genotype, read counts, region kind and what the other caller
  has. `genome.describe.txt` holds the counts of §1.2.
- `c20.newfalse.altreads.tsv`, `c20.newtrue.altreads.tsv`: the alt reads of §4, one row a read.
- `errrate.c20.10x.tsv`: the per-base count of §4.

Scripts (`describe.py`, `tally.py`, `roc.py`, `qualcal.py`, `reads.py`, `altreads.py`,
`classcal.py`, `errrate.py`, `recurrence.py`, `run_arm.sh`) are beside them.
