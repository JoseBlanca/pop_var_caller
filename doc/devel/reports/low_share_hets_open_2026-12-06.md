# What separates true from false low-share heterozygous SNPs: HG002, 30x, six chromosomes (2026-12-06)

*Analysis only; no change to pvc. pvc main + fix A (`tmp/bin/pvc_fixA`) run locally on chromosomes 17–22
of rick's 30x HG002 CRAM, the CRAM DeepVariant's suite run used, with `--min-site-quality 0
--hidden-dup-tag --explain-loci`. Labels from GIAB v4.2.1 inside its confident regions. Every figure is
one sample at 30x. §7 says what the findings would and would not carry to 10x, 3x and a large cohort;
none of that was measured.*

## 1. Answer

**The information that separates them is mostly already inside pvc. Where the allele-balance penalty
removes a call, two things tell true from false: how deep the site is, and how clean the variant
reads are.** A true low-share heterozygote is usually a site with fewer reads than typical, where
chance left only 2–3 reads carrying the variant. Those reads have high base quality, map uniquely and
carry no other mismatches. A false one is usually a site with more reads than typical (a collapsed
duplication), or one whose variant reads look like sequencing error: low base quality, a run of the
variant base beside the site, clipped reads, all on one strand.

pvc's allele-balance penalty does not look at either. It is a two-sided binomial p-value: how unlikely
this split is for a heterozygote. It never asks whether a duplication or an error would explain the
reads better. At a shallow site, a p-value of 1 in 100 is enough to remove a call whose own quality is
only about 10.

Measured on the **contested** candidates: candidates where pvc built the locus, kept the variant allele,
the reads alone favour 0/1 over 0/0, and pvc still wrote nothing (§2). There are 580 true and 23,928
false ones on the six chromosomes. Thresholds were chosen on chromosomes 17, 19 and 21 and are reported
on 18, 20 and 22:

| rule (calling the candidates it keeps) | train: true, false | test: true, false |
|---|---|---|
| **A′.** allele-balance penalty above 11.65, at most 3 variant reads, strand penalty at most 6.35, hidden-duplication posterior at most 0.03 (all pvc's own numbers) | 99, 42 | **85, 24** |
| A′ and variant reads' mean base quality ≥ 27 (combination chosen after seeing both halves) | 96, 38 | 85, 17 |
| **B6.** variant reads' mean base quality ≥ 27, depth at most 0.96 of typical, pvc's mean variant-read MAPQ ≥ 69.3 (every variant read at novoalign's maximum of 70), variant reads carrying at most 1 other mismatch on average | 78, 27 | 63, 20 |
| A′ or B6 | 127, 62 | 109, 42 |
| *DeepVariant calls it (reference)* | *237, 260* | *183, 145* |

- **Rule A′ uses only numbers pvc computes today**, and it is stable across chromosomes: it keeps
  more true than false calls on all six (§5.2). Over the six chromosomes it keeps 184 true and 66 false
  calls. These chromosomes hold 12.4 in 100 of the truth heterozygous SNPs, so scaled to the genome
  that is roughly 1,500 misses fixed against 530 false SNPs added: about 950 fewer errors.
- **A fitted model shows how much more there is.** Gradient-boosted trees fitted on the train
  chromosomes, given every feature family, rescue 179 true against 37 false on the test chromosomes.
  The same model given only pvc's own numbers rescues 133 true against 45 false (§4.2). Of the new
  families, **mapping** (the variant reads' mapping quality and alignment scores) adds most, and
  **sequence context** (a run of the variant base beside the site) second.
- **The 0/0 genotypes the prior holds back are much harder.** Of the 580 true contested candidates,
  211 were held at 0/0, against 18,515 false. No simple rule keeps more true than false there; the
  all-family model gains 45 true against 28 false on test (§6). Neither rule above reaches them: every
  call A′ or B6 keeps was removed by the artifact penalties (both rules read numbers that pvc writes
  only for records it emits, so a 0/0 candidate cannot pass them).
- **What does not separate:** whether the variant reads come from distinct fragments, whether a read's
  mate agrees, insert size, improper pairs, position in the read, the reference reads' mismatches,
  reads below MAPQ 20, CpG, GC and the GIAB strata (§5.3). Linkage to other mismatches in the same reads
  separates weakly (§5.3); another agent is studying it in depth.

## 2. Data and method

- **Reads.** Chromosomes 17–22 streamed whole from rick's `/media/giab/coverage_alignments/HG002/HG002.30x.seed42.cram`
  (novoalign, the CRAM DeepVariant ran on) with read-only `samtools view -@2`.
- **Candidates.** `bcftools mpileup` at every position: MAPQ ≥ 20 (pvc's floor), base quality ≥ 10, no
  BAQ, orphan pairs kept, overlapping mates both counted. A candidate is a position with at least 2
  reads of its most common non-reference base, where that base's share of reference-plus-variant reads
  (the **variant share**) is below 0.30, inside GIAB's confident regions. This is wider than the
  question's "under a quarter" so that the edge is not cut; 2,670 of the 8,488 true candidates are
  below 0.25.
- **Labels.** *True*: the truth has a heterozygous SNP there with the same variant base. *False*: the
  truth has no variant at the position and no indel spanning it. Anything else (truth homozygote,
  another base) is left out.
- **pvc's fate.** pvc_fixA run over each whole chromosome with `--defaults --call-satellites
  --min-site-quality 0 --hidden-dup-tag`, and `--explain-loci` on every candidate position. That gives,
  per candidate, the likelihoods of 0/0 and 0/1, the uncorrected site quality, the three artifact
  penalties, the hidden-duplication posterior and the final outcome. A default run removes records with
  QUAL below 1 and drops the hidden-duplication ones, so "QUAL<1" and "hidden-duplication filter" below
  are records a default run would not write.
- **DeepVariant's fate.** Its genome VCF from the suite run, which also lists its rejected candidates
  (`RefCall`, `NoCall`).
- **Features.** For each candidate, every read at the site was read with pysam (§4.1 lists them).
  "Variant reads" and "reference reads" are those at MAPQ ≥ 20 and base quality ≥ 10 carrying that base.
  Typical depth is the chromosome's median candidate depth (27–30 reads).
- **Separation.** **AUC** below is the chance that a randomly chosen true candidate scores on the "true"
  side of a randomly chosen false one: 0.5 means no separation, 1.0 perfect.
- **Against overfitting.** Train on chromosomes 17, 19, 21 (323 true, 14,640 false contested), test on
  18, 20, 22 (257 true, 9,288 false). Every threshold and model is fitted on train. A rescue is worth
  making when it keeps more true than false calls: each true one removes a miss, each false one adds a
  false SNP.

## 3. The labelled set

### 3.1 Every low-share candidate, by what pvc did

| pvc outcome | true | false | DeepVariant calls: true | DeepVariant calls: false |
|---|---|---|---|---|
| called | 7,514 | 628 | 7,482 | 278 |
| QUAL < 1 after the artifact penalties | 357 | 4,585 | 300 | 98 |
| genotype 0/0 (prior) | 280 | 106,745 | 140 | 105 |
| hidden-duplication filter | 12 | 828 | 10 | 256 |
| allele not kept as a candidate | 37 | 66,796 | 8 | 20 |
| inside a longer pvc locus (STR bundle or multi-base generic locus) | 288 | 9,691 | 275 | 18 |
| **total** | **8,488** | **189,274** | 8,215 | 775 |

**Where to look:** the QUAL < 1 row. DeepVariant calls 300 of its 357 true candidates and 98 of its
4,585 false ones; pvc writes none. That row is most of the gap. In the 0/0 row DeepVariant's advantage
is smaller (140 true against 105 false). At the hidden-duplication filter DeepVariant is worse: it calls
256 false candidates there. The longer-locus row is the STR path's and is not studied here.

### 3.2 The contested candidates

Contested = pvc built a single-base locus, kept the variant allele, did not write it, and pvc's
likelihood of 0/1 exceeds that of 0/0. That condition drops 69 true candidates of the 649 uncalled
single-base ones (580 left).

| | train true | train false | test true | test false |
|---|---|---|---|---|
| QUAL < 1 after the artifact penalties | 197 | 2,763 | 160 | 1,822 |
| genotype 0/0 | 116 | 11,360 | 95 | 7,155 |
| hidden-duplication filter | 10 | 517 | 2 | 311 |
| **total** | **323** | **14,640** | **257** | **9,288** |

By stratum (both halves): segmental duplications 157 true, 2,364 false; low mappability 136, 1,151;
tandem repeats and homopolymers 26, 2,729; everything else 261, 17,684.

## 4. What separates

### 4.1 One feature at a time (contested candidates)

Each feature's threshold maximises, on train, the share of true candidates kept minus the share of
false ones kept. The top of the list:

| family | feature | AUC train / test | rule | test: true, false kept |
|---|---|---|---|---|
| base quality | variant reads' mean base quality | 0.93 / 0.94 | ≥ 22.7 | 247, 1,567 |
| pvc's own | strand and read-position penalty | 0.91 / 0.93 | ≤ 53.2 | 156, 668 |
| sequence context | run of the variant base right beside the site | 0.91 / 0.91 | ≤ 1 base | 225, 1,212 |
| mapping | variant reads' alignment score minus reference reads' (novoalign `AS`) | 0.85 / 0.87 | ≤ 93 | 219, 2,085 |
| mapping | share of variant reads soft-clipped | 0.85 / 0.82 | ≤ 0.125 | 190, 1,628 |
| pvc's own | likelihood of 0/1 over 0/0 (natural log) | 0.77 / 0.76 | ≥ 5.4 | 197, 2,938 |
| strand | minority strand's share of variant reads | 0.75 / 0.74 | ≥ 0.14 | 143, 875 |
| neighbourhood | other low-share candidates within 50 bases | 0.69 / 0.73 | none | 150, 2,175 |
| pvc's own | allele-balance penalty | 0.67 / 0.66 | ≥ 7.2 | 152, 1,496 |
| depth | depth relative to typical | 0.66 / 0.69 | ≤ 0.70 | 152, 2,924 |

No single feature keeps more true than false candidates; the false ones are 41 times as many. The
features that rank best are error signatures (base quality, homopolymer runs, clipping, strand), which
pvc already penalises in part. The allele-balance penalty alone separates weakly (AUC 0.66).

### 4.2 Feature families together

Gradient-boosted trees fitted on train, rescue threshold chosen on train to maximise true minus false,
counted on test (median of five seeds). "pvc's own" is the variant and reference read counts, depth,
the likelihood ratio, the uncorrected quality, the three penalties, the hidden-duplication posterior,
and pvc's pooled mean MAPQ of reference and variant reads.

| features | test AUC | test rescue: true, false | false kept at half the test trues |
|---|---|---|---|
| pvc's own | 0.960 | 133, 45 | 40 |
| + base quality | 0.985 | 151, 61 | 43 |
| + strand, orientation, position in read | 0.972 | 141, 42 | 35 |
| **+ mapping** | 0.978 | **169, 46** | **17** |
| + read cleanliness (other mismatches, indels) | 0.966 | 145, 43 | 34 |
| + fragments and duplicates | 0.959 | 135, 38 | 37 |
| + linkage to other mismatches | 0.963 | 144, 44 | 32 |
| + neighbourhood | 0.967 | 127, 36 | 37 |
| **+ sequence context** | 0.982 | **160, 40** | **25** |
| + strata | 0.977 | 127, 34 | 37 |
| **all families** | **0.994** | **179, 37** | **10** |
| all except mapping | 0.991 | 180, 72 | 34 |
| all except sequence context | 0.992 | 170, 33 | 10 |

**Where to look:** the last column. With pvc's own numbers, keeping half the test trues (129) also
keeps 40 false candidates; adding the mapping family brings that to 17, and all families to 10.
Removing mapping from the full set is the only removal that hurts much (34). For comparison,
DeepVariant on the same test candidates calls 183 true and 145 false.

In the model given only pvc's numbers, the features that matter most (permutation importance on test)
are the strand penalty, the hidden-duplication posterior, the likelihood ratio, the variant share and
the relative depth. With all families, the variant reads' mean base quality dominates; then the
homopolymer run beside the site, clipping, the hidden-duplication posterior and pvc's mean variant-read
MAPQ.

The model is fitted to this sample's truth. It measures how much information there is; it is not a
proposal to ship a classifier.

## 5. The two rules

### 5.1 Rule A′: pvc's own numbers

A shallow decision tree on pvc's own numbers, fitted on train, isolates one cell:

> allele-balance penalty above 11.65, at most 3 variant reads, strand and read-position penalty at most
> 6.35, hidden-duplication posterior at most 0.03.

In that cell the median site has 18–20 reads, 3 of them variant, and an uncorrected quality of 9–11
(true and false alike). The allele-balance penalty, 21–24, takes it to zero. Next to it in the same
tree, the calls with an allele-balance penalty above 11.65 and **4 or more** variant reads are 111 true
against 2,498 false (both halves). There the median false site has 33 reads, 1.14 times typical depth:
the collapsed-duplication signature. The count of variant reads is standing in for depth.

### 5.2 Rule A′ by chromosome

| chromosome | A′: true, false | A′ and variant base quality ≥ 27: true, false |
|---|---|---|
| chr17 (train) | 28, 21 | 27, 18 |
| chr18 (test) | 38, 8 | 38, 6 |
| chr19 (train) | 52, 13 | 51, 12 |
| chr20 (test) | 32, 3 | 32, 2 |
| chr21 (train) | 19, 8 | 18, 8 |
| chr22 (test) | 15, 13 | 15, 9 |

Every call A′ keeps was written as 0/1 with QUAL below 1, and all 184 true ones are truth 0/1, so
rescuing them gives the right genotype. Their GQ is low: median 11 for the true ones and 9 for the false
ones.

### 5.3 Rule B6, and what remains inside the rescued set

B6 asks for clean, uniquely mapped variant reads at a site no deeper than typical. It reaches partly
different calls from A′: together they keep 236 true and 104 false over both halves, all of them from
the QUAL < 1 row. By stratum: low mappability 51 true, 15 false; segmental duplications 41, 34; repeats
10, 18; elsewhere 134, 37. DeepVariant calls 206 of the 236 true and 14 of the 104 false, so it still
has information beyond these rules. Inside the set the features that still separate (all six chromosomes
pooled, descriptive) are the minority-strand share (AUC 0.71), the homopolymer run beside the site
(0.74 read from the false side), clipping and the alignment-score difference. These are the error
signatures again.

### 5.4 What does not separate

On the contested candidates, AUC on train / test, with the counts the best threshold keeps on test (of
257 true and 9,288 false):

| feature | AUC train / test | test: true, false kept |
|---|---|---|
| distinct fragments per variant read (overlapping mates) | 0.50 / 0.50 | 257, 9,288 |
| variant read whose mate, over the same base, reads otherwise | 0.51 / 0.52 | 257, 9,006 |
| distinct start positions per variant read (unflagged duplicates) | 0.52 / 0.51 | 241, 8,535 |
| insert size, variant minus reference reads | 0.54 / 0.53 | 186, 6,376 |
| variant reads in improper pairs, or with the mate elsewhere | 0.51 / 0.51 | 244–249, 8,647–8,842 |
| variant base within 10 bases of a read end | 0.52 / 0.51 | 40, 1,118 |
| other mismatches in the variant reads | 0.55 / 0.51 | 99, 2,323 |
| other mismatches in the reference reads | 0.52 / 0.52 | 144, 4,769 |
| reference minus variant mean MAPQ (MAPQ ≥ 20 reads) | 0.52 / 0.53 | 73, 829 |
| extra variant reads at MAPQ 5–19 | 0.54 / 0.55 | 34, 274 |
| read orientation (F1R2 against F2R1) | 0.59 / 0.53 | 135, 4,130 |
| CpG site | 0.60 / 0.59 | 55, 395 |
| GC in 101 bases | 0.60 / 0.66 | 147, 2,796 |
| segmental duplication / low mappability / repeat stratum | 0.60 / 0.57; 0.66 / 0.68; 0.53 / 0.54 | 61, 887; 119, 1,030; 244, 8,117 |
| hidden-duplication posterior, alone | 0.55 / 0.51 | 162, 2,133 |
| **linkage**: a mismatch shared by most variant reads, absent from the reference reads | 0.60 / 0.61 | 102, 1,689 |

Fragment and duplicate checks fail because unflagged duplicates and single-mate errors are rare here:
on test only 69 false candidates (and 1 true) have a pair whose two mates both carry the variant. Plain
MAPQ differences fail because, at most contested sites, both alleles' reads map at 70. The mapping
family's value in §4.2 comes from novoalign's alignment scores and from MAPQ falling *just* below the
maximum. The hidden-duplication posterior is weak alone but matters inside rule A′.

## 6. The genotype-0/0 group

These are contested candidates the genotype prior held at 0/0: 116 true against 11,360 false on train,
95 against 7,155 on test. The reads favour 0/1 by a median of 4.3 natural-log units at the true ones
and 2.3 at the false ones.

- **Single features.** The same ranking as in §4.1: the variant reads' mean base quality (AUC 0.95 /
  0.97) keeps 88 true and 542 false on test at ≥ 24.5.
- **Hand rules.** The best, "variant base quality ≥ 30, no run of the variant base beside the site, no
  clipped variant read, every variant read at MAPQ 70, at most 1 other mismatch, depth at most 0.96 of
  typical, likelihood ratio ≥ 3", keeps 8 true and 14 false on train, 9 and 10 on test.
- **Models.** pvc's own numbers: 19 true, 11 false rescued on test. All families: 45 true, 28 false.
  DeepVariant calls 47 true and 20 false here.

So most of the 0/0-held true heterozygotes cannot be told from errors by any feature tried, and the gain
available is about 1 error in 4 rescues.

## 7. The best two: what pvc has, what it would cost, and the range of inputs

**Rule A′ (allele-balance penalty, variant-read count, strand penalty, hidden-duplication posterior).**
- *What pvc has when it decides.* The three penalties and the read counts are computed together in
  `correct_site_quality` (`src/calling/quality/artifact_correction.rs`). The hidden-duplication
  posterior is not: it comes from the filter's later passes (`src/run/paralog_filter/`), which see only
  records that passed the QUAL threshold. Using it needs QUAL < 1 records kept until that filter has
  scored them. On chromosome 20 those are 7,008 of 126,851 records, so the filter's spill would grow by
  about 6 in 100. They would also enter the filter's rate fit, as they did in these runs.
- *Without the posterior* (rule A), the counts are 102 true, 67 false on train and 87, 36 on test.
- *The principled form.* The cell exists because the allele-balance penalty is a p-value against "a
  heterozygote", with no alternative. A test that compares a heterozygote against a collapsed
  duplication (variant share near 1/(2×copies), depth raised by the same factor) and against an error
  (low base quality, one strand, homopolymer context) would keep shallow, clean sites and still charge
  deep ones. Depth relative to typical is what the duplication alternative needs; pvc's coverage model
  already gives the expected depth for a window.
- *At 10x.* The thresholds do not carry. With 2 variant reads in 10 the two-sided binomial penalty is
  9.6, below the 11.65 in the rule. The penalty is also smaller there, so fewer calls are lost in the
  first place; how many was not measured.
- *At 3x.* The class barely exists: a variant share under 0.30 with 2 or more variant reads needs 7 or
  more reads at the site.
- *At high depth.* "At most 3 variant reads" stands in for "shallow site" only at 30x. At 100x the rule
  would never fire, which is safe but useless. This is why only the principled, depth-relative form is
  worth building.
- *In a cohort of thousands.* The allele-balance counts are pooled over the cohort. A heterozygote
  unlucky in one sample is diluted by the other carriers, so the problem shrinks for common variants.
  It remains for singletons, where one sample's counts are the site's counts, and then the rule behaves
  as at one sample. The hidden-duplication posterior is better estimated in a cohort.

**Rule B6 (clean, uniquely mapped variant reads at a site no deeper than typical).**
- *What pvc has.* Per-read base quality, the base beside the site and pvc's pooled mean MAPQ per allele
  are all present at the decision. Per-read other mismatches are what the misplacement term (branch
  `dvgap-misplace`) counts. Relative depth needs the coverage model's expected depth at the locus.
- *Aligner dependence.* "Every variant read at MAPQ 69.3 or more" is novoalign's maximum. For BWA
  (maximum 60) the condition must be written as "at the aligner's maximum". The rule was not tested on
  another aligner.
- *Range.* The relative-depth part scales with coverage. At 3x, mean base quality and MAPQ rest on
  one or two reads. In a cohort, `MQALT` is pooled across samples and must become per sample, as fix A
  already requires.

## 8. Caveats

- One sample, one aligner (novoalign), one depth. The labels are HG002's truth; HG002 is a cell line,
  so a real low-fraction variant in the culture is labelled false.
- The contested set needs pvc's likelihood ratio above zero, which leaves out 69 true uncalled
  candidates.
- B6's other-mismatch condition replaced the tree's novoalign alignment-score split, by my choice, to
  keep the rule independent of the aligner. A′ with base quality ≥ 27 was formed after seeing test
  counts; A′ and B6 were not.
- The genome-wide estimate scales the six chromosomes by their share of truth heterozygous SNPs
  (255,468 of 2,063,087 inside confident regions). Chromosomes 17–22 are richer in segmental
  duplications than average, so the scaling is rough.

## 9. Files

All under `tmp/low_share_open/`:
- `scripts/stream.sh` (reads from rick), `run_chrom.sh` (mpileup candidates and the pvc run),
  `build.py` with `features.py` and `parse_explain.py` (labelled tables), `multilocus.py`.
- `scripts/load.py` (strata, derived features, the split), `analyze.py` (§3, §4.1, §5.4), `model.py`
  (§4.2), `trees.py` (§4.2 importances, §5.1 trees), `rules.py`, `extras.py`, `residual.py`,
  `gtcheck.py` (§1, §5), `gt00.py` and `gt00_rules.py` (§6).
- `work/<chr>.parquet`: one row per labelled candidate with every feature, pvc's explain fields and
  DeepVariant's outcome; `work/contested.parquet`; the printed outputs `work/*.out` and `*.tsv`.
- `runs/<chr>/`: pvc's VCF, log and explain table per chromosome. `bams/` holds the six chromosome
  BAMs (about 7 GB) and can be deleted.
