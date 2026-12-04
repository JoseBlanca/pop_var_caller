# Read linkage to a heterozygous neighbour as a test for false calls (2026-12-01)

**Question.** Can read pairs that join a called variant to a nearby confident heterozygous site
tell false SNP/indel calls from true ones in `pvc`?

**Answer: no, not usefully, on this data.** Over HG002 at 5×, 10× and 30×, the best simple
threshold removes 3 of 123 false variant calls and no true call. All 3 are at 10× and have QUAL
below 20, so a QUAL threshold of 20 removes them too. At 30× it removes none of 17. Most false
calls at 30× that read pairs do reach look like perfect heterozygotes. The reason is that their
neighbour is itself a false call from the same collapsed duplicate. **Recommendation: drop the
idea; do not build a filter.** Section 6 notes a lead that came out of the measurement, about the
duplication filter.

Branch `cq-read-link-check`, from main c45e3dc2. The scripts are in
[`read_linkage_false_calls_2026-12-01/`](read_linkage_false_calls_2026-12-01/).

## 1. The idea and the score

A true heterozygous variant sits on one of the two chromosome copies. A read pair that also covers
a confidently heterozygous neighbour shows, by the neighbour's allele, which copy the pair came
from. So for a true heterozygote, every pair showing the variant comes from one copy, and every
pair from that copy shows the variant. For a true homozygous alternative, pairs from both copies
show the variant and none shows the reference. A sequencing error, or a third copy collapsed onto
this place by mapping, gives a different pattern: variant pairs scattered over both copies, with
reference pairs on both copies too.

**The read table.** For each call, the read pairs informative at both sites are counted in four
cells:

| | variant at the call | reference at the call |
|---|---|---|
| copy 1 (neighbour shows its reference base) | v1 | r1 |
| copy 2 (neighbour shows its alternative base) | v2 | r2 |

**The score** (`spread_score`) is a log10 likelihood ratio between two explanations of that table:

- *Spread*: each pair shows the variant with one probability f, whatever its copy (f is fitted
  as variant pairs over all pairs).
- *A real genotype*: the best of three — variant on copy 1 only, variant on copy 2 only, variant
  on both. Each allows a misread at either site in 3 pairs in 100.

A positive score means the spread explains the table better. The score is 0 when no linked pair
shows the variant, since the table then says nothing about where the variant lies.

Example (a caught false call, chr4:4060076 at 10×): copy 1 has 3 variant and 6 reference pairs,
copy 2 has 0 and 4. A real heterozygote on copy 1 would have no reference pairs on copy 1. The
score is +6.18.

**What counts as a neighbour.** The same rule pvc uses when it writes phase from reads: a PASS
record of the same run, biallelic SNP, genotype 0/1, GQ 30 or more, not an STR record. It must
lie within 1,000 bases and outside the call's REF span. When several qualify, the one with the
most informative pairs is used.

## 2. Data and method

- **Sample and regions.** HG002 over the 1,000 GIAB-confident intervals of the benchmark suite's
  `hg002_5mb` (5.08 Mb; `benchmarks/human_genome_bottle/`). The full alignment is about 300×
  (301.3 measured). It was downsampled the way the suite does (`samtools view -s 42.<fraction>`)
  to 5×, 10× and 30×; the measured mean depths are 5.0, 10.0 and 30.0.
- **Calls.** pvc main, `call-from-alignments --defaults --call-satellites --hidden-dup-tag
  --threads 4`, over the 1,000 intervals. This is the suite's GIAB setting, plus `--hidden-dup-tag`,
  which keeps the sites the duplication filter would remove and marks them `hiddenDup` instead.
- **Truth.** GIAB v4.2.1 (`benchmarks/giab/all_bench_regions/`). Only calls lying wholly inside
  both the GIAB confident BED and the called intervals are scored.
- **Scoring** (`classify_calls.py`). This adapts the per-site comparison of
  `str_edge_fix2_early_stop_2026-11-30/sitecmp.py`. Each call is widened to every call and truth
  record overlapping or touching it. Both call sets' haplotype sequences are rebuilt over that
  stretch. A call is then one of:
  - **true**: both called haplotypes are truth haplotypes;
  - **false variant**: no truth record within the stretch, so the truth is homozygous reference;
  - **wrong genotype**: the truth has a variant there, but not the called one.

  "Touching" matters at repeats: GIAB writes an insertion on the base before a repeat, and pvc
  writes the repeat itself. Without it, 253 STR calls at 30× were scored as false variants. With
  it, 249 of them are true calls, 2 are wrong genotypes and 2 remain false variants.
- **Read alleles** (`read_linkage.py`, pysam). Reads are filtered as pvc filters them: no
  duplicates, QC failures, secondary or supplementary reads, and mapping quality 20 or more.
  - *At the neighbour*: the aligned base, with quality 20 or more.
  - *At the call*: the read's bases between two anchors are compared with each allele's expected
    sequence, and the nearest allele by edit distance is taken. The anchors are placed so that the
    stretch between them covers every place the aligner could have put an indel in a repeat.

  As a check, the pairs this assigns to each allele match the AD column. At 30×, true SNPs get
  122,774 variant and 54,361 reference pairs, against AD sums of 128,309 and 60,156. True STR
  records get 11,246 and 4,251, against 10,796 and 3,870.
- **Classes.** `snp` and `indel` are generic-path records; `str` is an STR record (`INFO/STR`).
  *STR flank* (`snp_flank`, `indel_flank`) is a generic-path call within 10 bases of an STR record
  of the same run.
- **Limit of the input.** The CRAM holds only reads mapped inside the 1,000 intervals. A mate
  mapped outside them is missing, which costs some linkage near interval edges.

## 3. How many calls can be reached

The table gives, per depth, class and verdict:

- *calls*: the number of calls;
- *neighbour*: calls with a confident heterozygous neighbour within 1 kb;
- *linked*: calls with at least one read pair that shows the variant and the neighbour's copy;
- *linked, ≥ 4 pairs*: the same, with at least four linked pairs in all, the fewest that can move
  the score far from 0.

STR flanks are folded into `snp` and `indel` here; section 4 gives them separately.

| depth | class | verdict | calls | neighbour | linked | linked, ≥ 4 pairs |
|---|---|---|---|---|---|---|
| 5× | snp | true | 4,884 | 2,213 | 1,236 | 354 |
| 5× | snp | false variant | 48 | 15 | 6 | 2 |
| 5× | snp | wrong genotype | 230 | 113 | 49 | 1 |
| 5× | indel | true | 341 | 148 | 83 | 25 |
| 5× | indel | wrong genotype | 28 | 15 | 6 | 0 |
| 5× | str | true | 373 | 164 | 81 | 23 |
| 5× | str | false variant | 1 | 0 | 0 | 0 |
| 5× | str | wrong genotype | 75 | 32 | 14 | 2 |
| 10× | snp | true | 6,294 | 3,962 | 2,586 | 1,152 |
| 10× | snp | false variant | 51 | 26 | 7 | 6 |
| 10× | snp | wrong genotype | 53 | 33 | 15 | 0 |
| 10× | indel | true | 452 | 264 | 167 | 63 |
| 10× | indel | wrong genotype | 10 | 6 | 2 | 0 |
| 10× | str | true | 566 | 337 | 193 | 63 |
| 10× | str | false variant | 6 | 2 | 1 | 0 |
| 10× | str | wrong genotype | 48 | 28 | 17 | 4 |
| 30× | snp | true | 6,653 | 4,537 | 3,819 | 2,877 |
| 30× | snp | false variant | 14 | 11 | 9 | 9 |
| 30× | snp | wrong genotype | 19 | 14 | 12 | 8 |
| 30× | indel | true | 510 | 337 | 275 | 202 |
| 30× | indel | false variant | 1 | 1 | 1 | 1 |
| 30× | indel | wrong genotype | 3 | 1 | 1 | 1 |
| 30× | str | true | 670 | 445 | 345 | 214 |
| 30× | str | false variant | 2 | 0 | 0 | 0 |
| 30× | str | wrong genotype | 11 | 5 | 4 | 2 |

In total there are 49 false variant calls at 5×, 57 at 10× and 17 at 30×: 123 over the three
depths. Few of them can be reached where they are numerous. At 5×, 2 of 48 false SNPs have four
linked pairs. At 10×, 6 of 51 do. At 30× most can be reached (9 of 14), but there are only 14.

## 4. Caught and lost

Counts of calls with `spread_score` at or above each threshold, written as *false variant caught /
wrong genotype caught / true lost*:

| depth | threshold | snp | indel | str | snp flank | indel flank |
|---|---|---|---|---|---|---|
| 5× | 0.5 | 2 / 0 / 0 | 0 / 0 / 0 | 0 / 1 / 0 | 0 / 0 / 0 | — |
| 5× | 1 | 2 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | — |
| 5× | 2 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | — |
| 10× | 0.5 – 2 | 3 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| 10× | 3 | 2 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| 10× | 4 – 6 | 1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| 30× | 0.5 | 0 / 0 / 2 | 0 / 0 / 0 | 0 / 0 / 3 | 0 / 0 / 0 | 0 / 0 / 0 |
| 30× | 1 | 0 / 0 / 1 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| 30× | 2 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |

(A dash means the depth has no call of that class. `summarize.py` prints the full sweep, up to 10.)

**The best simple threshold is 2** (the likelihood ratio favours spread by 100 to 1). It catches
3 false variant calls, all SNPs at 10×, and loses no true call at any depth: 0 of the 20,743 true
calls (5,598 at 5×, 7,312 at 10×, 7,833 at 30×). It catches none of the 49 false calls at 5× and
none of the 17 at 30×. STR records and STR flanks gain nothing at any threshold: no false call
in those classes reaches a score above 0.5, and no true one above 1.

**The false calls caught** (every one with a score of 0.5 or more):

| depth | locus | call | truth | QUAL / GQ | AD (ref, alt) | v1 r1 v2 r2 | score |
|---|---|---|---|---|---|---|---|
| 10× | chr4:4060076 | C>T 0/1 | hom-ref | 1.5 / 18 | 13, 3 | 3 6 0 4 | 6.18 |
| 10× | chr6:125093878 | A>T 0/1 | hom-ref | 14.1 / 19 | 6, 2 | 0 2 1 4 | 3.37 |
| 10× | chr6:125093843 | A>T 0/1 | hom-ref | 4.0 / 14 | 8, 2 | 0 2 1 2 | 2.00 |
| 5× | chr1:88334239 | G>A 0/1 | hom-ref | 19.0 / 22 | 5, 2 | 1 2 0 3 | 1.92 |
| 5× | chr11:9600579 | A>T 0/1 | hom-ref | 14.1 / 19 | 6, 2 | 1 2 0 3 | 1.92 |

**The true calls nearest to being lost.** None scores 2. These five, all at 30×, are every true
call scoring 0.5 or more:

| locus | call | truth | AD (ref, alt…) | v1 r1 v2 r2 | score |
|---|---|---|---|---|---|
| chr10:130024479 | A>G 1/0 | A/G | 4, 8 | 3 0 2 2 | 1.29 |
| chr20:34114452 | A₁₄ > A₁₆ 1/1 (STR) | CAA/CAA at 34114451 | 1, 22 | 1 1 0 0 | 0.93 |
| chr2:123912138 | A₁₃ > A₁₄ 0/1 (STR) | G/GA at 123912137 | 9, 10 | 1 1 0 1 | 0.72 |
| chr2:107438259 | C>T 0/1 | C/T | 19, 15 | 0 2 1 1 | 0.59 |
| chr10:75846166 | (TG)ₙ 1/2 (STR) | TTG/TTGTG at 75846177 | 1, 6, 7 | 0 0 3 1 | 0.59 |

Each scores above 0 because of one or two pairs that disagree with the called genotype.

## 5. Overlap with the existing filters

- **FILTER column.** Every scored call at every depth is PASS. The duplication filter, run with
  `--hidden-dup-tag`, marked no site at any depth (5,980 records at 5×, 7,480 at 10×, 7,883 at
  30×), and no site has `PARALOG_POST` of 0.1 or more. `EMNoConv` and `tooManyAlleles` do not
  occur either. So no existing filter removes any of the 123 false calls, and the read-linkage
  test overlaps nothing there.
- **QUAL.** pvc writes calls with QUAL below 20 as PASS (`--min-site-quality` defaults to 1). All
  3 calls caught at threshold 2 have QUAL below 20 (1.5, 4.0, 14.1) and GQ below 20. A QUAL
  threshold of 20 removes all three and more: at 10× it removes 43 of 51 false SNPs, for 171 of
  6,294 true SNPs lost. At 30× it removes 5 of 14 false SNPs, for 10 of 6,653 true ones lost. The
  read-linkage test adds nothing beyond that threshold.

**How the signal differs from the duplication filter.** The duplication filter compares, at
each site, the read depth and the alternative allele's share of reads against what one copy and
what a collapsed second copy would give (`doc/user/methods.md` §10). It looks at one site, across
samples. The read-linkage test looks at one sample, across two sites. It asks whether the
reference reads at the call come from the same copy as the variant reads. In principle it could
see a collapsed copy whose depth and allele share look ordinary. In practice, on HG002, the
collapsed copies carry several differences of their own, and those differences become the
neighbours (section 6).

## 6. Why it fails at 30×: the neighbour belongs to the same false haplotype

At 30×, 12 false variant calls have at least one linked pair. For 9 of them, the neighbour used is
itself a false variant call. All 9 look like a perfect heterozygote:

| locus | call | AD | neighbour (verdict) | v1 r1 v2 r2 | score |
|---|---|---|---|---|---|
| chr7:97925128 | C>T 0/1 | 31, 11 | 97925159 (false) | 0 24 11 0 | −9.00 |
| chr7:97925159 | A>G 0/1 | 35, 12 | 97925128 (false) | 0 22 10 0 | −8.21 |
| chr7:97925178 | C>T 0/1 | 29, 13 | 97925159 (false) | 0 24 11 0 | −9.00 |
| chr7:97924715 | C>T 0/1 | 30, 8 | 97925128 (false) | 0 8 6 0 | −3.97 |
| chr1:248273503 | T>G 0/1 | 17, 4 | 248273507 (false) | 0 13 4 0 | −3.80 |
| chr1:248273507 | G>A 0/1 | 17, 4 | 248273509 (false) | 0 16 4 0 | −4.08 |
| chr1:248273509 | G>C 0/1 | 16, 4 | 248273507 (false) | 0 16 4 0 | −4.08 |
| chr1:248273011 | A>G 0/1 | 20, 4 | 248273503 (false) | 0 1 3 0 | −0.92 |
| chr8:67662433 | TACACACG>TACACACACG 0/1 | 26, 8 | 67662410 (false) | 0 16 7 0 | −5.83 |

Each is a cluster of false heterozygotes in which every site shows the variant in about a quarter
of reads. The reads carrying one cluster variant carry all the others, so they come from one
haplotype that is not one of HG002's two copies at this place. It is a third copy, mapped here.
When the neighbour is a site of that third copy, "copy 2" means "the third copy", and the variant
is perfectly linked to it.

The only thing that still separates these calls from true heterozygotes is the share of pairs on
the variant's copy. For a true heterozygote it is about a half. For these calls it is about a
quarter to a third:

- at 30×, 7 of 8 false heterozygous calls with 8 or more linked pairs (and at least 2 variant
  ones) have under 35% of their pairs on the variant's copy;
- so do 190 of 1,496 true heterozygous calls.

So that share loses about 27 true calls for every false one it catches. It is also the
neighbour's allele balance seen through the reads, which is the duplication filter's own
evidence.

**A lead for the duplication filter.** The chr7 cluster carries the filter's evidence, but the
filter does not act on it. The four sites have depth 38–47 against a mean of 30, and
`PARALOG_LR` from +0.83 to +4.95 (positive favours a duplication). Yet `PARALOG_POST` is at most
1 in a million. The estimated rate of hidden duplications, fitted from one sample over 5 Mb, sets
the prior so low that the posterior stays near zero. This was not studied further here.

## 7. Across the range of inputs

- **At about 3×.** Reach falls with depth. Here, 7% of true SNPs at 5× (354 of 4,884) have four
  linked pairs; at 30× it is 43% (2,877 of 6,653). The phasing measurements in
  `doc/user/methods.md` §13 agree: from reads alone, 20 of 289 heterozygous SNPs (7%) were phased
  in 100 regions of HG002 at 3×. `doc/devel/ng/research/neighbour_evidence_hmm.md` §2 counts one
  adjacent heterozygous pair in five linkable at all at 3×. At 3× the test would reach a few
  percent of calls, and with one or two pairs each it cannot score far from 0. This was not run
  at 3×; the figure is extrapolated from 5× and the two sources above.
- **One sample against a cohort.** All measurements here are one sample. The test is per sample,
  so a cohort does not raise a sample's reach. Pooling tables across samples would add pairs only
  where several samples carry the same call. For a collapsed duplicate shared by the cohort, every
  carrier would show the same perfect linkage to the duplicate's own variants (section 6). For a
  sequencing error, which rarely repeats across samples, pooling adds nothing. The cohort's
  stronger tool for collapsed duplicates remains the duplication filter, whose power grows with
  the number of samples (`methods.md` §10).
- **Measured where.** All figures come from one human sample, 5.08 Mb, at 5×, 10× and 30×. The
  false calls are few: 49, 57 and 17. A larger region (whole chr20) would tighten the counts, but
  not reverse them. At 30×, 9 of the 12 linked false calls are linked to a false neighbour, and
  that is a property of how collapsed duplicates look, not of the sample size.

## 8. Recommendation

**Drop the idea.** At threshold 2, the best simple cut, the test removes 3 of 123 false variant
calls and no true call. All 3 already have QUAL under 20. The false calls left at 30× are clusters
from collapsed duplicates, and read linkage confirms them instead of exposing them. The one
signal in the tables that does separate them, a low share of pairs on the variant's copy, is the
allele-balance evidence the duplication filter already uses, and costs 27 true calls per false
one when used alone.

If anything is followed up, it is section 6's lead: why `hiddenDup` leaves the chr7 cluster's
`PARALOG_LR` of up to +4.95 at a posterior near zero in a single sample.

## Reproducing

```
S=doc/devel/reports/reviews/read_linkage_false_calls_2026-12-01
cargo build --release --bin pvc
mkdir -p tmp/catalog && cp <a GRCh38 catalog from pvc repeat-catalog> tmp/catalog/grch38.repeats.parquet
$S/run_hg002.sh 5x 10x 30x        # downsample, call, classify_calls.py, read_linkage.py
uv run python $S/summarize.py --tmp tmp/hg002 --depths 5x 10x 30x
uv run python $S/extras.py --tmp tmp/hg002 --depths 5x 10x 30x
```

Each depth takes about a minute on 4 threads. `summarize.py` prints the reach and sweep tables;
`extras.py` prints the FILTER and QUAL counts, the neighbours' verdicts, the copy-share figures and
the per-call examples.
