# Where and why pvc misses the SNPs DeepVariant calls: HG002, whole genome, 10x (2026-12-06)

*Analysis only; no change to pvc. pvc 7020b34f (main 07a3b8fa with fixes 1 and 2 and fix A), the benchmark
suite's `pvc_fitted` arm on rick: `generate-psps`, then `estimate-parameters`, then `call-from-psps` with the
fitted parameters. It is compared with DeepVariant's suite run on the same reads,
`/media/giab/coverage_alignments/HG002/HG002.10x.seed42.cram` on rick. Both are scored by pvc_eval over GIAB
HG002 v4.2.1's confident regions, chromosomes 1–22. Every figure is one human sample at 10x. §5 says what each
fix risks at 3x and in a cohort; the 3x figures come from the same sample's reads thinned to 3x, not from a
cohort. The 30x analysis this repeats (`dv_gap_snp_breakdown_2026-12-05.md`) used the `pvc_defaults` arm of an
earlier commit, so §7's comparison mixes depth, arm and commit.*

## 1. Answer

**At an equal number of false SNPs, DeepVariant misses 54,800 fewer SNPs than pvc.** On vcfeval's SNP
quality curves (genotype must match), at 32,721 false SNPs, the end of pvc's curve, pvc misses 226,317 and
DeepVariant 171,517. Scored by pvc_eval at each caller's own threshold, pvc misses 193,327 truth SNPs and
DeepVariant 146,913, a gap of 46,414. pvc writes fewer false SNPs: 6,782 against 9,194. Most misses are shared.
What separates the callers is 50,167 SNPs only pvc misses, against 3,742 only DeepVariant misses.

**Nearly all of the gap is one kind of site: a heterozygous SNP in ordinary sequence with 2 variant reads
out of about 10.** pvc writes nothing at 44,503 of its 50,167 pvc-only misses, all truth heterozygotes. 72 in
100 of these lie outside segmental duplications, low mappability, MHC and repeats. At 6,000 of them sampled, the median site has 10 reads
at mapping quality 20 or more, 2 of them carrying the variant, at mapping quality 70 and base quality 34.5,
with no other mismatches to speak of (a median of 0.5). At 72 in 100 of them, exactly 2 reads carry the
variant. DeepVariant calls these from the same reads.

At 100 of the 44,503 sites, sampled and rerun locally with pvc's decision log (`--explain-loci`, which
prints every candidate, likelihood, penalty and fate), three things removed the call:

1. **The allele-balance penalty took the site's quality below 1 at 55 sites: about 24,500 genome-wide
   (20,100–28,800).** Before the penalties these sites have a quality (QUAL, Phred) of 3 to 18, median 6.5.
   Beside 2 variant reads, the allele-balance penalty grows with the reference reads: 3.4 Phred at 5, 7.5 at
   7, 11.8 at 9, 16.5 at 11. It is a p-value: it charges the improbability, for a heterozygote, of seeing so
   few variant reads. A true heterozygote with 9 reads shows 2 or fewer variant reads 9 times in 100, and one
   with 11 reads 3 times in 100; the sites pay 7.5 and 11.8 Phred for it.

   **This is signal pvc throws away, and it has a cheap fix: drop the allele-balance penalty at 3 or fewer
   variant reads.** pvc already does this for its strand and read-position penalty. On 10 Mb of chromosome
   20 at 10x it adds 84 correct calls and 7 false SNPs, and removes no call. Genome-wide that is about 19,000
   to 23,000 SNPs gained for 1,600 to 1,900 false ones, roughly a third of the gap. At 30x it adds at most 39
   true calls and 25 false on chromosome 20; at 3x, 1 true and 2 false on the 10 Mb.

2. **The genotype prior kept 0/0 at 26 sites: about 11,600 genome-wide (7,700–15,400).** The heterozygote
   leads 0/0 by up to 6.6 natural-log units, and the prior asks about 6.7. **This is a trade-off.** The best
   separating rule found keeps the calls whose variant bases have base quality 20 or more, whose variant reads
   are not the two mates of one fragment, and whose variant reads carry at most 2 other mismatches. It recovers
   37 true heterozygotes for 12 false SNPs on the 10 Mb, about 3 to 1.

3. **pvc built no locus at 16 sites: about 7,100 genome-wide (3,900–10,300).** At 14 of them the second
   variant read carries the variant inside a soft clip, the read end the aligner declined to align. pvc
   counts one variant read and needs two to build a locus. DeepVariant realigns reads locally and counts two.
   Counting soft-clipped bases whose clipped segment otherwise matches the reference finds 80 true sites and
   20 false on the 10 Mb: partly signal, but each recovered site is then a 2-read call that still has to
   pass causes 1 and 2.

The other 3 sampled sites are repeat loci pvc did not write.

**The fitted base-quality multiplier is wrong, but fixing it does not close the gap.** The fit multiplies
every read's reported error probability by 6.15. Measured on the reads, the reported qualities are accurate
or slightly pessimistic: across all bases, the errors are 0.69 of what the qualities claim. A base reported at
Phred 35, a quarter of all bases, is wrong 1.3 times in 10,000; pvc scores it as wrong 19 times in 10,000.
This makes a 2-read heterozygote weak evidence. It is why the defaults arm, at the built-in multiplier of 2.0,
calls 22,489 of the fitted arm's 44,503 missed heterozygotes. But changing the multiplier moves pvc along its
quality curve rather than lifting it. On the 10 Mb, at 150 false SNPs, multipliers of 2.0, 1.0 and 0.69 miss
818 to 825 SNPs; at 200 false SNPs, 789 to 797. With the allele-balance fix in place, going from 6.15 to 2.0
adds 74 true calls for 51 false. The multiplier sets where pvc sits on the curve. The allele-balance penalty
is what keeps pvc below DeepVariant's curve.

**The smaller classes** (§4.1):
- **Heterozygotes called homozygous: 1,906 pvc-only, 519 DeepVariant-only.** 71 in 100 have exactly one
  reference read, which the inflated multiplier makes cheap to explain as an error. The defaults arm gets 955
  of them right.
- **Homozygotes with no record: 1,034.** These are the 30x analysis's mapping-quality-5-to-19 reads (16 of 17
  sampled), the target of fix B in `fixA_badly_mapped_minority_2026-12-05.md`.
- **Homozygotes called heterozygous: 510 pvc-only against 1,252 DeepVariant-only.** pvc is ahead here; at 30x
  this was pvc's second-largest class.
- **Different alleles: 2,210.** Mostly a pair of nearby truth SNPs where pvc called one and missed the
  other (1,052), or a truth site with two variant alleles called with one (495).

**What is different from 30x** (§7). At 30x, 46 in 100 pvc-only misses lay in low-mappability sequence; at
10x, 67 in 100 lie in unique sequence. The same two removal steps lead, the allele-balance penalty and then
the prior. At 30x, though, the penalty's removals were 51 true against 87 false, and at 10x they are 85 true
against 7 false. The hidden-duplication filter, 8 in 60 sampled misses at 30x, is 0 in 100 at 10x.

## 2. Data and method

- **Runs.** pvc 7020b34f, both suite arms at 10x on rick, under
  `~/pop_var_caller-fixA-combined/benchmark_results/pvc/7020b34f/giab_genome/10x/`. `pvc_fitted` is analysed;
  §1 and §5 give `pvc_defaults`' headline numbers. DeepVariant: `~/pop_var_caller/benchmark_results/
  competitors/giab_genome/10x/deepvariant/`, run on the same CRAM. All three are scored by the same pvc_eval
  code and STR regions.
- **Scorer.** As at 30x. A **missed SNP** is a truth SNP outside pvc_eval's STR regions whose outcome is
  *only in the truth*, *same alleles, other genotype* or *different alleles*. A **false SNP** is *only in the
  calls*. A miss is **pvc-only** when no DeepVariant miss overlaps it, and a false SNP is pvc-only when
  DeepVariant has no false or wrong call within 5 bases. DeepVariant-only is the reverse. The 30x scripts
  were reused unchanged apart from paths.
- **Strata.** GIAB v3.3 stratifications, as at 30x. "In / at the edge / near" a repeat means inside, within 5
  bases, within 50 bases.
- **Reads.** 18,390 sites were streamed from rick's 10x CRAM with read-only `samtools view` (one thread):
  6,000 sampled pvc-only heterozygotes with no record, every other pvc-only miss, 2,000 sampled DeepVariant-only
  misses, every pvc-only false SNP, and 600 correctly called SNPs each in low mappability, segmental
  duplications and unique sequence as controls. Reads flagged duplicate, secondary, supplementary or QC-fail
  were left out, as pvc leaves them out.
- **Local reruns of sampled sites.** `tmp/bin/pvc_fixA` (main and fix A) ran `call-from-alignments` with
  `--explain-loci` on ±1,000 bases around 190 sampled pvc-only misses. Three arms: the genome run's fitted
  parameters file (`--parameters`); the same with `--min-site-quality 0 --hidden-dup-tag`, which keeps every
  call the default run removes so its penalties can be read; and `--defaults`. The catalog was the oracle's
  GRCh38 catalog, not the suite's copy.
- **Chromosome 20, 10–20 Mb.** The same three arms were run on the whole 10 Mb from the 10x CRAM, with the
  decision log over every base. **Reproduction:** the fitted arm's local SNP records match the genome run's
  at 12,990 of 12,991; the defaults arm's at 13,185 of 13,190. Further arms replaced the fitted multiplier
  with 2.0, 1.0 and 0.69 in a copy of the parameters file. Calls were scored against the truth inside the
  confident regions, genotype required to match: 13,302 truth SNPs.
- **Scaling to the genome.** The rerun shares carry sampling error: a share of 55 in 100 carries about ±10
  points at 95 in 100 confidence, and the ranges in §1 and §4.3 are those intervals. Counts measured on the
  10 Mb are scaled two ways. The region holds 0.45 in 100 of the truth SNPs (13,302 of 2,984,172), and 0.37 in
  100 of the pvc-only heterozygotes with no record (164 of 44,503). Scaling by each gives the ranges quoted.
- **3x.** The 10 Mb's reads thinned to 30 in 100 (`samtools view -s 42.3`, 207,084 reads), run with the 10x
  fitted parameters and with `--defaults`. A real 3x run would fit its own parameters.

## 3. Where: by kind of sequence

### 3.1 Missed SNPs

Strata overlap. "Enrichment" is the stratum's share of pvc-only misses divided by its share of truth SNPs.

| stratum | truth SNPs (share) | pvc misses | DV misses | gap | **pvc-only** | DV-only | share of pvc-only | enrichment |
|---|---|---|---|---|---|---|---|---|
| tandem repeat or homopolymer ≥7: inside | 59,807 (2.0%) | 4,884 | 3,738 | +1,146 | 1,355 | 200 | 2.7% | 1.3 |
| … at the edge (≤5 bases) | 23,871 (0.8%) | 1,328 | 907 | +421 | 480 | 61 | 1.0% | 1.2 |
| … near (6–50 bases) | 380,311 (12.7%) | 23,213 | 17,053 | +6,160 | 6,736 | 572 | 13.4% | 1.1 |
| homopolymer of 4–6 beside the site | 211,811 (7.1%) | 13,606 | 10,354 | +3,252 | 3,498 | 245 | 7.0% | 1.0 |
| segmental duplication | 105,518 (3.5%) | 18,281 | 15,912 | +2,369 | 2,664 | 295 | 5.3% | 1.5 |
| low mappability, not segdup | 118,180 (4.0%) | 20,754 | 16,664 | +4,090 | 4,533 | 443 | 9.0% | 2.3 |
| GC above 65% | 54,410 (1.8%) | 6,832 | 5,469 | +1,363 | 1,504 | 139 | 3.0% | 1.6 |
| GC below 25% | 112,138 (3.8%) | 3,038 | 1,890 | +1,148 | 1,218 | 66 | 2.4% | 0.6 |
| MHC | 14,093 (0.5%) | 1,687 | 1,504 | +183 | 267 | 84 | 0.5% | 1.1 |
| KIR or VDJ | 2,463 (0.1%) | 161 | 123 | +38 | 42 | 4 | 0.1% | 1.0 |
| HG002 CNV/SV regions | 2,341 (0.1%) | 734 | 715 | +19 | 67 | 48 | 0.1% | 1.7 |
| SNP cluster (another SNP within 10 bases) | 102,293 (3.4%) | 12,583 | 10,057 | +2,526 | 2,798 | 266 | 5.6% | 1.6 |
| **none of the named strata** | 2,202,259 (73.8%) | 122,106 | 90,813 | **+31,293** | **33,398** | 2,104 | **66.6%** | 0.9 |
| **total** | 2,984,172 | 193,327 | 146,913 | **+46,414** | **50,167** | 3,742 | | |

"None" excludes the repeat rows, segdup, low mappability, GC, MHC and KIR/VDJ. **Where to look:** the "none"
row holds two thirds of the pvc-only misses at an enrichment of 0.9. The gap is spread over the genome in
proportion to the SNPs, not concentrated in difficult sequence. Low mappability is still enriched (2.3) but
holds 9 in 100.

### 3.2 Missed SNPs, each site counted once

First match wins, in the order of the rows.

| stratum | truth SNPs | pvc misses | DV misses | pvc-only | DV-only | gap |
|---|---|---|---|---|---|---|
| segmental duplication | 105,518 | 18,281 | 15,912 | 2,664 | 295 | +2,369 |
| low mappability, not segdup | 118,180 | 20,754 | 16,664 | 4,533 | 443 | +4,090 |
| MHC | 12,269 | 1,447 | 1,287 | 233 | 73 | +160 |
| inside a repeat | 55,000 | 4,103 | 3,111 | 1,176 | 177 | +992 |
| at a repeat's edge | 23,127 | 1,241 | 835 | 463 | 58 | +406 |
| near a repeat | 356,039 | 19,462 | 13,969 | 5,986 | 489 | +5,493 |
| high GC | 40,669 | 4,242 | 3,326 | 993 | 77 | +916 |
| low GC | 69,456 | 1,616 | 943 | 697 | 24 | +673 |
| none | 2,203,914 | 122,181 | 90,866 | 33,422 | 2,106 | +31,315 |

## 4. What pvc did, and why

### 4.1 What pvc wrote at the pvc-only misses

| what pvc wrote | none | segdup | low mappability | repeat (in, edge, near) | MHC | **total** | shared with DV | DV-only, for comparison |
|---|---|---|---|---|---|---|---|---|
| no record; truth heterozygous | 32,127 | 2,062 | 3,404 | 6,728 | 182 | **44,503** | 114,536 | 1,364 |
| different alleles or a merged record | 1,414 | 149 | 281 | 333 | 33 | 2,210 | 3,258 | 323 |
| homozygous; truth heterozygous | 1,214 | 72 | 163 | 444 | 13 | 1,906 | 14,340 | 519 |
| no record; truth homozygous | 237 | 242 | 483 | 68 | 4 | 1,034 | 9,129 | 283 |
| heterozygous; truth homozygous | 119 | 139 | 201 | 50 | 1 | 510 | 1,603 | 1,252 |
| no record; truth two variant alleles | 1 | 0 | 1 | 2 | 0 | 4 | 251 | 1 |

The hidden-duplication filter drops a record rather than tagging it, so a filtered call shows as "no record".
The "different" row is mostly a truth heterozygote written as another allele combination of the same group
(truth 0/1 written 0/2 or 0/3: 1,052). That is a pair of nearby truth SNPs of which pvc called one; at the
sampled chr2:162,777,811 the missed one is a 2-read heterozygote removed by the allele-balance penalty. The
rest are mainly truth sites with two variant alleles called with one (495).

By outcome over all misses, against DeepVariant, the gap is: heterozygote with no record +43,622 (159,039
against 115,417); different alleles +1,376; heterozygote called homozygous +1,307 (16,246 against 14,939);
homozygote with no record +855 (10,163 against 9,308). Homozygote called heterozygous goes the other way, −779
(2,113 against 2,892).

**The defaults arm** (`pvc_defaults`, multiplier 2.0, no fit) misses 166,961 SNPs and writes 14,740 false
ones, against DeepVariant's 146,913 and 9,194. Its pvc-only misses are 25,900, 21,812 of them heterozygotes
with no record; DeepVariant-only 5,823. It gets right 22,489 of the fitted arm's 44,503 pvc-only heterozygotes
with no record, 955 of its 1,906 heterozygotes called homozygous and 1,033 of its 2,210 "different" sites. On
vcfeval's curve at 32,721 false SNPs it misses 223,551, which is 2,766 fewer than the fitted arm at the same
point and 52,034 more than DeepVariant.

### 4.2 The reads at those sites

Medians over sites, reads at mapping quality (MAPQ) 20 or more unless stated. "Variant share" is variant
reads over all reads.

| sites | n | reads | variant reads | variant reads at MAPQ 5–19 | variant share | variant reads' MAPQ | reference reads' MAPQ | variant reads' other mismatches |
|---|---|---|---|---|---|---|---|---|
| pvc-only: no record, truth het (sampled) | 6,000 | 10 | **2** | 0 | **0.20** | 70 | 70 | 0.5 |
| … of which unique sequence | 5,266 | 10 | 2 | 0 | 0.20 | 70 | 70 | 0.5 |
| … of which low mappability, not segdup | 463 | 8 | 2 | 0 | 0.22 | 66.5 | 70 | 0.5 |
| pvc-only: hom, truth het | 1,906 | 8 | 7 | 0 | 0.89 | 70 | 70 | 0 |
| pvc-only: no record, truth hom | 1,034 | **1** | 1 | **1** | 1.0 | 36 | 15 | 1 |
| pvc-only: het, truth hom | 510 | 7 | 6 | 0 | 0.80 | 70 | **39** | 0.5 |
| DV-only: no record, truth het (sampled) | 747 | 6 | 2 | 0 | 0.33 | 70 | 70 | 0.5 |
| correctly called, low mappability | 600 | 9 | 6 | 0 | 0.62 | 70 | 70 | 0 |
| correctly called, segdup | 600 | 9 | 6 | 0 | 0.77 | 70 | 70 | 0 |
| correctly called, unique | 600 | 10 | 6 | 0 | 0.67 | 70 | 70 | 0 |

**Depth is not short and the reads are clean.** The missed heterozygotes have as many reads as correct
calls (10 against 9 to 10), map as well, and their variant bases have base quality 34.5. What differs is the
split: among the 6,000, the number of variant reads is 0 at 41 sites, 1 at 989, **2 at 4,317**, 3 at 452 and 4
or more at 201. 4,237 of the 6,000 (71 in 100) have a variant share below 0.25. At 10 reads a true
heterozygote shows 2 or fewer variant reads about 5 times in 100 by chance, and the genome has 1.76 million
truth heterozygotes.

**Among the heterozygotes called homozygous**, the number of reference reads is 0 at 321, 1 at 1,346, 2 at
184 and 3 or more at 55. **Among the homozygotes with no record**, 559 of 1,034 have at most one variant read at
MAPQ 20 or more and at least one at 5–19; 725 lie in low mappability or segmental duplications.

**DeepVariant sees the same reads and calls the sites anyway.** Across all 1.76 million truth heterozygous
single-base SNPs, DeepVariant's own read counts (its `AD` field) give:

| variant reads in DeepVariant's reads | truth hets | pvc misses | DV misses | pvc-only | DV-only |
|---|---|---|---|---|---|
| 2 or fewer | 152,381 | 38,265 | 5,540 | **33,278** | 558 |
| 3–4 | 513,820 | 15,484 | 5,559 | **10,152** | 231 |
| 5–6 | 523,334 | 5,020 | 4,278 | 867 | 127 |
| 7–9 | 379,672 | 3,070 | 2,570 | 549 | 51 |
| 10 or more | 85,143 | 1,016 | 505 | 526 | 15 |
| no DeepVariant record | 106,989 | 106,132 | 106,959 | 0 | 847 |

**Where to look:** the first row. pvc misses 1 in 4 of the heterozygotes with 2 or fewer variant reads;
DeepVariant misses 1 in 28. The heterozygotes with no DeepVariant record (106,989) are missed by both and
are not part of the gap.

**And DeepVariant's 2-read calls are accurate.** Genome-wide, of DeepVariant's heterozygous SNP calls with
exactly 2 variant reads, 146,855 are right and 4,549 are false; of pvc's, 132,043 are right and 2,061 false.
Each caller counts reads its own way, so this compares the callers' outputs, not the same sites.

### 4.3 What removed them: 190 sampled sites rerun with pvc's decision log

| class (sampled / total) | fate in the local rerun (fitted parameters) | sites | estimated genome-wide |
|---|---|---|---|
| no record, truth het (100 / 44,503) | QUAL taken below 1 by the artifact penalties; allele-balance penalty the largest at 52, strand at 2, base quality at 1 | 55 | ~24,500 (20,100–28,800) |
| | genotype 0/0: the heterozygote led by −3.9 to 6.6 natural-log units (median 5.6), less than the prior asks | 26 | ~11,600 (7,700–15,400) |
| | no locus built: one variant read aligned; at 14 a second carries the variant in a soft clip, at 2 a second maps at MAPQ 5–19 | 16 | ~7,100 (3,900–10,300) |
| | repeat locus not written | 3 | ~1,300 |
| hom, truth het (30 / 1,906) | called 1/1 in the slice too (28), or a repeat locus written 1/1 (2) | 30 | 1,906 |
| no record, truth hom (20 / 1,034) | no locus built: 16 of 17 reach two variant reads only by counting reads at MAPQ 5–19 | 17 | ~880 |
| | penalties 2, prior 1 | 3 | — |
| het, truth hom (20 / 510) | called 0/1 in the slice too | 20 | 510 |
| different alleles (20 / 2,210) | written locally 16 (13 as 0/1, 3 as 1/1); prior 2; no locus 1; penalties 1 | 20 | — |

**Reproduction.** All 100 sampled heterozygotes are unwritten in the slice too, all 30 heterozygotes called
homozygous are homozygous, all 20 homozygotes called heterozygous are heterozygous, and all 20 homozygotes
with no record are unwritten. The "different" sites were not checked for reproduction: their genome-wide
outcome depends on records around them.

**Defaults against fitted at the same 100 sites.** With `--defaults`, 47 of the 55 penalty sites are written.
Of the 26 sites the prior held at 0/0, 5 are written and 13 pass the prior only to be removed by the
allele-balance penalty instead. The 16 no-locus sites are unchanged. Of the 30 heterozygotes called
homozygous, the defaults call 17 heterozygous.

**At the penalty sites, 48 of 55 have exactly 2 variant reads.** Their QUAL before the penalties is 3.2 to
18.3 (median 6.5), and the allele-balance penalty is 3.4 to 19.0 where it is the largest.

**Examples:**
- chr17:50,658,280 C>A, truth 0/1: 7 reference and 2 variant reads. The heterozygote leads 0/0 by 6.8
  natural-log units, QUAL before the penalties is 3.2, and the allele-balance penalty is 7.5, so nothing is
  written. With the defaults' multiplier QUAL is 9.9 and the call survives.
- chr7:21,429,098 T>C, truth 0/1: 11 reference and 2 variant reads, QUAL 3.2, allele-balance penalty 16.5.
  The defaults' QUAL of 9.9 does not survive it either.
- chr1:1,695,538 G>A, truth 0/1: 4 reference and 2 variant reads. The heterozygote leads by 6.4 units and the
  prior keeps 0/0 at GQ 3.9. With the defaults it is written.
- chr4:109,135,931 G>A, truth 0/1: 5 reference reads and 1 aligned variant read, at base quality 40. A second
  read at MAPQ 70 carries the A in its soft-clipped end. pvc builds nothing; DeepVariant counts 2 variant
  reads and calls 0/1 at QUAL 22.

### 4.4 The fitted base-quality multiplier

The parameters file says every read's reported error probability is multiplied by 6.15
(`[base_quality_calibration]`, "fitted_here"). The fit's error rate at ordinary positions is 0.0019 per base,
and the multiplier is that rate divided by the **geometric** mean of the reads' reported error, which is about
Phred 35, 3 in 10,000 (`from_fitted_rate` in `src/calling/likelihood/mod.rs`).

**Measured on the reads, the reported qualities need no inflation.** On chr20:12–14 Mb (19,985,734 bases at
MAPQ 50 or more, inside the confident regions, no truth variant within 5 bases):

| reported base quality | share of bases | measured error | reported error | measured / reported | as pvc scores it (×6.15) |
|---|---|---|---|---|---|
| 7 | 0.7% | 0.148 | 0.200 | 0.74 | 1.23 (above one) |
| 20 | 0.3% | 0.0036 | 0.0100 | 0.36 | 0.062 |
| 30 | 1.4% | 5.1 in 10,000 | 10 in 10,000 | 0.51 | 62 in 10,000 |
| 35 | 24.5% | 1.3 in 10,000 | 3.2 in 10,000 | 0.42 | 19 in 10,000 |
| 41 | 18.6% | 1.2 in 10,000 | 0.8 in 10,000 | 1.54 | 4.9 in 10,000 |
| all bases | | 22 in 10,000 | 32 in 10,000 (arithmetic mean) | 0.69 | |

From base quality 10 to 41 every bin's measured error is 0.34 to 1.54 times what the base claims. The fitted
0.0019 matches the measured **arithmetic** mean error, 0.0022, which is dominated by the few low-quality
bases: base quality 7 is 0.7 in 100 of the bases and 44 in 100 of the mismatches. The reported qualities'
arithmetic mean is 32 in 10,000 and their geometric mean 2.8 in 10,000 (Phred 35.6). Dividing the arithmetic
rate by the geometric mean gives 6.84 on these bases (6.15 on the fit's own sample). Dividing it by the
arithmetic mean would give 0.59.

**The code documents why it uses the geometric mean, and the measurement does not support the conclusion.**
The comment gives two reasons. The model charges each observation the geometric mean of its reads' errors,
so the scale is chosen to make the charged geometric mean equal the fitted rate. And an arithmetic mean over
pvc's own minted errors is dominated by overlapping mates, which pvc silences by giving the losing mate an
error of one. The second reason argues for an arithmetic mean over the reads pvc does not silence, not for
the geometric one. The bases measured here include no silenced mate, and their arithmetic mean says the
qualities are, if anything, pessimistic.

**What the multiplier costs at equal false calls is small** (§5, last fix): it sets how far along its curve
pvc stops, not how high the curve is.

## 5. Candidate fixes

Every count is for HG002. The 10x counts are measured on chr20:10–20 Mb, emulated from the decision log of a
run with `--min-site-quality 0 --hidden-dup-tag`, at the default threshold (QUAL 1 after the penalties,
hidden-duplication drops applied), and scaled as §2 says. None has been built in pvc.

**Drop the allele-balance penalty at 3 or fewer variant reads.**
- **What reaches it.** The ~24,500 heterozygotes the penalties remove (§4.3), 52 in 55 of them by this
  penalty.
- **Measured.** Biallelic single-base loci on the 10 Mb:

  | variant of the penalty | true calls added | false SNPs added | calls removed |
  |---|---|---|---|
  | **none at 3 or fewer variant reads, full from 4** | **85** (84 with the right genotype) | **7** | 0 |
  | ramped as the strand test: none at 3 or fewer, full at 7 | 86 | 7 | 0 |
  | no allele-balance penalty at all | 87 | 7 | 0 |
  | none at 3 or fewer, only where the variant reads are clean | 77 | 2 | 0 |

  Among the 2–3-read candidates the penalties remove, 85 are true heterozygotes and 7 false; DeepVariant
  calls 83 of the 85.
- **At 30x** (the 30x analysis's whole-chromosome-20 run, pvc 07a3b8fa defaults; upper bounds, because that
  VCF holds QUAL after the penalties clipped at zero): the step adds at most 39 true calls and 25 false. The
  ramp to 7 adds at most 61 true and 354 false, nearly all at 4–6 variant reads, so the ramp must not be
  used; the step is the form to build.
- **At 3x** (the 10 Mb thinned): the step adds 1 true call and 2 false with the fitted parameters, 3 true and
  1 false with the defaults. The likely reason, not measured: at 3x a site seldom has enough reference reads
  beside 2 variant reads for the penalty to be large.
- **Estimate.** About 19,000 to 23,000 SNPs gained genome-wide at 10x, for 1,600 to 1,900 false ones; the
  false side rests on 7 sites (a Poisson range of 3 to 14). On the 10 Mb it closes 84 of the 248 missed SNPs
  that separate pvc from DeepVariant at equal false SNPs, about a third.
- **In a cohort.** The test pools the variant reads of the cohort. Read on the pooled count, the step changes
  nothing at a site many samples carry. A paralog artifact recurring in many samples still faces the full
  test, and a singleton heterozygote at 10x is the case measured here. Read per sample instead, the step
  would exempt an artifact showing 1–2 reads in each of many samples. **It must read the pooled count.**
- **Why it is principled.** The penalty is a p-value: it charges how improbable the split is for a
  heterozygote, without asking how probable it is for an artifact. At 2 of 9 reads, 9 in 100 true
  heterozygotes look like this, and an artifact cannot be told from them by the split alone. The quality spec
  (`doc/devel/ng/spec/calling_quality.md` §6.2) leaves this test without the ramp the strand test has, citing
  production's finding that it charged true heterozygotes nothing at every depth. With the fitted parameters
  at 10x that no longer holds. A likelihood-ratio form (the split under a heterozygote against the split
  under an artifact at a typical artifact fraction) would replace the step and is the better long-term fix.

**Rescue 0/0 calls with clean variant reads.**
- **What reaches it.** The ~11,600 heterozygotes the prior holds at 0/0.
- **Measured.** Unwritten candidates with 2–3 variant reads on the 10 Mb, as successive filters:

  | rule | true hets: prior / penalties | false: prior / penalties | DV calls of the true ones |
  |---|---|---|---|
  | every unwritten candidate | 100 / 85 | 4,986 / 7 | 145 |
  | variant bases at base quality ≥ 20 | 44 / 82 | 136 / 7 | 116 |
  | … and the variant reads are not the two mates of one fragment | 44 / 82 | 48 / 4 | 116 |
  | … and at most 2 other mismatches on any variant read | **37** / 76 | **12** / 2 | 104 |

  Base quality is the strongest single separator. Of all 2-variant-read candidates pvc builds, 4,183 of
  4,325 false ones have a variant base at base quality 19 or less, against 55 of 849 true ones. pvc's model
  already discounts overlapping mates, so a rule should count fragments, not reads. DeepVariant calls 5 of the
  14 false sites that pass the last rule.
- **Estimate.** For the prior's share, about 8,300–10,000 true calls for 2,700–3,300 false: about 3 to 1.
  This is the same trade DeepVariant makes, not free signal.
- **Risk.** At 3x a clean 2-read site is the typical true heterozygote and the typical artifact, and the
  rule would call many more of both. In a cohort the prior is fitted from the cohort and already moves; a
  rule that overrides it per site adds a second, unfitted prior. Not recommended without the tomato check.

**Count soft-clipped variant bases when building loci.**
- **What reaches it.** The ~6,200 heterozygotes (14 in 100) whose second variant read has the variant in a
  soft clip.
- **Measured.** On the 10 Mb, positions with exactly one aligned variant read (MAPQ and base quality 20 or
  more) and at least one soft-clipped read showing the same base:

  | clipped segment | true | false | near a truth variant |
  |---|---|---|---|
  | any | 88 | 78 | 15 |
  | otherwise matches the reference | 80 | 20 | 7 |

- **Estimate.** An upper bound only: each recovered site becomes a 2-read candidate and must pass the prior
  and penalty above, and the 80 include sites DeepVariant misses too.
- **Risk.** pvc's generic path deliberately does no local realignment. This is a narrower change, a count of
  clipped bases, but it reads bases the aligner rejected. At 3x it would build loci from one aligned and one
  clipped read. Not measured further.

**Calibrate the base-quality multiplier against the arithmetic mean.**
- **What reaches it.** The fitted arm's operating point. It is why the defaults arm calls 22,489 of the
  fitted arm's missed heterozygotes and 955 of its heterozygotes called homozygous.
- **Measured.** On the 10 Mb, changes against the fitted run as written:

  | multiplier | true calls gained | false SNPs added | wrong genotypes added | with the allele-balance step: gained / false |
  |---|---|---|---|---|
  | 6.15 (fitted) | 0 | 0 | 0 | 84 / 7 |
  | 2.0 (built-in default) | 118 | 21 | −5 | 158 / 58 |
  | 1.0 | 146 | 73 | −7 | 178 / 123 |
  | 0.69 (measured) | 161 | 112 | −8 | 182 / 175 |

  And the quality curves, each caller's QUAL swept:

  | missed SNPs at … false SNPs | 100 | 150 | 200 |
  |---|---|---|---|
  | DeepVariant (699 missed at its own 107) | 711 | — | — |
  | pvc fitted (curve ends at 131) | 2,215 | — | — |
  | pvc defaults | 2,045 | 825 | 789 |
  | multiplier 2.0 | 1,879 | 818 | 793 |
  | multiplier 1.0 | 1,511 | 823 | 790 |
  | multiplier 0.69 | 1,399 | 824 | 797 |

  pvc's QUAL ranks its calls poorly at the top: at 100 false SNPs pvc misses about 1,400 to 2,200 against
  DeepVariant's 711. Past 150 false SNPs the multipliers trace one curve.
- **Estimate.** Genome-wide, defaults against fitted: 26,366 fewer misses for 7,958 more false SNPs (pvc_eval),
  about 3 to 1, and 2,766 fewer misses at equal false SNPs on vcfeval's curve. With the allele-balance step in
  place, 6.15 → 2.0 adds 74 true calls for 51 false on the 10 Mb.
- **Recommendation.** Fix the calibration because the file states a multiplier the reads contradict, and
  choose the operating point separately. It is not a fix for the gap.
- **Risk.** The multiplier is per read group and is fitted the same way at one sample and at a thousand, so
  a cohort changes nothing about the defect. At 3x a lower multiplier makes every 2-read site stronger
  evidence, true and false alike.

**Not reached by any of these:**
- Heterozygotes called homozygous with no reference read (321 of 1,906): there is nothing to call from.
- Homozygotes with no record (1,034): fix B's class. The fix A report measured that admitting MAPQ 5–19 reads
  writes 75 new homozygous calls from 2 reads each in one tomato sample at low depth, and does not recommend
  it as a default.

## 6. Which classes are unused signal, which are a trade-off

| class | genome-wide (pvc-only) | discriminator | true : false at the margin, 10 Mb at 10x | verdict |
|---|---|---|---|---|
| heterozygotes removed by the allele-balance penalty at 2–3 variant reads | ~24,500 | the penalty itself: at 2–3 reads it removes true calls | 85 : 7 (12 : 1); at 30x ≤ 39 : 25 | **unused signal** |
| heterozygotes held at 0/0 by the prior | ~11,600 | clean variant bases, not one fragment, few other mismatches | 37 : 12 (3 : 1) | trade-off, favourable |
| heterozygotes with a soft-clipped second variant read | ~6,200 | the clipped segment otherwise matches the reference | 80 : 20 (4 : 1), upper bound | partly signal; needs more work |
| the fitted multiplier's operating point | (overlaps the rows above) | none: it scales true and false evidence alike | after the step, 74 : 51 | trade-off; the calibration itself is a defect |
| heterozygotes called homozygous | 1,906 | one reference read in 71 in 100 | not measured beyond the multiplier | mostly trade-off |
| homozygotes with no record | 1,034 | none found without fix B's low-depth cost | — | trade-off |

## 7. 10x against 30x

| | 30x (pvc 07a3b8fa, defaults) | 10x (pvc 7020b34f, fitted) |
|---|---|---|
| missed SNPs, pvc / DeepVariant | 21,054 / 16,151 | 193,327 / 146,913 |
| pvc-only / DeepVariant-only misses | 5,672 / 767 | 50,167 / 3,742 |
| false SNPs, pvc / DeepVariant | 6,764 / 5,235 | 6,782 / 9,194 |
| heterozygotes with no record, share of pvc-only | 3,195 (56 in 100) | 44,503 (89 in 100) |
| homozygotes called heterozygous, pvc-only / DV-only | 1,485 / not tabulated | 510 / 1,252 |
| pvc-only misses in unique sequence / low mappability / segdup | 17 / 46 / 28 in 100 | 67 / 9 / 5 in 100 |
| missed heterozygotes' median reads / variant reads | 19 / 3 | 10 / 2 |
| sampled removals: penalties / prior / hidden duplication / no locus | 27 / 17 / 8 / 6 of 60 | 55 / 26 / 0 / 16 of 100 |
| no locus built because | variant reads at MAPQ 5–19 | soft-clipped variant base (14 of 16) |
| allele-balance penalty's removals, true : false | 51 : 87 (chr20) | 85 : 7 (2–3-read candidates, 10 Mb) |

**What holds.** The largest class at both depths is a heterozygote with few variant reads that pvc proposes
and then removes, mostly through the allele-balance penalty and then the prior. Homozygotes with no record are
the MAPQ 5–19 class at both.

**What differs.**
- At 30x the misses concentrated in low-mappability sequence; at 10x they follow the genome.
- At 30x the allele-balance penalty's removals were mostly false and relaxing it was close to even; at 10x
  they are mostly true. The penalty is the same function of the read counts, but at 10x the sites it removes
  have 2 variant reads in 10 rather than 3 in 19, and the false 2-read sites no longer reach it: the prior has
  already held them at 0/0.
- The homozygotes called heterozygous, pvc's 14-to-1-discriminator class at 30x, are now a class where pvc
  is ahead of DeepVariant. Fix A is in this build and depth changed too, so this analysis cannot say how much
  is fix A.
- The hidden-duplication filter removed none of the 100 sampled sites at 10x.
- The 30x analysis did not analyse the fitted arm. The multiplier defect of §4.4 applies to every fitted run,
  so a fitted 30x run would carry it too.

## 8. Files

All under `tmp/dv_gap/snp_breakdown_10x/` (not committed):
- `data/`: the three pvc_eval `loci.tsv.gz` files, both pvc VCFs and logs, the fitted parameters file,
  DeepVariant's VCF, vcfeval's SNP curves (`roc/`), and the read slices (`data/reads/sites.bam`,
  `windows.bam`, `chr20_10M.bam`, `chr20_10M_3x.bam`).
- `scripts/prep.py`, `annotate.py`, `tables.py`, `what_pvc_did.py`, `make_beds.py`, `site_reads.py`,
  `reads_summary.py`, `vaf_bins.py`, `parse_explain.py`, `categorize.py`: the 30x scripts with 10x paths (§3,
  §4.1, §4.2; the read summaries' `alt` column, inherited from 30x, sums a median by mistake and is not used).
- `roc_gap.py` (§1), `defaults_headline.py` (§4.1), `lowread_calls.py` (§4.2).
- `rerun.sh`, `rerun_detail.py`, `nolocus_reads.py`, `softclip_check.py` (§4.3); runs in `work/rerun_*`.
- `bq_calibration.py` (§4.4).
- `mult_arms.sh`, `score_region.py`, `candidates.py`, `two_read.py`, `rescue.py`, `ab_ramp.py`,
  `ab_ramp_30x.py`, `combined.py`, `softclip_rescue.py` (§5); runs in `work/chr20_*`, parameter copies in
  `work/params/`.
