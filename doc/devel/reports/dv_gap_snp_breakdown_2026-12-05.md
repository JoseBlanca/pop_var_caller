# Where and why pvc misses the SNPs DeepVariant calls: HG002, whole genome, 30x (2026-12-05)

*Analysis only; no change to pvc. pvc 07a3b8fa with `--defaults --call-satellites` (the benchmark suite's
`pvc_defaults` arm on rick) against DeepVariant's suite run on the same 30x CRAM, both scored by pvc_eval
over GIAB HG002 v4.2.1's confident regions, chromosomes 1–22. Every figure is one sample at 30x; nothing
here says how the classes behave at 3x or in a cohort, and §5 says what each fix risks there. The fitted
arm (`pvc_fitted`) of the same commit had not been scored by pvc_eval on rick when this was written, so
only the defaults are analysed.*

## 1. Answer

**The missed-SNP gap has two large causes and one small one. They are not the false-SNP mechanism the
earlier genome report put first.** pvc misses 21,054 truth SNPs and DeepVariant 16,151, a gap of 4,903.
Most misses are shared: DeepVariant also misses 15,382 of pvc's. What separates the two callers is
5,672 SNPs only pvc misses against 767 only DeepVariant misses.

1. **pvc writes nothing at heterozygous SNPs whose variant reads are few: 3,195 of pvc's own misses.**
   At these sites the median is 3 variant reads out of 19 at mapping quality 20 or more, and 3 in 4
   sites have fewer than a quarter of their reads carrying the variant. At most of them pvc proposes
   the variant and then removes it. At 60 sampled sites, rerun locally with pvc's decision log:
   - the allele-balance penalty took the site's quality to zero at 27 (about 1,440 genome-wide);
   - the genotype prior kept 0/0 at 17, with the heterozygote ahead by only 3.5–6.8 natural-log
     units (about 900);
   - the hidden-duplication filter dropped a confident call at 8 (about 430);
   - the variant reads all had mapping quality 5–19, which pvc discards, at 6 (about 320).

   **None of these is a free fix.** On chromosome 20 (a pvc rerun of the same sample at 30x), the calls the
   allele-balance penalty removes are 51 true against 87 false. In the earlier report's chromosome 20
   run, the 0/0 sites the prior holds back are 25 true against 841 false. The hidden-duplication filter's drops are 2 true against 140 false. DeepVariant
   calls these sites from information pvc's model does not use. The best separating rule I found recovers
   about 400 errors genome-wide (§5, fix C).

2. **pvc calls homozygous SNPs heterozygous: 1,485 of pvc's own misses.** pvc writes this error 2,342
   times in all, DeepVariant 946. The median site has 13 variant reads and 3 reference reads, and the
   reference reads map far worse: median mapping quality 24–32, against 63–70 for the variant reads.
   They come from another copy of the sequence, and they carry no more mismatches than reads placed
   correctly (a median of 0–1 each). pvc's genotype model counts 3 reference reads in 16 as a
   heterozygote, whatever their mapping quality. **This class has a clean discriminator.** Among pvc's
   genome-wide heterozygous calls whose reference reads are 30 in 100 or fewer and map 15 or more
   mapping-quality units worse than the variant reads, 810 are truth homozygotes and 59 true
   heterozygotes. Calling those 1/1 would remove about 750 errors.

3. **pvc discards reads of mapping quality 5–19, which DeepVariant uses** (pvc's floor is 20;
   DeepVariant's default is 5 and the suite's run does not change it). This leaves 468 homozygous
   variants with no pvc record, nearly all in low-mappability sequence; the median site has 1 read at 20
   or more and 2 at 5–19. Lowering pvc's floor to 5 on its own is neutral: on 198 random
   low-mappability windows it fixed 12 missed SNPs and created 10 new wrong genotypes. The new wrong
   genotypes are cause 2: reference reads from another copy, admitted at mapping quality 5–19, turn
   homozygotes into heterozygotes. **The floor helps only together with the fix for cause 2.**

**By kind of sequence, the gap sits in low-mappability sequence outside segmental duplications.** That
sequence holds 4 in 100 truth SNPs but 46 in 100 of pvc's own misses (2,605 of 5,672). Segmental
duplications hold 28 in 100 (1,612) and unique sequence 17 in 100 (973). Tandem repeats and
homopolymers, inside, at the edge or within 50 bases, hold about 1 in 6 together (878), and MHC goes
slightly the other way (§3).

**What is new against the earlier work** (`tmp/dv_gap/genome/REPORT.md`, 2026-12-04, scored by vcfeval,
false and missed together):
- That report ranked misplaced reads causing **false** SNPs first. For **missed** SNPs, the largest
  class is low-fraction heterozygotes removed after they were proposed. It sits in low mappability more
  than in segmental duplications.
- That report dismissed relaxing the artifact correction at 22 false calls per true one. On chromosome
  20 that ratio comes almost entirely from the strand and read-position penalty (15 true against 1,235
  false). Where the allele-balance penalty is the largest one, it is 51 true against 87 false. Relaxing
  it is still a net loss, but a filtered version is close to even or slightly positive (§5, fix C).
- Homozygotes called heterozygous have a 14-to-1 discriminator in the reads' mapping qualities. The
  misplacement term (branch `dvgap-misplace`) does not reach them, because it works from unexplained
  mismatches and these reads carry none. Locally it fixed 4 of 29 sampled sites.
- That report's fix 4 (admitting reads below mapping quality 20) was measured as neutral. This
  analysis gives the reason: the reads it admits carry the paralog's reference bases at homozygous
  sites.

## 2. Data and method

- **Scorer.** pvc_eval gives every truth locus one outcome per caller. A **missed SNP** is a truth SNP
  locus outside pvc_eval's STR regions whose outcome is *only in the truth* (no call there), *same
  alleles, other genotype* or *different alleles*; these three add up to the doc's 21,054 and 16,151.
  A **false SNP** is *only in the calls* (6,764 and 5,235). pvc_eval puts variants inside its STR
  regions in a class of their own, so the SNPs here are SNPs outside STRs.
- **pvc-only.** A pvc miss is pvc-only when no DeepVariant missed locus overlaps it. A pvc false SNP is
  pvc-only when DeepVariant has no false or wrong call within 5 bases. DeepVariant-only is the reverse.
- **Strata** are GIAB v3.3 genome stratifications: tandem repeats (`AllTandemRepeats`), homopolymers of 7
  bases or more (`AllHomopolymers_ge7bp`, its 5-base slop removed), segmental duplications, low
  mappability (`lowmappabilityall`), MHC, KIR and VDJ, HG002's own CNV/SV regions and SNP clusters. A
  site is **in** a repeat when inside it, **at the edge** when within the 5-base slop, and **near**
  when within 50 bases. GC is the share of G and C in the 101 bases centred on the site, computed from
  the reference: high above 0.65, low below 0.25. I also computed, from the reference, the longest
  homopolymer touching each site.
- **Reads.** All 11,916 sites (every pvc-only and DeepVariant-only miss, every pvc-only false SNP, and
  600 correctly called SNPs each in low mappability, segmental duplications and unique sequence as
  controls) were streamed from rick's 30x CRAM with read-only `samtools view`, and counted per
  mapping-quality band. Reads flagged duplicate, secondary, supplementary or QC-fail were left out, as
  pvc leaves them out.
- **Local reruns.** pvc 07a3b8fa (same source as main a8b92319) was run with `--explain-loci` on ±1,000
  bases around 130 sampled pvc-only misses, which prints every candidate, likelihood, penalty and fate.
  It was run again with `--min-site-quality 0` to see the penalties of the calls a default run removes.
  - **What a slice rerun cannot reproduce.** The hidden-duplication filter estimates its rate over 50-kb
    windows, which a slice does not contain. The 8 sites it tags are attributed to it because the genome
    run wrote nothing there and the local call had QUAL 155–756; no other step removes a call that
    confident.
  - **Reproduction.** In the three main classes, 108 of 110 sampled misses reproduce locally: all 30
    homozygotes called heterozygous, all 20 homozygotes with no record, and 58 of 60 heterozygotes with
    no record. The 20 "different alleles" sites were not checked for reproduction.
- **Chromosome 20.** pvc 07a3b8fa was run over the whole of chromosome 20 at 30x with
  `--min-site-quality 0 --hidden-dup-tag`. The input was the chr20 benchmark's BAM, another alignment
  of the same sample. The removed calls were matched against the truth.
- **Mapping-quality floor.** The `dvgap-misplace` build (05942285, which has the `PVC_MIN_MAPQ` and
  `PVC_MISPLACE` switches) was run on 198 random 4-kb windows centred on low-mappability sequence
  outside segmental duplications, 169,540 reads from rick's CRAM.

## 3. Where: by kind of sequence

### 3.1 Missed SNPs

Strata overlap, so a site can count in several rows. "Enrichment" is the stratum's share of pvc-only
misses divided by its share of truth SNPs.

| stratum | truth SNPs (share) | pvc misses | DV misses | gap | **pvc-only** | DV-only | share of pvc-only | enrichment |
|---|---|---|---|---|---|---|---|---|
| tandem repeat or homopolymer ≥7: inside | 59,702 (2.0%) | 542 | 337 | +205 | 249 | 42 | 4.4% | 2.2 |
| … at the edge (≤5 bases) | 23,864 (0.8%) | 50 | 37 | +13 | 21 | 7 | 0.4% | 0.5 |
| … near (6–50 bases) | 380,324 (12.7%) | 1,909 | 1,367 | +542 | 608 | 66 | 10.7% | 0.8 |
| homopolymer of 4–6 beside the site | 211,802 (7.1%) | 1,510 | 1,172 | +338 | 403 | 61 | 7.1% | 1.0 |
| segmental duplication | 105,513 (3.5%) | 9,535 | 8,221 | +1,314 | **1,612** | 297 | 28.4% | 8.0 |
| low mappability, not segdup | 118,163 (4.0%) | 8,736 | 6,373 | **+2,363** | **2,605** | 242 | **45.9%** | **11.6** |
| GC above 65% | 54,408 (1.8%) | 781 | 551 | +230 | 271 | 40 | 4.8% | 2.6 |
| GC below 25% | 112,117 (3.8%) | 279 | 250 | +29 | 44 | 15 | 0.8% | 0.2 |
| MHC | 14,091 (0.5%) | 641 | 668 | −27 | 53 | 80 | 0.9% | 2.0 |
| KIR or VDJ | 2,463 (0.1%) | 36 | 28 | +8 | 8 | 0 | 0.1% | 1.7 |
| HG002 CNV/SV regions | 2,340 (0.1%) | 446 | 490 | −44 | 18 | 62 | 0.3% | 4.0 |
| SNP cluster (another SNP within 10 bases) | 102,191 (3.4%) | 4,197 | 3,544 | +653 | 849 | 198 | 15.0% | 4.4 |
| **none of the named strata** | 2,202,224 (73.8%) | 1,550 | 664 | +886 | 973 | 87 | 17.2% | 0.2 |
| **total** | 2,984,016 | 21,054 | 16,151 | **+4,903** | **5,672** | 767 | | |

"None" excludes the repeat rows, segdup, low mappability, GC, MHC and KIR/VDJ; it does not exclude SNP
clusters or CNV/SV regions. **Where to look:** the low-mappability row holds nearly half the pvc-only
misses from 4 in 100 truth SNPs, and the gap in that row (+2,363) is about half the total. The repeat
rows together hold 878 pvc-only misses, about 1 in 6.

### 3.2 Missed SNPs, each site counted once

First match wins, in the order of the rows.

| stratum | truth SNPs | pvc misses | DV misses | pvc-only | DV-only | gap |
|---|---|---|---|---|---|---|
| segmental duplication | 105,513 | 9,535 | 8,221 | 1,612 | 297 | +1,314 |
| low mappability, not segdup | 118,163 | 8,736 | 6,373 | 2,605 | 242 | +2,363 |
| MHC | 12,268 | 531 | 576 | 31 | 76 | −45 |
| inside a repeat | 54,898 | 248 | 121 | 152 | 25 | +127 |
| at a repeat's edge | 23,121 | 13 | 7 | 11 | 5 | +6 |
| near a repeat | 356,050 | 295 | 114 | 204 | 23 | +181 |
| high GC | 40,668 | 142 | 72 | 82 | 11 | +70 |
| low GC | 69,456 | 3 | 2 | 2 | 1 | +1 |
| none | 2,203,879 | 1,551 | 665 | 973 | 87 | +886 |

## 4. What pvc did, and why

### 4.1 What pvc wrote at the pvc-only misses

| what pvc wrote | segdup | low mappability | repeat (in, edge, near) | MHC | none | **total** | shared with DV, for comparison |
|---|---|---|---|---|---|---|---|
| no record; truth heterozygous | 755 | 1,282 | 262 | 17 | 879 | **3,195** | 9,428 |
| heterozygous; truth homozygous | 549 | 812 | 47 | 1 | 76 | **1,485** | 857 |
| different alleles or a merged record | 121 | 217 | 45 | 13 | 92 | 488 | 589 |
| no record; truth homozygous | 185 | 279 | 3 | 0 | 1 | **468** | 4,239 |
| homozygous; truth heterozygous | 2 | 13 | 10 | 0 | 9 | 34 | 161 |
| no record; truth two variant alleles | 0 | 2 | 0 | 0 | 0 | 2 | 106 |

Every record in pvc's VCF is PASS. With `--hidden-dup-tag` off, which is the default, the
hidden-duplication filter **drops** records instead of tagging them, so a filtered call shows as "no
record". There are no no-calls (`./.`) among the SNPs. The "different" row is mostly truth sites with
two variant alleles called with one, or the reverse.

By outcome, against DeepVariant, the gap is: heterozygote with no record +2,869 (12,623 against 9,754);
homozygote called heterozygous +1,396 (2,342 against 946); homozygote with no record +509 (4,707
against 4,198); heterozygote called homozygous −96 (195 against 291).

### 4.2 The reads at those sites

Medians over sites. Mapping quality is MAPQ; "variant share" is variant reads over all reads at MAPQ ≥ 20.

| sites | n | reads at MAPQ ≥ 20 | variant reads at MAPQ ≥ 20 | variant reads at MAPQ 5–19 | variant share | variant reads' MAPQ | reference reads' MAPQ | variant reads' other mismatches |
|---|---|---|---|---|---|---|---|---|
| pvc-only: no record, truth het | 3,195 | 19 | 3 | 0 | 0.17 | 70 | 70 | 1 |
| … of which low mappability | 1,282 | 17 | 2 | 1 | 0.15 | 36 | 70 | 1 |
| pvc-only: het, truth hom | 1,485 | 19 | 15 | 0 | 0.83 | 67 | **28** | 0 |
| pvc-only: no record, truth hom | 468 | **1** | 1 | **2** | 1.0 | 16 | 12 | 0.5 |
| correctly called, low mappability | 600 | 27 | 15 | 0 | 0.55 | 70 | 70 | 0 |
| correctly called, segdup | 600 | 28 | 17 | 0 | 0.60 | 70 | 70 | 0 |
| correctly called, unique | 600 | 29 | 18 | 0 | 0.58 | 70 | 70 | 0 |

**Depth is not the problem.** The missed heterozygotes have 19 reads where correct calls have 27–29,
and 3 in 4 of them have fewer than a quarter of those reads carrying the variant (2,396 of 3,195). At
the correct calls the share is 0.55–0.60. **Base quality is not the problem either:** the median
variant read's base quality is 35 in every class.

**DeepVariant sees the same low share and calls anyway.** Across all 1.76 million truth heterozygous
single-base SNPs, DeepVariant's own read counts give:

| variant share in DeepVariant's reads | truth hets | pvc misses | DV misses | pvc-only | DV-only |
|---|---|---|---|---|---|
| below 0.15 | 794 | 754 | 339 | 424 | 9 |
| 0.15–0.25 | 9,928 | 2,033 | 637 | **1,582** | 186 |
| 0.25–0.35 | 95,452 | 746 | 210 | 655 | 121 |
| 0.35 or more | 1,647,962 | 568 | 393 | 338 | 164 |

**Where to look:** the 10,722 hets with a variant share below 0.25 are 6 in 1,000 truth heterozygotes.
They hold 2,006 of the 2,999 pvc-only heterozygote misses in this table. pvc misses 26 in 100 of them;
DeepVariant misses 9 in 100.

### 4.3 What removed them: 130 sampled sites rerun with pvc's decision log

| class (sampled / total) | fate in the local rerun | sites | estimated genome-wide |
|---|---|---|---|
| no record, truth het (60 / 3,195) | QUAL taken to 0 by the artifact correction, the allele-balance penalty the largest in 25 of 27 | 27 | ~1,440 |
| | genotype 0/0: the heterozygote led by 3.5–6.8 natural-log units, less than the prior asks (about 6.9) | 17 | ~900 |
| | dropped by the hidden-duplication filter, QUAL 155–756 | 8 | ~430 |
| | no locus built: the variant reads were at MAPQ 5–19 | 6 | ~320 |
| | called correctly in the slice | 2 | — |
| het, truth hom (30 / 1,485) | called 0/1 in the slice too; 1–4 reference reads, mostly at MAPQ 28–57 | 30 | 1,485 |
| no record, truth hom (20 / 468) | no locus built: every variant read at MAPQ 11–20 | 19 | ~440 |
| | hidden-duplication filter | 1 | — |
| different alleles (20 / 488) | mixed; mostly two-allele truth called with one allele | 20 | — |

The estimates scale the sampled share to the class. With 60 sites, a share of 45 in 100 carries roughly
±13 points.

**Examples:**
- chr16:69,154,890 G>A, truth 0/1: 5 variant reads in 24, all at MAPQ 70. The heterozygote leads 0/0 by
  14.9 natural-log units and pvc's QUAL is 34.5, but the allele-balance penalty is 21.8, the
  low-base-quality penalty 9.2 and the strand penalty 3.9, so QUAL falls to 0 and nothing is written.
- chr15:24,198,045 T>G, truth 0/1: 3 variant reads in 15. The heterozygote leads by 5.8 units, the
  prior keeps 0/0, and the site QUAL is 1.2.
- chr14:98,985,408, truth 1/1: 11 variant reads and 1 reference read at MAPQ 57. The likelihoods of
  0/1 and 1/1 differ by 0.15 units and the prior picks 0/1, at GQ 5.
- chr19:53,503,891, truth 1/1: 24 variant reads at MAPQ 70 and 4 reference reads at MAPQ 32. pvc calls
  0/1 at GQ 54.

### 4.4 pvc's read filters against DeepVariant's

| filter | pvc 07a3b8fa (`src/bam/alignment_input.rs`, `src/read/filtering.rs`) | DeepVariant default (the suite's run sets none) | effect here |
|---|---|---|---|
| mapping quality | drop below 20 (10,751,698 reads in this run, 1.6 in 100) | drop below 5 | ~470 pvc-only homozygotes and ~320 heterozygotes have their variant reads only at MAPQ 5–19 |
| duplicates, secondary, supplementary, QC-fail | dropped | dropped | none seen |
| read mismatch fraction | drop above 10 in 100 at base quality ≥ 10 (1,042 reads) | none | negligible |
| depth cap | 1,000 reads a position (87,761 loci dropped) | none at this depth | none: the sites have about 20 reads |
| repeat-shift check | caps base quality where a repeat-unit shift explains a mismatch | none | not seen at the sampled sites, which are mostly outside repeats |

None of the sampled misses lost reads to the depth cap or the mismatch filter.

## 5. Candidate fixes

Every count is for this sample at 30x. Each is bounded by the class it targets. None has been built in
pvc.

**A. Call homozygous when the minority reads are the reference allele and map much worse.**
- **What reaches it.** The 2,342 homozygotes pvc calls heterozygous, 1,396 more than DeepVariant.
- **Measured.** Over pvc's own genome-wide heterozygous calls, the effect of turning a call into 1/1
  (single-base, biallelic calls, scored by pvc_eval):

  | rule: the variant reads' mean MAPQ minus the reference reads', and the reference share | truth 1/1 (fixed) | truth 0/1 (broken) |
  |---|---|---|
  | more than 15, reference share at most 30 in 100 | 810 | 59 |
  | more than 25, at most 30 in 100 | 499 | 21 |
  | 5 to 15, at most 30 in 100 | 273 | 116 |
  | 5 or less, at most 30 in 100 | 369 | 21,677 |

  The last row is the control: reference share alone does not separate the two; mapping quality does.
- **Estimate.** About 750 fewer errors with the first rule.
- **Risks.**
  - The threshold was chosen on this sample, and should be checked on the trio and on tomato.
  - pvc's `MQREF` and `MQALT` are pooled over the cohort, so a cohort version must compare
    mapping qualities within one sample.
  - At 3x the means rest on one or two reads, and the rule would rarely fire.
  - The principled form is a likelihood term that discounts a read whose MAPQ is far below the rest
    of its site's reads. The `dvgap-misplace` term discounts by unexplained mismatches, which these
    reads lack.

**B. Admit reads of MAPQ 5–19, only together with A.**
- **What reaches it.** The 468 pvc-only homozygotes and about 320 heterozygotes whose variant reads
  are all below 20. Upper bound about 790.
- **Measured alone, on 198 random low-mappability windows** (960 truth SNPs scored): 12 missed SNPs
  fixed and 10 new wrong genotypes, net −1 error. The misplacement term with it gives net −5.
- **Why it is neutral alone.** The new wrong genotypes are homozygotes turned heterozygous by
  reference reads at MAPQ 5–19, the same mechanism as fix A.
- **Estimate with A.** Not measured; at most about 790.
- **Risk.** At 3x one MAPQ-5 read can make a whole call; this needs A, or the misplacement term, in
  place first.

**C. Do not let the allele-balance penalty alone remove a call whose variant reads are clean.**
- **What reaches it.** About 1,440 pvc-only heterozygotes, but most cannot be told from false calls.
- **Measured on chromosome 20** (calls a default run removes, matched to the truth):

  | removed calls by largest penalty | true | false |
  |---|---|---|
  | allele balance | 51 | 87 |
  | strand and read position | 15 | 1,235 |
  | low base quality | 4 | 72 |
  | allele balance largest, other two penalties below 5, variant MAPQ ≥ 60, outside segdup/low mappability | 22 | 13 |

- **Estimate.** The last row nets −9 errors on chromosome 20, about −400 genome-wide by the share of
  truth variants chromosome 20 holds (2.2 in 100). It rests on 35 calls, so the sign is not certain.
- **Risk.** The allele-balance test is pvc's defence against paralogs and contamination at low depth
  and in cohorts; this would weaken it exactly where a site has clean reads. It should not be adopted
  without the tomato and 3x checks.

**Not recommended:**
- **A weaker genotype prior.** In the earlier report's chromosome 20 run (6e3ef365 caller code, every locus logged), the 0/0 sites whose QUAL is 0.3–3 are 25 truth
  heterozygotes against 841 truth reference.
- **Loosening the hidden-duplication filter.** On chromosome 20 its drops are 2 true against 140 false.
  The ~430 true calls it drops genome-wide are its cost, and it saves more.

**Already in hand for the other gaps (§6):**
- the misplacement term (`dvgap-misplace`, measured −733 false SNPs genome-wide by vcfeval) targets the
  false SNPs;
- the clip rule at medium indels (`dvgap-partial`, measured −425 missed indels) targets the missed
  indels of 10 bases or more.

## 6. The other gaps, briefly (strata and what pvc wrote only)

### 6.1 False SNPs: pvc 6,764, DeepVariant 5,235

pvc-only 3,677, DeepVariant-only 2,142. Each site is counted once, first match wins:

| stratum | pvc false | DV false | pvc-only | DV-only | gap |
|---|---|---|---|---|---|
| low mappability, not segdup | 1,178 | 527 | 940 | 290 | **+651** |
| inside a repeat | 348 | 52 | 324 | 28 | +296 |
| segmental duplication | 4,671 | 4,438 | 1,968 | 1,731 | +233 |
| none | 398 | 177 | 299 | 75 | +221 |
| near a repeat | 91 | 23 | 79 | 11 | +68 |
| high GC | 57 | 5 | 53 | 1 | +52 |

- **What pvc wrote.** Nearly all are heterozygous calls (6,660 of 6,764).
- **The reads.** In segmental duplications and low mappability, the variant reads map at a median
  MAPQ of 31–32 against 70 for the reference reads, and carry 3 other mismatches against 0. This is
  the misplaced-read signature of the earlier report, and the misplacement term targets it.
- **Fix A in mirror image** (call 0/0 when the variant reads are the minority and map much worse) is
  weak: at a 25-unit difference and a variant share of 30 in 100 or less, it fixes 543 false calls and
  breaks 284 true heterozygotes.
- **Inside repeats** the false SNPs have median QUAL 12 and variant reads with 5–6 other mismatches.
  They remain after the repeat-shift check was merged.

### 6.2 Missed other variants: pvc 9,722, DeepVariant 6,018

| pvc_eval class | pvc missed | DV missed | pvc-only | DV-only | what pvc wrote at its pvc-only misses |
|---|---|---|---|---|---|
| indel outside STRs | 2,410 | 1,132 | 1,356 | 94 | no record 1,133; different alleles 130; wrong genotype 93 |
| STR locus | 6,393 | 4,310 | 3,626 | 1,548 | different alleles (wrong repeat length) 1,828; no record 1,123; wrong genotype 675 |
| complex | 919 | 576 | 446 | 83 | different alleles 395 |

- **Indels outside STRs.**
  - By length, the pvc-only misses are 1 base 211, 2–4 bases 303, 5–9 bases 173, 10–19 bases 217 and
    20–49 bases 450. DeepVariant-only misses are 12–26 in each size class.
  - Inside GIAB repeats are 594 of them (enrichment 4.6), and 337 are in unique sequence.
  - The medium indels (667 of 10 bases or more) are the earlier report's few-reads-cross-the-locus
    class, which `dvgap-partial` targets.
- **STR loci.** Inside repeats 1,868 pvc-only against 692 DeepVariant-only. These belong to the STR
  work; this analysis did not re-examine them.

### 6.3 False other variants: pvc 1,762, DeepVariant 842

- **Indels.** pvc 203 against DeepVariant 220; pvc is level or ahead.
- **STR loci.** pvc 1,490 against 590; pvc-only 1,186, nearly all heterozygous (1,154).
  - Inside a repeat 521 pvc-only against 19, at the edge 170 against 69, near 96 against 7.
  - High GC 57 against 2. Segmental duplications are level (189 against 158).
- **Complex.** 69 against 32.

## 7. Files

All under `tmp/dv_gap/snp_breakdown/`:
- `data/`: both pvc_eval `loci.tsv` files, pvc's genome VCF and log, DeepVariant's VCF, and the read
  slices (`data/reads/sites.bam`, `windows.bam`, `lowmap.bam`).
- `scripts/prep.py` and `annotate.py`: loci to `work/sites.parquet`, with strata and the other caller's
  status.
- `tables.py` (§3, §6), `what_pvc_did.py` (§4.1), `what_other.py` (§6.2–6.3).
- `make_beds.py`, `site_reads.py` and `reads_summary.py` (§4.2); `vaf_bins.py` (§4.2, the
  variant-share table).
- `parse_explain.py` and `categorize.py` (§4.3, from `work/rerun1/`; `work/rerun2/` is the
  `--min-site-quality 0` rerun).
- `mqdiff_rule.py` (§5 A, §6.1), `chr20_removed.py` (§5 C, from `work/chr20/`).
- `lowmap_windows.py`, `arms_v1.sh` and `eval_arms.py` (§5 B).
