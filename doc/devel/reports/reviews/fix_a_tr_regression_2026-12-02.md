# Fix A and the HG002 tandem-repeat benchmark: what the drop was made of (2026-12-02)

**What this is.** A diagnosis, with no change to the caller. Fix A (merge 67562442) calls every
STR repeat as one record over the repeat plus up to 6 flank bases a side, the *window*; an allele
is the read's bases between the window's edges, and a window-flank base read below Phred 20 is
written as unknown (`N`). On the HG002 tandem-repeat benchmark the suite showed it losing ground:
at 30× the homopolymer tracts genotyped right went from 3,531 to 3,470, the longer repeats from
2,892 to 2,865, and vcfeval's false indel calls in the benchmark regions rose from 1,556 to 1,953.
A bisection on rick put the whole change on that merge. This report asks how much of the drop is
real, and what causes the part that is.

The two builds compared are the previous pushed pvc (d589b239, *before*) and the current one
(9486bc6f, *after*, which is fix A plus an unrelated change to the duplication filter), both with
pvc's defaults, scored on rick from the existing call sets without rerunning pvc. The site-level
checks used the binaries of the bisection worktrees, c45e3dc2 (fix A's first parent) and 67562442
(fix A). All numbers are HG002 alone, one sample, at 5× to 50×; this is the high-coverage,
single-sample corner of the range the caller has to serve, and nothing here was measured on a
cohort or at 3×.

**Answer.**

- **Most of the drop was the benchmark, not the caller.** Scored correctly, fix A gets more
  tracts right than the build before it, at every depth and in both classes: at 30× homopolymers
  3,527 → 3,579 and longer repeats 2,895 → 2,972; at 5×, 1,928 → 2,068 and 1,463 → 1,596 (§1.3).
  Indel errors in vcfeval (false calls plus missed) go from +298 at 30× to −98 once the truth is
  not cut at the region edges (§2.3).
- **Three scorer and benchmark faults made up the difference.** The tract scorer reads a change
  that starts on the flank as if all of it lay on the flank (§1.1); the suite cuts the truth set to
  the confident regions before vcfeval, so a call that crosses a region's edge cannot be matched
  (§2.2); and the same cut drops truth records anchored on the base just before a region, which
  the tract scorer then misses (§3.1).
- **What is real is a smaller loss inside a larger gain.** At 30×, fix A turns 246 tracts from
  wrong to right and 99 from right to wrong (§3). Of the 99:
  - **62 come from the flank bases next to a homopolymer**, which reads that have just sequenced
    through the run read badly. Below Phred 20 they become unknown, and then at the median tract
    every complete read carries an unknown base, so no read's own spelling can propose an allele.
    At Phred 20 or more they are misread, usually on one strand only, and a false flank change
    becomes an allele (§3.2).
  - **11 are long repeats where most reads now stop inside the window** and so cannot propose an
    allele; the longer allele of a heterozygote is the one lost (§3.3).
  - **23 are mixed**, most of them an extra allele carried by 1 to 4 reads (§3.4). The remaining
    3 are 2 tracts where the uncut truth disagrees with both builds and 1 where no STR locus was
    built.
- **The new false indels in A/T runs are, for the most part, right calls outside the confident
  regions.** At 307 of the 319 sites with no truth and no earlier pvc call nearby, the GIAB region
  starts partway into a poly-A run. Fix A grows the region over the whole run and calls it; the
  old pvc never built a locus there. At 267 of those 307 the full GIAB truth carries exactly the
  indel fix A called, just outside the region (§2).

## 1. The tract scorer

### 1.1 What it got wrong

`benchmarks/lib/tract_qual_experiment.py` rebuilds both copies of the DNA from each side's records
and compares them over the tract's own bases. Each allele is first reduced to the change it makes,
trimmed of the bases it shares with the reference (`minimal_edit`); `Haplotype.apply` then writes
the change's replacement bases **at its first position**. That is exact for a SNP, and for an
insertion or deletion once it has been shifted left within the repeat. It is wrong for a change
that is both a substitution and a change of length, which cannot be shifted: its added bases land
where the change starts, and if that is on the flank, outside the tract, the tract reads as if
nothing were added.

Fix A makes exactly such records. At chr1:15,977,333 it writes `TCTTTC T14 AGATGG` →
`TCTCTC T15 AGATGG`: the truth's `T→C` two bases before the run and its one-base insertion in the
run, in one allele. Trimmed, that is `TTC → CTCT` at 15,977,336; the extra T is written on the
flank and the tract reads 14 Ts, so a call identical to the truth base for base was scored as
never having offered the truth's allele. The same happens on the right flank (chr1:112,979,826,
`G → AA` on the first base after an `A10`), and with an equal-length change that runs from the
repeat onto the flank (chr4:110,087,804, the truth's two SNPs, one in the run and one on the
flank, in one record).

### 1.2 The corrected comparison

A new option, `--tract-readout covering`, keeps the old behaviour as the default
(`--tract-readout tract`). In covering mode:

- **the compared DNA is the tract widened to take in every change of length that alters it from
  outside**: a deletion or complex change that overlaps or abuts the tract, or a complex change
  within 5 bases of it, and then every further change of length within 5 bases of the widened
  interval, from either side's records. The chaining is needed because two callers place the
  pieces of one event differently: at chr1:206,844,482 GATK deletes `T` and `AC` where the truth
  deletes `TAT`, which is the same DNA, and widening only to GATK's `AC` cut the truth's deletion
  off. **A substitution never widens it**, so a flank SNP on its own is still not charged to the
  tract;
- **an equal-length change is split into the single-base substitutions it is made of**, which is
  exact.

Pin 9 of the scorer's `--self-test` carries the shapes above, and checks that the earlier pins'
shapes come out the same in covering mode.

### 1.3 Rescored

Tracts genotyped right, tract-only comparison → corrected comparison
(`results/tract_scores_tract_vs_covering.txt`). The truth calls 3,944 homopolymer and 3,397
longer-repeat tracts at every depth.

| depth | class | before fix A | after fix A |
|---|---|---|---|
| 5× | homopolymer | 1,938 → 1,928 | 2,019 → **2,068** |
| 10× | homopolymer | 2,870 → 2,859 | 2,876 → **2,946** |
| 30× | homopolymer | 3,531 → 3,527 | 3,470 → **3,579** |
| 50× | homopolymer | 3,604 → 3,604 | 3,543 → **3,659** |
| 5× | longer repeat | 1,466 → 1,463 | 1,550 → **1,596** |
| 10× | longer repeat | 2,348 → 2,347 | 2,352 → **2,438** |
| 30× | longer repeat | 2,892 → 2,895 | 2,865 → **2,972** |
| 50× | longer repeat | 2,941 → 2,945 | 2,917 → **3,028** |

**The competitors barely move**, and where they move the corrected verdict was checked by eye. At
30×, homopolymer / longer repeat, tract-only → corrected:

| caller | homopolymer | longer repeat |
|---|---|---|
| GATK | 3,147 → 3,140 | 2,904 → 2,916 |
| DeepVariant | 3,494 → 3,491 | 2,900 → 2,907 |
| freebayes | 3,032 → 3,075 | 2,689 → 2,739 |
| HipSTR | 2,799 → 2,875 | 2,645 → 2,740 |

GATK and DeepVariant move by 2 to 14 tracts at any depth. The tracts they lose are genuine errors
the old comparison could not see because the error sits just outside the tract: at
chr2:127,798,395 the truth deletes the `T` after an `A28` and GATK calls `T→A`, which lengthens
the run to `A29`; at chr3:62,784,758 the truth deletes `AAC` beside an `A12` on both copies and
GATK deletes one more `A` on one. HipSTR and freebayes gain because they, like fix A, write
alleles that include flank bases: at chr15:100,211,298 HipSTR's `A22G → A21T` is the truth's
one-base deletion plus its `G→T`, and the old comparison scored it wrong.

**The flips between the two builds** (`results/flips.txt`). Tract-only, at 30×, 306 tracts went
from right to wrong and 218 from wrong to right; corrected, 117 and 246. **200 of the 306 losses
and 19 of the 218 gains were the scorer's**. At the other depths, right→wrong / wrong→right,
tract-only → corrected: 5×, 230 / 395 → 147 / 420; 10×, 346 / 356 → 210 / 388; 50×,
277 / 192 → 83 / 221.

## 2. The new false indels in A/T runs

### 2.1 Where they are

`fixA_new_false_indels_30x.tsv` (the bisection's list) holds 954 false indel calls fix A makes at
30× that the build before it did not; 319 of them have neither a truth record nor an earlier pvc
record within 20 bases. For each of the 319 (`results/sites319.out.tsv`):

- **at 307 the indel lies outside the confident region**, and at 310 the region begins inside the
  run, so only the run's end is in it;
- **the full GIAB truth** (`HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz`, not the suite's cut of it)
  carries the same change at 267 of the 307, a change of another length at 37, and nothing at 3;
  of the 12 inside a region, it carries the same change at 2, another length at 3, nothing at 7;
- **GATK, DeepVariant and freebayes call none of the 319**. They are run on the requested regions
  only, so at the 307 they were never asked, and at the 12 inside they call nothing. HipSTR,
  whose tract list covers the runs, calls the same change at 182 of the 319.

### 2.2 Why the old pvc made no call and fix A does

**Because the run starts outside the requested region.** chr2:228,098,759 is the bisection's
example: the GIAB region starts at 228,098,776 and the 18-base A run spans 228,098,760 to
228,098,777, so 2 of its bases are inside. The old pvc builds a locus only from the requested
region holding its first base; `--explain-loci` over the run shows no locus at all. Fix A grows a
requested region over the whole STR region it overlaps (`run::segments::grown_over_str_ground`,
fix A's report §1.2), calls the run, and writes a homozygous one-base deletion from 21 of 21
reads, which is the full truth's `TA>T` 1/1 at 228,098,759.

vcfeval then counts it false because the suite runs it with the confident regions as evaluation
regions (`-e`) **and a truth already cut to those regions** with `bcftools view -R`. `-e` lets a
call that crosses a region's edge match a truth record across it, but the cut has removed that
record.

### 2.3 Rescored with the truth cut 100 bases wider

The same vcfeval command, with the truth cut to the confident regions padded by 100 bases a side
(`results/vcfeval_counts.txt`); the number of truth indels scored is unchanged, because `-e` still
decides what counts. Indel false calls / missed (their sum):

| depth | before, suite's truth | after, suite's truth | before, padded truth | after, padded truth |
|---|---|---|---|---|
| 5× | 1,720 / 7,614 (9,334) | 2,174 / 7,357 (9,531) | 1,697 / 7,610 (9,307) | 1,987 / 7,343 (9,330) |
| 10× | 1,864 / 4,640 (6,504) | 2,318 / 4,506 (6,824) | 1,821 / 4,632 (6,453) | 1,989 / 4,479 (6,468) |
| 30× | 1,556 / 2,336 (3,892) | 1,953 / 2,237 (4,190) | 1,492 / 2,321 (3,813) | 1,522 / 2,193 (3,715) |
| 50× | 1,468 / 2,069 (3,537) | 1,851 / 1,940 (3,791) | 1,399 / 2,052 (3,451) | 1,393 / 1,889 (3,282) |

At 30× GATK's false calls go from 998 to 992 and DeepVariant's from 1,029 to 1,026, so the change
touches only callers whose records cross region edges; HipSTR's go from 1,001 to 757.

With the padded truth, **263 of the 319 sites are no longer false calls**. The 56 that remain are
46 outside a region (36 where GIAB has a change of another length, 7 where my check finds the
same change but vcfeval does not match it, 3 with no GIAB record) and 10 inside one (7 with no
GIAB record, 3 another length). No competitor makes the call at any of the 10 inside, so those are
best read as pvc errors.

**So at 5× and 10× fix A is level with the build before it on indels (+23 and +15 errors), and
at 30× and 50× better (−98 and −169).** The false calls it still adds at 5× and 10× (about 170
to 290) are offset by about as many fewer missed.

## 3. The real tract errors

### 3.1 How many

Of the 117 tracts the corrected comparison still scores right before and wrong after at 30×
(`results/real_losses_30x.tsv`), two kinds are still artefacts:

- **16 are the truth cut at a region edge.** The tract starts or ends within 6 bases of its
  region, and the full truth carries a record the cut lacks: at chr18:2,507,491 a homozygous
  `CA>C` anchored on the base before the region. Scored against the full truth, fix A is right
  at all 16 (the old build at 9). Of the other 2 edge tracts, fix A is wrong at both against
  the full truth, the old build at 1.
- **2 are a complex change that the corrected comparison still cannot place**: at
  chr1:200,579,615 fix A's alleles are exactly the truth's (one more `A` in an `A7` before an
  `AT` repeat, plus a `T→A`), but its added `A` sits inside the tract and the truth's, shifted
  left, before it.

That leaves **99 real losses against 246 gains**. Each loss was explained by running fix A's
binary with `--explain-loci` on its region (`results/losses.explain.tsv`,
`results/losses.cause.tsv`).

### 3.2 Misread flank bases next to a homopolymer: 62

A read that has just sequenced through a long run of one base reads the next bases poorly: at
lower quality, and often as one more base of the run (`misread_context.rs`). Before fix A those
bases were the SNP/indel path's business. In the window they are part of the allele, and for a
homopolymer the flank on one side or the other is "after the run" for one strand of reads. Two
things follow.

- **Below Phred 20 they become unknown, in nearly every read.** In these 62 tracts the median
  share of complete reads carrying an unknown base is 100% (lowest 60%). A spelling with an
  unknown base cannot be a candidate, and the unknown bases fall at different places, so the
  reads spread over many spellings and none reaches the bar of 2 reads and a tenth. Alleles then
  come only from the fallbacks: the spelling with its unknown bases read as the reference's, and
  the flank-and-repeat combinations. At chr17:81,649,754 (truth `T22/T23`) 11 complete reads fit
  no candidate, `T23` is never offered, and the call is `T22/T22`; the build before called it
  right from 9 and 3 reads.
- **At Phred 20 or more they are misread, usually on one strand, and become an allele.** At
  chr2:168,855,605 five reverse-strand reads read the `C` before an `A13` as `A`; the
  flank-and-repeat rule offers that spelling (it asks for 2 reads and a tenth of the sample's,
  whatever the strand), and the call is heterozygous for it. Before fix A the generic path saw
  3 such reads, all reverse, and left them below its support threshold.

Outcomes in the 62: a substitution in the called allele that the truth lacks, 26; one allele of
the wrong length, 12; an extra allele, 7; an allele missed, 6; no record, 9; other, 2. 56 of the
62 are homopolymers.

Over all 7,237 STR records fix A writes inside the confident regions at 30×, 800 called alleles
carry a flank change the truth also has and **126 carry one it lacks**; at 34 of the 126 the
changed base is the one next to the run, turned into the run's base
(`results/flank_changes_30x.txt`). And reads count for fewer alleles: at 30×, a homopolymer tract
of 15 to 24 bases has on average 17.3 reads in its record's `AD` before and 14.8 after, one of 25
to 39 bases 10.2 and 8.9, while the depth rises (`results/reads_per_tract_30x.tsv`).

### 3.3 Reads that stop inside the window, at long repeats: 11

A read now has to cross the repeat and 6 flank bases on each side to propose an allele; one that
stops inside the window is partial and only scores. At long repeats most reads are partial: at
chr1:119,200,277 (a 40-base `TG` repeat, truth −8 / +2 bases) 9 complete reads against 29
partial, and the call is −8/−8. Outcomes: an allele missed, 7 (6 of them longer repeats); no
record, 2; other, 2. A related shape is at chr1:195,815,969, where the reads carrying the truth's
`A23 → A27` are aligned with soft clips at the run's edge (`13S135M`, `118M30S`), count as
partial, and leave the 4 complete reads all reading `A23`; the build before called it from 4 and
3 reads.

### 3.4 Other: 23

Most are an extra allele carried by very few reads: chr1:77,711,528, an allele one `AC` shorter than the truth's, from 3
reads; chr4:81,772,892, a 4-base deletion from 4; chr13:57,043,260, a sequence that runs off into
unrelated bases, from 1 read, called heterozygous at QUAL 296. Several of these alleles come from
the flank-and-repeat rule, which admits a sequence "whatever its own reads". 7 are longer repeats
called heterozygous where the truth is homozygous. These were not traced into the code.

## 4. Recommendations

1. **Score tracts with the corrected comparison.** Pass `--tract-readout covering` in
   `benchmarks/suite/bench/hg002_tr.py`. Effect: at 30× fix A's homopolymer figure becomes 3,579
   against the previous build's 3,527, not 3,470 against 3,531; GATK and DeepVariant change by
   at most 14 tracts at any depth; at 30× HipSTR and freebayes rise by 43 to 95, rightly.
2. **Stop cutting the truth at the region edges.** For vcfeval, cut it with a margin (100 bases
   here) and keep `-e` as it is. Effect at 30×: fix A's false indel calls 1,953 → 1,522, against
   1,492 before fix A. For the tract scorer, the same margin restores the 16 edge tracts. This is
   a benchmark decision: fix A now calls a whole STR segment that a requested region touches, and
   the GATK, DeepVariant and freebayes arms are not run beyond the regions. I recommend keeping
   fix A's region growth (its calls there are right at 263 of 319 checked) and fixing the cut.
3. **Read the window's flank strand-aware next to a homopolymer.** For runs of 8 bases or more
   (the shortest the misread table charges), write as unknown the window flank bases a read
   reaches after the run in its sequencing direction, whatever their quality, and let the
   flank-and-repeat rule and the flank tallies count a flank change only from reads that reach the
   flank before the run. Each flank is still read, by the other strand, at its good end. This
   removes the one-strand misreads that become alleles (the chr2:168,855,605 shape), and it makes
   the unknown bases fall at the same places for all reads of a strand, so the reads of an allele
   pool into two spellings rather than many. Expected effect: most of the 62 losses of §3.2 and
   of the 126 false flank alleles. It needs measuring at 5× and on the 3× tomato cohort, where
   masking a whole flank per strand halves the reads that read it.
4. **Let a read that has crossed the whole repeat propose an allele**, with the flank bases it
   did not reach written as unknown, rather than counting it partial because it stops inside the
   window's far flank. Expected effect: the 11 losses of §3.3, and more at 5×, where partial reads
   dominate.
5. **Look at the weakly supported extra alleles** of §3.4 before changing anything: why a
   1-read allele is called heterozygous at QUAL 296 at chr13:57,043,260, and whether a
   flank-and-repeat sequence that adds a new repeat length should need its own reads at the bar.

## 5. Limits of this diagnosis

- The causes were assigned at 30× only, by rule from the `--explain-loci` counts (a tract is put
  in §3.2 when at least 60% of its complete reads carry an unknown base, in §3.3 when partial
  reads are at least twice the complete ones), and checked by reading about 30 sites.
- Recommendations 3 to 5 are untested.
- A third scoring run (`edges` in `rescore.sh`) used the padded truth and the confident regions
  widened by 10 bases. It counts 4,291 truth-called homopolymer tracts instead of 3,944, and at
  30× fix A gets 3,913 right against the previous build's 3,585; it is not reported above,
  because the competitors were not run on the widened ground.

## 6. Reproducing

The scripts are beside this report, in `fix_a_tr_regression_2026-12-02/`; they ran on rick from
`~/pop_var_caller/tmp/fixA_diag/` against `~/pop_var_caller/benchmark_results/`. `rescore.sh`
runs the scorer in three modes for both builds and the four competitors at 5×, 10×, 30× and
50×; `summarise.py`, `pvcflips.py` and `real_losses.py` make the tables and the loss list;
`classify2.py`, `explain_after.sh`, `parse_explain.py` and `boundary.py` assign causes;
`sites.py` and `sites_sum.py` check the 319 sites; `vcfeval_whole.sh` and `vcfeval_counts.sh`
redo vcfeval with the padded truth; `flank_changes.py` and `ad_compare.py` make the counts of
§3.2.
