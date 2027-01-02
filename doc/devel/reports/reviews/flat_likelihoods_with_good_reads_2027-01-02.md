# Samples with good reads and a flat PL: one badly placed read spoils the others

*Diagnosis, 2027-01-02, branch `flat-pl` (from `nocall-flat`, ced007e2). Nothing in the program is
changed. The traces and the comparison runs come from a temporary build; its patch is
[`diagnosis.patch`](flat_likelihoods_with_good_reads_2027-01-02/diagnosis.patch).*

## 1. The answer

**It is a defect, in the step that joins one sample's sites into one wider site.** pvc gives each
read a chance of having come from another copy of the sequence. It judges this from the differences
the read carries that no variant of the sample explains. At most sites that chance stays with its
read. But when a site is several bases wide because *another* sample has a deletion, an insertion or
a multi-base change there, pvc puts each read's allele together from several one-base sites. It then
gives every read **the average chance of the reads that showed the same base as it, at the worst of
those one-base sites**. One read that clearly comes from elsewhere, and that shares a single base
with the good reads, makes them all look misplaced.

How strong the effect is depends on how many reads share the average:

| reads that share the base, one of them surely misplaced | chance of being misplaced that each one gets |
|---:|---:|
| 7 | 0.986 |
| 12 | 0.92 |
| 30 | 0.63 |
| 100 | 0.26 |

(A surely misplaced read carries `ln(1 − m) = −30`, the floor `MIN_LN_PLACED`. The average over `n`
reads is `−30/n`, so each gets `1 − exp(−30/n)`.)

**How common.** In 63 tomato accessions over 1 Mb, 488 genotypes have a PL margin (the distance from
the best genotype to the second) that is half or less of what the reads give when each keeps its own
chance. That is 3 to 4 in 1,000 of the genotypes at multi-base sites with a margin of 10 or more.
They fall in 217 of 2,834 multi-base records, 8 in 100. 144 written genotypes change.

**HG002 alone is not affected.** With one sample no site is joined, and the two rules wrote the same
genotypes and PLs at 100 regions (10x and 30x) and at the 1,000 regions of
`benchmarks/human_genome_bottle`.

## 2. The example, read by read

SL4.0ch01:3496401 `TGA>TGG`, sample SRS3394713, in the 16-accession run with `--defaults`.

**The alignments.** Eight; the one at mapping quality 11 is a supplementary alignment and is not
used. Of the other seven, all at mapping quality 60:

| read | alignment | shows | unexplained differences | its own chance of being misplaced |
|---|---|---|---:|---:|
| 11547350 | 150M, NM 6 | TGG | 0 | 0.00000 |
| 44562243 | 151M, NM 6 | TGG | 0 | 0.00000 |
| 29464129 | 151M, NM 4 | TGG | 0 | 0.00000 |
| 29541493 | 151M, NM 4 | TGG | 0 | 0.00000 |
| 33708510 | 151M, NM 4 | TGG | 0 | 0.00000 |
| 33210620 | 151M, NM 3 | TGG | 0 | 0.00000 |
| **8750422** | 60M1I63M1D25M, NM 13, mate 80 Mb away at mapping quality 0 | TG (a deletion) | **13.1** | **1.00000** |

The six good reads differ from the reference at 3 to 6 positions, but the same positions in all of
them (5 or 6 reads of 6, 6 or 7 of 7). pvc sees that the sample carries those variants and charges
nothing. The seventh read has ten differences that no other read has, and shows the reference where the
others are all variant. pvc is right that it comes from elsewhere.

**What is collected.** The sample has a site at 3496401 where **all seven reads show `T`**, and one
at 3496402–3496403 where six show `GG` and one shows `G`.

**How they are joined.** Another accession's deletion makes the cohort's site 3496401–3496403. Each
of the six good reads is now `T` + `GG`. At `GG` its group of six has no misplaced read. At `T` its
group of seven has one, and the average is `−30/7 = −4.29`. The code takes the worse of the two, so
each good read gets 0.986.

**The candidates** are `TGA` and `TGG`. The deletion read fits neither and counts the same for both.

**The likelihoods** (natural log) then follow:

| genotype | pvc | with each read's own chance | the same sample called together with only SRS3394709 |
|---|---:|---:|---:|
| `TGA/TGA` | −10.497 | | −61.158 |
| `TGA/TGG` | −10.456 | | −11.068 |
| `TGG/TGG` | −10.414 | | −6.910 |
| PL | 0,0,0 | **221,18,0** | |

pvc's −10.414 is −6.908 (the deletion read, equal for every genotype) plus `ln 0.03 = −3.507`, the
chance that the other copy carries a variant here. So the model explains all six reads as coming
from a copy that carries `TGG`, for the price of one factor of 0.03, and the genotype hardly matters.
With only two samples and no deletion at 3496401, the site is not joined there and the same
six reads give a difference of 54 natural-log units.

Mapping quality, the contrast of mapping qualities and contamination play no part: the reads all map at 60, they are
the sample's most-read allele, which the contrast never discounts, and no contamination is fitted
under `--defaults`. The record was not cut from an STR window. The two leading bases in `TGA>TGG`
are only the sign that the site is joined, which is what matters.

### Two more, with most reads perfect

- **32991027 `TAAA>TCAA`, SRS3394698.** Twelve reads. Eleven are at mapping quality 60, match the
  reference and show `TAAA`. The twelfth maps at 30 with NM 29 (11 unexplained differences) and
  shows `TCAA`. pvc writes PL 0,0,0. With each read's own chance: 0,33,415.
- **18792974 `TAA>CAA`, SRS3394594.** Seven reads at mapping quality 60 show `TAA`, and one at 21 with
  NM 15, mate on chromosome 3, shows `CAA`. AD is 7,1 and **pvc writes `1/1`**, PL 1,2,0. With each read's
  own chance: `0/0`, PL 0,21,267.

## 3. All the flat genotypes, by cause

Genotypes with PL 0 throughout and a read on a written allele, over the runs in the request
(63 accessions over the ten 100 kb regions; the 63, 16 and 315-sample cases of
`scripts/code_quality_oracle.sh`). My baseline runs match the earlier VCFs byte for byte. I count all such genotypes; the
earlier counts (20, 7, 2, 1) were of those the `./.` rule changed, so two of mine are higher.

| cause | 63 × 1 Mb | tomato63 | tomato16 | tomato315 | defect? |
|---|---:|---:|---:|---:|---|
| **A. a good read given its neighbours' average** (§1) | 12 | 4 | 2 | 0 | **yes** |
| B. the sample's only read there is itself judged misplaced | 7 | 3 | 0 | 1 | no |
| C. the only read on the allele has a base set to quality 0 | 2 | 0 | 0 | 5 | no |
| total | 21 | 7 | 2 | 6 | |

A was decided by calling again with each read's own chance: ten of the 12 get an informative PL, and
the record of the other two (37011718) is no longer written. B and C were decided by tracing the reads:
14 of the 18 one by one. The other four, all in B (15084026, 33005032, 3504027 and 3504039), lie within 14 bases of a
traced one, in the same sample and also with a single read.

**B, for example 33012526 `CA>CC`, SRS3394633:** one usable read, mapping quality 48, NM 17, with
six differences that the other reads at those positions do not show. Its chance is 0.98.
In one B read the evidence is thin: at 3504025 (SRS3394709) the read has NM 1 and is at 60, and its chance of 0.93
comes only from showing the reference at eight positions where the two other reads show a variant.
Those eight are one haplotype carried by two reads, not eight independent observations. This is rare: in
three accessions traced over the 1 Mb, 5 of 203 reads judged misplaced owed it mainly to this.

**C, for example 33002822, SRS3394689_SRR7279535:** the read starts 7 bases before the site, and its
differences there fit better with the read moved along the repeat. The shift check
(`src/read/shift_check.rs`) sets those two bases to quality 0 on purpose, and a joined allele is as
good as its worst base.

## 4. How much it matters where the PL is not flat

Three runs over each data set: pvc as it is; **own chance**, where each read keeps its own; and
**expected chance**, a smaller repair described in §6. The table compares pvc with *own chance*.

| | 63 × 1 Mb | tomato63 | tomato16 | tomato315 (30 kb) | GIAB trio 5x / 10x / 30x / 300x |
|---|---:|---:|---:|---:|---:|
| genotypes with reads, multi-base records | 172,243 | 45,297 | 4,259 | 37,223 | 206 / 228 / 249 / 327 |
| PL differs at all | 14,087 | 2,714 | 168 | 656 | 1 / 2 / 12 / 103 |
| margin half or less of what it should be (and that is 10 or more) | 488 | 64 | 5 | 10 | 0 / 0 / 0 / 0 |
| margin under 10 where it should be 20 or more | 183 | 22 | 2 | 3 | 0 |
| written genotype changes | 144 | 7 | 2 | 0 | 0 |

- **Single-base records never change**: every difference is at a multi-base record.
- **Depth does not protect.** Of genotypes that should have a margin of 10 or more, those at half or
  less are 2 of 7,124 at 1–4 reads, 89 of 43,558 at 5–9, 240 of 58,540 at 10–19 and 157 of 24,437 at
  20 or more. At few reads there is rarely a misplaced read to do the damage. With many reads the
  average is milder but such a read is more often there.
- **These accessions are deeper than 3 reads**: about 10 on average (2.4 to 30).
- **QUAL**: 141 records rise by more than a tenth and 6 fall. 12 positions are written only with
  *own chance*, 6 only by pvc.

**Are the changed genotypes better?** There is no truth for tomato, so this is a rough check: does
the genotype match what the read counts say (two alleles if the second has 20 reads in 100 or more,
otherwise one)? Of the 144 changes, *own chance* matches 95, pvc 40, neither 9. For instance, at 32978133
`TTATGGTA>TGATGGTA`, SRS3394701 has AD 0,6 and pvc writes `0/0`; with own chance it is `1/1`, PL 171,15,0.
Read counts ignore which reads are misplaced, so they can favour either side wrongly. The six
accessions sequenced twice do not help: 303 of 5,871 pairs of multi-base genotypes disagree
with pvc, 305 of 5,879 with own chance.

Not every gain is a real variant. At 15083971 `TAAAA>TAGAA` about 4 reads in 10 show the alternative in
most of these inbred accessions, which looks like a hidden duplication. pvc
wrote some of them `0/0` only through this defect. With own chance more are written `0/1`.

### HG002

- **Alone: no effect**, so no true variant is missed and no genotype is wrong because of it.
  At the 1,000 regions, about 290 reads a position, the two rules wrote the same 7,929 records (1,268 of
  them multi-base), byte for byte.
- **With its parents** (the trio's 100 regions, 0.45 Mb): PLs move slightly at 1 to 103 genotypes, none
  halves, and no genotype changes. So nothing moves against the truth there either.
- **Not measured:** human samples in a large cohort, or in duplicated sequence. More samples bring more indels,
  so more joined sites, and duplicated sequence brings more misplaced reads. I expect the effect to be larger there.

## 5. Why it is a defect and not the model at work

1. **The result depends on who else is in the cohort.** The same reads give PL 236,18,0 in §2 when
   the sample is called with one other accession, and 0,0,0 when a deletion elsewhere in the cohort widens the site.
2. **The program already knows better.** At the sighting `GG`, the sums say that none of the six
   reads is likely misplaced. The code reads that and discards it for the worse average at `T`.
3. **The code states the right rule and does another.** The comment says "a read's chance of having
   come from elsewhere is its own, the same at every sighting".
4. **The likelihood keeps misplaced, doubtful and well-placed reads in three groups** so that a bad
   read is not averaged with the good (`MisplacementSums`, `src/types.rs`). Joining sites undoes it.

It came in with 67fa410d (2026-12-11), which repaired the opposite error. Until then a joined read got the
average over *all* its sightings, so a truly misplaced read was diluted among some fifty good ones and
counted nearly in full: most of 313 false SNPs on HG002 at 10x. Taking the worst sighting restored the misplaced
read and harmed the good reads beside it.

## 6. Where, and the proposed fix

**Where:** `share_of_one_read`, `src/run/cohort_merge/build.rs:1665–1673` (`weakest_mean_ln_placed`).
`class_of_one_read` (line 1683) picks the read's mapping-quality class from that same sighting when
several classes are mixed; I did not measure that.

**Recommended: let each doubtful read carry its own chance.** Each observation would list the reads
whose chance is above 1 in 1,000, by read id, with the chance. Joining would look the read up in the
list; a read not in it gets the average of the well-placed group, which is near zero. The list is short: 550 of 79,757 reads in
SRS3394713, 196 of 81,048 and 50 of 20,588 in two other accessions. It needs a new psp
version, so psps must be written again. My *own chance* run is this rule (held in memory, from alignments).

**Smaller, with no psp change: the expected chance.** If at any of its sightings the read's group holds no likely
misplaced read, then this read is not one. Otherwise use the average chance, `bad/n`, and not
the average logarithm: one bad read in 30 then gives 0.03, not 0.63. It repairs every
genotype of cause A, and leaves 100 halved margins where pvc has 488. It fails where misplaced and good reads
show the same allele throughout.

**What either would change:** only multi-base records of cohorts. The counts in §4 are the size of it.
At 1 sample, nothing. I saw no cost in time or memory beyond noise in single runs, which is not a proper measurement.
Because 67fa410d was made for HG002's false SNPs at 10x, its benchmark should be run again. The same joining feeds
`call-from-psps` and the sites the parameter fits read, so fitted numbers may move a little (inferred, not measured).

## 7. Measured and inferred

- **Measured:** every number in the tables; the chance of each read in §2; that own chance repairs the 12 + 4 + 2.
- **Inferred:** that one sample never has a joined site (the code joins only a sample's separate sites, and
  the runs show no difference); the expectation for large human cohorts; that 15083971 is a duplication.
- **One approximation:** where the two mates of a pair overlap, *own chance* gives both the worse of their two chances.

**To repeat:** apply `diagnosis.patch` and build. `DIAG_SHARE=exact` is own chance, `DIAG_SHARE=expected` the smaller
repair; `DIAG_WEIGH=<start>-<end>` prints each read's differences and chance. `compare_pl.py BASE.vcf OTHER.vcf` makes the counts of §4.
