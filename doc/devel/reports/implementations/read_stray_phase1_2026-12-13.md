# Stray reads, phase 1: where QUAL's overconfidence comes from, and the reference-at-homozygous switch (2026-12-13)

*Branch `read-stray` from `principled` (03fa13bc). No code change. Data: GIAB HG002, one sample, 30
reads a position (`HG002.30x.seed42.cram`), the accuracy suite's whole-genome run of principled
(430dccfa, `--defaults`), scored by vcfeval inside the GIAB v4.2.1 confident regions; regions are
GIAB v3.3 stratifications. Every figure is from that one sample at that one depth: a corner of the
range. Scripts in this worktree's `tmp/rs/`; outputs on rick in `~/read-stray-work/rs/`. The
baseline is [`../../handoff_2026-12-13_false_snps.md`](../../handoff_2026-12-13_false_snps.md); the
spec this phase leads to is [`../../ng/spec/read_stray.md`](../../ng/spec/read_stray.md).*

## 1. The answers

1. **The baseline reproduces exactly.** Re-running the handoff's scripts from scratch gives the same
   12,007 false SNP records, the same breakdown and the same calibration tables, line for line
   (§2).
2. **QUAL's overconfidence in easy regions is in the likelihoods, not in how QUAL is formed from
   them.** Calls whose reads alone claim 200 to 400 Phred against the reference are wrong 1 time in
   575. The site prior is a constant 28 Phred at one sample. The three penalties take more from
   false calls than from true ones and make QUAL better calibrated, not worse (§3).
3. **The confident easy-region false calls are mostly reads of another copy**, which pvc cannot
   see as such: their variant reads have their mates elsewhere 64 times in 100 (true heterozygotes:
   1 in 100) and carry about 2.4 other differences each, shared between them. At QUAL 60 and above,
   220 of 260 such sites show these signs; 1 of 499 true heterozygotes does (§4).
4. **`PVC_MISPLACE_REF_AT_HOM=on` turns 210 of the 1,483 homozygous sites called heterozygous
   back to `1/1` and loses 11 true heterozygotes**, with QUAL and GQ calibration unchanged (§4).
5. **Those signs do not carry genome-wide.** Measured without the truth at the unbalanced
   low-MAPQ sites, a per-site stray copy built on them makes as many true heterozygotes wrong as it
   fixes. The cause is reference bias: true heterozygotes in duplicated sequence look the same
   (§3.6). Item 3 holds for the easy regions only, and its differences count excluded truth variants.
6. **What works is MAPQ measured on the read group's own reads.** The aligner overstates its
   confidence by about 10 Phred at MAPQ 20–40 (§3.7). A table fitted without the truth matches the
   truth within about 1 Phred at 30x, and cuts confident wrong calls at low-MAPQ sites from 6,807 to
   5,509 (§3.8). At 3x it needs genotypes the other samples settle (§3.8). The rate differs between
   read groups and repeats within one (tomato, §3.9). The spec was rewritten around this table.

## 2. Step 1: the baseline, reproduced

`collect.sh`, `breakdown.py`, `calib.sh` and `calib.py` were copied from the principled worktree
and run on rick into a new directory. Both printouts (`breakdown_defaults30.txt`, `calib30.txt`) are
identical to the handoff's apart from the scripts' progress lines. The figures the targets rest on:

- 12,007 false SNP records; 10,130 also false in main.
- **The 1,483 homozygous sites called heterozygous** are the `homalt_as_het` records where
  DeepVariant is right (1,409) or silent (74); with DeepVariant wrong too there are 976 more, 2,559
  in all.
- Easy regions, QUAL 45 to 60: 49 calls with no truth allele among 2,146, observed QUAL 16.4
  against a claimed 53.4.

## 3. Step 2: which part of QUAL is overconfident

### 3.1 Method

At one sample QUAL is built in three layers (`calling_quality.md` §5): the reads' likelihoods of
`0/0`, `0/1` and `1/1`; the site prior on the number of variant copies (this run: the stated human
heterozygosity, `α_ref = 1`, `α_alt = 0.001`, which puts a toll of 28.2 Phred on a variant at one
sample); then the three penalties (ABPEN, SPPEN, BQPEN) are subtracted. `qual_layers.py` rebuilds the
second layer from each call's written PL and the prior, checks it against the written QUAL plus the
penalties, and calibrates each layer separately against vcfeval's allele mode ("wrong" = no truth
allele at the call). Data: every easy-region SNP call of the whole-genome run below written QUAL
200 (88,621; `easy_calls.sh`).

**The rebuild matches**: at 87,177 of 88,617 biallelic calls the written QUAL equals the rebuilt
one within 1 Phred. The 1,438 others differ by exactly 30 Phred, all one way; they are repeat-tract
records, which take the tract's own prior (`calling_quality.md` §8.1), not the generic seed.

### 3.2 The three layers

Observed Phred (claimed: the band's median), easy regions:

| band (Phred) | the reads alone: PL of `0/0` | reads and prior: QUAL before penalties | QUAL as written |
|---|---|---|---|
| 30–45 | 2.3 (36) — 304 wrong of 517 | 12.1 (38) | 13.5 (38) |
| 45–60 | 8.2 (53) | 12.9 (53) | 16.4 (53) |
| 60–100 | 13.3 (84) | 16.7 (84) | 21.4 (83) |
| 100–200 | 21.7 (168) | 25.0 (166) | 29.8 (164) |
| 200–400 | 27.6 (237) — 97 wrong of 55,769 | 27.5 (219) | (above 200 not extracted) |

**Where to look:** the gap between observed and claimed grows with the claim in every column, from
about 3 Phred at a claim of 5 to about 140 at a claim of 166. A wrong prior would shift every band by
the same amount, because at one sample it is a constant (28.2 Phred) added to the reads' evidence.
The gap is already in the first column, before the prior. **So the reads' likelihoods are
overconfident.**

**The penalties help.** By the QUAL before penalties, false calls have a median penalty of 30 to
104 Phred and true calls 0 to 40, band by band; the written QUAL is 3 to 5 Phred better calibrated
than the QUAL before penalties in every band from 45 up.

| QUAL before penalties | false calls: median penalty | true calls: median penalty |
|---|---:|---:|
| 30–60 | 29.5 | 0.0 |
| 60–100 | 51.8 | 19.0 |
| 100–200 | 75.8 | 25.6 |
| 200–400 | 103.8 | 40.1 |

### 3.3 Why the likelihoods are overconfident: the reads are not this sample's

The likelihood says that a read showing a base other than the genotype's is a misread, at the
read's own error. Ten reads of thirty-four showing the same wrong base at Phred 30 then cost about
80 nats under `0/0`, and no plausible error rate changes that. The question is what those reads are.

**Neighbourhood** (`fp_kinds.py`; easy-region calls, false against a random 1,000 true ones at the
same QUAL before penalties):

| | false, 100 Phred or more (322) | true, 100 or more | false, 30–100 (208) | true, 30–100 |
|---|---:|---:|---:|---:|
| median depth | 34 | 30 | 22 | 18 |
| median share of reads on the variant | 0.30 | 0.59 | 0.22 | 0.25 |
| 3 or more other pvc calls within 100 bases | 52 in 100 | 7 | 26 | 15 |
| a truth indel within 10 bases | 3 in 100 | 1 | 5 | 2 |
| variant reads' MAPQ 10 or more below the reference reads' | 21 in 100 | 0 | 12 | 1 |

Depth is normal, and truth indels nearby (a misalignment signature) are rare. The false calls come in
clusters.

**The reads themselves** (`site_reads.py` from the het-balance work, unchanged, on the CRAM; 523 false
calls with 100 Phred or more and 30–100, and 499 true heterozygotes with under 45 in 100 of their
reads on the variant):

| | false, 100 Phred or more (319) | false, 30–100 (204) | true heterozygotes (495) |
|---|---:|---:|---:|
| other differences per variant read (median over sites) | **2.38** | 0.71 | **0.00** |
| variant reads with 3 or more other differences | 46 in 100 | 28 | 0 |
| sites whose variant reads share a difference | 79 in 100 | 53 | 2 |
| **variant reads whose mate is elsewhere** | **64 in 100** | 34 | **1** |
| MAPQ, variant reads / reference reads | 65 / 70 | 67 / 70 | 70 / 70 |
| at HG002's homozygous-variant positions nearby, variant reads showing HG002's allele | 26 in 100 | 56 | 100 |

"Other differences" are mismatches at base quality 20 or more and indels at positions with no truth
variant. "Mate elsewhere": unmapped, on another contig, or more than 1,500 bases away.

**Where to look:** the first and fourth rows. The reads showing the variant at confident false calls
come from a copy of the sequence that is not this locus: they carry that copy's differences, their
mates map somewhere else, and at nearby positions where HG002 is homozygous for a variant they
usually show the reference. Their MAPQ is 65, so the aligner did not see the other copy.

**Why pvc's read weight misses them.** The read weight counts a read's differences that its
sample's columns do not call (`src/read/misplacement.rs`). At a share of 30 in 100 at 30x, each
difference these reads share is shown by about ten reads of a column, which the column test calls a
variant, so the differences count as explained. pvc parses each read's mate position (for the
adaptor boundary, `src/read/aligned_read.rs:158`) and uses it for nothing else.

### 3.4 How many of the false calls this explains

Each easy-region false call classed by its variant reads (`fp_classes.py`): *signs of another copy*
if at least 1 in 3 have their mate elsewhere, or they average one other difference or more, or at
HG002's nearby homozygous-variant positions they show its allele less than half the time; *no signs*
otherwise; or the variant is the majority allele.

| written QUAL | signs of another copy | no signs | variant is the majority |
|---|---:|---:|---:|
| 0–10 | 23 | 33 | 6 |
| 10–20 | 30 | 19 | 8 |
| 20–30 | 25 | 12 | 4 |
| 30–45 | 33 | 20 | 6 |
| 45–60 | 27 | 10 | 7 |
| 60–100 | 54 | 10 | 7 |
| 100–200 | 69 | 7 | 1 |
| 200 and over | 97 | 5 | 10 |

The same rule marks **1 of 499 true heterozygotes**. At written QUAL 60 and above, 220 of 260 false
calls carry signs of another copy. (Only sites whose QUAL before penalties was 30 or more were read,
so the lowest bands are incomplete.) The *no signs* group, 15 to 40 in 100 by band, looks like this
sample's own reads; the misread after a run of one base (`context_errors_2026-12-11.md`) is the
likely kind and was not checked here.

**For the paralog-review session:** these are easy-region sites, outside GIAB's segmental
duplications and low-mappability regions, at normal depth. Their reads look like a copy missing from
the reference (mates elsewhere at MAPQ 65), which is what a hidden duplication is; the hidden-duplication
filter's depth signal would not see them.

### 3.5 How far mapping quality reaches the homozygous sites called heterozygous

The baseline's MQREF field (the mean MAPQ of a site's reference reads; `mapq_lever.py`) at the
1,481 biallelic sites of the 1,483, against true heterozygotes called right whose reference allele is
the minority. The last column applies the aligner's chance at full strength as a read weight (spec
§3.2), approximating every reference read at its observation's mean MAPQ and a base error of 1 in
1,000:

| mean MAPQ of the reference reads | homozygous sites called heterozygous | true heterozygotes | turned to `1/1`: wrong calls / true hets |
|---|---:|---:|---:|
| under 30 | 430 | 197 | 11 / 0 |
| 30–40 | 356 | 586 | 9 / 3 |
| 40–50 | 203 | 922 | 2 / 0 |
| 50 and over | 492 | not counted | 0 / – |

MAPQ under 40 marks 786 of the 1,481 and 783 true heterozygotes alike, and as a weight it moves 22
sites. The spec therefore uses it as one of the stray copy's signs (§4.2 there) rather than relying
on it alone.

The table above did not condition on the allele balance. The owner's hypothesis is narrower: an
allele held by a minority of the reads, and those reads of low MAPQ, is almost never a true
heterozygote. Whole genome, confident regions, biallelic SNP records with 10 or more reads,
minority allele on 5–35% of them (`tmp/rs/skew_lowmq.py`):

| minority share | minority mean MAPQ | sites | true hets | called het | called het, wrong |
|---|---|---:|---:|---:|---:|
| 5–15% | under 30 | 1,230 | 13 (1%) | 43 | 42 |
| 5–15% | 30–40 | 585 | 21 (4%) | 135 | 121 |
| 5–15% | 40–50 | 359 | 49 (14%) | 186 | 138 |
| 5–15% | 50+ | 6,974 | 985 (14%) | 1,593 | 673 |
| 15–25% | under 30 | 416 | 50 (12%) | 315 | 267 |
| 15–25% | 30–40 | 932 | 346 (37%) | 910 | 564 |
| 15–25% | 40–50 | 1,167 | 661 (57%) | 1,161 | 500 |
| 15–25% | 50+ | 21,033 | 18,848 (90%) | 20,812 | 1,968 |
| 25–35% | under 30 | 421 | 128 (30%) | 397 | 269 |
| 25–35% | 30–40 | 1,143 | 617 (54%) | 1,139 | 522 |
| 25–35% | 40–50 | 1,875 | 1,448 (77%) | 1,875 | 427 |
| 25–35% | 50+ | 213,786 | 211,317 (99%) | 213,749 | 2,432 |

At a fixed share, low minority MAPQ cuts the chance of a true heterozygote sharply: at 15–25% from
90 in 100 (MAPQ 50+) to 12 in 100 (under 30). Below MAPQ 40 with a minority under 25%, 994 of the
1,403 het calls are wrong. Combining the two signs is what the stray copy (spec §4) does: imbalance
enters through the copy's fraction f, MAPQ through its per-read sign.

**A prototype with the MAPQ sign alone does not separate the middle cells.** `tmp/rs/skew_proto.py`
and `skew_proto_low.py` call the same sites from AD and the two mean MAPQs alone. Both use one
simple reads model with read error 1e-3 and genotype priors 1 − 1.5e-3, 1e-3 and 0.5e-3. One
version is today's model, with the mapping contrast's `m`. The other is the spec's stray copy
(`ρ` = 0.009, HG002's f grid, MAPQ sign at each allele's mean, f_here normal on the majority mean
with spread 10). The prototype has no mate or differences signs.

- With `f_copy` uniform over 0–60, wrong het calls fall from 7,808 to 3,462. True hets called
  fall from 233,066 to 213,030, 11,500 of them at 15–25% share with MAPQ 50+. The counts-only
  copy at f = 0.25 has a prior of about 1.3e-3, more than a heterozygote's 1e-3, so with no sign
  against it, it takes unbalanced clean hets.
- With `f_copy` falling with MAPQ (weight max(60 − q, 3)), the MAPQ 50+ cells stay as today. In
  the cells below MAPQ 50, wrong het calls fall from 2,496 to 930, but true hets called fall from
  3,093 to 1,384. That is about one true het lost for each wrong call removed. Most of the loss is
  in the middle cells: at 25–35% share and MAPQ 40–50, 210 wrong calls are fixed and 638 true hets
  are lost.

So imbalance and MAPQ settle the extreme cells, but in the middle cells they cannot be the whole
case. The mate and differences signs (§3.3: 64 against 1 in 100, and 79 against 2 in 100) have to
carry it there, which is the spec's design. This prototype does not test that design.

### 3.6 The read-level check: the signs do not separate the middle cells either

**Method.** `tmp/rs/pick_sites.py` took the same unbalanced records genome-wide: all 8,128 whose
minority allele has a mean MAPQ under 50, and 1,000 at random from each MAPQ 50+ cell, 11,128 in
all. `tmp/rs/read_signs.py` read each site's reads from the HG002 30x CRAM, with pvc's read filter
and **no truth set**. For each read it took the MAPQ; the differences from the reference elsewhere in
the read (mismatches at base quality 20 or more, and each indel once); the compared bases; and
whether the mate is elsewhere (unmapped, on another contig, or over 1,500 bases away). The run
took 3 minutes on rick. `tmp/rs/proto_signs.py` and `proto_conf.py` call each site with the spec's
§4.2 formula per read, using one simple reads model: error 1e-3, `m_r` = 0, priors as in §3.5.

**The minority reads' signs, truth-free, by truth** (mean per site):

| minority MAPQ | truth | sites | mate elsewhere | differences per minority read | per majority read |
|---|---|---:|---:|---:|---:|
| under 30 | hom | 1,865 | 0.216 | 1.46 | 0.53 |
| under 30 | het | 191 | 0.005 | 0.43 | 0.26 |
| 30–40 | hom | 1,669 | 0.081 | 0.99 | 0.47 |
| 30–40 | het | 984 | 0.006 | 0.47 | 0.18 |
| 40–50 | hom | 1,233 | 0.188 | 1.54 | 0.45 |
| 40–50 | het | 2,156 | 0.008 | 0.75 | 0.20 |
| 50+ | hom | 853 | 0.082 | 0.90 | 0.53 |
| 50+ | het | 2,036 | 0.020 | 0.54 | 0.30 |

Both signs point the right way, but they are far weaker than §3.3 found in the easy regions, for
two reasons. The mate is elsewhere for 8 to 22 in 100 stray reads here, not 64. And the
differences count is truth-free: a true het's reads carry its neighbouring variants, about 0.5 per
read, while a stray read carries 1 to 1.5. §3.3's 2.38 against 0 excluded truth variants, which
pvc cannot do. The spec's values (mate 0.64, `X` = 0.03, that is 4.4 differences per stray read)
do not fit these reads.

**Het calls, wrong / right**, all cells (5,367 true hets among the sites):

| model | wrong | right |
|---|---:|---:|
| pvc as it called them | 3,017 | 5,337 |
| simple model, no stray copy | 3,378 | 4,964 |
| stray copy, MAPQ sign only | 703 | 2,352 |
| stray copy, all signs, spec's values (mate 0.64, `X` 0.03) | 2,092 | 4,306 |
| stray copy, all signs, mate 0.64, `X` 0.008 | 1,576 | 3,575 |
| stray copy, all signs, mate 0.2, `X` 0.008 (closest to these reads) | 1,129 | 3,009 |

Every version removes roughly one true het for each wrong call it removes. The mate share and `X`
were set by looking at the truth, so the last row is optimistic.

**Confidence (posterior of the chosen genotype ≥ 0.99), sites with minority MAPQ under 50,**
all signs, mate 0.2, `X` 0.008:

| truth | model | confident right | uncertain | confident wrong |
|---|---|---:|---:|---:|
| hom | no stray copy | 508 | 1,682 | 2,577 |
| hom | stray copy | 2,659 | 1,660 | 448 |
| het | no stray copy | 2,795 | 514 | 22 |
| het | stray copy | 618 | 1,391 | 1,322 |

The stray copy does not make these sites uncertain. It moves the confident errors from the
homozygotes to the heterozygotes. Per-read signs multiply across reads, so weak per-read
differences turn into confident site calls.

**What this means for the spec.** The premise of §4, that signs decide which reads are a stray
copy's, holds in the easy regions with truth-filtered differences. It does not hold genome-wide in
the unbalanced low-MAPQ cells with signs pvc can compute. There, at one sample, these reads do not
carry enough to tell the two kinds of site apart.

**Why: reference bias looks the same as misplacement.** In the middle band the minority allele is
the alternative at 2,781 of 3,070 true heterozygotes, 91 in 100. Reads that carry a non-reference
base map worse in duplicated sequence, so a true het there shows an unbalanced, lower-MAPQ alternative
allele, just as misplaced reads do. Two tests confirm it (`tmp/rs/read_mapq_all.py`,
`mapq_trend.py`, every read including MAPQ under 20):

- Whether the minority share rises as MAPQ falls at the site does not separate them: among
  middle-band sites with the strongest such trend, 67 in 100 are true hets.
- Adding back the reads under MAPQ 20 does not restore a het's balance (minority share 0.266 →
  0.278).
- Counting unbalanced low-MAPQ neighbours within 1 kb (`neighbours.py`) separates weakly: true hets
  are 66 in 100 of middle-band sites with no such neighbour and 40 in 100 of those with 5 or more.

### 3.7 MAPQ recalibrated from the sample's own reads

**Method** (`tmp/rs/mapq_recal.py`, truth-free). Take the baseline's homozygous-alternative SNP calls
with 10 or more reads in the confident regions: every one whose alternative reads' mean MAPQ is
under 60 (11,881), plus 40,000 at random. For every read (base quality ≥ 20, any MAPQ), record
whether it shows the reference base, by its stated MAPQ and by whether its mate is in place (same
contig, fragment of 1 to 1,500 bases):

| stated MAPQ | reads | show the other allele, per 1,000 | observed Phred | mate elsewhere: per 1,000 |
|---|---:|---:|---:|---:|
| 0 | 66 | 682 | 1.7 | 882 |
| 1–9 | 2,325 | 213 | 6.7 | 678 |
| 10–19 | 10,697 | 134 | 8.7 | 524 |
| 20–29 | 37,250 | 37 | 14.4 | 155 |
| 30–39 | 45,047 | 8.4 | 20.7 | 22 |
| 40–49 | 10,195 | 2.7 | 25.6 | 36 |
| 50–59 | 23,195 | 1.7 | 27.7 | 25 |
| 60–69 | 32,067 | 0.7 | 31.4 | 11 |
| 70 | 1,213,832 | 0.4 | 34.0 | 1.9 |

The aligner (novoalign, maximum 70) overstates its confidence by about 10 Phred between MAPQ 20 and
40. A read whose mate is elsewhere is several times likelier to be wrong at every MAPQ. The rate at
MAPQ 70 (0.4 in 1,000) is the floor: sequencing errors left after the base-quality filter, plus any
contamination and hidden duplications. Everything above it rises as MAPQ falls, which is
misplacement.

Two biases push these rates low. Sites where many reference reads made the call `0/1` are missing.
And a misplaced read that happens to show the alternative base is not counted.

**Calls with the recalibrated rate** (`tmp/rs/proto_recal.py`, the read-level check's sites,
MAPQ ≥ 20 reads, read error `max(1e-3, rate)` at a homozygous site, 0.5 at a het, no stray copy).
Each cell gives confident right / uncertain / confident wrong, where confident means a posterior of
0.99 or more:

| sites | truth | stated MAPQ | recalibrated |
|---|---|---|---|
| middle band | het | 2,535 / 516 / 19 | 1,876 / 1,060 / 134 |
| middle band | hom | 16 / 302 / 1,720 | 156 / 791 / 1,091 |
| other minority MAPQ < 50 | het | 134 / 117 / 10 | 37 / 149 / 75 |
| other minority MAPQ < 50 | hom | 740 / 1,400 / 589 | 1,616 / 1,018 / 95 |
| MAPQ 50+ (sampled) | het | 1,791 / 218 / 27 | 1,780 / 223 / 33 |
| MAPQ 50+ (sampled) | hom | 391 / 367 / 95 | 404 / 370 / 79 |

Over these sites, confident wrong calls fall from 2,460 to 1,507 and confident right ones rise from
5,607 to 5,869. Unlike the stray copy (§3.6), most of the change is wrong calls becoming uncertain or
right. Some true hets do become confidently wrong: 134 in the middle band, against 1,322 with the
stray copy. The MAPQ 50+ cells barely move. The middle band stays the hardest, for the reason given
in §3.6.

### 3.8 The misplacement rate fitted without the truth (EM prototype)

**Data** (`tmp/rs/em_extract.py`). The baseline's biallelic SNP records in the confident regions,
any genotype: every one whose MQREF or MQALT is under 60 (50,703), plus 60,000 of the other
3,286,454 at random, each weighted by 54.8. For every read at these 110,703 sites: MAPQ (≥ 20), mate
in place or not, allele, base quality (≥ 20), and a read-name hash for downsampling. That gives
2.73 million reads, extracted in 23 minutes on rick. The truth genotype is stored for the check
only.

**Model** (`tmp/rs/em_fit.py`). Each site's genotype (RR, RA, AA) is unknown, with fitted weights.
A read of class k (MAPQ band × mate in place) is misplaced with chance `m_k`. Otherwise it shows its
genotype's allele, with error from its base quality. A het shows its alternative allele with
chance `h_k`, so reference bias may grow as MAPQ falls. A misplaced read shows the reference base at
an AA site (fixed). It shows the alternative allele at an RR record with chance `v_RR`, and at an RA
site with chance `v_RA` (both fitted). EM runs on the sampling-weighted sites.

**30x: fitted m against the truth.** The truth column is the reference-read share beyond base-quality
error at truth AA sites. The second truth column leaves out the 1,444 of 44,145 truth AA sites
(3 in 100) whose reference reads are 20% or more of the site's reads, which look like hidden
duplications (`em_truth_split.py`):

| MAPQ | mate | reads | fitted m, Phred | truth, all AA sites | truth, AA sites with reference share < 0.2 |
|---|---|---:|---:|---:|---:|
| 20–29 | in place | 121,046 | 13.7 | 11.5 | 13.9 |
| 20–29 | elsewhere | 9,601 | 5.8 | 5.0 | 6.6 |
| 30–39 | in place | 171,484 | 17.9 | 12.9 | 17.4 |
| 30–39 | elsewhere | 4,878 | 10.2 | 8.1 | 10.9 |
| 40–49 | in place | 34,013 | 21.1 | 17.0 | 20.5 |
| 40–49 | elsewhere | 1,169 | 10.5 | 7.8 | 11.1 |
| 50–59 | in place | 71,909 | 24.3 | 19.2 | 23.7 |
| 50–59 | elsewhere | 1,692 | 13.5 | 11.0 | 14.0 |
| 60–69 | in place | 112,604 | 27.4 | 17.9 | 25.1 |
| 60–69 | elsewhere | 1,574 | 14.8 | 10.2 | 14.6 |
| 70 | in place | 2,174,189 | 39.1 | 38.2 | 39.6 |
| 70 | elsewhere | 24,225 | 26.8 | 23.4 | 27.9 |

The fit recovers the mapper's misplacement rate to within about 1 Phred in 11 of the 12 classes,
2.3 at MAPQ 60–69 in place. It does so once the high-share sites are set aside, and the fit sets
them aside on its own, by giving those sites to the het genotype. Whether they are hidden
duplications or heavy misplacement cannot be told here. Calling them het is the hidden-duplication
filter's case either way.

**30x: genotypes.** Sites with reads and a truth of RR, RA or AA, unweighted. Same priors (the
fitted weights) in both models. "Stated" means error `max(e, 10^(−MAPQ/10))` and het 0.5.

| stratum | model | confident right | uncertain | confident wrong | true hets made hom |
|---|---|---:|---:|---:|---:|
| MQ < 60 | stated | 38,051 | 5,731 | 6,807 | 8 |
| MQ < 60 | fitted | 38,789 | 6,291 | 5,509 | 20 |
| MQ 60+ (sampled) | stated | 59,614 | 106 | 105 | 0 |
| MQ 60+ (sampled) | fitted | 59,631 | 91 | 103 | 1 |

Forcing one `h` for every class changes the fitted m by under 1 Phred, and the genotype counts by
under 300 sites.

**3x (reads kept with hash < 100, mean depth 2.8): the fit fails for reads whose mate is in place.**
It gives m ≈ 0 at MAPQ 30–69 (Phred 27–70, against 13–19 in the truth), and 6e-4 at MAPQ 70,
which is too high. Started from m = 0.05 in every class, it returns to the same solution with a
slightly better likelihood (−5,459,253 against −5,459,261), so this is not a poor local optimum. At
about three reads a site, one low-MAPQ reference read at an AA site costs the het explanation
little, and the per-class fit cannot tell the two apart. The calls still change: in the MQ < 60
stratum, confident wrong 4,391 → 3,712, but confident right 16,548 → 15,784. The classes with the
mate elsewhere are fitted roughly (4.2–9.5 Phred against 5.4–10.0).

**3x with shape constraints: no rescue** (`em_fit.py` argument `iso` or `loglin`). Two constraints
were tried. The isotonic one only requires m not to rise as MAPQ rises. The log-linear one makes
log m a straight line in MAPQ, per mate class. Both still fit the in-place classes at 3x as almost
no misplacement (25–35 Phred against 13–19). At 30x the isotonic fit equals the free fit, which is
already monotone. The log-linear fit is worse at 30x, because the MAPQ-70 class holds 80% of the
reads and pulls the line.

**3x with genotype information from outside: the rate is recovered.** These runs stand in for what
other samples tell about a site. They use the 30x fit's genotype posteriors, which are truth-free,
as each site's genotype prior; the 3x reads then fit m. In-place classes, MAPQ 20–29 to 70, in
Phred, against the 30x fit (13.7, 17.9, 21.1, 24.3, 27.4, 39.1):

| outside information | 20–29 | 30–39 | 40–49 | 50–59 | 60–69 | 70 |
|---|---:|---:|---:|---:|---:|---:|
| genotypes fixed | 13.4 | 17.3 | 20.2 | 24.8 | 29.8 | 38.6 |
| prior, weight 0.99 | 14.3 | 18.9 | 22.2 | 28.0 | 37.7 | 61.6 |
| prior, weight 0.9 | 15.3 | 21.0 | 32.5 | 40.4 | 47.7 | 68.5 |
| prior, weight 0.5 | 19.5 | 29.5 | 60.4 | 62.5 | 56.0 | 65.3 |
| AA prior only at the 35,346 sites the 30x fit calls AA with posterior > 0.999; m measured there only | 15.1 | 19.3 | 21.4 | 27.1 | 35.7 | 44.5 |

With genotypes known, three reads a site are enough to fit the table. The information has to be
strong, because one low-MAPQ reference read at a site believed AA still tips it toward het unless
the belief is near certain. The realistic source is the last row: the sites where a cohort is
near-certain of the genotype, such as alternative alleles almost fixed in the population. Measure
the table there and apply it everywhere. In this stand-in that row errs high at MAPQ 50 and above,
by 3 to 10 Phred. One likely reason is that its sites were chosen with this sample's own 30x reads,
which favours sites with few stray reference reads. A cohort would choose them by the other samples'
alleles, so it should not share that bias. That needs a cohort to test. When it supplied genotypes
for those sites only and m was fitted at every site, MAPQ 70 came out at 23.8 Phred against 39.1:
uninformed sites must not feed the table.

**One sample at 3x has no such source.** There the table cannot be fitted from the sample, so the
read keeps the stated MAPQ. That is the hardest case, and it stays weak.

### 3.9 Tomato at about 3x: the table per read group, measured at sites other samples are sure of

**Data** (kimura, `tmp/rs/kimura_setup.sh`, `kimura_job.sh`, `tomato_sites.py`). The tomato25 CRAMs
(minimap2, MAPQ maximum 60), taken from the 13 BioProjects with 50 or more CRAMs, with up to 60
CRAMs per project at random. The region is 10 Mb: chromosomes 1 to 5, 5–7 Mb each. It took 30
minutes on 40 jobs.

Each region went through one `samtools mpileup -A` pass over the project's CRAMs, with MAPQ ≥ 20
and base quality ≥ 20, recording every read's MAPQ and proper-pair flag. A site counts as near-fixed
for CRAM c when the project's other CRAMs' MAPQ-60 reads there are at least 98% one alternative base,
from at least 30 reads. Each CRAM is left out of its own selection.

The cohort VCF (2,176 samples) could not supply these sites. In 1 Mb it holds one biallelic SNP with
a fitted frequency of 0.95 or more, because many accessions are close to the Heinz reference. They
have to be chosen within a group of related samples.

**What a "near-fixed" site is worth in a diverse cohort.** Even at MAPQ 60, a CRAM's reads show the
reference base at its project's near-fixed sites 4 to 46 times per 1,000, depending on the project.
Within a project, CRAMs at MAPQ 60 differ far beyond chance (chi²/df 7 to 2,189). Those accessions
carry the reference allele at some of the sites, or are mixed. Other samples being nearly all
alternative does not make this one homozygous-alt.

That mismatch is the same at every MAPQ, so it can be removed CRAM by CRAM. Subtract the CRAM's own
MAPQ-60 rate, its floor, from each lower band (`tomato_excess.py`). What remains is the part that
grows as MAPQ falls. This is the separation the owner proposed: a flat part per sample (genotype,
contamination, hidden copies) and a MAPQ-dependent part (misplacement).

**Excess over each CRAM's floor, per 1,000 reads** (proper and improper pairs pooled; projects with
1,000 or more reads in the band):

| project | near-fixed sites | MAPQ 20–29 | 30–39 | 40–49 | 50–59 |
|---|---:|---:|---:|---:|---:|
| PRJDB6546 (deep) | 26,439 | 30 | 19 | 7.4 | 2.9 |
| PRJEB64210 | 12,747 | 67 | 45 | 32 | ≈ 0 |
| PRJNA1014227 | 400 | 99 | 43 | 5.9 | 4.8 |
| PRJNA454805 | 332 | 101 | 47 | 0.1 | ≈ 0 |
| PRJNA353161 | 263 | 117 | 28 | 10 | 5.7 |
| PRJEB5235 | 353 | 135 | 54 | 14 | 7.5 |
| PRJNA1066603 | 436 | 167 | 18 | ≈ 0 | ≈ 0 |
| PRJDB8245 | 757 | 197 | 19 | ≈ 0 | ≈ 0 |
| PRJCA030093 | 550 | 301 | 89 | 22 | ≈ 0 |

("≈ 0" means a small negative estimate.) The misplacement share rises steeply as MAPQ falls in
every project. Its level differs between projects by up to ten times at MAPQ 20–29. Read length,
insert size and the accessions' divergence from the reference all plausibly change it, and this run
cannot tell which.

**Within a project, CRAMs differ, and the difference is their own.** After the floor is removed,
CRAMs still vary beyond sampling noise (chi²/df mostly 2 to 9 at MAPQ 20–49). Misplaced reads
cluster at particular sites, and at 3x each CRAM covers different sites, so this alone could be
noise. To test it, each project's sites were split into two halves, and each CRAM's excess at MAPQ
20–39 was computed in each half (`tomato_halves.py`). Spearman correlation of the halves across
CRAMs: PRJDB6546 0.81, PRJNA1066603 0.78, PRJDB8245 0.64, PRJEB5235 0.61, PRJNA454805 0.44,
PRJEB64210 0.41, PRJCA030093 0.37 (18 to 60 CRAMs each). A CRAM's misplacement rate repeats across
independent sites, so the table belongs to the read group, not to the library type.

**What this means for the design.**

- **The table is per read group.** At about 3x it is measurable only at sites whose genotype the
  other samples settle. Its flat floor, measured at the top MAPQ, is removed before the
  MAPQ-dependent part is read off.
- **There is enough data.** These 10 Mb give a 3x CRAM a few hundred reads below MAPQ 60 at
  near-fixed sites. The genome, about 80 times larger, would give tens of thousands.
- **The flat floor is itself a per-sample measurement.** It is the share of a sample's top-MAPQ
  reads that disagree with the sample's group at sites the group has fixed. That is the
  contamination signal, mixed with the sample's real genotype differences from its group. Telling
  those two apart needs the sites where the sample's own genotype is known, which is the
  contamination fit's existing job.

## 4. Step 3: `PVC_MISPLACE_REF_AT_HOM` on HG002 30x

**Method.** Commit 430dccfa, the baseline's build, called HG002 30x twice with default options. The
only difference between the two runs was the environment variable, read at the walk, `off` and
`on`. The calls cover 63.2 Mb (`tmp/rs/make_regions.py`): 1 kb around each of the handoff's 2,559
sites, plus random 10 kb windows totalling 50 Mb, 1.739% of the genome, for calibration. Each run
took 88 minutes on rick with 8 threads. vcfeval scored each run against the GIAB truth inside the
called regions and the confident bed. `tmp/rs/compare_arms.py` compared them.

**SNPs, vcfeval genotype mode, inside the called regions:**

| arm | false | missed |
|---|---:|---:|
| off | 11,227 | 8,419 |
| on | 10,964 | 8,177 |

The `on` run has 263 fewer false SNPs and misses 242 fewer. Allele mode barely moves (false 8,855
against 8,843, missed 6,469 against 6,474): the setting changes genotypes, not which alleles are
called.

**The handoff's sites.**

- Of the 1,483 homozygous-alternative sites called `0/1` where DeepVariant is right or silent,
  `on` turns 210 to `1/1`. Under `off`, 7 were already `1/1` (the walk's other changes since the
  handoff).
- Of all 2,559, `on` turns 251 to `1/1`.
- Truth SNPs genotyped right in one run only: 253 under `on`, all homozygous-alternative; 11 under
  `off`, all heterozygous. The setting's cost is those 11 true heterozygotes.

**Calibration** (random windows, scaled to the genome). QUAL against calls with no truth allele,
and GQ against wrong genotypes, are unchanged in the easy, repeat and other-difficult strata, cell
for cell. In segdup and lowmap, a few dozen calls move between neighbouring bands under 60, and
observed Phred moves by under 0.6 in any band. The setting does not touch the overconfidence
measured in §3.

**Why 210 and not more.** The sign raises one read's `m` by its reference bases at its column's
homozygous variants, and each such base counts as one unexplained difference. A stray reference
read typically has one or two such bases inside the read, against 148 compared bases, so its `m`
rises but stays small. The reads still pay one at a time, which is the stray copy's argument
(spec §4).

## 5. Files

- Scripts (`tmp/rs/`): `collect.sh`, `breakdown.py`, `calib.sh`, `calib.py` (the handoff's,
  unchanged); `easy_calls.sh`, `qual_layers.py`, `fp_kinds.py`, `fp_classes.py`, `read_feats.py`,
  `make_regions.py`, `run_arms2.sh`, `compare_arms.py`, `worked_numbers.py`, `mapq_lever.py`; `site_reads.py` is
  `~/het-balance-work/site_reads.py` on rick.
- Outputs on rick, `~/read-stray-work/rs/`: `defaults30/`, `calib30/`, `easyall/`, `easy.reads.tsv`,
  `regions.bed`, `regions.windows.bed`, `eval.bed`, `arms/{off,on}/`.
