# Stray reads: what the extra heterozygous calls in tomato's homozygous blocks are, and a likelihood term for reads from another genome (2026-12-07)

> Copied on 2027-01-02 from branch `stray-reads` (commit 9b51eb7c), which was not merged. `main` treats reads from another individual with a different model ([`read_stray.md`](../ng/spec/read_stray.md), 2026-12-20). See [`todo.md`](../todo.md), topics 5 and 13.

*Branch `stray-reads` from `error-model` (`faef2b5c`: the corrected base-quality multiplier, the
noisy class of site mixed per position, the run-base misread, the low-base-quality test off,
indel errors scaled). Nothing is merged or pushed. Measured on the laptop, 4 threads a run.
tomato1 is 63 runs of tomato accessions over the output-check gate's 80 regions, at full depth
(about 10 reads a position) and thinned to about 3; it has no truth, so heterozygous calls are
placed by the sample's state in the owner's introgression blocks (`tmp/introgressions/work/blocks.tsv`,
100 kb bins). HG002 chromosome 20 is one human sample at about 30, 10 and 3 reads a position,
scored by vcfeval against GIAB v4.2.1 inside its confident regions, genotype required to match.
tomato2 is 59 tomato samples over 160 regions of 200 kb at about 5 reads a position.*

## 0. Second round (2026-12-07, later): fitted rates, a spread of read shares — answer

*Commits `5a25f13a` (the estimator, the share grid, the file section, the contamination term's
no-variant entry) and `c4eea00c` (the heterozygosity guard on the site share, the spec
amendment). Every number below uses rates `estimate-parameters` fitted from the data; no rate is
set by hand. Details in §8.*

**With the rates fitted from the data, the term removes a quarter to a third of the heterozygous
calls inside homozygous blocks while giving up 3 in 1,000 or fewer inside heterozygous blocks,
and at about 3x it removes 739 false heterozygotes for 61 true ones. HG002 is unchanged at every
depth, because at one sample the fit has no panel and the term is off by declaration.**

| data | measure | term off | term on, fitted rates |
|---|---|---|---|
| tomato1, full depth | het calls in homozygous blocks (candidate-main 14,837) | 18,025 | **13,460** |
| | het calls in heterozygous blocks | 27,769 | **27,542** |
| tomato1, ~3x | het calls in homozygous blocks | 9,211 | 7,869 |
| | het calls in heterozygous blocks | 19,300 | 19,311 |
| tomato1, ~3x scored against full depth | true heterozygotes found | 40,573 | **40,512** |
| | false heterozygotes (true 0/0 or homozygous-alternative called heterozygous) | 2,737 | **1,998** |
| tomato2, ~5x, 59 samples | het calls in homozygous blocks | 11,161 | 8,419 |
| | het calls in heterozygous blocks | 73,599 | 73,393 |
| | the hybrids SRS1839220 / SRS1839258, het calls in heterozygous blocks | 32,888 / 16,992 | 32,896 / 17,037 |
| HG002 chr20, SNPs missed at candidate-main's false counts, 30x / 10x / 3x | | 551 / 4,365 / 37,666 | **551 / 4,365 / 37,666** (identical files) |

- **What the fit returns.** tomato1 at full depth: 26 of 62 measured read groups keep a site
  share (median of those 0.0086, largest 0.044, SRS3394697), 10 keep a background share (largest
  0.023, SRS3394709); the cohort's weights over the read shares 0.02 to 0.25 are 0.12, 0.11,
  0.11, 0.13, 0.19 and 0.33. At ~3x the same accessions give 4 and 2 read groups, a cohort mean
  share of 0.0016 against 0.0063: **at three reads the fit says less, it does not say something
  else**. tomato2: 3 read groups keep a site share, 18 a background share; SRS1839242 (0.061) and
  SRS1839272 (0.039) are the samples the windowed-inbreeding work already found anomalous, and
  SRS1839242's blocks are mostly "mixed".
- **Hybrids.** Before the guard of `c4eea00c` the fit gave the hybrid SRS1839220 a site share of
  0.20: its extra heterozygotes were handed to a stray genome. The site share must now survive the
  sample's own heterozygosity being searched down to an F1's, as the contamination fraction
  already had to; the hybrid's share is zero and its calls move by 8 or fewer in each block class (SRS1839258, the
  other hybrid, gains 45 heterozygous calls in its heterozygous blocks).
- **5 + 5 reads.** With tomato1's fitted cohort rates the heterozygote's lead at five reads of
  each allele falls from 40 nats to 8.0 (6.3 in the first round), and at one alternative read
  among eight from 3.15 to 2.39. **The coordinator's premise that most stray genomes supply a few
  reads in a hundred is not what the data say**: fitted with the owner's blocks, the share sits at
  0.1 (61 in 100), 0.3 (34) and 0.4 (5); fitted inside pvc with shares capped at a quarter, the
  top share, 0.25, takes a third of the weight. A lead of 8 nats still beats an inbred sample's
  genotype prior (about 4 nats); the 40 cannot be kept by any model in which a stray genome can
  hold a fifth of a site's reads.
- **One sample and too little data.** The fit refuses, writes the reason into the parameters
  file, and the term is off: HG002 at every depth ("there is no panel to compare against"); any
  cohort under 8 samples ("too few positions where the cohort varies"); a sample that is its own
  frequency's echo (one tomato1 accession at full depth, two at ~3x).
- **The contamination term's no-variant gap is closed** — it was the same code. A contaminated
  locus's site quality in the unit fixture moves from 107.79 to 144.20.
- **Cost.** Calling: tomato1 full depth +125 in 100 instructions (3,178 → 7,149 billion), ~3x +61,
  tomato2 +27, HG002 nothing (the term is off); peak memory within ±35 MB. `estimate-parameters`
  on tomato1: +0.7 in 100 instructions and +140 MB peak (287 → 427 MB: the fit keeps, per library,
  six ratios at up to 20,000 markers).

**Recommendation.** The model is now fitted, refuses where it cannot measure, and on the two tomato
cohorts it removes stray-read heterozygotes at little cost to real ones: at ~3x, 12 false
heterozygotes for each true one lost. Before adoption: (1) the calling cost — six read shares
times every allele per observation — needs to come down (skip shares whose weight times the site
share cannot move a row; most read groups have a site share of zero and need no stray sums at
all); (2) the background share inherits the contamination fit's behaviour on mixed or hybrid
samples (tomato2's SRS1839242 loses 3,911 heterozygous calls at a fraction of 0.061), which needs
the owner's judgement on whether those samples are contaminated; (3) Linux checksums were not
re-verified.

## 1. Answer (first round)

**About one in five of the extra heterozygous calls looks real; most of the rest are reads from
another genome.** At error-model's head, 3,285 genotypes inside the owner's homozygous blocks are
heterozygous where candidate-main's are not (the 4,285 of the windowed-inbreeding report were
counted on the steps 1+2 build, which makes 4,244 by the same count; the commits since — the
noisy class mixed per position, the low-base-quality test off, the run-base misread — removed
about 950). Two estimates of how many are real heterozygotes agree: about 600.

| what the reads at the 3,285 calls show | calls |
|---|---|
| the minority allele on fewer than 15 in 100 of the sample's reads | 1,313 (763 of them in one sample, SRS3394709) |
| 15 to 30 in 100 | 1,001 |
| 30 to 70 in 100, a heterozygote's balance | 971 |
| of the 2,956 SNPs: minority reads carry the majority's other differences, the minority base only here (a repeated error) | 284 |
| of the 2,956 SNPs: minority reads form a haplotype of their own (they lack the majority's other differences, or carry their own) | 2,208 |
| depth 1.6 times the sample's median or more (a collapsed second copy) | 280 |
| `PARALOG_POST` 0.5 or more / 0.01 or more | 0 / 284 |
| within 100 kb of a block's edge | 340 (10 in 100, against 15 in 100 for the heterozygous calls candidate-main already made there) |

- **The minority reads are usually a real second haplotype, but not this sample's.** They form a
  haplotype of their own at 2,208 of 2,956 SNPs, so they are not sequencing errors (284 are). What
  decides whether that haplotype is the sample's own is its share of the reads and whether it is
  in the sample's DNA at all.
- **It is often not in the sample's DNA.** Six accessions were sequenced twice. At 276 new calls
  whose other run has reads there, the other run shows the minority allele at 162; a real
  heterozygote would show it at 249 of them (from each run's depth), a library-only artefact at 9.
  So about 64 in 100 are in the genome — a real heterozygote or a duplicated copy — and 36 in 100
  are in one library only. For the heterozygous calls inside heterozygous blocks the same test
  gives 99 in 100 in the genome (5,480 shown against 5,510 expected), and for the ones
  candidate-main already made inside homozygous blocks 84 in 100.
- **What the other genome carries is the cohort's allele.** Across all 1.05 million sample-sites
  inside homozygous blocks with 8 reads or more, a homozygote's reads show the other allele 22
  times in 10,000 where that allele is rare in the rest of the cohort (under 2 in 100 of the
  copies) and 160 times in 10,000 where it is common (over 9 in 10) (§3).
- **Neither the hidden-duplication filter nor the block edges explain them.** No call has
  `PARALOG_POST` of 0.5 or more, and the calls sit at block edges less often than the old ones.
- **How many look real**: the balanced calls at normal depth that are not repeated errors are 782;
  scaled by the share the replicate runs put in the genome at that balance (83 in 100) that is
  about 650. The mixture fitted to the homozygous blocks (§3) gives each call a posterior and puts
  585 in its heterozygous part, 1,376 in its stray-genome part and 1,325 in its clean-homozygote
  part (minority reads at the background rate). About 600, then, and about 2,700 that are not.

**The stray-read term (built, not adopted).** A read at a sample's site may come from another
genome: as a background share `c` of every read, drawn from the cohort's frequencies (this is §3.6's
contamination term, which it reuses), and at a share `π` of sites as one other genome supplying a
share `f` of the reads and carrying one allele drawn from the cohort (`read_likelihoods.md`
§3.6.1). The rates fitted on tomato1's homozygous blocks are `c` = 26 in 10,000, `π` = 3.4 in 100,
`f` = 0.20.

| | without | with the term (tomato1 rates) |
|---|---|---|
| **tomato1 full depth**: heterozygous calls in homozygous blocks (candidate-main 14,837) | 18,025 | **10,308** |
| in heterozygous blocks (candidate-main 27,370) | 27,769 | **27,049** |
| **tomato1 ~3x against full depth**: true heterozygotes found, all blocks | 40,573 | 38,126 |
| false heterozygotes (true 0/0 or homozygous-alternative called heterozygous) | 2,737 | 1,055 |
| **HG002 SNPs missed at candidate-main's false count**, 30x / 10x / 3x (candidate-main 547 / 4,527 / 37,919) | 551 / 4,365 / 37,666 | 836 / 4,606 / 37,678 |
| the same at rates measured on HG002 itself (`c` 5 in 10,000, `π` 3.5 in 1,000, `f` 0.14) | | 550 / 4,409 / 37,670 |
| **tomato2 ~5x**: heterozygous calls in homozygous blocks / in heterozygous blocks | 11,161 / 73,599 | 7,331 / 73,521 |

**Recommendation: do not adopt it as built.** It removes 43 in 100 of the heterozygous calls in
tomato1's homozygous blocks, more than error-model added, and 34 in 100 in tomato2's at a cost of
1 in 1,000 inside heterozygous blocks there, its two hybrids untouched; but in tomato1 at about 3x it gives up 1.5 true heterozygotes
for each false one it removes, and on HG002 at tomato's rates it misses 285 more SNPs at 30x. Two
things are wrong with it, and both are fixable inside the model:

1. **The rates must be measured from the run, per sample.** HG002's stray-genome sites are a tenth
   of tomato's, and inside tomato1 the per-sample share runs from 0 (4 of 51 samples) to
   0.19. A fixed constant is wrong at both ends. There is no estimator inside pvc yet; the one used
   here needs the owner's blocks.
2. **One share `f` = 0.2 for every stray genome lets it explain balanced sites at low depth.** At
   five reads of each allele, a stray genome still costs the heterozygote's lead 34 of its 40 nats
   (§4.3). The measured shares are spread out (§3); a share drawn from that spread, mostly small,
   would charge a balanced site far less.

The diagnosis in the first half of this answer stands without the term: the calls are mostly
reads from another genome, in the library or in the genome, carrying the cohort's allele.

## 2. Q1 in detail: how each call was classed

**Calls.** `tmp/q1/newhets.py` lists every sample genotype heterozygous on error-model's
full-depth calls (`faef2b5c`, the run-base commit, `pvc_rb5`) at a PASS record inside a
homozygous block of that sample, where candidate-main's call (`eca1d428`) at that position is not
heterozygous or not written. Before, candidate-main called 2,205 of them homozygous alternative,
401 homozygous reference, and wrote no record for 679. Their median genotype quality is 6
(quartiles 4 and 10).

**Reads.** `tmp/q1/phase.py` reads each SNP's alignment file (fragments with mapping quality 20 or
more; the site's base at quality 13 or more; other differences at quality 20 or more within 300
bases, from both reads of a pair). A difference belongs to a group of reads when at least two of
them, and at least half of those covering it, carry it.

| what the minority reads are, at 2,956 SNPs | calls |
|---|---|
| a haplotype of their own: they carry 30 in 100 or fewer of the majority's other differences, or a difference of their own | 2,208 |
| the majority's haplotype with the minority base here (70 in 100 or more of its differences, none of their own) | 284 |
| no other difference within reach | 464 |

**Replicates.** `tmp/q1/reptest.py`, per share of minority reads:

| minority share | calls with a replicate | other run shows it | if real heterozygotes | if a genomic copy at the call's own share |
|---|---|---|---|---|
| under 15 in 100 | 26 | 8 | 24 | 13 |
| 15 to 30 | 126 | 63 | 117 | 92 |
| 30 to 70 | 124 | 91 | 108 | 102 |

The same at every homozygous-block site where both runs of an accession have 6 reads or more
(`tmp/q1/repl.py`): when one run shows the minority allele on under 35 in 100 of its reads, the
other run shows it 222 times in 1,165 (19 in 100); when one run shows none, the other shows it 377
times in 42,141 (9 in 1,000). At a balanced site the other run shows the minority allele 78 times
in 80. **So most low-share minority reads are in one library only**, contamination or index
hopping, and most balanced ones are in the genome.

**One sample carries a quarter of the calls.** SRS3394709 holds 931 of the 3,285, and 763 of its
calls have the minority allele under 15 in 100. Its reads show the other allele at homozygous
sites 6 times as often as the median sample's (windowed-inbreeding report §11).

## 3. What a stray read shows: the measurement behind the term

`tmp/q1/strayq.py` and `strayfit_q.py`. Every sample-site inside a homozygous block of that sample
with 8 reads or more, at biallelic SNP PASS records of error-model's full-depth calls, 1,051,004 in
all; the minority allele by reads; `q` the minority allele's frequency in the other samples'
called genotypes (the sample's replicate run left out).

| `q` | sample-sites | minority reads per 10,000 | sample-sites with any |
|---|---|---|---|
| under 0.02 | 287,791 | 22 | 2.2 in 100 |
| 0.02 to 0.1 | 281,439 | 26 | 2.6 |
| 0.1 to 0.3 | 132,823 | 59 | 3.6 |
| 0.3 to 0.6 | 40,610 | 64 | 5.2 |
| 0.6 to 0.9 | 208,005 | 78 | 6.7 |
| over 0.9 | 100,336 | 160 | 10.3 |

**Where to look:** the minority rate rises sevenfold with `q`. The reads that are not the sample's
carry what the rest of the cohort carries.

The model fitted to these counts (each sample-site's minority count `k` of `n` reads):

```text
P(k | n, q) = (1 − h)·[ (1 − π)·Bin(k; n, e₀ + c·q) + π·( q·Bin(k; n, e₀ + c·q + f) + (1 − q)·Bin(k; n, e₀ + c·q) ) ]
            + h·Bin(k; n, ½)
```

| part | fitted |
|---|---|
| `e₀`, minority reads at a flat rate (base errors and everything else not shaped by the cohort) | 12.8 in 10,000 |
| `c`, every read's chance of being drawn from the cohort | 26 in 10,000 |
| `π`, sample-sites carrying one other genome | 3.4 in 100 |
| `f`, that genome's share of the reads | 0.20 |
| `h`, heterozygous-looking sample-sites | 2.6 in 1,000 |

It fits better than a flat model (minority reads at one rate, one stray-site class at one share)
by 7,242 log-likelihood units, with one parameter more. **Per sample** (`persample_pi2.py`, the
other numbers held), `π` has quartiles 0.008, 0.022 and 0.041; 4 of 51 samples with enough sites
fit 0, and the six highest are 0.09 to 0.19 (SRS3394633, SRS3394697, SRS3394559, SRS3394709,
SRS3394636, SRS3394560).

**HG002 measured the same way** (`tmp/hg_hom.py`): at 25,359 GIAB-confident homozygous-alternative
SNPs with 15 reads or more at 30x, reference reads are 14 in 10,000; a two-part fit gives 9.5 in
10,000 at every site and 3.5 in 1,000 sites carrying another copy at 0.14 of the reads. The human
sample has a tenth of tomato1's stray-genome sites.

## 4. The term

### 4.1 The model

A sample's reads at a site come from its own copies, except:

- a share `c` of every read, each drawn on its own from the rest of the cohort, showing allele `o`
  with probability `q(o)`;
- at a share `π` of sites, one other genome supplying a share `f` of the reads, carrying allele `a`
  with probability `q(a)`.

```text
L(g) = (1 − π) · Π_o [ (1 − c)·own(o|g) + c·q(o) ]^{n_o}
     +  π · Σ_a q(a) · Π_o [ (1 − c)·((1 − f)·own(o|g) + f·e(o|a)) + c·q(o) ]^{n_o}
```

`q` is §3.6's contaminant frequency: the batch's frequency with the scored sample's own copies left
out, recomputed every pass. **The first part is the contamination term**; where the fit measured
a contamination fraction it is `c`, and the switch adds no second background. The noisy class and
the run-base misread model errors and keep the flat part of the fit (`e₀`); the term models
candidate alleles from another genome. The noisy class is mixed per class of site, each class's
row being mixed for the stray genome first (`read_likelihoods.md` §3.6.1 has the relations to
every other term).

**The site quality.** Its count of zero non-reference copies is a cohort without the variant, so no
stray genome can carry it there. The row stashes each sample's reference homozygote under that
hypothesis and the fold reads it for that count. The first build lacked this: tomato1's QUAL
values fell four- to fivefold and 7,555 of 182,584 records were not written.

**At one sample** the leave-one-out frequency has nobody left and takes §3.6's fallback, the
reference: stray reads show the reference.

### 4.2 Switches

| switch | effect |
|---|---|
| `PVC_STRAY_READS=on` | the tomato1 rates, `c,π,f` = 0.0026, 0.034, 0.20 |
| `PVC_STRAY_READS=c,pi,f` | other rates |
| `PVC_STRAY_READS_SITE_SHARES=π₁,π₂,…` | each sample's own `π`, in the run's sample order |
| unset or `off` | today's caller, bit for bit (checked on tomato1 full depth and ~3x) |

### 4.3 What it does to one site

From the tests (`a_stray_genome_explains_a_lone_minority_read_and_leaves_a_balanced_site`), reads at
Phred 36, a cohort at one half:

| reads (alternative / reference) | heterozygote's lead over the reference homozygote, without → with |
|---|---|
| 1 / 8 | 3.15 → 0.05 nats (the formula evaluated by hand) |
| 5 / 5 | 40 → 6.3 nats |

The second row is the cost: an inbred sample's genotype prior charges a heterozygote about 4 nats,
so at five and five the call survives, and at fewer reads it often does not.

## 5. Measured

### 5.1 tomato1

Heterozygous calls by the sample's block state (`tomhet.py`):

| arm | records | in heterozygous blocks | mixed | **homozygous blocks** | outside blocks |
|---|---|---|---|---|---|
| candidate-main, full depth | 180,100 | 27,370 | 8,697 | 14,837 | 38,073 |
| error-model, full depth (term off) | 182,584 | 27,769 | 8,983 | **18,025** | 40,423 |
| background `c` only | 182,530 | 27,668 | 8,929 | 15,139 | 37,771 |
| stray genome only (`π`, `f`), before the site-quality entry | 175,095 | 26,332 | 8,339 | 9,154 | 30,225 |
| both, before the site-quality entry | 175,029 | 26,247 | 8,277 | 8,665 | 29,534 |
| **both (shipped prototype)** | 182,999 | **27,049** | 8,641 | **10,308** | 31,232 |
| both, per-sample `π` | 182,996 | 27,055 | 8,617 | 9,725 | 32,169 |
| candidate-main, ~3x | 162,201 | 18,311 | 5,257 | 7,564 | 20,097 |
| error-model, ~3x | 165,117 | 19,300 | 5,680 | 9,211 | 22,133 |
| both, ~3x | 165,637 | 18,959 | 5,548 | 6,069 | 18,153 |
| both, per-sample `π`, ~3x | 165,608 | 18,979 | 5,543 | 5,265 | 18,154 |

**What it removes at full depth.** The 7,933 heterozygous calls inside homozygous blocks that the
term turns homozygous: minority share under 15 in 100 at 1,903, 15 to 30 at 4,627, balanced at
1,403; SRS3394709 holds 2,084. The fitted mixture puts 524 of them in its heterozygous part. The
740 it removes inside heterozygous blocks are almost all skewed (605 at 15 to 30 in 100, 125 under
15, 10 balanced) and sit in a few samples (SRS3394701 182, SRS3394606 141, SRS3394641 113,
SRS3394697 103).

**~3x against full depth** (`tmp/score3x.py`): the truth is a sample's genotype where
candidate-main's and error-model's full-depth calls agree, both at genotype quality 20 or more.

| arm, ~3x | block state | true heterozygotes found | true heterozygotes called homozygous | true homozygous-alternative called heterozygous | true 0/0 called heterozygous |
|---|---|---|---|---|---|
| candidate-main | heterozygous | 16,639 | 7,869 | 23 | 10 |
| | homozygous | 3,107 | 6,447 | 754 | 62 |
| | other | 18,673 | 18,086 | 485 | 309 |
| error-model | heterozygous | 17,467 | 7,039 | 32 | 17 |
| | homozygous | 3,533 | 6,015 | 1,089 | 150 |
| | other | 19,573 | 17,181 | 736 | 713 |
| with the term | heterozygous | 17,153 | 7,353 | 27 | 16 |
| | homozygous | 2,703 | 6,841 | 416 | 70 |
| | other | 18,270 | 18,483 | 273 | 253 |
| with the term, per-sample `π` | heterozygous | 17,169 | 7,337 | 27 | 16 |
| | homozygous | 2,634 | 6,910 | 294 | 43 |
| | other | 18,380 | 18,373 | 199 | 252 |

Summed over block states, error-model finds 40,573 true heterozygotes and makes 2,737 false ones;
the term 38,126 and 1,055; candidate-main 38,419 and 1,643. **At 3x the term lands near
candidate-main's true heterozygotes with 588 fewer false ones**, but against error-model it pays
2,447 true heterozygotes for 1,682 false ones. The truth here holds full-depth calls of both
callers, some of them stray-read heterozygotes themselves (9,697 truth heterozygotes sit inside
homozygous blocks), so part of the "true heterozygotes" lost in homozygous blocks may not be real.

### 5.2 HG002 chromosome 20

| arm | 30x missed / false | at 138 false | 10x missed / false | at 820 false | 3x missed / false | at 4,686 false |
|---|---|---|---|---|---|---|
| SNPs, candidate-main | 547 / 138 | 547 | 4,527 / 820 | 4,527 | 37,919 / 4,686 | 37,919 |
| SNPs, error-model (term off) | 515 / 163 | 551 | 4,127 / 1,046 | 4,365 | 37,666 / 4,663 | 37,666 |
| SNPs, tomato1 rates | 548 / 196 | 836 | 4,191 / 1,111 | 4,606 | 37,678 / 4,669 | 37,678 |
| SNPs, HG002's own rates | 518 / 164 | 550 | 4,134 / 1,053 | 4,409 | 37,670 / 4,663 | 37,670 |
| indels, error-model | 143 / 88 | 143 (at 87) | 1,455 / 541 | 1,455 (at 549) | 6,765 / 909 | 6,765 (at 925) |
| indels, tomato1 rates | 143 / 85 | 143 | 1,477 / 558 | 1,521 | 6,776 / 916 | 6,776 |
| indels, HG002's own rates | 142 / 86 | 142 | 1,460 / 544 | 1,460 | 6,766 / 910 | 6,766 |

At one sample a stray read shows the reference. At tomato1's rates about 150 heterozygous SNPs at
30x with a minority of reference reads (1 to 4 among 10 to 25) are called homozygous alternative;
at HG002's own rates nothing moves at 30x and 3x, and 10x misses 44 more SNPs and 5 more indels.

### 5.3 tomato2

psps and a fit made with this build (identical to `faef2b5c` with the switch off), then calls with
the term off and on at tomato1's rates (`tmp/t2.sh`, `tmp/t2summ.py`). Heterozygous calls by the
sample's block state:

| | records | heterozygous blocks | homozygous blocks | mixed | outside blocks |
|---|---|---|---|---|---|
| all 59, off | 288,999 | 73,599 | 11,161 | 20,392 | 193,362 |
| all 59, on | 287,780 | 73,521 | **7,331** | 20,128 | 180,094 |
| SRS1839220 (hybrid), off → on | | 32,888 → 32,867 | 1,789 → 1,785 | 2,604 → 2,611 | |
| SRS1839258 (hybrid), off → on | | 16,992 → 17,035 | 579 → 582 | | |
| SRS1839250, off → on | | 17,702 → 17,758 | | | |

**At about 5x in a cohort that includes hybrids the term behaves as intended**: it removes 3,830 of
the 11,161 heterozygous calls inside homozygous blocks (34 in 100) and 78 of the 73,599 inside
heterozygous ones (1 in 1,000). The two hybrids that are heterozygous over most of their genome
keep their calls (within 43 either way), and SRS1839250 gains 56. Outside the blocks it removes
13,268 of 193,362; tomato2 has no truth there.

### 5.4 Cost

`call-from-psps`, instructions retired and peak memory, term off → on (tomato1 rates):

| case | instructions, billions | peak memory, MB |
|---|---|---|
| tomato1 full depth | 3,165 → 4,674 (+48 in 100) | 476 → 488 |
| tomato1 ~3x | 1,856 → 2,659 (+43 in 100) | 422 → 469 |
| HG002 30x | 350 → 363 (+4 in 100) | 211 → 209 |

The cost is the rows being reassembled every pass (as a contaminated run's are) and one extra sum
per allele a stray genome could carry. Unoptimised; a built version would skip alleles whose `q`
is negligible beyond the floor used here and keep the row once per pass.

## 6. Recommendation

- **The diagnosis**: the extra heterozygous calls inside homozygous blocks are mostly reads from
  another genome carrying the cohort's allele — in the library (about 36 in 100 by the replicate
  runs) or in the genome as a second copy — not sequencing errors (284 of 2,956 SNPs) and not
  block-edge effects. About 600 of 3,285 look real.
- **The model is the right shape**: stray reads drawn from the cohort fit the homozygous-block
  counts far better than a flat rate, and contamination is the same term's background part, so
  one term replaces two. The site quality's no-variant entry is required for any such term; the
  contamination term has the same gap, small while its fraction is small.
- **Not as built.** Next, in order:
  1. a two-point share `f` → a share drawn from the measured spread (most stray genomes contribute
     a few reads in a hundred), so a balanced site at low depth is not explained away;
  2. per-sample `π` and `c` estimated inside the parameter fit, so HG002 gets its own tenth and a
     clean tomato sample its own zero; at one sample, measured at confidently homozygous sites of
     that sample (the human fit of §3 is that measurement with GIAB in place of confidence);
  3. then re-measure 3x tomato1 and HG002 at 10x, where this build loses.

## 7. Files and commits

- Code: `src/calling/likelihood/stray_reads.rs` (the model, the switch, the mixture);
  `src/calling/likelihood/generic.rs` (`assemble_genotype_log_likelihood_row`: the stray sums, the
  per-class mixing, the no-variant entry; four tests); `src/calling/likelihood/mod.rs`
  (`GenericRowScratch::stray_reads`, `stray_null_reference_correction`);
  `src/calling/run_parameters.rs` (`view`: the background as a contamination fraction);
  `src/calling/inference/summarise_condition.rs` (each row's model; the site quality's entry).
- Spec: `doc/devel/ng/spec/read_likelihoods.md` §3.6.1 (built, not adopted).
- Commits: `30bef131` (the prototype, its tests and the spec note), `a97849fa` (formatting).
  The runs used builds of that code; the build at `a97849fa` reproduces the ~3x tomato1 calls with
  the term on bit for bit.
- Tests: `cargo test --lib --tests`: 5,506 library tests passed, none failed.
- Scripts and runs, not committed, in the worktree's `tmp/`: `q1/` (`newhets.py`, `phase.py`,
  `classify.py`, `crosstab.py`, `posterior.py`, `reptest.py`, `repl.py`, `strayq.py`,
  `strayfit_q.py`, `persample_pi2.py`, `shares_list.py`), `arm.sh`, `score3x.py`, `hg_hom.py`,
  `t2.sh`, runs under `runs/<case>/<arm>/` (`off`, `on2` the shipped prototype, `ps` per-sample,
  `hgm` HG002's rates, `bg`/`site`/`on` the decomposition before the site-quality entry).

## 8. Second round in detail (2026-12-07, later)

### 8.1 The estimator

`parameter_estimation::joint::contamination::stray`, run by `estimate-parameters` right after the
contamination fit, on the same markers (positions the SNP/indel fit holds ordinary and
segregating, fix `88298900`). At each marker a library's reads are scored with the sample's
genotype summed over, at the frequency the panel's axes give the sample and its fitted homozygote
excess; the contaminant's genotype and a stray genome's allele are drawn at the batch's frequency
with the sample left out. Per library:

| quantity | how |
|---|---|
| `c`, background share | the contamination fit's own search and both its tests, against the declared batches or, with none declared, everyone |
| `π`, share of sites with a stray genome | expectation–maximisation over `(1 − π)·L₀ + π·Σ_j w_j·L_j`, pulled towards the cohort mean by 200 sites' weight; kept at a gain of 2.71 that also survives the sample's homozygote excess set free down to −1 |
| `w_j`, weights over the read shares 0.02, 0.05, 0.10, 0.15, 0.20, 0.25 | one set for the cohort, from every library's responsibilities |
| refusals (term off, reason written) | fewer than two samples; fewer than 100 markers (any cohort under 8 samples); alone in its batch; leverage above one half; fewer than 100 covered markers |

**Why the shares stop at a quarter.** The owner's blocks put a stray genome's share at 0.1 (61 in
100 of the weight), 0.3 (34) and 0.4 (5) (`tmp/q1/strayfit_grid.py`); a share near a half is a
heterozygote's. Offered shares up to 0.4, a fit has to trade real heterozygotes against stray
genomes through the genotype prior; the cap leaves those sites to the prior and to the
hidden-duplication filter.

### 8.2 Fitted values

| run | read groups measured | keep `π` (median, max) | keep `c` (max) | cohort mean `π` | weights at 0.02 … 0.25 |
|---|---|---|---|---|---|
| tomato1 full depth | 62 of 63 | 26 (0.0086, 0.044) | 10 (0.023) | 0.0063 | 0.12 0.11 0.11 0.13 0.19 0.33 |
| tomato1 ~3x | 61 of 63 | 4 (0.006, 0.021) | 2 (0.015) | 0.0016 | 0.17 0.16 0.17 0.19 0.19 0.13 |
| tomato2 ~5x | 59 of 59 | 3 (0.016, 0.023) | 18 (0.061) | 0.0116 | 0.17 0.19 0.20 0.18 0.14 0.11 |
| HG002 chr20, each depth | 0 of 1 ("there is no panel to compare against") | — | — | — | — |

The in-pvc site shares are lower than the owner's-block fit of §3 (per-sample median 0.022
there): that fit counted only homozygous-block sites and had a free heterozygous part, while this
one scores every marker with the sample's genome-wide homozygote excess as the prior.

### 8.3 What changes

tomato1 at full depth: 4,787 heterozygous calls inside homozygous blocks become homozygous; 279
of them balanced (30 to 70 in 100 of the reads), and SRS3394709 holds 2,313. Of the first round's
3,285 extra calls over candidate-main, 1,693 remain heterozygous (§1 put about 600 of the 3,285
as real). Inside heterozygous blocks 240 calls change, 187 with the minority allele at 15 to 30
in 100 and 3 balanced, in SRS3394697 (89), SRS3394701 (74), SRS3394606 (54) and two more — the
read groups with the largest fitted site shares.

~3x against full depth (`tmp/score3x.py`, the truth as in §5.1):

| arm | block state | true het found | true het called hom | hom-alt called het | 0/0 called het |
|---|---|---|---|---|---|
| off | heterozygous | 17,467 | 7,039 | 32 | 17 |
| | homozygous | 3,533 | 6,015 | 1,089 | 150 |
| | other | 19,573 | 17,181 | 736 | 713 |
| fitted | heterozygous | 17,475 | 7,031 | 31 | 17 |
| | homozygous | 3,476 | 6,071 | 653 | 106 |
| | other | 19,561 | 17,193 | 522 | 669 |

tomato2 per sample, heterozygous calls lost: SRS1839272 4,398 (`c` 0.039, not in the owner's
blocks), SRS1839242 3,911 (`c` 0.061; its blocks are 22 mixed and 9 heterozygous), SRS1839372
2,581 (`c` 0.012), SRS1839379 2,320, SRS1839218 1,228. These come from the background share, the
contamination fit's own answer for these libraries.

### 8.4 Cost

| | instructions, billions, off → on | peak memory, MB |
|---|---|---|
| calling, tomato1 full depth | 3,178 → 7,149 | 500 → 479 |
| calling, tomato1 ~3x | 1,860 → 2,987 | 409 → 441 |
| calling, tomato2 | 5,358 → 6,783 | 404 → 375 |
| calling, HG002 (term off) | unchanged (347 at 30x) | unchanged |
| `estimate-parameters`, tomato1 full depth | 113,990 → 114,824 | 287 → 427 |

### 8.5 Files, tests, commits

- `src/parameter_estimation/joint/contamination/stray.rs` (the estimator, three tests);
  `src/calling/likelihood/stray_reads.rs` (the shares, the model, the fitted rates, five tests);
  `generic.rs` (the row over the shares, the no-variant entry now owed to contamination too, five
  stray tests and `contamination_alone_owes_the_no_variant_entry`); `parameters_file/` (the
  `[stray_reads]` section, writer, reader, two tests); `run_parameters.rs`,
  `frozen_parameters.rs`, `summarise_condition.rs`, `census_fit.rs`, `fit.rs` (plumbing).
- Re-recorded: the six cross-platform checksums (the parameters file gains `[stray_reads]`, the VCF
  header its md5; macOS only, Linux not re-run) and the contaminated fixture's site quality.
- `cargo test --lib --tests` at the last commit: 5,511 library tests and every integration test
  passed, none failed (the share grid moved to `parameter_estimation` so the module graph keeps no
  new cycle).
- Scripts and runs in the worktree's `tmp/`: `fitp.sh`, `arm2.sh`, `straysumm.py`, `queue4–6.sh`,
  runs `runs/<case>/params_f3.toml`, `runs/<case>/{foff,fon}/` (`f2` for HG002, whose files are
  identical).

### 8.6 Calling cost cut, output unchanged (2026-12-07, later)

Two exact shortcuts: no stray sums for a sample whose fitted site share is zero (the mixture
returns the row without a stray genome unread), and a row whose read groups all have a
contamination fraction of exactly zero and no site share is assembled once against the loop's
estimate and then kept (it reads no frequency). With `PVC_STRAY_READS=on` the VCF records and
header (less the command line and log path) have the same md5 as before on tomato1 full depth
(`85cb29ed…`), ~3x (`415d4b11…`) and tomato2 (`98ce469a…`).

| calling, term on | instructions, billions: before → after | peak memory, MB: before → after | term off |
|---|---|---|---|
| tomato1 full depth | 7,149 → 6,060 | 479 → 474 | 3,178 |
| tomato1 ~3x | 2,987 → 2,244 | 441 → 451 | 1,860 |
| tomato2 | 6,783 → 5,873 | 375 → 378 | 5,358 |

The six re-recorded cross-platform checksums pass on Linux (`./scripts/dev.sh cargo test --lib
cross_platform_digests`: 5 passed).
