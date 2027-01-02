# Are the stray reads in tomato's homozygous blocks a duplicated copy? A direct test (2026-12-07)

> Copied on 2027-01-02 from branch `stray-reads` (commit 9b51eb7c), which was not merged. An analysis, with no change to the caller. See [`todo.md`](../todo.md), topic 5.

*Branch `stray-reads` (`3563ea74`). Analysis only; no caller code changed. Measured on the laptop,
4 threads at most. Data: tomato1 (63 runs of 57 tomato accessions over 80 regions of 100 kb, about
10 reads a position), the calls of error-model's full-depth run with the stray-read term off
(`tmp/runs/t63f/off/calls.vcf.gz`, the same calls `stray_reads_2026-12-07.md` §2 analysed), the
read alignments in `benchmarks/tomato1/crams/`, and the owner's introgression blocks
(`tmp/introgressions/work/blocks.tsv` of the main checkout). The figures describe this one cohort at
about 10 reads a position; they say nothing about other depths or cohort sizes.*

## Vocabulary

- **Homozygous block**: a stretch where the owner's block caller says the plant carries a
  wild-derived haplotype (from *S. pimpinellifolium*, "sp", or a green-fruited wild species) on both
  chromosomes. Every call in this report lies in one; in most of them the rest of the cohort carries
  the cultivated haplotype, which is also the reference's.
- **Extra call**: one of the 3,285 sample genotypes that error-model calls heterozygous inside a
  homozygous block of that sample where candidate-main did not (listed in `tmp/q1/new_full.tsv`).
- **Minority allele, share**: at an extra call, the allele with fewer reads; its *share* is its reads
  over all reads of the sample there.
- **Expected depth**: the reads a sample would have at this position from its own two copies. It is
  the sample's median depth times the median, over "clean" plants carrying the same allele here
  (inside a homozygous block, called homozygous, no minority read), of their depth over their own
  median. Taking only plants with the sample's allele removes the 5 in 100 depth loss of haplotypes
  that differ from the reference.
- **Duplicated copy** (the explanation under test): the plant has a second copy of the sequence
  somewhere in its genome. Where the two copies differ, the second copy's reads land on the
  reference's single copy and show the other allele.
- **Another genome's reads**: reads of a different plant, in the library (contamination, index
  hopping) or in the DNA (tissue of more than one plant). They *replace* a share of the sample's own
  reads instead of adding to them.

## 1. Answer

**A duplicated copy explains about one extra call in six (about 515 of 3,285, plausible range 350
to 770). Most of the rest are reads of another genome that take a share of the sample's reads
without adding depth (about 1,600), and real heterozygotes (about 690).**

| class | calls, each call's own evidence only | calls, with the cohort's priors | what puts a call there |
|---|---|---|---|
| duplicated copy | **376** | **346** | its minority reads fit another place in the reference as well or better while its majority reads do not (337), or its majority reads are at full depth with the minority reads on top (39 / 9) |
| single-library artefact | **35** | **35** | the accession's other library has reads enough to show the allele and shows none (testable only at the 207 calls in the six twice-sequenced accessions) |
| real heterozygote missed by the blocks | **337** | **688** | balanced reads (share 0.3 or more) at the depth of two copies, majority reads at half depth |
| another genome's reads, no extra copy | 57 | **1,626** (801 of them SRS3394709) | majority reads short of full depth by the minority's share |
| unexplained | 2,480 | 590 | no explanation reaches 0.8 probability (269 with priors), or too few clean plants to set the expected depth (321) |

The two count columns differ because a single call at ten reads rarely separates "extra reads on top"
from "reads in place of the sample's": the difference in the majority count is the minority's share,
one or two reads. The first column decides each call on its own reads with equal prior odds; the
second takes the odds from how often each explanation fits the 2,920 calls with an expected depth,
fitted separately for minority shares under 0.15, 0.15 to 0.3, and 0.3 or more (§7). Summing each
call's probability of a duplicated copy, plus the 337 remapping calls, gives the 515 of the
headline; with every expected depth 10 in 100 lower it gives 770.

**Strongest evidence for the duplication explanation.**

1. **The sites recur across plants, and the recurring ones carry extra reads.** At an extra call's
   position, other plants in their own homozygous blocks show the same minority allele 2.4 times in
   100, against 0.1 to 0.7 in 100 at positions where the allele is as common in the cohort (§3). At
   every block site where 5 or more other plants show the allele, the sample's depth is 1.27 to 1.54
   times expected, and where the share is under 0.3 its majority reads are at or above full depth
   (§2.4).
2. **The reads of 337 calls belong somewhere else in the reference.** Remapped one by one, half or
   more of the minority reads fit another locus at least as well, while a quarter or fewer of the same
   call's majority reads do. Those minority reads carry 6.9 mismatches against 3.6, map with
   mapping quality under 20 in 45 in 100 cases against 17, and have a supplementary hit 11 times as
   often (§5.2).
3. **In the other library, sites where one library shows 5 or more minority reads have 1.30 times the
   expected depth** (98 sites; reads that played no part in choosing the site) (§6).

**Strongest evidence against.**

1. **At the extra calls the majority-allele reads fall short of full depth.** A duplicated copy adds
   reads, so the sample's own allele keeps its full depth. Pooled over the 2,920 extra calls with an
   expected depth, the majority allele has 0.76 of its expected reads and all reads together 0.94:
   the minority reads (0.19) took the place of the sample's own. Over the 1,267 calls with minority
   shares under 0.15, the fitted share of duplicated copies is 0 (bootstrap 90% interval 0 to 0)
   (§2.3).
2. **The independent library sees no extra depth at the extra calls.** In the six twice-sequenced
   accessions the other library's depth at the 136 extra calls is 0.97 of expected (§6).
3. **The sites cluster over a read pair, not over a duplicated segment.** Extra calls of one sample
   sit within 300 bp of each other 3.3 times as often as at random, within 5 kb only 1.2 times; depth
   1 to 5 kb away is raised (1.3 times or more) at 3.6 in 100 extra calls against 2.8 in 100 clean
   sites. A copy longer than about 1 kb is ruled out for all but some 25 to 80 calls (§2.2, §4).
4. **The shares do not sit at a copy-number value.** At positions where 3 or more plants show the
   allele, the pooled share is 0.15 to 0.30 at 172 of 261, near 1/3 at 63, near 1/2 at 2 (§3.2).
5. **SRS3394709 (931 calls) is contamination, not a copy.** Its minority reads are closer to the
   reference than its own reads (1.6 mismatches a read against 3.7), recur in no other plant, add no
   depth, and carry the reference allele (§5).

## 2. Test 1: depth

### 2.1 What each explanation predicts

A homozygous plant has two copies of the locus, one per chromosome. An extra copy carrying the
other allele changes the share and the depth together:

| source of the minority reads | minority share | depth over expected | majority reads over expected |
|---|---|---|---|
| one extra copy, on one chromosome only | 1/3 | 1.5 | 1 |
| one extra copy on each chromosome (an inbred line's usual state) | 1/2 | 2 | 1 |
| two extra copies on each chromosome | 2/3 (the "minority" becomes the majority) | 3 | 1 |
| an extra copy whose reads map here only in part (a diverged copy) | lower than above | 1/(1 − share) | 1 |
| real heterozygote | 1/2 | 1 | 1/2 |
| another genome's reads, at share *s* | *s* | 1 | 1 − *s* |

The test that does not depend on copy number or mappability is the last column: **a copy adds reads,
so the majority allele keeps its full depth; another genome's reads, or a heterozygote, take reads
away from it.**

### 2.2 Depth beside the site (independent of the call)

`flankdepth.py`, `flank2.py`. Depth at the sample's other records 200 bp to 5 kb from the site, over
the same records' depth in the clean plants. Reads there do not cover the site, so they did not
decide the call; a duplicated segment longer than the gap raises them.

| sample-sites | records 200 bp-1 kb away: median / raised 1.3× or more | 1-5 kb away |
|---|---|---|
| clean homozygous sites (30,000 drawn) | 1.00 / 7.9 in 100 | 1.00 / 2.8 in 100 |
| the extra calls | 1.00 / 10.3 in 100 | 1.00 / 3.6 in 100 |
| every block site with 2+ minority reads, shown by no other plant | 1.00 / 13.3 | 1.00 / 5.6 |
| the same, shown by 6+ other plants | 1.05 / 13.1 | 1.05 / 5.5 |

Over the extra calls the excess of raised flanks is 2.4 in 100 at 200 bp-1 kb (about 76 calls) and
0.8 in 100 at 1-5 kb (about 25).

### 2.3 Depth at the site: the read-count models

At the site itself the depth is biased: an extra call is one candidate-main did not make, so it is a
marginal call, and marginal heterozygous calls come from sites with few reads (pooled, the extra
calls have 0.94 of their expected reads: 0.93, 1.02 and 0.88 in the three share bands below, with the
majority allele at 0.82, 0.81 and 0.52). The bias depends only on the two read counts, so it
cancels when the explanations are compared through the probability of those counts.
`classify_dup.py` scores each call's majority count *m* and minority count *k* under three models,
with the expected depth λ and a local depth factor that varies as at clean sites (a gamma
distribution whose spread, fitted at 1.5 million clean sites by `dispersion.py`, makes the variance
of depth λ + λ²/10):

- **extra copy**: *m* has mean λ, *k* has mean λ·*s*/(1 − *s*);
- **another genome's reads**: *m* has mean λ(1 − *s*), *k* has mean λ·*s*;
- **heterozygote**: both have mean λ/2.

Both share models range over the same grid of shares (0.02 to 0.5), so neither is favoured by
having more ways to fit a share. `em_mix.py` then fits how often each model holds among the calls:

| extra calls with an expected depth | calls | extra copy | heterozygote | another genome's reads |
|---|---|---|---|---|
| minority share under 0.15 | 1,267 | **0** (0-0) | 0 | 100 |
| 0.15 to 0.3 | 857 | **21** (15-28) | 0 | 79 |
| 0.3 or more | 796 | **5** (2-7) | 89 | 7 |
| SRS3394709 | 905 | 0 | 0 | 100 |
| other plants show the allele here (2 or more) | 51 | **70** (26-100) | 0 | 30 |
| no other plant shows it | 2,461 | 5 (3-7) | 0 | 95 |
| minority reads fit another reference locus (§5.2) | 293 | 31 (22-44) | 0 | 69 |

*Per 100 calls; brackets: 90% bootstrap interval.* Heterozygote and another genome's reads at share
1/2 predict the same counts, so between them the split rests on the share. **Sensitivity**: with the
spread of local depth doubled, or halved with expected depth 10 in 100 higher, the duplicated-copy
class of §1 moves by 7 calls or fewer and the heterozygotes by 13 or fewer; up to 180 calls move
between "another genome's reads" and "unexplained". With every expected depth 10 in 100 lower, the
duplicated-copy share rises to 5, 44 and 9 in 100 in the three share bands.

### 2.4 All block sites with minority reads, not only the extra calls

`em_sites.py`: the same models on every block sample-site with 2 or more minority reads and a share
of 1 in 10 or more (7,086 sites), grouped by how many other plants show the same minority allele.

| other plants showing it | share 0.1-0.2: depth / majority over expected | 0.2-0.3 | 0.3+ |
|---|---|---|---|
| none | 1.15 / 1.00 | 1.06 / 0.81 | 1.09 / 0.63 |
| 1 | 1.26 / 1.08 | 1.12 / 0.84 | 1.11 / 0.66 |
| 2-4 | 1.28 / 1.10 | 1.36 / 1.03 | 1.21 / 0.73 |
| 5+ | 1.54 / 1.30 | 1.43 / 1.09 | 1.27 / 0.78 |

**Where to look**: down each column the depth rises with the number of plants sharing the site. These
sites were picked for having 2 or more minority reads, which at a share of 0.1-0.2 needs 10 reads or
more, so this table is biased towards high depth and its model fits are not quoted; the rise with
recurrence within one column is not affected by that bias.

## 3. Test 2: recurrence across plants

### 3.1 The same positions in several plants

`recur.py`. For each extra call at a SNP, the other plants (the replicate run left out) inside their
own homozygous block, called homozygous for the sample's majority allele, with 6 reads or more: how
many show the minority allele (2 reads or more, 1 in 10 or more). Baseline: the same rate at every
such sample-site, by how common the minority allele is in the cohort's calls (*q*).

| *q* | baseline: showing per 100 | extra calls | other plants examined | showing per 100 | calls with another plant's extra call at the same position |
|---|---|---|---|---|---|
| under 0.02 | 0.08 | 409 | 4,253 | 0.47 | 72 |
| 0.02-0.1 | 0.12 | 255 | 1,142 | 4.12 | 82 |
| 0.1-0.3 | 0.28 | 164 | 574 | 2.96 | 33 |
| 0.3-0.6 | 0.19 | 134 | 1,295 | 0.15 | 12 |
| 0.6-0.9 | 0.48 | 1,159 | 7,621 | 3.29 | 160 |
| over 0.9 | 0.74 | 835 | 662 | 5.89 | 93 |
| all | | 2,956 | 15,547 | **2.42** | **452** |

Positions recur 5 to 30 times as often as chance at the same *q*. 452 of the 2,956 SNP calls (15 in
100) have another plant's extra call at the same position.

### 3.2 Do plants sharing a site share one minority share?

`share_homog.py`, `recur_shares.py`. At the 261 positions where 3 or more plants show the allele:

| pooled share | positions |
|---|---|
| under 0.15 | 8 |
| 0.15-0.25 | 115 |
| 0.25-0.30 | 57 |
| 0.30-0.37 | 44 |
| 0.37-0.45 | 35 |
| 0.45-0.55 | 2 |

The plants at a position agree with one common share at 259 of 261 (only read sampling between them),
but the test is weak: plants with fewer than 2 minority reads were not counted, which hides plants
with lower shares. The common shares sit at about 1/5 to 1/4, not at 1/3 (one extra copy on one
chromosome) or 1/2 (on both). Among copy explanations only a copy whose reads map here in part fits
that; another genome's reads at a fifth of a library fit it too.

## 4. Test 3: clusters along the genome

`clusters.py`. Extra calls of the same sample within a distance of each other, against the same
number of calls placed at random among the sample's records with 6 reads or more inside the same
block (200 draws):

| within | calls with a neighbouring call | at random (range) |
|---|---|---|
| 300 bp | 1,136 | 349 (296-444) |
| 1 kb | 1,630 | 842 (777-915) |
| 5 kb | 2,341 | 1,928 (1,863-1,991) |

Joining calls closer than 1 kb gives 627 stretches of 2 or more calls; their span has median 292 bp
(quartiles 46 and 612), the longest 3,127 bp. 183 are seen in no other plant, 136 are shared with 6
or more (another plant has an extra call or 2 minority-showing records inside the span). **The
clustering is at the scale of a read pair (a fragment is about 500 bp): the minority reads carry a
haplotype with several differences, which is what any foreign haplotype gives.** A duplicated
segment of several kb would put calls along its length; they are not there.

Calls also gather by region: 39 in 100 fall in 15 of the 132 occupied 100-kb windows, up to 180
calls in 16 plants at SL4.0ch08:30.9 Mb. Plants sharing an introgression share its positions, so
this region-level sharing is expected under every explanation.

## 5. Test 4: what the minority haplotype is

### 5.1 How the aligner placed the reads

`readtags.py` reads every SNP call's alignments (minimap2's own tags) and compares the minority-
allele reads with the majority-allele reads at the same call (means over 2,946 calls):

| | majority reads | minority reads | minority, without SRS3394709 |
|---|---|---|---|
| mapping quality under 20 | 15 in 100 | 21 | 26 (majority 18) |
| best other placement within 1 in 10 of the chosen one's score | 19 in 100 | 23 | 29 (24) |
| supplementary alignment (part of the read placed elsewhere) | 0.8 in 100 | 2.2 | 2.8 (0.8) |
| mate on another chromosome or over 2 kb away | 5 in 100 | 11 | 14 (6) |
| mismatches a read | 4.1 | 3.8 | 4.8 (4.3) |

In SRS3394709 the minority reads have 1.6 mismatches a read against 3.7 for the plant's own reads:
they are reference-like reads in a wild-derived block, cultivated tomato DNA.

### 5.2 Remapping the reads on their own

`readtags.py` wrote each call's minority reads (12,111) and `majreads.py` up to four majority reads
(11,184); both were mapped as single reads to the whole SL4.0 reference with minimap2 (`-x sr`,
up to 20 secondary placements), and `remap_summ.py` compared the best score at the call with the best
anywhere else (another chromosome or over 2 kb away):

| | majority reads | minority reads |
|---|---|---|
| no other placement, or one much worse | 68 in 100 | 35 |
| another placement within about 2 mismatches | 10 | 15 |
| another placement equally good | 6 | 16 |
| another placement better, or none at the call | 17 | 33 |

Per call: at **337** half or more of the minority reads fit another locus as well or better while a
quarter or fewer of the majority reads do (**a copy the reference has elsewhere**); at 446 both
groups do (a repeated region); at 2,094 the minority reads fit here best. Of the 337, the other
locus is on another chromosome for 120 and within 1 Mb on the same chromosome for 116. The same
locus recurs across plants: reads of calls at SL4.0ch08:30.93-30.97 Mb fit
SL4.0ch08:30.63-30.66 Mb in 8 plants. Depth does not rise there (0.97 of expected): the two copies
exchange reads in both directions.

### 5.3 Is the minority haplotype an allele other accessions carry?

`allelic.py`, from `tmp/q1/phase.py`'s differences carried by the minority reads and not the majority
reads ("own differences", within 300 bp):

| at 2,956 SNP calls | calls |
|---|---|
| no own difference (the minority reads lack the plant's differences from the reference, and add none) | 1,678 |
| own differences that no plant is called for | 599 |
| plants homozygous for the minority allele also carry its own differences (an allele of the cohort) | 275 |
| own differences are variant records, but not carried with the minority allele | 228 |
| no plant homozygous for the minority allele to compare | 176 |

The minority allele is the reference allele at 2,308 of the 3,285 calls (70 in 100), at 1,465 of the
1,626 in the "another genome" class (90 in 100), and at 209 of the 688 real heterozygotes (30 in
100). **Most minority haplotypes are the cultivated, reference-like haplotype the rest of the cohort
carries; about one in five carries differences no accession has as an allele**, which a paralog or a
diverged copy would give.

## 6. Test 5: the six accessions with two libraries

SRS3394549, SRS3394641, SRS3394687, SRS3394688, SRS3394689 and SRS3394712 were sequenced twice
(the second run named `<SRS>_<SRR>`). The other library's reads were drawn independently of the
call, so they are free of the low-depth bias of §2.3. `replicate_b.py`, other library, pooled
counts:

| one library shows | sites | other library: depth / majority over expected | its minority share | shows the allele | fitted: extra copy / heterozygote / this library only |
|---|---|---|---|---|---|
| no minority read (1 in 20 drawn) | 12,551 | 1.00 / 0.99 | 0.004 | 2 in 100 | 0 / 0 / 99 |
| 1 minority read | 3,274 | 1.05 / 0.98 | 0.069 | 12 | 7 / 4 / 88 |
| 2 | 287 | 1.07 / 0.83 | 0.228 | 42 | 38 / 17 / 42 |
| 3-4 | 167 | 1.03 / 0.64 | 0.380 | 55 | 39 / 37 / 24 |
| 5 or more | 98 | **1.30** / 0.77 | 0.407 | 66 | 60 / 35 / 0 |
| **the extra calls** | 136 | **0.97 / 0.67** | 0.313 | 46 | **20 / 37 / 43** |

`two_libs.py` splits the extra calls in these accessions by whether the other library shows the
allele. "One library only" requires the other library to have reads enough that a copy in the
genome at the call's own share would show at least once with probability 0.8.

| | both libraries | one library only |
|---|---|---|
| calls | 162 (116 of them SRS3394689's two runs) | 45 |
| median share | 0.33 | 0.25 |
| depth over expected, this library / the other | 0.91 / 0.90 | 1.07 / 1.07 |
| the other library's majority reads over expected | **0.42** | 1.07 |
| another extra call of the sample within 1 kb | 48 in 100 | 40 |
| other plants showing it at the position (mean, any) | 0.14, 12 in 100 | 0.34, 20 in 100 |
| minority reads fit another reference locus (§5.2) | 21 | 5 |

**Seen in both libraries, the calls look like heterozygotes**: the other library has half its
majority reads and full depth. SRS3394689, an accession whose blocks cover nearly its whole genome,
carries most of them. **Seen in one library, they add no depth in either**; they are library
artefacts. Neither group shows a duplicated copy's signature (full majority depth with extra reads
on top).

## 7. How the classes were assigned

`final_classes.py`, first rule that applies:

1. **Duplicated copy, a copy the reference has elsewhere**: §5.2's per-call remapping test.
2. **Single-library artefact**: the other library has reads enough (as in §6) and shows none.
3. **Duplicated copy, reads on top**: probability of the extra-copy model 0.8 or more.
4. **Real heterozygote**: probability of no extra copy (heterozygote or another genome's reads, which
   depth cannot separate near a share of 1/2) 0.8 or more, and a share of 0.3 or more.
5. **Another genome's reads, no extra copy**: the same with a share under 0.3.
6. **Unexplained**: nothing reaches 0.8, or fewer than 3 clean plants carry the sample's allele here.

The two count columns of §1 differ only in the prior odds of rules 3-5: equal odds, or the share of
each model fitted over all calls in the call's share band (§2.3). With the fitted odds, the 269
calls left unexplained by rule 6 have 1.61 times the expected depth and majority reads at 1.26:
they look more like extra copies than the fitted odds in their band allow.

The real heterozygotes have other heterozygous calls of the same sample nearby (median 14 within
10 kb, against 8 to 10 for the other classes) and 208 of the 688 are SRS3394633's: they are
heterozygous segments that the blocks call homozygous.

## 8. Limits

- **Selection by depth.** Every test at the site is biased by how the site was picked: extra calls
  towards low depth, sites with 2+ minority reads towards high depth. The likelihood comparison of
  §2.3 is valid under that selection only if the model of local depth is right; its tails are the
  weak point. The selection-free measures (flanking depth, the other library) carry the conclusion.
- **Copies the reference has elsewhere exchange reads**, so depth does not test them (§5.2).
- **A short copy** (under about 300 bp) cannot be seen in flanking depth, and its reads mostly overlap
  its ends; the site-level depth is all that tests it.
- **Library artefact and DNA mixture are separable only in the six twice-sequenced accessions.**
- One cohort at about 10 reads a position; at 3 reads none of the per-call tests has power.

## 9. Files

Scripts, committed in `scripts/duplicated_copy_test/` (run from a working directory holding their
outputs; each script's docstring gives its usage):

| step | script | output |
|---|---|---|
| sample → alignment file | `rg.py` | `sample_cram.tsv` |
| VCF → arrays | `load.py`, `common.py`, `make_pf_allele.py` | `calls.npz`, `pf_allele.npy` |
| depth spread at clean sites | `dispersion.py` | |
| §2 depth | `depth.py`, `flankdepth.py`, `flank2.py`, `majbyk.py`, `em_sites.py` | `flank_rows.tsv` |
| §3 recurrence | `recur.py`, `recur_shares.py`, `share_homog.py` | `recur_rows.tsv` |
| §4 clusters | `clusters.py` | `stretches_<gap>.tsv` |
| §5 reads | `readtags.py`, `readtags_summ.py`, `majreads.py`, `remap_summ.py`, `allelic.py` | `readtags.tsv`, `remap_per_call_vs_majority.tsv`, `allelic_rows.tsv` |
| §6 two libraries | `replicate_b.py`, `two_libs.py` | |
| §1, §7 classes | `classify_dup.py`, `em_mix.py`, `final_classes.py` | `classes.tsv`, `final_classes.tsv` (with `FLAT_PRIOR=1`: equal odds) |

The outputs are in the worktree's `tmp/dup/` (not committed). Inputs from the earlier report:
`tmp/q1/new_full.tsv` (the extra calls) and `tmp/q1/phase_full.tsv` (`phase.py`).
