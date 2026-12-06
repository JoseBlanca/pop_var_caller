# Wild introgressions in the tomato25 cohort: what they look like, for simulation and testing

Date: 2026-12-06. Read-only analysis of the owner's tomato25 project
(`/Users/jose/analyses/tomato25`). Every number below comes from the files in
`tmp/introgressions/` (scripts in `tmp/introgressions/scripts/`, numbers in
`real_patterns.json`, regions in `test_regions.tsv`).

## 1. What this is for

Modern tomato cultivars carry long stretches of chromosome bred in from wild species
during the 20th century, mostly disease resistances. Inside such a stretch a sample
differs from the reference genome (Heinz 1706, itself a modern cultivar) about twenty
times more often than elsewhere, and the differences sit close together. A simulation
of cultivated samples needs those stretches to be realistic, and the caller's fixes for
misplaced reads and dense variants need real regions to be checked on. This report gives
both: the pattern as numbers, and 46 concrete regions in 10 samples whose reads exist today.

## 2. The owner's analysis and how it calls introgressions

tomato25 is a population study of about 2,000 public tomato genomes (2,176 samples in the
call set, 2,046 in the panel used for haplotypes). Its variant calls are a pvc run of
2026-11-03 (`snvs/variants.20261103.nei`, an Arrow file), made with the caller as it was
then: it still wrote `*` alleles and merged nearby SNVs into multi-base records.

Introgressions are called in `src/introgressions.py`, by **wild-marker alleles**:

- The SNPs are the biallelic ones of the haplotype panel with minor allele frequency at
  least 1 % and at most 50 % missing genotypes (`cache/haplotypes/<chrom>.genotypes.npz`).
- A **marker** is an allele that none of 179 vintage tomatoes carries (pre-breeding
  cultivars, at least 40 of their alleles called), and that is carried by at least 5 % of
  the green-fruited wild species ("green" marker) or of *S. pimpinellifolium* ("sp"
  marker), but not both.
- The vintage tomatoes are split at random in two halves; each half is scored with the
  markers of the other half, so the vintage tomatoes serve as a control that should carry
  nothing.
- The owner counts each sample's carried markers in 1 Mb bins. A bin with at least 20
  green or 50 sp markers is introgressed, and consecutive bins (a gap of one bridged) make
  a segment.

The owner's genome painting (`explore/genome_painting/`) is a different analysis: it
colours each region by which cultivated group (flat or elongated vintage, Central American
cultivated) its haplotype belongs to, not by wild origin. It is not used here.

**What I did on top.** I reproduced the marker rule exactly (my segment counts at 1 Mb
equal the owner's for all 1,753 scored samples) and then called blocks at 100 kb:

- a 100 kb bin is wild in a sample when the sample carries at least 3 green + sp markers
  there;
- runs of wild bins, a one-bin gap bridged, with at least 10 markers in total, are
  **blocks**;
- a block's **hom share** is the fraction of its marker calls that are homozygous. It is
  **hom** at 0.7 or more, **het** at 0.3 or less, **mixed** in between.

The density numbers then come from the full call set: every record with `passed`, for
every sample, split by whether the sample's bin is background or inside a het or hom
block. Because this pvc merged nearby SNVs into one record, records are converted to
**events**: each mismatching base of the called allele against REF is one SNV, and a
length change is one indel (`scripts/s3_variant_density.py`; checked against an
independent per-record count on two sample-bins).

Groups below follow the owner's `classifications.xlsx`: **modern** = `sll_modern` (538
samples); **cultivated** = modern plus the vintage, Ailsa-Craig/Moneymaker and Yucatan
groups (879).

## 3. The numbers

### 3.1 Block length

Modern samples, 13,572 blocks. Lengths are whole numbers of 100 kb bins.

| | median | 75th pct | 90th pct | 99th pct | blocks |
|---|---|---|---|---|---|
| all | 500 kb | 1.0 Mb | 2.4 Mb | 18.1 Mb | 13,572 |
| hom blocks | 500 kb | 1.0 Mb | 2.4 Mb | 18.2 Mb | 8,194 |
| het blocks | 400 kb | 1.0 Mb | 2.3 Mb | 18.2 Mb | 4,277 |
| ≥ 90 % euchromatic | 500 kb | 800 kb | 1.2 Mb | 2.9 Mb | 4,726 |
| ≤ 10 % euchromatic | 500 kb | 1.2 Mb | 2.5 Mb | 18.2 Mb | 8,039 |

Blocks in euchromatin are shorter: one in a hundred exceeds 2.9 Mb there, against 18.2 Mb
in heterochromatin, where recombination is rare and a bred-in segment stays whole.

A modern sample carries a median of 23 blocks covering 33 Mb (10th–90th percentile: 4–50
blocks, 4–62 Mb); 26 of the 538 (4.8 %) carry none. Most of it is on two chromosomes: per
modern sample, 18.8 Mb on chromosome 11 and 5.1 Mb on chromosome 6, against 0.2–2.3 Mb on
each of the others. That fits the resistance loci the owner's code names (I-2 on 11,
Mi-1 and Ty-1 on 6).

Origin: 81 % of modern blocks are sp-marked and 19 % green-marked.

### 3.2 Heterozygous against homozygous

| | hom | het | mixed |
|---|---|---|---|
| share of modern blocks | 60 % | 32 % | 8 % |
| share of modern block length | 60 % | 30 % | 10 % |
| share of blocks, samples with < 15 % missing genotypes | 61 % | 37 % | 3 % |

The hom share is bimodal: of 13,572 blocks, 3,557 have a hom share below 0.1 and 7,595
above 0.9. 52 % of modern samples carry at least one het block. At low depth a het site is
sometimes called homozygous, so the hom fraction is an upper bound; in the
better-covered samples the het share rises from 32 % to 37 % and the mixed share falls
from 8 % to 3 %.

### 3.3 How many samples share a block

For each modern block, the number of the 879 cultivated samples that have a block over
the same bins (median over the block's bins):

| carriers | 1 | 2–5 | 6–20 | 21–100 | 101–300 | > 300 |
|---|---|---|---|---|---|---|
| blocks | 31 | 508 | 729 | 5,432 | 5,963 | 909 |

The median block is shared by 119 of the 879 cultivated samples. **This is biased toward
common blocks by construction**: markers come from SNPs with minor allele frequency of at
least 1 % in a panel of 2,046 samples, so a block carried by one or a few samples has few
or no markers and goes undetected. The real cohort surely has more private blocks than
the 31 counted here.

### 3.4 Variants against the reference, inside and outside blocks

Events per kb of the sample's own sequence, cultivated samples with less than 15 %
missing genotypes (429 samples), median over samples:

| region | SNV hom | SNV het | indel hom | indel het | all events |
|---|---|---|---|---|---|
| background, euchromatin | 0.33 | 0.010 | 0.16 | 0.002 | 0.50 |
| het block, euchromatin | 0.53 | 5.61 | 0.17 | 0.86 | 7.2 |
| hom block, euchromatin | 5.89 | 0.031 | 0.93 | 0.008 | 6.9 |
| background, heterochromatin | 0.19 | 0.010 | 0.11 | 0.001 | 0.31 |
| het block, heterochromatin | 0.14 | 5.22 | 0.08 | 0.42 | 5.9 |
| hom block, heterochromatin | 4.58 | 0.017 | 0.39 | 0.003 | 5.0 |

So inside a euchromatic block a sample differs from the reference at about 6 SNVs and
0.9 indels per kb, on one haplotype (het block) or both (hom block); outside, at about 0.3
SNVs and 0.2 indels per kb, nearly all homozygous. SNVs are about 18 times denser inside.
`real_patterns.json` also gives the pooled rates (all events over all bp), which are higher
in background (0.10 SNV het per kb in euchromatin) because some background bins hold
divergent haplotypes the marker rule missed (§5.4).

### 3.5 Euchromatin against heterochromatin

27 % of the genome (chromosomes 1–12, `results/euchromatic_regions.bed`) is
euchromatic, and 26 % of the modern samples' introgressed bins are. Introgressions are
not enriched in either. What differs is length (§3.1) and density: blocks in euchromatin
carry about 20–40 % more events per kb than those in heterochromatin (§3.4: 7.2 against
5.9 in het blocks, 6.9 against 5.0 in hom blocks).

### 3.6 How close neighbouring variants sit

An event counts as close when another non-reference record of the same sample starts
within 150 bases of its record, or when its own record holds two or more events within
150 bases. Cultivated samples with less than 15 % missing genotypes:

| region | events with another within 150 bp (pooled) | median over samples | records whose previous record is ≤ 150 bp away |
|---|---|---|---|
| background, euchromatin | 69 % | 67 % | 46 % |
| het block, euchromatin | 92 % | 91 % | 73 % |
| hom block, euchromatin | 91 % | 90 % | 71 % |

Inside blocks, this is what random placement at that density gives: at about 7.9 events
per kb, the chance of no other event within 150 bases on either side is
exp(−2 × 150 × 0.0079) ≈ 0.09, so 91 % would have a neighbour. In background it is not:
0.5 events per kb would give 14 % with a neighbour, and 67 % have one. Background
differences come in clusters (multi-SNV records, short divergent patches), which a
simulation that places background variants uniformly will miss.

## 4. Test regions

`tmp/introgressions/test_regions.tsv` lists 46 windows in 10 samples, 8.2 Mb in total, all
in euchromatin:

| state | windows | Mb |
|---|---|---|
| het | 9 | 1.6 |
| hom | 15 | 2.6 |
| none (background) | 22 | 4.0 |

A window is introgressed when all its 100 kb bins lie in one het or hom block of the
sample. It is background when none of its bins carries a wild marker and the sample has
at most 1 variant event per kb there. That second condition was needed: some marker-free
windows still showed up to 4.7 SNVs per kb, divergent haplotypes the markers do not see.
Each introgressed window has a background window of the same sample, on the same
chromosome where one exists. The table records the block's full extent, origin and hom
share, the sample's missing-genotype rate, and its event densities over the bins the
window overlaps.

The windows are benchmark windows, because those are the stretches with reads:

| sample | group | windows (het / hom / none) | reads |
|---|---|---|---|
| SRS1839216 | modern | 0 / 2 / 2 | laptop, tomato2 |
| SRS1839250 | modern | 2 / 0 / 2 | laptop, tomato2 |
| SRS1839258 | modern | 0 / 1 / 1 | laptop, tomato2 |
| SRS1839224 | vintage flat | 0 / 1 / 1 | laptop, tomato2 |
| SRS1839229 | vintage flat | 0 / 1 / 1 | laptop, tomato2 |
| SRS1839220 | MIM | 2 / 2 / 4 | laptop, tomato2 |
| SRS1839372 | MIM | 1 / 2 / 3 | laptop, tomato2 |
| SRS3394641 | wild cerasiforme (Ecuador) | 1 / 2 / 3 | laptop, tomato1 |
| SRS3394695 | wild cerasiforme (Ecuador) | 1 / 2 / 1 | laptop, tomato1 |
| SRS3394598 | wild cerasiforme (Peru) | 2 / 2 / 4 | rick, chromosome 1 |

(MIM: the owner's class for samples intermediate between *S. pimpinellifolium* and
cultivated tomato.)

The three modern samples and SRS1839224 share a window (SL4.0ch11:7.74–7.94 Mb) in the
common chromosome 11 block (7.2–10.4 Mb in SRS1839216), whose bins between 7.7 and 9.4 Mb
are in a block in 321 to 441 of the 879 cultivated samples. The window is homozygous in
SRS1839216, SRS1839258 and SRS1839224, heterozygous in SRS1839250. SRS1839224 is classed as a vintage
tomato and still carries it.

The median densities over the bins the windows overlap are 2.1 SNV het per kb in het
windows, 0.03 SNV het per kb in hom windows (where the differences are homozygous), and
0.005 SNV het per kb in background windows.

A wider list of 233 candidate windows in 58 samples, before curation, is in
`test_regions_all.tsv`. It includes seven tomato1 accessions with a hom block inside the oracle's first region
(SL4.0ch01:3,406,886–3,506,886). Three of them are among the 16 accessions of the oracle's
tomato16 case: SRS3394713 (run SRR7279483), SRS3394709 (SRR7279490) and SRS3394707
(SRR7279492, green-marked). Three other tomato16 accessions are clean background there:
runs SRR7279482, SRR7279485 and SRR7279489.

## 5. Read availability

Sample names were matched through the read-group `SM` tag of each alignment file. A run
named `SRSxxxx_SRRyyyy` is a second run of sample `SRSxxxx`.

- **Laptop, `benchmarks/tomato1/crams`** (the oracle's tomato inputs: tomato16, tomato63,
  tomato1, tomato3x and tomato315 all read it): 63 runs of PRJNA454805, 57 distinct
  samples, sliced to 80 windows of 100 kb. 43 carry introgressions by the owner's 1 Mb rule
  and 8 do not; the other 12 are *S. pimpinellifolium* or second runs. Most are wild
  cerasiforme from Ecuador and Peru, whose "introgressions" are their own wild ancestry
  rather than bred-in segments.
- **Laptop, `benchmarks/tomato2/bams`**: 59 samples of PRJNA353161, 160 windows of 200 kb.
  Not used by the oracle. Mostly cultivated tomatoes: 36 vintage, 7 modern, 3
  Ailsa-Craig/Moneymaker, 9 MIM, 4 others. This is where the bred-in blocks of modern
  cultivars have reads.
- **rick, `~/tomato25/bench_crams/PRJNA454805`**: 157 runs (SRR7279481–SRR7279727),
  chromosome 1 only. The sample is known for the 62 runs also in tomato1; for the other
  95 it would take one `samtools view -H` per file on rick, which I did not run (only `ls`
  and reading the first bytes of each CRAM were allowed; the header is compressed). The full
  archive CRAMs' mount, `/media/tomato25_bams`, was empty when checked.

**All 46 test regions can be rerun with today's pvc**: the 38 tomato1 and tomato2 windows
on the laptop from the existing slices, and the 8 rick windows from the chromosome 1
CRAMs on rick (launching anything there needs the owner's go-ahead).

## 6. Copy-number and presence/absence variation

**The owner's analysis contains none.** There is no depth, coverage or copy-number
analysis in `src/` or `scripts/`, and the call set stores genotypes only, with no depth.

As a proxy I looked for excess heterozygous calls in background bins of the
better-covered cultivated samples, which are inbred lines, so a cluster of hets outside
any block suggests reads from two copies piled onto one. Of 3.2 million background bins,
half have no het events and 90 % have at most 10, but 1 % have more than 736, as dense as
a het block. Of the 3,207 bins above the 99.9th percentile (1,442 het events per 100 kb),
2,578 are flagged in at least 10 % of these samples and only 10 in a single sample. So
this signal is mostly shared: undetected divergent haplotypes or paralogy common to the
cohort, not sample-only duplications. These data give no usable list of sample-specific
duplications; a depth-based scan of the alignments would be needed.

## 7. Caveats

1. **Old pvc.** The calls come from a pvc of 2026-11-03 that wrote `*` alleles and merged
   nearby SNVs into multi-base records. The event conversion (§2) undoes the merging, but
   genotype errors of that version remain, and today's pvc may call these regions
   differently.
2. **Low depth.** Many samples are shallow (tomato2's have a median of 22 % missing genotypes, 14–34 %
   between the 10th and 90th percentiles). Het
   sites called homozygous push blocks toward "hom", and missed calls lower all densities.
   The tables quote the better-covered samples.
3. **What the markers can see.** Only SNPs with minor allele frequency of at least 1 % and
   at most 50 % missing are used, and a marker must be present in the wild panel. Private
   or rare introgressions, and donors absent from the panel, are missed. The cohort
   frequencies (§3.3) are biased toward common blocks for this reason, and some
   "background" bins are divergent (§3.4, §6).
4. **False blocks.** The vintage control (179 tomatoes that should carry nothing) gets a
   mean of 2.0 blocks and 2.7 Mb per sample (median 0), against 25 blocks and 31 Mb in a
   modern sample. Roughly one modern block in thirteen may be noise or old shared variation.
5. **Resolution.** Block ends are known to 100 kb only, and a one-bin gap is bridged, so two
   blocks closer than 100 kb count as one.
6. **The reference is a cultivar.** Heinz 1706 carries introgressions of its own; where it
   does, the "background" of other samples is itself different from the reference.
7. **Wild accessions.** In wild cerasiforme (most of tomato1), blocks reflect their own
   wild ancestry rather than breeding. They are realistic divergent haplotypes, but their
   lengths and frequencies are not those of bred-in segments.

## 8. Files

- `tmp/introgressions/real_patterns.json` — all numbers above, each section with a `_how`
  note of how it was computed.
- `tmp/introgressions/test_regions.tsv` — the 46 curated windows; `test_regions_all.tsv` —
  the 233 candidates.
- `tmp/introgressions/bench_sample_map.tsv` — run to sample name for tomato1 and tomato2.
- `tmp/introgressions/work/blocks.tsv` — every block of every sample (136,339), with
  state, origin and cohort frequency; `work/samples.tsv` — groups and missing rates.
- `tmp/introgressions/scripts/` — `s1_marker_counts.py` (markers per 100 kb),
  `s2_call_blocks.py` (blocks), `s3_variant_density.py` (events, neighbours),
  `s4_summarise.py` (the JSON), `s5_test_regions.py` (the windows),
  `check_events.py` (independent check of the event counts). Run with `uv run`.
