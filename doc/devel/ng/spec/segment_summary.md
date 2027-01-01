# ng: the segment summary, what a cohort needs of a sample to find its duplicated and inbred segments

*Spec, 2026-12-26, of code that exists: [`src/segment_summary/`](../../../../src/segment_summary/mod.rs).
Plan: [`impl_plan/duplicated_and_inbred_segments.md`](../impl_plan/duplicated_and_inbred_segments.md),
step 2. `pvc estimate-parameters` reads the summaries
([`segments_file.md`](segments_file.md)).*

*Words used. A **psp** is one sample's stored evidence, written by `generate-psps`. Its **trailer**
is the last section, written when the file is closed, and already held the **census**, what the
sample shows at a fixed set of positions that `estimate-parameters` reads. A **covered** position is
one where at least one kept read has a base and the reference is not `N`.*

## 1. What it is

**A small description of one sample, along the whole genome, that is enough to look for the segments
the sample carries duplicated and those where it is inbred.** `generate-psps` gathers it while it
walks the sample, with no second pass, and writes it in the psp's trailer behind the census. A
cohort step can then read thousands of samples without opening any sample's records.

It holds three things:

1. **The histogram of window depth by GC content**, from which the depth that one copy gives is
   fitted ([`SingleCopyCoverageModel`](../../../../src/paralog/coverage_model.rs)). It is the
   histogram a calling run measures, over 500-base windows (§4.6).
2. **The depth along the genome**, summed over windows of 100 bases, and every stretch that no read
   covers.
3. **The reads of each allele at some positions**: those where a heterozygote explains the sample's
   reads better than misreads do.

For any position the reader answers one of three things
([`SummaryBlock::evidence_at`](../../../../src/segment_summary/mod.rs)): *no reads*; *these counts*;
or *the reference, with about this many reads*, the mean depth of its window.

**It does not** say what is duplicated or inbred; hold base qualities, strands or read names; or
describe indels and repeats beyond their depth and the count of reads that start one. No option
switches it off, because a psp without it could not be used with the others of its cohort.

## 2. Writing it and reading it

**Written** by [`SegmentSummaryGatherer`](../../../../src/segment_summary/gatherer.rs), which is
offered every locus the walk stores, in order. It is not offered the bases beside repeats that are
walked for the census alone: the repeat's own record gives the depth there, and it would count
twice. The same loci read back from a psp's records give the same bytes, so a summary can be checked
against its own file, or made again from it.

**Read** by [`SegmentSummaryReader`](../../../../src/segment_summary/reader.rs). Opening one reads
the psp's header, block index and footer, and the summary's histogram and list of blocks. Then
`read_block` reads one megabase with one seek. A cohort step going along the genome holds one block
of each sample at a time.

**A psp written before this one** is as good as ever for every command. Asked for its summary, it
gives the error `NoSummary`, which names `generate-psps`. The psp format's version did not change: the
container does not interpret the trailer ([`psp_file_format.md`](psp_file_format.md) §3.4). A pvc
older than this one reads the new files too, since it reads the census from the front of the trailer
and ignores what follows.

**A stale summary cannot be written.** The trailer is made in one place, when the walk ends, by a
type that holds the census and the summary of that walk or neither
([`PspTrailer`](../../../../src/run/psp_writer_line.rs)). Nothing in `pvc` replaces a trailer or
appends to a psp.

## 3. The bytes

```text
trailer  = census | summary
summary  = block, block, … | head | tail
block    = six columns
column   = length | compressed length | zstd frame, level 3, with its checksum
```

Lengths and counts are unsigned LEB128 numbers unless a width is given; fixed-width ones are
little-endian. Windows and blocks start at multiples of their length in reference coordinates, the
same in every sample.

**The tail**, 34 bytes, is what a reader looks at first: the length of the head (8 bytes), of the
whole summary (8), the head's XXH3 checksum (8), the version (2, now 1), and the letters `NGSEGSUM`
(8). It is at the end because the census does not say where it ends.

**The head**: the window length and the block length in bases; the histogram; and, for each block
with a covered position, its contig and number as differences from the block before, and its length.
The histogram is one byte saying whether there is one (0 to 2 are the three reasons for none, 3 is a
histogram), then its fields and its counts, compressed as a column.

**The six columns of a block**, one megabase:

| column | holds |
|---|---|
| depth, low byte | for each window up to the last one with reads: the change in summed depth from the window before, as a number without sign (0, −1, 1, −2, …), its lowest byte |
| depth, the rest | the rest of the same number |
| stretches | how many positions are uncovered, then how many are covered, in turn |
| positions | how far each stored position is from the one before |
| alleles | for each stored position, one bit for each allele with reads: reference, `A`, `C`, `G`, `T`, other |
| reads | the reads of each of those alleles |

"Other" is an insertion or a deletion that starts after this base. Splitting the depth in two columns
saves about 9% of it, because the low byte is nearly random and the rest is nearly always 0 or 1.

**What is checked**: the head's checksum at the opening, each column's when its block is read, and
that the numbers describe a possible block. A summary with a changed byte is refused or reads the
same (`a_changed_byte_never_changes_what_is_read`, in
[`tests.rs`](../../../../src/segment_summary/tests.rs)). A summary of another version is refused as
that, and the census in front of it can still be read.

## 4. Why these choices, with what was measured

**The data.** Tomato, chromosome 1, 4 to 9 Mb, four accessions, each at all its reads and cut to
about 3 reads a position. Human, HG002 and HG06807 at 30 reads a position, chromosome 20, 10 to
14 Mb. Measured by [`examples/segment_summary_probe.rs`](../../../../examples/segment_summary_probe.rs)
from psps, before the code was written. §4.5 to §4.7 were measured with the code itself.

### 4.1 Which positions are stored

A position is stored when, for one allele other than the reference, this holds:

> allele reads × ln(3/2) − Σ ln(error of each of those reads)  >  reference reads × ln 2

The left side grows with every read of the allele, by more when its base quality is high. The right
side grows with every reference read. The two sides are equal when a heterozygote, where each read
shows either allele half the time, and a reference homozygote with that many misreads explain the
reads equally well. A misread shows one given wrong base a third of the time, hence the 3. The error
of a read is the one the psp stores, already recalibrated on the sample. **Nothing in the rule was
chosen**: depth and base qualities decide. It is computed in whole steps of the stored error, so
every machine stores the same positions.

At 3 reads a position one good read of another base is enough. At 30 it takes three of base
quality 30. At any depth it takes about 1 read in 11 of that quality.

**What each bar keeps and what it loses.** *Lost*: heterozygotes called with GQ 30 or more from all
the reads (tomato) or in the truth set (human) that are not stored. The first row stores every
position with a read that is not reference, so what it loses had no such read, or lies at a
multi-base record whose position is not that of the changed base; no bar can lose less. The bytes
are those of the stored positions alone, without the depth.

| position stored when | SRS3394595, 3 reads | SRS3394595, 15 reads | SRS3394604, 37 reads | HG002, 30 reads |
|---|---:|---:|---:|---:|
| any other allele has 1 read: bytes a megabase | 16,169 | 68,486 | 328,783 | 111,833 |
| … heterozygotes lost | 162 of 549 | 46 of 551 | 107 of 2,220 | 21 of 2,702 |
| any has 2 reads: bytes a megabase | 1,727 | 5,525 | 58,796 | 11,889 |
| … lost | 283 | 53 | 146 | 31 |
| 2 reads and 1 in 10: bytes a megabase | 1,727 | 4,983 | 12,333 | 6,837 |
| … lost | 283 | 53 | 156 | 31 |
| **the rule: bytes a megabase** | **14,880** | **7,829** | **11,162** | **4,647** |
| **… lost** | **165** | **53** | **156** | **23** |

On HG06807, at 30 reads, every bar loses the same 14 of 4,270, and the rule takes 5,681 bytes against
6,730 for *2 reads and 1 in 10*. At 3 reads a position a fixed count of 2 reads would lose 121 of the
387 heterozygotes that have a read to show, and the rule loses 3. A lower bar on the same comparison
was tried on SRS3394595 at 15 reads: storing down to a quarter of the likelihood takes 26,672 bytes
to save one heterozygote.

**What is not stored is not proof of the reference.** Such a position may have a few reads of
another allele, too few to outweigh the others. A step that takes it as *no such read* overstates
slightly the evidence for the reference, by less than the evidence that would have tipped the rule.

### 4.2 The length of a depth window

At a position that is not stored, its reads are taken to be the window's mean depth. The error of
that, in reads (root mean square), at positions where every read shows the reference:

| window, bases | 3.1 reads | 14.8 reads | HG002, 30.4 reads | bytes a megabase, HG002 |
|---|---:|---:|---:|---:|
| 25 | 0.46 | 0.97 | 1.36 | 47,944 |
| 50 | 0.63 | 1.35 | 1.91 | 29,674 |
| **100** | **0.85** | **1.92** | **2.73** | **17,388** |
| 200 | 1.13 | 2.71 | 3.86 | 9,773 |
| 500 | 1.34 | 3.33 | 4.99 | 4,446 |
| 1,000 | 1.47 | 3.78 | 5.50 | 2,539 |
| *random spread of depth (√ of the mean)* | *1.77* | *3.85* | *5.51* | |

(The bytes are those of a plain encoding; the two columns of §3 take 14,471 at 100 bases.)

**100 bases, because it halves the error that read sampling alone would give, at the three depths
alike**. At 30 reads, windows of 1,000 bases do no better than knowing the mean depth. Positions nearer than a read's
length share most of their reads, which is why short windows know more. At 100 bases the number
inferred is within 1 read of the real one at 93 positions in 100 at 3 reads, and within 2 at 83 in
100 at 15 reads and at 67 in 100 at 30. It is off by 0.03 reads or less on average. Going to
50 bases costs about 10 kB more a megabase, a quarter to a half more summary, and cuts the error by 30%. Reading
along a line between neighbouring windows instead of taking the mean cuts it by about 10% at no cost
in bytes; that is for the step that reads them to decide.

### 4.3 Uncovered stretches are listed, not counted

A window whose reads cover 60 of its 100 positions could store "60". It would then give about its
mean depth to the 40 positions with no read. At 3 reads a position (SRS3394595) that invents at least
one read at 282,295 of the 436,395 uncovered positions of 5 Mb. Listing each stretch exactly invents
none, and takes 3,271 bytes a megabase there against 3,050 for the counts; 1,390 against 1,159 on
HG002.

### 4.4 The counts are of every read the psp keeps

No base quality is asked of a counted read. The counts at a position then add up exactly to the
depth the windows sum, checked at every covered position outside repeats in the inputs above, so a stored count and
an inferred one are the same quantity. Base quality acts through the rule of §4.1 instead. The reads
with mapping quality under 20 were already dropped by the walk's filters.

### 4.5 Size

Written by `generate-psps`. The tomato rows are the 63 accessions of the cohort over chromosome 1,
0 to 5 Mb: median, with the least and the most in brackets.

| sample | reads a position | bytes a megabase | share of the psp |
|---|---:|---:|---:|
| tomato, cut to about 3 reads | 3.0 | 39,400 (22,400–63,800) | 0.80% (0.35–1.03) |
| tomato, all reads | 15.3 (6.0–36.8) | 30,000 (21,700–51,300) | 0.20% (0.08–0.74) |
| HG002, chromosome 20, 10–20 Mb | 30.1 | 21,500 | 0.15% |

At these rates a whole tomato genome (about 780 Mb) takes 20 to 30 MB, and a whole human genome about
67 MB. Those two are extrapolated: no whole genome was run.

### 4.6 It changes nothing else, and does not depend on how it was made

**The rest of the psp is the same bytes.** The files of §4.8, written by the build before and by
this one, are equal from the header's date on, apart from the summary and the offsets that the
header's own length shifts; the census is equal byte for byte. Six tomato accessions, chromosome 1,
0 to 2 Mb, all reads, were then fitted and called by the build before on the old files, by this
build on the old files, by this build on the new files, and by the build before on the new files.
The four gave the same parameters file, the same inbred segments and the same 24,385 VCF records.

**The summary is the same however it was made.** Tests hold it to be the same bytes on 1, 2 and 5
threads, and with the ground given whole or cut in three inside its windows. For each of the 126
psps of §4.5's tomato rows and the three of §4.8, gathering it again from the psp's records gave the
bytes in the file. For the six accessions above, the histogram in the summary is, bit for bit, the
one the calling run measured from the same files.

### 4.7 Are the summaries enough to find inbred segments?

**They find the same ones as exact counts.** The model of inbred segments was fitted to the 63
tomato accessions, chromosome 1, 0 to 5 Mb, twice: from the exact counts of the psp's records, and
from what each accession's summary says. Sites: 97,804 SNPs with two alleles outside repeats, called
from all the reads, those that the hidden-duplication filter marks included. Every read was taken to
be wrong 1 time in 100. *Accepted* means that inbred and non-inbred genome do not alternate too
often to be believed.

| reads | sites | accepted, exact counts | accepted, summaries |
|---|---|---:|---:|
| about 3 | all | 41 of 63 | 44 of 63 |
| about 3 | without those with too many heterozygotes | 59 | 60 |
| all | all | 19 | 22 |
| all | without those with too many heterozygotes | 62 | 62 |

The non-inbred stretches agree too. With all the sites, the exact counts give 8.74 Mb of them at
3 reads, summed over the accessions, and the summaries 8.21 Mb, of which 8.19 Mb are in both; with
all the reads, 10.72 and 10.31 Mb, 10.30 in both. Tomato has no truth set, so this shows agreement
with exact counts and not that the segments are right. (Measured with
[`examples/segment_summary_read.rs`](../../../../examples/segment_summary_read.rs) and
[`examples/inbred_stretch_probe.rs`](../../../../examples/inbred_stretch_probe.rs).)

**At those sites**, of the confident heterozygotes that pass the filters and have a read of the
alternative allele, 33 of 9,769 are not stored at 3 reads and none of 13,626 with all the reads.
At the sites not stored, the number of reads inferred misses the real one by 0.88 (root mean square)
at 3 reads and by 3.4 with all the reads, where the mean is 17.5. It is too high by 0.05 and
0.34 reads on average, more than in §4.2; why was not looked into.

### 4.8 Time and memory

`generate-psps` before and after, taking turns on the same 4 cores of a shared machine, three runs of
each. Processor time is the sum over threads.

| input | processor seconds, before | after | elapsed, before | after | peak memory, before | after |
|---|---|---|---|---|---|---|
| SRS3394595 at 3 reads, 30 Mb | 115, 105, 126 | 123, 119, 120 | 59, 51, 62 | 61, 60, 61 | 269–273 MiB | 271–276 MiB |
| SRS3394604, 37 reads, 5 Mb | 110, 119, 124 | 111, 110, 107 | 72, 79, 84 | 72, 72, 68 | 841–844 MiB | 839–844 MiB |
| HG002, 30 reads, 10 Mb | 168, 166, 155 | 155, 169, 155 | 125, 120, 114 | 116, 124, 114 | 1.2 GiB | 1.2 GiB |

The runs differ among themselves by more than the summary costs. Timed apart, over the records of the
same psps, gathering and encoding take 2.5, 0.5 and 0.9 seconds of processor time for the three
inputs: about 2%, 0.4% and 0.5% of the command's.

**Memory**: the open megabase, one 500-base window of positions, and the finished blocks compressed,
which are kept until the file is closed. That last part grows with the genome, to the sizes of §4.5:
about 67 MB for a human genome, beside a peak of 1.2 GiB. A whole genome was not run.

## 5. From one sample to thousands, from 3 reads to hundreds

- **One sample.** The summary is made from the sample alone, so it is the same in any cohort.
- **Thousands.** Each sample is read a megabase at a time: 20 to 60 kB compressed, and about 0.4 MB
  decoded for a typical accession at 3 reads (4 bytes a window, 8 a stretch, 32 a stored position).
  An open sample also holds its histogram, 80 kB, and its psp's block index, and keeps the file open.
  Reading a cohort of thousands was not measured.
- **A few reads a position.** One good read is stored, because at 3 reads it is evidence of a
  heterozygote. This is what makes the summary largest there.
- **Hundreds of reads.** Not measured: the deepest input here has 37 reads a position. The share of
  reads the rule asks for does not change with depth, so the number of positions should not grow; the
  counts themselves take one byte up to 127 reads and two up to 16,383.
- **A duplication of many copies, one of which differs**, shows the other allele in fewer than 1 read
  in 11 from about 11 copies on. The rule does not store it, at any depth. Its depth still shows.

## 6. Not resolved

- **Whether the search for segments would do better with more**, such as the mean base quality of each
  allele: it takes 1 read in 100 for wrong at every position. Not measured. §4.7 tests the inbred
  segments alone; the report of the detection,
  [`segment_detection_2026-12-26.md`](../../reports/segment_detection_2026-12-26.md), tests both kinds.
- **Repeats, satellites and indels.** A repeat gives depth and no allele counts. Satellites are not
  walked, and give nothing.
- **Depth above the calling cap.** A calling run leaves out of its windows the records above
  `--max-depth` reads a read group (1,000). The summary has them, because `generate-psps` does not
  know the calling run's cap. The two histograms were the same on the six accessions compared (§4.6),
  and may differ in a genome with collapsed repeats of thousands of reads.
- **A command that adds the summary to an old psp from its records.** The gatherer already gives the
  same bytes from them, so no alignment file would be needed. Not built: `generate-psps` can write
  the file again.
- **A shorter depth column.** The sums are exact. Rounding them to what read sampling can resolve
  would save perhaps half of the column; not tried.
