# Finding duplicated and inbred segments before calling: exploration plan

*Status: exploration, 2026-12-26. Branch `dup-inbred-segments`, split from `principled` 28032e73.
The owner agreed the per-sample summary and the separate detection step on 2026-12-26. The numbers
that decide whether the detection is adopted do not exist yet (§5).*

## 1. The problem

**A hidden duplication is a segment that some accessions carry in two or more copies and the
reference has once.** The reads of all the copies pile up on the one, and the differences between
the copies look like heterozygotes. Two steps of `pvc` meet these false heterozygotes in the wrong
order:

- `estimate-parameters` looks for the **inbred segments** of each sample, and a run of false
  heterozygotes breaks an inbred segment in two.
- The **hidden-duplication filter** removes such sites, but only after calling has ended.

Measured on 63 tomato accessions, chromosome 1, 0 to 30 Mb, all reads. `pvc` rejects a sample's
inbred segments when inbred and non-inbred genome alternate more than 5 times a megabase:

| sites given to the detection of inbred segments | accessions accepted |
|---|---:|
| `pvc`'s own run, before the filter | 20 of 63 |
| the same model, on the sites left in the final calls | 63 of 63 |

The final calls lack sites for other reasons too, such as low QUAL. A run that marks the filtered
sites instead of dropping them will separate the two effects.

**The filter also misses duplications where accessions with one copy carry the alternative allele.**
At SL4.0ch01:5,959,000–6,163,723, 21 accessions look heterozygous; in the 19 checked, depth is
about 1.8 times that of the 900 kb before, and reads split evenly between the alleles. The filter's
model says that an accession without the duplication shows the reference. Here, at 207 of the 223
sites where 15 or more accessions are heterozygous, 3 or more are homozygous for the alternative.
The model cannot explain them, so it keeps the sites as real variants.

## 2. The structure

**Once per sample, when its psp file is made.** `generate-psps` reads everything and writes a small
summary into the psp file's trailer, the section that already holds the census:

- the sample's normal depth at each GC content, that is, the depth one copy gives;
- its depth along the genome, in short windows;
- the reads of each allele at every position where the sample differs from the reference.

**Once per cohort: segment detection, a new step before calling.** It reads the summaries, not the
records, and uses all the samples together. It finds both kinds of segment at once, because each
helps to find the other: a known duplication explains heterozygotes that would break an inbred
segment, and a heterozygote inside an inbred segment is evidence of a duplication.

**It seems not to need the fitted error rates.** On 63 tomato accessions, chromosome 1, 0 to 5 Mb,
inbred segments were found from allele counts alone, taking 1 read in 100 as wrong. 46 accessions
passed the check, against 48 with the fitted rates; without the sites with too many heterozygotes,
62 with either. The duplication model also needs each sample's inbreeding coefficient, which it
takes from the parameters file today. That the step can estimate it by itself is not tested.

**It is a command of its own, run before `estimate-parameters` (owner, 2026-12-26).** The parameters
are then fitted without the duplicated segments. Running both at the same time was considered and
measured: `estimate-parameters` on the 63 tomato accessions, chromosome 1, 0 to 30 Mb, with 409
segments (8.87 Mb) that look duplicated left out, and, as a control, with the same lengths left out
elsewhere. The last row calls the same psps, those without the duplicated segments, with each set of
parameters and no inbred segments.

| | all the sequence | without the duplicated segments | control |
|---|---:|---:|---:|
| median inbreeding coefficient | 0.908 | 0.990 | 0.810 |
| accessions that pass the check on inbred segments | 20 | 63 | 19 |
| heterozygous SNP genotypes called | 76,022 | 61,879 | 79,809 |

So duplications change genotypes outside their own segments, through the inbreeding coefficient.
The segments were chosen partly for their excess of heterozygotes, so some rise was bound to follow;
tomato has no truth set to say how much of it is right.

`estimate-parameters` reads the psp records once to find inbred segments, and the same reading
fits the misplaced-read table of samples with few reads. If the segments move out, that fit needs
the reading kept, or another home.

**Calling** then writes `./.` for a sample inside a segment it carries duplicated, and keeps the
site for the other samples (owner, 2026-12-26).

**A sample's segments may change from one cohort to another**, as its genotypes already do. The
owner accepts this: the reason for the summary is time, not a fixed answer per sample.

## 3. The duplication model, corrected

Today's model compares two explanations of a site:

- **a real variant**: every sample has one copy, and its genotype is `0/0`, `0/1` or `1/1`;
- **a duplication**: samples that carry it have more depth and a fixed share of alternative reads;
  the others have one copy **and show the reference**.

**The change: under a duplication, the samples with one copy have a genotype like any other sample**,
`0/0`, `0/1` or `1/1`, in the proportions that the allele's frequency and the sample's inbreeding
give. The frequency is integrated over, as in the first explanation. Nothing is tuned.

**The risk** is that the second explanation becomes flexible enough to take real variants, since it
includes the first when few samples carry the duplication. Integrating over its unknowns charges
for that flexibility; whether it charges enough is measured in §4, on human truth sets.

This change can be tried in today's filter, before and apart from the new structure.

## 4. The steps

Each step ends with a report to the owner before the next begins.

1. **The corrected model in today's filter.** Does it find the 205 kb block? How many real variants
   does it lose on HG002 and HG06807, and how many false ones does it remove?
2. **The summary, written by `generate-psps`** as it goes through the genome, into the trailer
   (owner, 2026-12-26: built now, since it is the same whatever the order of the later steps).
   Measured: its size beside the psp file's, and the time and memory it adds.
3. **One by one against together.** Duplicated segments of the 63 tomato accessions, from each
   summary alone and from all of them, at full depth and at 3 reads a position.
4. **Inbred segments without the duplicated ones.** How many accessions are accepted, and whether
   real heterozygous blocks survive, such as that of SRS3394568 at 646,261–1,233,793.
5. **The decision**, with the owner: build it into `pvc`, build a part, or stop.

**Step 1's result (2026-12-26): the corrected model finds the block, at almost no cost on the human
samples.** Of the block's 1,257 sites with 10 or more confident heterozygotes, today's model marks
1,032 and the corrected one 1,239. Genotype errors at 30x, each sample alone, chromosomes 16, 19,
20, 21 and 22:

| sample | false calls, today's → corrected | missed calls, today's → corrected |
|---|---:|---:|
| HG002 | 1,657 → 1,637 | 4,457 → 4,470 |
| HG06807 | 3,789 → 3,755 | 11,319 → 11,357 |

With the sites that either model marks left out, all 63 tomato accessions pass the check on inbred
segments over 0 to 30 Mb; with every site, 35 do, and with as many sites left out at random, 35.
**Marking sites one by one still leaves gaps**: 29 accessions keep a false non-inbred stretch inside
the block. Still to do: simulated duplications, and the sites without heterozygotes that only the
corrected model marks (4,927 of its 11,270 new ones), a few hundred of which may be real variants.

**Step 2's result (2026-12-26): `generate-psps` writes the summary**
([`segment_summary.md`](../spec/segment_summary.md)). The psp's records, its census, the fitted
parameters and the VCF are the same as before.

| sample | reads a position | bytes a megabase | share of the psp |
|---|---:|---:|---:|
| 63 tomato accessions cut to about 3 reads, median | 3.0 | 39,400 | 0.80% |
| 63 tomato accessions, all reads, median | 15.3 | 30,000 | 0.20% |
| HG002, chromosome 20, 10–20 Mb | 30.1 | 21,500 | 0.15% |

| input | processor seconds, before (3 runs) | after | peak memory, before | after |
|---|---|---|---|---|
| tomato at 3 reads, 30 Mb | 115, 105, 126 | 123, 119, 120 | 269–273 MiB | 271–276 MiB |
| tomato at 37 reads, 5 Mb | 110, 119, 124 | 111, 110, 107 | 841–844 MiB | 839–844 MiB |
| HG002 at 30 reads, 10 Mb | 168, 166, 155 | 155, 169, 155 | 1.2 GiB | 1.2 GiB |

Runs differ by more than the summary costs. Timed alone, it takes about 2% of the processor time at
3 reads and 0.5% or less at 30 and 37. It is kept in memory until the file is closed: about 67 MB
for a whole human genome, extrapolated.

Positions where the sample shows only the reference are not stored: their reads are taken from the
depth of their 100-base window. Fitted from the summaries, the model of inbred segments accepts as
many accessions as from exact counts: 60 of 63 against 59 at 3 reads, and 62 against 62 with all
the reads, without the sites with too many heterozygotes. Duplications were not tested; that is
step 3.

**Step 3's result (2026-12-26): in a cohort the segments are found from the summaries alone; one
sample alone gains nothing** ([report](../../reports/segment_detection_2026-12-26.md)). Built as a
library module and an example, not used by any command.

| | all reads | 3 reads a position |
|---|---:|---:|
| tomato: accessions with the 205 kb duplication | 32 | the same 32 |
| tomato: accessions that pass the check on inbred segments | 63 of 63 | 57 of 63 |
| simulated cohorts: carriers found | 1,044 of 1,044 (10 and 30 reads) | 522 of 522 |
| simulated cohorts: samples without a duplication given one | 0 | 0 |

SRS3394568's real heterozygous block stays non-inbred, with 5.5 of its 588 kb called duplicated. In
HG002 and HG06807, each alone, the segments would remove 74 false calls more than today's filter and
lose 112 true ones. Duplications of 1 or 2 kb are mostly missed. 63 accessions over 30 Mb take 66
seconds on 8 threads and 1.4 GB; 1,000 samples on 800 Mb would need about 20 GB, extrapolated.

**Fitting and calling without the carriers' reads in those segments (2026-12-27, report §9) improves
the genotypes.** Tomato at full depth: heterozygotes from 172,474 to 86,814, with 95% of those of the
outbred accession kept; at 3 reads their number does not change. Second simulated cohort at 10 reads:
variants missed from 5,309 to 565, false ones from 11,624 to 69. The corrected duplication model
alone, without the segments, misses 22,150: it should not be adopted by itself. Two things to do in
the build: close the half window left at a segment's edges, and have `estimate-parameters` use the
inbred segments found here, because its own check still rejects 34 of the 63 accessions.

### 4.1 Step 3's design: one model for both kinds of segment

A test program reads the summaries of a cohort and writes, for each sample, its duplicated and its
inbred segments. **Along the genome each sample has two hidden states: one copy or duplicated, and
inbred or not.** Four kinds of evidence bear on them:

1. **Its depth**, relative to what one copy gives at that GC content. A duplicated segment has a
   raised depth that stays the same along the segment, unknown beforehand and integrated over.
2. **Its reads of each allele.** With one copy, a genotype in the proportions that the site's allele
   frequency and the sample's inbred state give. With a duplication, some sites differ between the
   copies, and there every carrier shows a share of alternative reads that fits its depth.
3. **The other samples.** They share a duplication's ends and the sites where its copies differ. So
   a window's share of carriers, and each site's chance of being a difference between copies, are
   estimated from the cohort, leaving out the sample being judged.
4. **The neighbouring windows.** Segments have length, which closes the gaps that judging site by
   site leaves.

A sample's inbreeding is estimated here too, from its one-copy genome, by turns with the segments:
nothing comes from a parameters file. Reads are taken to be wrong 1 time in 100.

**Two things to get right.** Nearby windows share reads and local depth bias, so their depths are not
independent evidence; counted as if they were, any long mild rise becomes a certain duplication. And
an introgressed or outbred block is dense in heterozygotes at normal depth: it must not be taken for
a duplication.

**At one sample** there is no cohort: only depth and allele balance speak. The answer may be "no
segments", never a confident wrong one.

## 5. How a result is judged

- **HG002 and HG06807**, against their truth sets: false and missed calls, beside `principled` as it
  is and DeepVariant.
- **Simulated genomes with hidden duplications**, the ones the filter was measured on: the only data
  where the true segments and their carriers are known.
- **Tomato has no truth set.** It shows whether the 205 kb block is found and whether inbred
  segments are accepted. An accepted sample is not proof that its segments are right.

## 6. Open questions

- **One sample alone** has only its own depth and allele counts, and `pvc` uses no inbred segments
  below five samples. The duplicated segments must do no harm there: finding none is acceptable,
  removing real variants is not.
- **Thousands of samples.** The cohort step reads every summary. Its time and memory must be
  measured before it is built in, and it must not hold every sample's whole genome at once.
- **`call-from-alignments` has no psp files**, so no summaries. Keeping today's filter at the end
  for that command is the proposal; it means two methods to maintain.
- **Indels and repeats.** A segment applies to every record inside it, but indels and repeats
  outside the segments found would lose today's per-record check unless calling keeps one.
- **Depth windows leave gaps** where the psp holds no depth, such as satellites and STR bundles
  (`window_coverage.md` §8).
- **Real copy-number variants**, where the reference itself is right and a sample has gained a copy,
  look the same as a hidden duplication. `./.` is the intended answer for both.

## 7. The build (owner, 2026-12-27: go ahead)

The owner approved building the command, with three conditions:

- **The rest of `pvc` keeps working without segments.** They will not always exist: no command
  writes them below five samples, and `call-from-alignments` has no psps. A chromosome without
  segments is one segment, not duplicated, at the sample's fitted inbreeding coefficient. So the
  duplication filter at the end and the fitted coefficient stay.
- **Duplications of 1 or 2 kb are expected to be missed**: they have few reads and few
  heterozygotes. The filter at the end is what is left for them.
- **Cohorts of thousands of samples must fit in memory.**

### 7.1 The command

**Since 2027-01-01 it is a step of `estimate-parameters`** (owner), which looks for the segments before its
fits and writes them beside the parameters file. The command below is now `pvc dev detect-segments`, for
looking at the segments without fitting, and `call-from-psps` has no `--segments`
([`../spec/segments_file.md`](../spec/segments_file.md) §5,
[`../spec/command_line.md`](../spec/command_line.md) §4.3.2).

`pvc detect-segments --reference … --psp … --output segments.tsv`, between `generate-psps` and
`estimate-parameters`. One text file for the cohort, with a line for each segment and one for each
sample, tied to its psps by the digest that the inbred-segments file already uses. Below five samples
it writes the file with no segments and says so. `estimate-parameters` and `call-from-psps` take it
with `--segments`; without the option they do what they do today.

### 7.2 Memory for thousands of samples

Today's test program goes round the whole genome up to 30 times and keeps every sample's states for
all of it: about 7 of the 20 GB extrapolated for 1,000 samples, whatever the size of the pieces read.
**Two passes replace the rounds:**

1. **The rates** (how often duplications start and how long they last, how depth scatters in each
   sample, and the others in `CohortRates` and `SampleRates`) are fitted by rounds on pieces spread
   evenly over the genome. A genome smaller than the pieces together is used whole.
2. **The segments** are found with the rates fixed, one piece at a time: read once, solved until its
   states settle, written, freed. Pieces overlap, and each gives only the segments of its own middle.

Memory then grows with the samples and the size of a piece, not with the genome. **To measure before
adopting it:** the segments against today's on the tomato and the simulated cohorts; the size of the
overlap; memory and time at 63, 252 and 1,008 samples, the last two cloned.

### 7.3 `estimate-parameters`

**Built 2026-12-27**, except for the third row of the table. What a sample shows inside its own
duplicated segments is left out; the other samples' reads there stay. Each kind of evidence allows
it differently:

| evidence | where its position is | what is done |
|---|---|---|
| SNP and indel sites, and contamination, which is fitted from them | known | left out as "not walked" when the census is read (`joint/census/left_out.rs`) |
| repeats | known, by their order | left out in the same place, with their share of the bases compared; the reads that cross no repeat stay, because only their total is kept |
| sites for the misplaced-read table of samples at 15 reads or more | **dropped when the psp is written** | not built: the position has to be stored with each site, which is a new census version, and the psps made again |
| base-quality tables and misreads after runs | summed over the genome | left as they are: a read in a duplication is misread as often as any other |

The last row has one exception to check: a difference between the copies can be counted as a misread.

**The inbred segments come from the file**, and are not looked for again. The pass over the psp
records has one use left, the misplaced-read tables of samples below 15 reads in a cohort. It leaves
out their duplicated segments too, and is skipped when no sample needs it.

The parameters file records the digest of the segments file. `call-from-psps` refuses such parameters
without that same file: they describe the samples without their duplicated segments.

### 7.4 `call-from-psps`

**Built 2026-12-27.**

- **Duplicated segments:** a sample's records that touch one of its duplicated segments are dropped as
  its psp is read, where records before the wanted region already are. The sample then has no reads
  there: `./.`, nothing added to allele frequencies, QUAL or the final filter.
- **Inbred segments:** the coefficient of a window is judged from the other windows, because calling
  multiplies it by the reads of that same window, which would otherwise count twice.
- **The final filter** uses the corrected model of §3 when it is given segments, and today's model
  when it is not. The report's §10 has the comparison.
- **`--refine-genotypes` leaves a sample out of the records that touch one of its duplicated
  segments** (2026-12-29): its `./.` stays, and no other sample copies it there. Refinement fills
  genotypes of samples without reads from the sites around, and free to do so it wrote more wrong
  variants than right ones there in two of four simulated cohorts at 3 reads (the report's §19).
  The segments are kept with the run's scratch, so `resume-calling` leaves the same samples out.

- **How much the copies differ at a place** (2026-12-30) is judged from the other carriers there, and
  the carriers share the price of a place without differences: an accession on its own pays all of it.
  Depth is read as reads per covered base, which matters below about 3 reads (the report's §20).

### 7.5 The ends of a duplicated segment

**Not built.** Windows are 500 bases long, so an end is misplaced by about 100 bases on average, in
or out. What that costs in the six simulated cohorts, counting the false heterozygotes of carriers in
the part of the duplication left outside:

| cohort | 3 reads | 10 reads | 30 reads |
|---|---:|---:|---:|
| first (720 ends) | 12 | 7 | 174, at 15 sites |
| second (324 ends) | 1 | 5 | 6 |

So it matters at high depth only. The two windows at each end would be judged again in steps of 100
bases, the summary's own depth windows. That needs the depth of those steps kept, and the carriers
that share an end judged together.

**Since then (2026-12-27)** a duplication may end in a cluster of dense heterozygotes, which takes
the window that holds its last bases (the report's §11). In the first cohort at 30 reads, false
heterozygotes without the final filter went from 633 to about 31, so the steps of 100 bases are not
needed for now.

### 7.6 Order

1. Today's filter against the corrected one, each with the segments (running).
2. The two passes of §7.2, with the comparison.
3. The ends (§7.5), and the inbred probability without the window's own sites (§7.4).
4. The command and its file.
5. `call-from-psps`, then `estimate-parameters`.
6. The comparison of the report's §9 again, with the real commands in place of reads removed from the
   alignments; HG002 and HG06807, which must not change without segments.
