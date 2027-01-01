# Finding duplicated and inbred segments from the summaries of a cohort: results

*2026-12-26. Branch `dup-inbred-segments`. Step 3 of the
[plan](../ng/impl_plan/duplicated_and_inbred_segments.md). The model is `src/segment_detection/`,
run by `examples/segment_detection.rs`; no `pvc` command uses it.*

## 1. What was found

**In a cohort it works.** From the summaries alone, with no psp records, parameters file or VCF:

- **The 205 kb duplication of tomato chromosome 1 is found in 32 of 63 accessions**, in one unbroken
  segment in 25 of them, and in the same 32 when each accession is cut to 3 reads a position.
- **All 63 accessions pass the check on inbred segments** (57 at 3 reads). With every site, today's
  fit accepts 20.
- **In simulated cohorts, all 1,566 planted duplications were found** at 3, 10 and 30 reads, and no
  sample without a duplication was given one.

**It has three weak points:**

- **Duplications of 1 or 2 kb are mostly missed in the tomato.**
- **One sample alone gains nothing.** On HG002 and HG06807, after today's filter, the segments would
  remove 74 more false calls and lose 112 true ones.
- **A thousand samples would need about 20 GB of memory** (extrapolated), because a whole
  chromosome of every sample is held at once.

**Fitting and calling without the carriers' reads there improves the genotypes** (§9): in the tomato
at full depth heterozygotes fall from 172,474 to 86,814, and in a simulated cohort with varied
duplications the variants missed at 10 reads fall from 5,309 to 565.

## 2. The model

*(As first built. §11 has what was added on 27 December, and why.)*

The genome is cut in windows of 500 bases. In each window a sample is in one of these states:

| state | depth | heterozygotes |
|---|---|---|
| inbred | one copy | none but false ones |
| not inbred | one copy | as the allele frequencies give |
| one distant chromosome, as in an introgressed block | one copy | dense, half the reads |
| misplaced reads, a few kilobases inside any of the above | one copy | dense, any share of the reads |
| duplicated, with 3, 4, 6 or 8 copies | raised, the same along the segment | dense, at the share the copies give |

A duplicated segment remembers whether the genome around it is inbred, so it does not cut an inbred
segment in two. Each sample's path through the states is found with a hidden Markov model, which
gives every window a probability of each state.

**The other samples supply what one sample cannot know**, always leaving out the sample being judged:

- each site's allele frequency, among those with one copy;
- how the copies differ at each site. The reference copy may vary among samples, so accessions with
  one copy may be homozygous for the alternative;
- where duplications, and clusters of misplaced reads, start and end;
- how much deeper than usual a window is in everybody.

The program goes round: these sums from every sample's states, then every sample's states from the
sums. It stops when less than 1 window in 1,000 changes in every sample. The tomato takes 18 rounds.

### What differs from the plan's design (§4.1)

| the plan | what was built | why |
|---|---|---|
| duplicated or not, inbred or not | also a distant chromosome, and misplaced reads | without the first, an introgressed block had no explanation but a duplication. Without the second, and with other samples' low depth making a normal one look high, the tomato had 33,845 duplicated segments at full depth, 13,171 of them one window long and 8 in 10 of those near normal depth; it now has 7,568 |
| each site's chance of being a difference between copies | that knowledge is shared by duplications, distant chromosomes and misplaced reads | where the heterozygotes are then favours none of them; only depth, and the split of the reads, tell a duplication apart |
| a window's share of carriers | where the others' duplications start and end | a share of carriers says nothing of a segment's edges |
| all the evidence from the start | depth alone decides in the first two rounds | the carriers' heterozygotes look like common variants until one carrier is known, so none was ever the first |

### The two traps

**Depths of neighbouring windows are not independent.** The program measures how much the mean depth
of 20 windows scatters in each sample, against what 20 independent windows would give. The ratio says
how many windows count as one, 2.6 in the median tomato accession and 4.1 in HG002, and the weight of depth is
divided by it. A test with depth that drifts by 15% over 20 kb finds no duplication.

**Heterozygotes at normal depth are not a duplication.** In simulated cohorts, 39,000 of 22.5 million
sample-bases in introgressed blocks were called duplicated at 3 reads, none at 10 and 30. Almost all of it is one block of one sample, whose depth over those 38 kb happens
to be 1.42 times normal.

## 3. Simulation

Two simulated cohorts of 30 samples, plus three samples analysed one at a time: every duplication on
one chromosome, on both, and none. The first cohort is the existing one, with 5 kb segments. The
second, made for this work, has 19 duplications of 2 to 200 kb whose copies differ at 0.1 to 2% of
the bases; in 9 of them, 4 in 10 samples with one copy are homozygous for the alternative. Its depth
is uneven along the genome.

| | reads | carriers found | their bases found | bases wrongly duplicated, introgressed blocks | elsewhere |
|---|---:|---:|---:|---:|---:|
| first cohort | 3 | 360 of 360 | 96% | 0 of 16.6 M | 3,973 of 103 M |
| | 10 | 360 of 360 | 97% | 0 | 881 |
| | 30 | 360 of 360 | 95% | 0 | 0 |
| second cohort | 3 | 162 of 162 | 99% | 39,000 of 5.9 M | 23 of 114 M |
| | 10 | 162 of 162 | 100% | 0 | 14 |
| | 30 | 162 of 162 | 100% | 0 | 14 |

Neither frequency (1 to 18 carriers in 30), divergence, length nor copy number made a difference in a
cohort. **One sample alone is where they do:**

| one sample alone | 3 reads | 10 reads | 30 reads |
|---|---:|---:|---:|
| first simulation, on one chromosome (3 copies) | 20 of 24 | 24 of 24 | 24 of 24 |
| first simulation, on both (4 copies) | 24 of 24 | 24 of 24 | 24 of 24 |
| second simulation, on one chromosome | 13 of 19 | 14 of 19 | 16 of 19 |
| second simulation, on both | 18 of 19 | 18 of 19 | 18 of 19 |
| sample with none | none called | none called | none called |

Those missed at 30 reads are two of 2 kb and the one whose copies differ at 1 base in 1,000. A lone
sample had 5,500 bases wrongly called duplicated, all in introgressed blocks and all at 3 reads.

**What `./.` for carriers would cost.** Inside the segments called at 10 reads lie 266 of the
157,163 true variant genotypes of the first cohort and 1,373 of the 105,551 of the second. They
belong to carriers of the duplication; 10 and 5 more belong to samples or stretches without one. At
3 reads the wrong block adds 296.

**Inbreeding** is 0.017 to 0.018 above the truth on average in cohorts, 0.021 at most. The simulation
scatters its 3% of non-inbred sites one by one, which no model of segments can see. The sample with
every duplication on one chromosome comes out 0.037 too low at most.

## 4. Tomato, 63 accessions, SL4.0ch01 0–30 Mb

**The 205 kb duplication**, 5,959,000–6,163,723. The same 32 accessions carry it at full depth and at
3 reads:

- 27 carry at least 96% of it, 25 of those in one segment. Depth is 1.8 to 2.0 times normal in most,
  2.5 to 2.65 in three (six copies fit best), and 1.43 in SRS3394598, which seems to have it on one
  chromosome;
- 5 carry only about 77 kb at its right end, in four or five pieces: SRS3394556, SRS3394580,
  SRS3394584, SRS3394585 and SRS3394596;
- the other 31 have none of it.

At full depth none of the 31 inbred carriers keeps a non-inbred stretch inside it. At 3 reads 11 do.
Nothing is lost by that if the segment is left out as duplicated.

**The two exceptions behave.** SRS3394568's real heterozygous block, 646,261–1,233,793, lies inside a
non-inbred stretch, 531,000–1,283,000, at both depths; 5,500 of its bases are called duplicated, in
four pieces, and 2,000 at 3 reads. SRS3394598 is outbred over 25.4 of the 30 Mb.

**Against the segments taken from the calls** (`dup_segments.bed`, 8.87 Mb in units of 10 kb, all
accessions together). 2.79 Mb are called duplicated in some accession, and 93% of that is inside the
bed. The other way round the agreement is poor:

| length in the bed | segments | with some duplication found | at least half covered |
|---|---:|---:|---:|
| 10 kb | 259 | 98 | 7 |
| 20–30 kb | 103 | 79 | 12 |
| 40 kb or more | 47 | 46 | 16 |

The bed's units are wider than most duplications, so low cover is expected; the 186 segments with
nothing found are not explained by that. In a quarter of them the heterozygous accessions have less
than 1.27 times their usual depth, so misplaced reads are likelier than a duplication. In half they
have more than 1.47 times. Of the first 25 with more than 1.6 times, all but 4 have their marked
sites in one to three windows of 500 bases. **These short ones are probably real, and missed.**

**3 reads against full depth**: 82% of the bases called at full depth are called at 3 reads, and 87%
the other way round; of segments of 5 kb or more, 90% both ways.

**Inbreeding, against the fit without duplicated segments** (`order/nodup/fit.toml`). That file has
two numbers for each accession:

| compared with | median difference, full depth | 3 reads | largest |
|---|---:|---:|---|
| its inbreeding coefficient | 0.014 | 0.009 | SRS3394568: 0.940 here, 0.720 there |
| the inbred share of its segments | 0.012 | 0.006 | SRS3394598: 0.157 here, 0.230 there |

For SRS3394568 the fit disagrees with itself: its own segments are 96% inbred. Most accessions come
out about 0.015 too low here. A third of all the non-inbred bases lie where at least half of the
accessions look non-inbred, two fifths of that in the repeats at 10.5–11.2 Mb. True heterozygosity would not
coincide like that in inbred lines.

## 5. Human, each sample alone, 30 reads

Chromosomes 16, 19, 20, 21 and 22. "Without the filter" scores the same calls keeping those that the
hidden-duplication filter, with the plan's corrected model, removes.

| | HG002 | HG06807 |
|---|---:|---:|
| called duplicated | 3.54 Mb | 3.03 Mb |
| of which inside the scored regions | 29 kb | 58 kb |
| **without the filter**: true / false calls | 375,665 / 1,794 | 471,064 / 4,365 |
| **removed by the filter** | 23 / 157 | 225 / 610 |
| **inside duplicated segments** | 33 / 125 | 184 / 383 |
| in both | 4 / 107 | 101 / 327 |
| **removed by the segments after the filter** | 29 / 18 | 83 / 56 |

The scored regions leave out nearly all the duplicated sequence, so this says little of the segments
themselves. It does say that for a lone sample they add nothing to today's filter.

Both samples fail the check on inbred segments (28 and 32 switches a megabase, where 5 is the most
allowed), so no inbred segment would be used. Their coefficients, 0.42 and 0.30, are wrong and must
not be read without that check.

## 6. Time and memory

On rick, 8 threads:

| | time | processor time | largest memory |
|---|---:|---:|---:|
| 63 tomato accessions, all reads, 30 Mb | 66 s | 449 s | 1.4 GB |
| the same at 3 reads | 77 s | 500 s | 1.5 GB |
| the first, 3 threads | 153 s | 427 s | 0.9 GB |
| HG002, five chromosomes, 4 threads | 8 s | 9 s | 0.3 GB |
| the same, one chromosome held at a time | 22 s | 24 s | 0.3 GB |

Processor time a round for each sample grows slowly with the cohort: 0.29 s with 8 accessions, 0.31
with 16, 0.38 with 32 and 0.40 with 63, because more sites vary. Of the 1.4 GB, 0.43 is the evidence;
most of the rest is working space, which each thread needs for a whole chromosome.

**Extrapolated, not measured: 1,000 samples on an 800 Mb genome** would take about 60 processor hours,
a third of them reading each chromosome again in every round, and about 20 GB, holding one chromosome
of 90 Mb at a time. Holding the whole genome would take about 100 GB. Memory grows in proportion to
samples and to the longest chromosome. Of the 20 GB, 12 are one
chromosome's evidence and 7 the states of the whole genome; working on overlapping stretches of 10 Mb
would take away most of the 12. It is not built.

## 7. What the settings do

Each setting was halved and doubled. In the simulated cohorts all 1,566 carriers were always found,
except one with doubled read error, and no non-carrier was ever called.

| setting | default | tomato: bases of the default still called | simulated cohorts: bases wrong in introgressed blocks (39,000 by default) |
|---|---:|---:|---:|
| share of bases that differ between copies, beforehand | 0.01 | 98%, 98% | 66,500, 38,500 |
| duplications that start, a window, beforehand | 0.0005 | 99%, 100% | 39,000, 38,500 |
| windows a duplication lasts, beforehand | 20 | 99%, 99% | 37,000, 46,000 |
| samples' worth of what is known beforehand | 1 | 98%, 99% | 39,500, 38,500 |
| chance that a carrier's copy is not the others' at a site | 0.05 | 97%, 95% | 41,000, 38,000 |
| windows over which the scatter of depth is measured | 20 | 96%, 99% | 38,000, 130,500 |
| *weight taken from depth, a multiple of the measured one* | 1 | 89%, 98% | 36,500, 288,000 |

In the tomato, all 63 accessions pass the check and 27 carry the 205 kb block whole in every one of
these runs. The last row is no setting: it shows what an error in the measured number would do.
Halved, it also puts 150,515 wrong bases outside introgressed blocks, against 4,905.

Constants written in the code, on the simulation only: the share of wrong reads (0.01) gives 72,500
wrong bases in introgressed blocks when halved, and when doubled it loses 1 of 1,566 carriers in
cohorts and 10 of 258 in lone samples. The share of windows whose depth says nothing (0.01), the
length and spacing of clusters of misplaced reads, and the smallest likelihood of a site (tested only
ten times larger) change no carrier in cohorts and at most 500 wrong bases.

**The order of the samples and the number of threads change nothing**: the tables from the tomato with
8 and 3 threads are the same bytes, and with the samples reversed the same lines.

## 8. Limits

- **Short duplications**, §4. A window of 500 bases holds too few reads to judge one or two alone.
- **A duplication whose copies are identical** is found only by depth, and with less certainty. It
  causes no false heterozygotes.
- **Everything repeated in the reference as one copy counts as duplicated**, in all the samples if
  all have it: 0.6 Mb of the tomato's 30 Mb in at least half of the accessions.
- **Windows where the other samples have few reads** are judged by the sample's own depth alone. In
  the first version, accessions with normal depth looked duplicated beside others that lack the
  sequence.
- **The simulation has no outbred sample in its cohorts**: a test with made-up evidence, SRS3394598
  and the two human samples are all there is.
- **At 3 reads, one accession, SRS3394578, came out with 72 switches a megabase.** It fails the check,
  as it should; why is not known.
- **At 3 reads, three accessions got no usable depth in the runs above** (SRS3394549, SRS3394591 and
  SRS3394633), so nothing was called duplicated in them. Every window where no two reads overlap has a
  depth of exactly 1, and that pile was taken for the one-copy peak. Corrected in `efbbe61c`: they now
  get 0.73, 0.12 and 1.33 Mb, and 58 accessions pass the check instead of 57. §9 uses the corrected
  program.
- **The tomato has no truth.** Passing the check does not prove that the segments are right.

## 9. Fitting and calling without the duplicated segments

Three sets of calls from the same reads. `pvc` has no option for this yet, so the reads that overlap
a carrier's own segments were taken out of its alignment files, and its genotypes there are read as
`./.`. The scripts are in `scripts/segment_detection/comparison/`.

- **today**: `principled` (`59f86354`; for the tomato at 3 reads, the code of 24 December).
- **filter**: this branch, with the corrected duplication model in the filter at the end, all reads.
- **segments**: the same program, without the carriers' reads in their segments.

"Today's filter with the segments" was not run, so the third set differs from the first in two things.

### Simulated cohorts, against the truth

Genotypes of 30 samples, alleles compared after normalising. "False" is a variant called where the
truth is homozygous reference. "`./.`" are true variants inside the segments called.

| cohort, reads | calls | right | missed | false | `./.` |
|---|---|---:|---:|---:|---:|
| first, 3 | today | 135,018 | 8,833 | 189 | |
| | filter | 134,803 | 9,086 | 199 | |
| | segments | 134,742 | 8,895 | 188 | 126 |
| first, 10 | today | 155,111 | 1,573 | 47 | |
| | filter | 154,719 | 2,027 | 49 | |
| | segments | 155,132 | 1,484 | 58 | 126 |
| first, 30 | today | 155,996 | 1,065 | 99 | |
| | filter | 155,639 | 1,489 | 106 | |
| | segments | 156,030 | 970 | 216 | 124 |
| second, 3 | today | 83,427 | 14,608 | 5,347 | |
| | filter | 75,602 | 23,497 | 1,389 | |
| | segments | 92,220 | 4,552 | 146 | 1,622 |
| second, 10 | today | 98,771 | 5,309 | 11,624 | |
| | filter | 83,106 | 22,150 | 580 | |
| | segments | 103,403 | 565 | 69 | 1,333 |
| second, 30 | today | 102,889 | 1,356 | 17,290 | |
| | filter | 81,490 | 24,030 | 52 | |
| | segments | 103,874 | 318 | 68 | 1,333 |

- **The corrected filter alone is worse than today's** in variants right and missed, in all six runs.
  It removes whole sites, and with them the true variants of the samples with one copy: at 30 reads
  in the second cohort it misses 22,316 of their 22,424 variants inside duplications.
- **With the segments those are kept**: 22,313 of the 22,424 are right.
- **False heterozygotes are left at the edges of segments.** In the first cohort at 30 reads they rise
  from 61 to 174 in carriers, at 6 sites, all within 250 bases of a segment's edge. The windows are
  500 bases, so up to half a window of a duplication stays outside.
- The second cohort was made to test duplications. The size of its gain is not that of real data.

### Tomato, 63 accessions, 0-30 Mb, SNPs with two alleles

| | | sites | heterozygotes | in the median accession | in SRS3394598 | differ between 3 reads and all, in 10,000 |
|---|---|---:|---:|---:|---:|---:|
| all reads | today | 504,717 | 172,474 | 1,719 | 43,289 | 27.2 |
| | filter | 493,666 | 110,959 | 626 | 41,187 | 19.0 |
| | segments | 506,767 | 86,814 | 329 | 41,004 | 16.6 |
| 3 reads | today | 488,097 | 68,058 | 275 | 33,790 | |
| | filter | 483,112 | 58,863 | 148 | 33,017 | |
| | segments | 499,205 | 67,904 | 209 | 33,448 | |

The last column compares each set's calls at 3 reads with its own at full depth. SRS3394598 is
outbred, and keeps 95% of its heterozygotes. **At 3 reads the number of heterozygotes does not
fall.** There is no truth here: fewer heterozygotes in inbred lines, and better agreement between
depths, are what correct calls would show, not proof of them.

**Median inbreeding coefficient** at full depth goes from 0.908 to 0.990. The accessions that pass
`estimate-parameters`' own check on inbred segments go from 20 to 29 at full depth and from 20 to 46 at
3 reads, where this program passes 63 and 58. That command should therefore take the inbred segments
found here and not look for them again.

## 10. Which duplication filter to use with the segments (2026-12-27)

§9 changed two things at once: the filter at the end, and the segments. The missing set is **today's
filter with the segments**.

**Simulated cohorts:** the same genotypes as the corrected filter with the segments in five of the six
runs. In the first cohort at 30 reads, 233 false heterozygotes against 183.

**Tomato, SNPs with two alleles, both sets with the segments:**

| | filter | sites | heterozygotes | differ between 3 reads and all, in 10,000 |
|---|---|---:|---:|---:|
| all reads | today's | 511,688 | 114,041 | 21.9 |
| | corrected | 506,767 | 86,814 | 16.6 |
| 3 reads | today's | 500,568 | 73,100 | |
| | corrected | 499,205 | 67,904 | |

**The heterozygotes that only today's filter keeps look like copies the reference lacks.** At full
depth, for every site called with today's filter:

| | sites with a heterozygote | heterozygotes | a site, on average | with fewer than 3 variant reads in 10 | at sites with 10 or more heterozygous samples |
|---|---:|---:|---:|---:|---:|
| the corrected filter keeps the site | 60,970 | 86,256 | 1.4 | 9% | 11% |
| only today's filter keeps it | 4,314 | 27,785 | 6.4 | 33% | 61% |

Lines this inbred are rarely heterozygous at one site in ten or more accessions at once. Copies that
the reference lacks do look like that, and they show fewer variant reads than half. There is no truth
here to count how many of the 27,785 are false.

**So the corrected filter is used when a run is given segments, and today's when it is not** (§9: alone,
the corrected one misses more true variants than today's in all six simulated runs).

**Correction to §4 and §6: the inbred segments of the tomato.** The data stop at 30 Mb. The program
that held the genome whole continued each last segment to the end of the chromosome, at 91 Mb, so its
total length of inbred segments was 5,593 Mb where 1,820 Mb have reads. The two-pass program stops at
the reads. Within the first 30 Mb the two agree on every inbred segment's length, to 1 base in 1,000.

## 11. Finding what the final filter removes (2026-12-27)

With the segments of §10, the hidden-duplication filter still removed 212,378 heterozygotes of the
tomato at full depth. The owner asked for the detection to find them itself. **It now leaves 15,136 to
the filter, 7 in 100 of them; at 3 reads, 17,033 of 80,205, 21 in 100.**

### Where they were

At full depth, 77 in 100 were in windows the program called "misplaced reads", which it recognised and
did not write; 17 in 100 were in inbred genome and 6 in 100 in non-inbred genome.

### What was added to the model of §2

| what | why |
|---|---|
| "misplaced reads" are now two states: real dense heterozygotes, with half the reads, and **patches of another copy's reads**, with a sixth to a half of them. Patches are written as duplicated | this is where most of them were |
| **a distant chromosome on both sides**: an introgressed block that inbreeding has fixed | without it such a block looked duplicated, or not inbred: at 3 reads the simulated cohorts had 525 false heterozygotes for 48 |
| how often copies differ varies from window to window | a window with one or two differences was penalised as if it should have had many |
| **the samples together say whether anything lies at a window** | ten samples that each lean a little are strong evidence, though none is alone |
| a duplication may end in a cluster of dense heterozygotes | the window with its last bases is only partly duplicated |
| **extra copies too different for all their reads to be placed**, as in a repeat family. It is a property of the whole duplication | see below |

The last one came from 10.80 to 10.90 Mb, where 42 of the 63 accessions have 2.6 to 3.2 times the
depth. About 11 bases in 100 differ there, and at half of those sites the alternative is in fewer than
one read in six. The model allowed only whole extra copies, at least a third of the reads at that
depth. So at 3 reads the sites spoke for common variants in outbred genome, and the more samples took
that answer the likelier it looked to the rest. Only 28% of the carriers' stretch was found.

### Tomato, SNPs with two alleles, with the real commands

"Without the filter" keeps the sites it removes; the other filters stay.

| | segments | filter | heterozygotes | in the median accession | in SRS3394598 | differ between 3 reads and all, in 10,000 |
|---|---|---|---:|---:|---:|---:|
| all reads | §10 | with | 86,814 | 329 | 41,004 | 16.6 |
| | | without | 299,192 | 3,396 | 44,972 | 50.1 |
| | new | with | 66,883 | 167 | 40,210 | 11.9 |
| | | without | 82,019 | 264 | 40,391 | 13.8 |
| 3 reads | §10 | with | 67,904 | 209 | 33,448 | |
| | | without | 148,109 | 1,145 | 35,300 | |
| | new | with | 57,273 | 122 | 31,611 | |
| | | without | 74,306 | 239 | 31,893 | |

**The price is more `./.`**: 6.9% of the genotypes at the sites called, for 4.1% before, at full
depth. The outbred accession, SRS3394598, loses 2% of its heterozygotes at full depth and 5% at 3
reads.

**What the filter still removes looks mostly false**, though there is no truth to count it with. At
sites with 8 reads or more, 55 in 100 of those heterozygotes have fewer than 4 variant reads in 10,
against 22 in 100 of those it keeps. Three accessions, SRS3394555, SRS3394573 and SRS3394579, have
5,240 of the 15,136. §13 says where these heterozygotes are.

### Simulated cohorts, with the real commands

Genotypes of 30 samples, SNPs and indels, as in §9.

| cohort, reads | segments | right | false heterozygotes with the filter | without |
|---|---|---:|---:|---:|
| first, 3 | §10 | 135,215 | 89 | 136 |
| | new | 135,192 | 87 | 129 |
| first, 10 | §10 | 155,137 | 27 | 103 |
| | new | 155,119 | 28 | 54 |
| first, 30 | §10 | 156,029 | 9 | 633 |
| | new | 156,018 | 9 | 31 |
| second, 3 | §10 | 92,199 | 48 | 48 |
| | new | 92,395 | 49 | 49 |
| second, 10 | §10 | 103,407 | 15 | 18 |
| | new | 103,368 | 18 | 21 |

The second cohort at 30 reads was run only with the detection of §12. **The filter removes no right
genotype in any of these runs**: with it and without it the count is the same.

### Humans, each alone

`detect-segments` writes no segments below five samples, so this is the test program only, and says
what the model would do. The counts are in §12. Those first written here were too low: the script that
counted them left out half of the kinds of duplication.

### Limits

- **Differences between copies that are indels were not seen** when this was measured. §12 adds them.
- **In a repeat family that most of the cohort has, the samples without it have some windows called
  duplicated** at 3 reads: 1 to 4 in 100 on made-up cohorts.
- **It is slower**: 8.6 minutes for the 63 tomato accessions, 30 Mb, 14 threads, at full depth, in
  0.7 GB. In each of the two tomato runs one piece of the six was still changing after 30 rounds.
- Outbred cohorts were tested on made-up evidence only.

**Also corrected:** where a cohort has genetic groups, a sample's inbreeding coefficient could be
written with a standard error of exactly zero, and `estimate-parameters` then refused its own file. It
happened to SRS3394598 at full depth. The error now includes the width of the grid the coefficient is
looked for on, 0.0029 at least.

## 12. Insertions and deletions that differ between copies (2026-12-27)

**The psp did not have to change.** Its segment summary already counts, at each stored position
outside repeats, the reads with an insertion or deletion that starts there. The detection read only
the counts of the four bases. It now follows an insertion or deletion as one more allele of the
position. The summary does not say which one it is, so all those at a position count as one.

**The stored counts can be used as they are.** In the second simulated cohort at 30 reads, true indel
heterozygotes with at least 20 cases a kind show the variant in 46.7 to 50.1% of the reads, against
49.5% for SNPs. None of the 8,977 homozygous reference genotypes at those indels had one stored.

**Simulated cohorts, with the real commands:**

| cohort, reads | right, §11 | right, now | false heterozygotes without the final filter, §11 | now | with the filter, now |
|---|---:|---:|---:|---:|---:|
| first, 3 | 135,192 | 135,137 | 129 | 87 | 84 |
| first, 10 | 155,119 | 155,104 | 54 | 30 | 25 |
| first, 30 | 156,018 | 156,002 | 31 | 12 | 10 |
| second, 3 | 92,395 | 92,374 | 49 | 47 | 47 |
| second, 10 | 103,368 | 103,374 | 21 | 19 | 19 |
| second, 30 | not run | 103,694 | not run | 4 | 4 |

**In these cohorts the final
filter has almost nothing left to remove**, at most 5 false heterozygotes.

**Tomato: little changes.** Heterozygotes:

| | | §11, with the filter | without | now, with the filter | without |
|---|---|---:|---:|---:|---:|
| all reads | SNPs with two alleles | 66,883 | 82,019 | 66,849 | 81,671 |
| | sites with an indel | 16,944 | 18,653 | 16,857 | 18,158 |
| 3 reads | SNPs with two alleles | 57,273 | 74,306 | 57,158 | 75,547 |
| | sites with an indel | 7,530 | 8,425 | 7,912 | 8,826 |

With the segments of §10, sites with an indel had 49,958 heterozygotes without the filter at full
depth, and 15,443 at 3 reads. So most of what could be gained there had come already from the SNPs
around them.

**The humans, each alone, with the test program:** inside its segments HG002 has 780 of its 375,665
true variants and 307 of its 1,794 false ones; HG06807 has 842 of 471,064 and 699 of 4,365.

**Time:** 10.3 minutes for the tomato at full depth, for 8.6.

**What is still not seen: differences inside repeats.** There the summary has the depth and no counts
of alleles. Adding them would need a new version of the psp.

## 13. Where the heterozygotes the filter still removes are (2026-12-27)

Tomato, all reads, SNPs with two alleles, with the segments of §12: the filter removes 14,822
heterozygotes at 3,358 sites. **They are not inside recognised duplications**, where the genotype is
`./.`: 30 of the 14,822 touch a 500-base window whose likeliest state is duplicated. The detection
called the accession's window inbred for 6,433 of them, not inbred for 5,503, and a distant chromosome
or dense heterozygotes for nearly all the rest.

**For 63 in 100, other accessions have a recognised duplication in the same window.** For 37 in 100
nobody has.

Each heterozygote is counted once, in the first row that fits it:

| | removed | share |
|---|---:|---:|
| in a window beside, or partly in, a duplicated segment of the same accession | 4,079 | 28% |
| the detection gave duplication a chance of 5 in 100 or more, and not enough | 2,379 | 16% |
| 5 or more accessions are heterozygous at the site | 4,593 | 31% |
| fewer than 5 are, and it is SRS3394555, SRS3394573 or SRS3394579 | 2,704 | 18% |
| the rest | 1,067 | 7% |

- **First row**: segments that end too early. The median depth there is 1.14 times the normal one.
- **Third row**: 787 of them are at 4.750 to 4.755 Mb and 281 in the next 5 kb. At 423 of its 631 sites
  no accession is homozygous for the variant. A variant that common in selfing accessions would have
  homozygotes.
- **Fourth row**: 2,233 are at sites where exactly three accessions are heterozygous. Most depths are
  high, 1.34 times the normal one in the median, but at some places depth is normal and half the reads
  have the variant, as at 19,238,413. Those may be real.

## 14. Closing the gap with the final filter (2026-12-28)

The owner asked for the detection to find by itself what the final filter removes. At full depth, the
filter without segments removes 225,980 heterozygotes of the tomato. The detection of §12 had 204,931
of them inside its segments, and left 21,049. **It now leaves 14,065, and half of those are in groups
shorter than a read.**

Here each accession's heterozygotes are put in one group while the next is within 1,000 bases:

| length of the group | left by §12 | left now | covered now |
|---|---:|---:|---:|
| over 2,000 bases | 6,488 | 1,655 | 97% |
| 500 to 2,000 | 4,639 | 3,438 | 95% |
| 150 to 500 | 2,669 | 1,900 | 95% |
| under 150 | 7,253 | 7,072 | 87% |

The last row is not duplicated segments. The same few reads show every site of such a group: SRS3394593
has 19/4, 21/4, 19/4, 19/3 and 18/3 reads, reference and variant, at five sites within 27 bases of
12,374,023, at normal depth.

### What was wrong

| what the model did | what it does now |
|---|---|
| **It hardly listened to depth in a short duplication.** Neighbouring windows' depths agree, so every window's was divided by about 3. That is right along a stretch, and wrong where depth jumps: 25 reads at 1.5 times the depth said 2 to 1 for a duplication | each window's depth is judged from the one before it. The correlation of neighbours is measured in each sample: 0.37 in the median accession at full depth. A jump keeps its whole weight |
| **It had no state for a place the sample lacks.** At 4.7125 to 4.7695 Mb, 12 of the 63 accessions have no reads, but for 2.5 kb where copies elsewhere give them reads, half with each allele, at about normal depth | a new kind of duplication, no copy here. The windows without reads around it, where the others have reads, give it away; windows with reads count against it |
| **It corrected a window that gives everybody more depth, never one that gives less.** At 6.033 to 6.0345 Mb carriers have 1.0 to 1.5 times the depth, and the accession without the duplication 0.5 to 0.8 | it corrects both, the second only as far as the samples with one copy agree |
| a patch of another copy's reads always added depth | it may have lost as many of its own reads as it got |

### Heterozygotes the filter keeps

The segments also cover 35.5% of the heterozygotes that the filter without segments keeps, for 30.4%
with §12. **They look like those it removes.** Of the 9,070 newly covered, 203 are in SRS3394598, the
one outbred accession, 5 in 1,000 of its heterozygotes. The rest are in inbred accessions, where few
are real. With 10 reads or more, 52% of them have 35 to 65% of variant reads, against 54% of those the
filter removes and 73% of those neither touches.

### What was tried and not kept

- **Starting from the filter's own answer**, to see whether the detection only fails to reach a better
  one. With the model of §12, 1,449 of the 14,822 heterozygotes stayed. With this one, over 10 to 15 Mb,
  coverage goes from 95.8 to 96.2% at full depth and from 78.6 to 79.8% at 3 reads. A search for the
  better of two answers would gain no more than that.
- **Low depth as a sign of a patch, or of a place the sample lacks.** Both took copies that are only hard
  to map, and right genotypes with them.

### Checks

- Simulated cohorts, with the test program: the right genotypes outside the segments change by at most
  8 of 155,994 in the first cohort and by 11 fewer to 77 more in the second. False ones change by 3 at most.
- **One human alone**, for which `detect-segments` writes nothing: the segments would have 1,239 true and
  368 false variants of HG002, for 780 and 307, and 1,256 and 807 of HG06807, for 842 and 699.

### Tomato, with the real commands

Heterozygotes at SNPs with two alleles. The gap is what the filter still removes when the segments are
given.

| | | with the filter | without | gap | in SRS3394598, without |
|---|---|---:|---:|---:|---:|
| all reads | §12 | 66,849 | 81,671 | 14,822 | 40,352 |
| | now | 61,158 | 70,721 | 9,563 | 40,340 |
| 3 reads | §12 | 57,158 | 75,547 | 18,389 | 31,815 |
| | now | 53,060 | 72,714 | 19,654 | 31,912 |

Of 10,000 genotypes called at both depths, 10.9 differ with the filter, for 11.8, and 12.8 without it,
for 13.8.

**At 3 reads the gap did not close.** The segments there cover 72.9% of what the filter without segments
removes, for 74.1% with §12: 5,413 heterozygotes were gained and 6,410 lost. Many of the lost are at
places that turned over as a whole. At 10.96 Mb §12 had 23 carriers and now there are 4: the model has
two stable answers, a duplication in many accessions or common variants in genome that is not inbred,
and at 3 reads little decides between them. Tempering the depth that samples share, or changing what a
patch's depth can be, moved coverage by about 1 point over 10 to 15 Mb.

**It is slower**: 13.3 minutes at full depth, for 10.3. One piece of six was still changing after 30
rounds.

## 15. The gap at 3 reads (2026-12-28)

§14 left the gap at 3 reads open: with the segments given, the final filter still removed 19,654
heterozygotes of the tomato, for 18,389 with §12. **It now removes 12,331, and 6,982 at full depth, for
9,563.**

### What was wrong

| what the model did | what it does now |
|---|---|
| **A duplication told it that the genome around was not inbred.** The extra copies of a repeat differ from carrier to carrier, which looks like a reference copy with two alleles. At 10.96 Mb, 26 accessions left a duplication that 45 share as not inbred | inside inbred genome a duplication may look either way, one or the other from its start to its end. It says at most 2 to 1 for non-inbred genome |
| **A distant block was on one chromosome or on both, as likely**, whatever the sample | on both as often as the rest of the sample's genome is inbred |
| **No accession could be the first with a patch of another copy's reads.** At 26.383 Mb, 61 of 63 have one at full depth, and none was found at 3 reads: each saw the others' heterozygotes as a common variant | in the first three rounds every sample's reads also teach what a patch there would show |
| **In the first rounds, where depth decides, a duplication explained the sites as well as inbred genome does**, and spread to samples without it | it explains them as well as non-inbred genome does, no better |

### A version that covered more and left more to the filter

The first form of these changes (commit 2d121560) covered 78.5% of what the filter without segments
removes at 3 reads, for 72.9% in §14. **With the real commands it was much worse**: the filter had
30,565 heterozygotes to remove. Coverage only counts the heterozygotes called without segments. It
does not see the new ones that a wrong segment makes: where the genome is said not to be inbred, calling
expects heterozygotes, and calls them from 2 or 3 reads.

About 16,700 of the new ones were at places that had turned from duplicated to not inbred, most of them
at 10.75 to 10.77 Mb and 5.96 to 6.15 Mb. Around 30 accessions share a duplication there, at about twice
the depth. At 5,993,238, 15 of them have reads with each allele, 2/3, 3/4, 4/3, and no other accession
has the variant. There were two causes. The two ways a duplication may look were averaged in every window,
which costs up to a factor of two each time, and a long duplication lost to non-inbred genome. And the
duplication had spread to nearly all 63 samples in the first rounds, the last row of the table above, so
that its carriers could not be told apart. Both are corrected in commit 87570a5a.

Windows duplicated at full depth and not inbred at 3 reads count this error directly: 3,210 in §14,
5,600 in the first form, 1,999 now. (Counted against one full-depth answer, that of the first form.)

### Tomato, with the real commands

Heterozygotes at SNPs with two alleles, as in §14:

| | | with the filter | without | gap | in SRS3394598, without |
|---|---|---:|---:|---:|---:|
| all reads | §14 | 61,158 | 70,721 | 9,563 | 40,340 |
| | first form | 58,426 | 65,616 | 7,190 | 40,223 |
| | now | 58,136 | 65,118 | **6,982** | 40,237 |
| 3 reads | §14 | 53,060 | 72,714 | 19,654 | 31,912 |
| | first form | 51,281 | 81,846 | 30,565 | 31,994 |
| | now | 50,735 | 63,066 | **12,331** | 31,597 |

Of 10,000 genotypes called at both depths, 10.6 differ with the filter, for 10.9, and 11.8 without it,
for 12.8. At sites with insertions or deletions the filter removes 467 heterozygotes at 3 reads, for 917,
and 543 at full depth, for 694.

**What it costs**: SRS3394598, the one outbred accession, has 103 fewer heterozygotes at full depth and
315 fewer at 3 reads without the filter, 3 and 10 in 1,000. Some of those are likely real.

### What is left

By the test program at 3 reads, 18,132 of the 86,497 heterozygotes that the filter without segments
removes are outside the segments, for 23,412 in §14:

- 8,691 are duplicated at full depth and inbred with one copy at 3 reads. Two thirds of everything left
  is in groups shorter than a read, which are few reads seen many times.
- 4,941 are duplicated or a patch at full depth and a distant chromosome at 3 reads. A patch's share of
  another copy's reads is chosen anew in each window, the same mistake as the first form's. It has not
  been tried otherwise.
- At 0.92 to 0.94 Mb, 52 accessions are duplicated at full depth and mostly not inbred or a distant
  chromosome at 3 reads.

### What was tried and not kept

- Letting the samples teach only where few carriers are known: no gain. Letting them teach in the last
  rounds too: up to 3 false windows in a made-up cohort of 32,000.
- Letting them teach distant chromosomes as well: 201 false heterozygotes, for 43, in the first simulated
  cohort at 30 reads.
- Letting patches look either way too, as duplications do: worse.

### Checks

- The six simulated cohorts keep 196, 61, 43, 146, 71 and 62 false heterozygotes outside the segments, for
  196, 61, 43, 142, 71 and 62 in §14.
- Made-up cohorts without duplications, 32,000 windows each: 0.2 to 0.6 windows are called duplicated in
  one at 3 reads and 0 to 0.25 at 10 and 30, for 0 to 0.06 in §14. **That is more than before**, about
  one window in 60,000 at worst.
- Three new tests, one for each of the first and third rows of the table and one for the averaging. Each
  fails on the code before its change. **The last row has no test of its own**: only the tomato shows it.
- The whole suite: 6,238 passed, none failed.

**It is slower**: 14.7 minutes at full depth, for 13.3, and 11.0 at 3 reads, for 7.5, with 14 threads and
both running at once; 741 and 862 MiB at most. Three pieces of six at 3 reads were still changing after
31 rounds, for one before.

## 16. Patches of another copy's reads (2026-12-28)

A patch is a stretch where only some of another copy's reads are placed. §15 left 4,941 heterozygotes in
windows that are duplicated or a patch at full depth and a distant chromosome at 3 reads. **95% of those
measured were in runs of 5 windows or more**, most at 1.2 to 1.5 times the depth. The share of the reads
that are the other copy's was chosen anew in every window, and each choice cost the patch some evidence.
Each share is now a state of its own, held from the patch's start to its end (commit 2cf54f02).

Heterozygotes at SNPs with two alleles, with the real commands:

| | | with the filter | without | gap | in SRS3394598, without |
|---|---|---:|---:|---:|---:|
| all reads | §15 | 58,136 | 65,118 | 6,982 | 40,237 |
| | now | 57,619 | 64,549 | **6,930** | 40,204 |
| 3 reads | §15 | 50,735 | 63,066 | 12,331 | 31,597 |
| | now | 49,696 | 60,653 | **10,957** | 31,450 |

By the test program at 3 reads, 16,094 of the 86,497 heterozygotes that the filter without segments
removes are outside the segments, for 18,132. Of the 4,941, 3,903 are left. 10,966 of all those left are
in groups shorter than a read.

- **What it costs.** SRS3394598, the outbred accession, has 147 fewer heterozygotes at 3 reads and 33 fewer
  at full depth, without the filter. In all the accessions about 110,000 fewer genotypes are called
  homozygous reference at 3 reads, 5 in 1,000, because more of the genome is `./.`. In made-up cohorts
  where 20 of 40 samples share a patch of 60 kb, the other 20 have 7 to 8% of it called on average
  where the copies differ at 2 sites a window, for 4 to 5% before.
- **Checks.** False heterozygotes outside the segments of the six simulated cohorts: 196, 62, 42, 146, 70 and
  62, for 196, 61, 43, 146, 71 and 62. False windows in made-up cohorts without duplications: 0 to 0.6 in
  32,000, as in §15. The whole suite: 6,239 passed, none failed. The new test is of the chain of states
  alone: no made-up cohort was found that the code before gets wrong and this one right.
- **Time**: 11.0 minutes at 3 reads, as before, and 15.3 at full depth, for 14.7; 945 and 911 MiB at most, for
  862 and 741. All the pieces settle at 3 reads with the test program; at full depth two of six do not.
- **A sample whose depth cannot be read** is no longer called duplicated in part. Without depth, a long
  patch with half of the reads looks like a distant chromosome.

**Tried and not kept**: holding also whether the other copy's reads come on top of the sample's own or in
place of them. It left 15,733 outside, 361 fewer, and slow drift of the depth then passed for a
duplication of 64 kb in a test. In one simulated cohort 123 right genotypes were lost.

## 17. Three checks before merging: outbred cohorts, another region, small cohorts (2026-12-28)

Everything up to §16 was measured on inbred cohorts, on the first 30 Mb of tomato chromosome 1, and on 63
or 30 samples. **The module failed the first of these checks, and was corrected** (commits f9693d43 and
0b582160). The numbers below are of the corrected code, with the real commands, unless they say otherwise.

### Outbred cohorts

Two cohorts of 30 were simulated with an inbreeding coefficient of 0, over the same 4 Mb and with the same
duplications as the inbred ones. In one a sample has about 1 heterozygote a kilobase, as a human; in the
other about 4.5. Both also have three blocks from a distant population, of 200 to 500 kb.

Windows called duplicated where the sample has no duplication, of about 230,000, and windows found of the
9,912 that are duplicated, by the test program:

| | reads | false, before | false, now | found, before | found, now |
|---|---:|---:|---:|---:|---:|
| 1 a kilobase | 10 | 3,181 | **213** | 8,620 | 8,790 |
| 4.5 a kilobase | 10 | 28,673 | **477** | 8,700 | 8,654 |

At 3 reads there are now 358 and 114. The code before was not measured there in the same way.

What was wrong:

- **"The sample lacks the place" cost next to nothing at one copy's depth.** That state is for a place whose
  reads all come from copies elsewhere, at any depth. A window a little below one copy's depth cost it a
  factor of two. Once all 30 samples were in it, nobody was left to tell which alleles are common.
- **Not having what others have was paid again at every window.** The share of samples that have something at
  a window was used as the chance that it starts there. A patch does not pay that, so it won by the length of
  the stretch alone, with no more evidence than ordinary genome had.
- **A patch beside a distant chromosome explained any heterozygote.** There are none there now, as inside a
  fixed block since §14.
- **Dense heterozygotes in non-inbred genome left no room for the sample's own variants**, and a patch with
  half of the reads did.

SNP genotypes outside the planted duplications, with the final filter:

| | reads | right heterozygotes, without segments | with | true heterozygotes in a segment, `./.` |
|---|---:|---:|---:|---:|
| 1 a kilobase | 3 | 58,930 | 59,306 | 534 |
| | 10 | 89,104 | 89,081 | 208 |
| | 30 | 91,303 | 91,077 | 203 |
| 4.5 a kilobase | 3 | 232,746 | 235,726 | 177 |
| | 10 | 344,588 | 346,481 | 756 |
| | 30 | 353,299 | 353,904 | 593 |

Inside the duplications of their carriers, false heterozygotes without the final filter fall from 29,573 to
2,352 at 10 reads in the first cohort, and from 30,151 to 2,772 in the second.

### Another region: 60 Mb to the end of chromosome 1

30.9 Mb of the same 63 accessions, on which nothing had been tuned. Heterozygotes at SNPs with two alleles:

| | | with the filter | without | gap | in SRS3394598, without |
|---|---|---:|---:|---:|---:|
| all reads | no segments | 84,054 | 239,206 | 155,152 | 15,716 |
| | segments | 52,351 | 57,686 | **5,335** | 13,618 |
| 3 reads | no segments | 47,890 | 141,586 | 93,696 | 8,964 |
| | segments | 42,059 | 57,606 | **15,547** | 10,450 |

Genotypes called at both depths differ in 13.7 of 10,000 with the filter, for 23.0 without segments; without
the filter, in 14.8 for 55.0. As in the first region, the gap is larger at 3 reads.

### Small cohorts

Two cohorts of 5 accessions and two of 10, over the first 30 Mb; one of each has the outbred accession,
SRS3394598. Heterozygotes in all their samples, without the final filter:

| | all reads, no segments | segments | 3 reads, no segments | segments |
|---|---:|---:|---:|---:|
| 5 | 101,737 | 1,356 | 60,253 | 1,567 |
| 5, with SRS3394598 | 269,554 | 51,911 | 152,288 | 27,611 |
| 10 | 303,335 | 6,640 | 195,912 | 6,551 |
| 10, with SRS3394598 | 228,245 | 46,772 | 147,480 | 33,771 |

**At 3 reads and with the filter on, segments do not lower the heterozygotes of the small cohorts without
SRS3394598**: 1,497 for 1,202 with 5 samples, and 5,358 for 5,275 with 10. Those genotypes do agree better
with the ones that the 63 accessions together give: 9.9 differences in 10,000 for 11.9, and 5.9 for 10.3.

**SRS3394598 at 3 reads among 5 samples loses heterozygotes**: 20,988 with segments and 23,588 without, for
about 31,400 in the cohort of 63. Before the correction 774 of 39,987 were in a segment; most of the rest is
lost with or without segments. In the cohort of 10 with it, the 3-read genotypes agree less with those of the
63 accessions: 28.6 differences in 10,000 for 21.3 without segments. Before the correction, 924 of its 4,499
alternative homozygotes were called heterozygous there, for 201 without segments. Its inbred segments are not
trusted in that cohort, so one coefficient serves its whole genome. That it is the cause was not tested.

### What the correction costs in the first region

| | | with the filter | without | gap | in SRS3394598, without |
|---|---|---:|---:|---:|---:|
| all reads | §16 | 57,619 | 64,549 | 6,930 | 40,204 |
| | now | 60,071 | 66,710 | **6,639** | 40,190 |
| 3 reads | §16 | 49,696 | 60,653 | 10,957 | 31,450 |
| | now | 51,662 | 65,377 | **13,715** | 31,727 |

2,161 more heterozygotes without the filter at full depth and 4,724 more at 3 reads, 3% and 8%. The segments
cover 3% and 4% fewer windows. The losses are spread out: the 10 places of 20 kb that gain most have 1,508 and
1,544 of them. Many are the ends of a duplication, or patches of 1 to 5 windows that many accessions share. The
correction was not tuned against them.

- **Inbred simulated cohorts**: false heterozygotes outside the segments are 215, 69, 53, 146, 71 and 62, for
  214, 69, 46, 146, 70 and 62. In the newer cohorts, false windows go from 170, 33 and 92 to 31, 8 and 63 at 3,
  10 and 30 reads.
- **Tests**: 6,240 passed, none failed. One is new, of a diverse outbred cohort with a block, and fails on
  the code of §16. The one of a place that samples lack now has the depths seen in the tomato: before, its
  windows all had exactly one copy's.

### What is not known

- **The outbred cohorts are simulated**, and their variants are independent but for small clusters. Real ones
  have longer shared haplotypes. The only real outbred sample measured is SRS3394598.
- **Fewer than 5 samples** give no inbred segments, as before.

## 18. What the differences inside repeats would add (2026-12-28)

The segment summary has the depth inside tandem repeats (STR segments and bundles of the repeat
catalogue) and no counts of alleles (§12). Adding them needs a new version of the psp. **It would reach
too little to be worth it.**

Measured on the called genotypes of the 63 tomato accessions, chromosome 1, 0–30 Mb, with the code
merged into `principled`. Genotypes at repeats stand in for the counts the summary would keep.

**A repeat is good evidence, and there are few.** Calls made without segments, inside and outside each
accession's own duplicated segments:

| | all reads | 3 reads |
|---|---:|---:|
| repeats called heterozygous inside duplicated segments | 20,531 of 77,911 (26%) | 7,286 of 46,026 (16%) |
| repeats called heterozygous outside | 6,403 of 893,575 (0.7%) | 2,337 of 717,532 (0.3%) |
| SNP and indel heterozygotes inside duplicated segments | 2,082,506 | 1,213,359 |
| heterozygous repeats for each 100 of those | 1.0 | 0.6 |

**Few of the heterozygotes that are left have such a repeat beside them.** SNPs with two alleles, calls
with segments, the ones the final filter removes included. SRS3394598, the outbred accession, is left
out: its 40,102 heterozygotes with all reads and 31,721 at 3 reads are mostly expected to be real.

| in the other 62 accessions | all reads | 3 reads |
|---|---:|---:|
| SNP heterozygotes left | 30,139 | 37,044 |
| with a heterozygous repeat within 750 bases | 3,537 (12%) | 2,225 (6%) |
| ... and at most 5 SNP or indel heterozygotes there, itself included | 895 (3%) | 356 (1%) |
| of those the final filter removes, with a heterozygous repeat within 750 bases | 459 of 10,216 (4%) | 532 of 16,809 (3%) |

The third row is where a repeat could change the decision. In the rest of the second row the accession
already has 6 or more heterozygotes in those 1,500 bases, and the segment was still not found: what is
missing there is not one more position.

**The heterozygotes at repeats themselves are few too**: 5,036 with all reads, of which the final filter
removes 94, and 2,018 at 3 reads, of which it removes 23.

**What this does not say.** A repeat where the copies differ but the caller wrote a homozygote is not
counted, so the summary's own counts could show somewhat more. The figures are of tomato, where the
true heterozygotes are few; no other species was measured.

Scripts: `scripts/segment_detection/repeat_evidence.py` and `repeat_evidence_beside_snps.py`.

## 19. Genotype refinement together with the segments (2026-12-28)

`--refine-genotypes` re-calls each sample from the samples it shares stretches of chromosome with, and
writes genotypes where a sample had no reads. pvc refuses it together with `--segments`, because the
`./.` of a duplicated segment look to it like places without reads (plan §7).

**With a small change the two work together, and the refusal can go.** On branch
`refine-with-segments` a sample is left out of the records that touch one of its own duplicated
segments: its genotype stays as calling wrote it, its walk reads nothing there, and no other sample
copies it there. Refinement already treated a column without numbers that way.

Four arms of the calling step, on the same psps and fits: segments alone; both, with the change;
both, with refinement free to fill the `./.`; and refinement without segments. Sites the final filter
keeps.

### Inside the duplicated segments

Genotypes in the carriers' own segments, simulated cohorts of 30, 3 reads:

| cohort | arm | right variant | false heterozygote | false homozygote |
|---|---|---:|---:|---:|
| second inbred | with the change | 0 | 0 | 0 |
| | free to fill | 199 | 0 | 265 |
| outbred, 1 heterozygote a kilobase | with the change | 0 | 0 | 0 |
| | free to fill | 226 | 1,037 | 6 |
| outbred, 4.5 a kilobase | with the change | 0 | 0 | 0 |
| | free to fill | 319 | 168 | 10 |

At 3 and at 10 reads, in all four cohorts, the arm with the change has inside the segments exactly
the counts of segments alone. **Filling is not worth having**: in the second inbred cohort and the
first outbred one, more of the variants it writes are wrong than right.

In the tomato (63 accessions, chromosome 1, 0–30 Mb), refinement free to fill would write a genotype
at 1.13 million of the 1.92 million SNP genotypes left `./.` there with all reads, and at 0.72 of 1.27
million at 3 reads. With the change it writes none.

### Outside them

Simulated, 3 reads, everything outside duplications:

| cohort | | segments alone | both | refinement alone |
|---|---|---:|---:|---:|
| first inbred | right variants | 135,133 | 152,415 | 152,415 |
| | false heterozygotes | 75 | 213 | 220 |
| second inbred | right variants | 92,372 | 100,527 | 91,029 |
| | false heterozygotes | 41 | 128 | 198 |
| outbred, 1 a kilobase | right variants | 205,781 | 221,368 | 215,209 |
| | false heterozygotes | 2,036 | 5,766 | 5,513 |
| outbred, 4.5 a kilobase | right variants | 742,616 | 757,358 | 750,128 |
| | false heterozygotes | 13,460 | 23,147 | 19,250 |

- **Both together have as many right variants as refinement alone, or more**, in every cohort at 3 and
  at 10 reads: 9,498 more in the second inbred one at 3 reads.
- **Refinement adds false heterozygotes in shallow data, with segments or without.** In the outbred
  cohorts both together have 5% and 20% more of them than refinement alone, at 3% and 1% more right
  variants. At 10 reads the numbers are small: 254 with segments alone, 455 with both and 436 with
  refinement alone in the first outbred cohort.
- **In the part of a duplication the detection missed**, at 3 reads, both together have 4,431 false
  heterozygotes in the first outbred cohort for 3,504 with segments alone, and 4,828 for 4,302 in the
  second.

Tomato, SNPs outside the accession's own segments, SRS3394598 left out:

| | all reads, segments alone | both | 3 reads, segments alone | both |
|---|---:|---:|---:|---:|
| heterozygotes | 19,980 | 22,132 | 20,248 | 29,717 |
| `./.` | 170,466 | 56,523 | 2,192,213 | 103,153 |

At 3 reads refinement writes 2.09 million genotypes more, and 9,469 more of them are heterozygotes.
There is no truth to say how many are false, and refinement without segments was not run on the tomato,
so how much of the rise is refinement's own is not measured there.

### Finished since (2026-12-29)

- `pvc resume-calling` keeps the segments: a run stopped in its writing pass and resumed writes the
  records an unbroken run writes, the carriers still `./.` (one new end-to-end test).
- The measurement's switch (`PVC_TEST_REFINE_FILLS`) is out. The arm *free to fill* in the script
  below ran with commit f12041cc and cannot be run with later ones.

Scripts: `scripts/segment_detection/refine_with_segments_{run.sh,score.py,tomato.py}`.

## 20. False duplications in very shallow cohorts (2026-12-30)

The accuracy benchmarks include a simulated F2: 100 samples at 1 read, 408 Mb of genome over all
samples, with no duplication planted. **The detection merged on 2026-12-28 called 167 Mb of it
duplicated, 41%.** With refinement on, right SNP genotypes fell from 102,861 without segments to
80,749 with them. Now it calls 0.75 Mb, and segments no longer harm that cohort.

### What was wrong

1. **Depth** (74269fd4). The summary keeps reads per *covered* base. At 1 read a sample with three
   copies shows 1.22 times the normal value, not 1.5, and the model expected 1.5.
2. **The same reads counted twice** (74269fd4). The number of samples already called duplicated at a
   place and the joint evidence of all samples were added. Now the larger of the two is taken.
3. **The extra copy's allele** (74269fd4). It could only be the allele of the sample's own
   chromosome. Now it may be any allele, at the cohort's frequencies.
4. **The coverage model of the final filter** (3c70e1c8). At very low depth the windows with depth 1
   can fall in two bins, and the model kept one of them. One copy was then taken as 1.02 reads. This
   part is also used without segments.
5. **How much the copies differ at a place.** These corrections lost real duplications in the tomato at
   3 reads: the 205 kb block at 6.0 Mb went from 62% found to 46%. The model expected in every
   place the cohort's mean, 8.6 differences in 100 bases, and that block has 0.7. Now each carrier
   expects what the other carriers show there (6960d741).
6. **Who pays for a place without differences** (e9bad67c). See the next part.

### An error the totals hid

With 6960d741 the tomato's heterozygotes at 3 reads fell from 51,662 to 44,774, which looked like
false heterozygotes gone. **The fall was in one accession, SRS3394598, the outbred one**: 6.8 Mb of it
were called duplicated, for 2.2 Mb before. Of the 7,830 heterozygotes it lost, 6,898 are also
heterozygous with all reads.

Small doubts about the 62 accessions that carry nothing, or one to four others called there, were
enough to tell the model "the copies here do not differ", and then SRS3394598 could be called
duplicated without showing any difference. Now the N carriers of a place share the price: each pays 1/N of the
price at the cohort's mean, and an accession on its own pays all of it.

**Always look at SRS3394598 apart from the other 62 accessions.** No simulated cohort has one outbred
sample among inbred ones, so no test there covers this case.

### Simulated cohorts

*Merged* is the detection of 2026-12-28. Carriers found of those planted, and sequence falsely called
duplicated:

| | merged | now |
|---|---:|---:|
| F2, 1 read: false | 167 Mb | 0.75 Mb |
| inbred: carriers, of 1,566 | 1,558 | 1,558 |
| inbred: false | 135 kb | 57 kb |
| outbred, 10 to 30 reads: carriers, of 648 | 591 | 592 |
| outbred, 10 to 30 reads: false | 740 kb | 788 kb |
| outbred, 3 reads: carriers, of 324 | 240 | **220** |
| outbred, 3 reads: false | 359 kb | 127 kb |

Genotypes of the F2 with refinement on:

| | without segments | segments, merged | segments, now |
|---|---:|---:|---:|
| SNP, right | 102,861 | 80,749 | 102,936 |
| SNP, wrong | 728 | 1,253 | 679 |
| SNP, `./.` | 2,811 | 24,398 | 2,985 |
| STR, right | 133,905 | 67,438 | 133,569 |
| STR, wrong | 954 | 5,357 | 899 |
| STR, `./.` | 5,641 | 68,305 | 6,132 |
| indel, right | 10,581 | 8,358 | 10,564 |
| indel, wrong | 117 | 238 | 104 |
| indel, `./.` | 302 | 2,404 | 332 |

### Tomato, 63 accessions, 0-30 Mb, with the real commands

SNPs with two alleles, whole cohort:

| | all reads, merged | now | 3 reads, merged | now |
|---|---:|---:|---:|---:|
| duplicated, Mb over all accessions | 152.0 | 153.4 | 120.9 | 120.5 |
| heterozygotes with the final filter | 60,071 | 58,524 | 51,662 | 51,567 |
| heterozygotes without it | 70,416 | 68,575 | 68,863 | **72,757** |
| what the filter still removes | 10,345 | 10,051 | 17,201 | **21,190** |
| genotypes that differ between depths, in 10,000 | | | 10.9 | 10.7 |

**In the tomato the calls are about as good as before, not better.** At 3 reads the final filter has
3,989 more heterozygotes left to remove.

SRS3394598 has 39,939 to 40,091 heterozygotes with all reads, depending on the version. Against the
table of 40,091, at 3 reads 27,376 of them were heterozygous with the merged detection, 20,857
with 6960d741 and **26,667 now, 709 fewer than merged**. It has 2.5 Mb called duplicated, for 2.2 Mb;
0.42 Mb of the 0.52 Mb new are not called with all reads.

In the other 62 accessions at 3 reads, 3,961 heterozygotes agree with all reads for 3,916 before, and
16,878 do not for 16,332.

### Without segments

Of these corrections only the coverage model (3c70e1c8) is used without segments. The same F2 called
again without them has an identical fit, and with refinement 102,836 right SNP genotypes for 102,861,
683 wrong for 728, 134,067 right STR genotypes for 133,905 and 955 wrong for 954. Between one and
four records appear or disappear, of about 2,650.

The accuracy benchmarks of humans, stutter and inbreeding ran with 1deb25cb, before the corrections:
their 14,536 results are identical to those of `principled` (59f86354). They use no segments.

### Found, not fixed: with segments, the final filter drops real one-base repeats

Simulated cohort `natural_F0`: 400 outbred samples at 2 to 30 reads, no duplication planted. With
the merged detection and refinement on, wrong STR genotypes go from 8,327 without segments to 10,798
with them, and from 330 to 947 in the samples at 30 reads. The final filter drops 43 records with
segments and none without, and every carrier of a dropped variant then counts as wrong. The new
detection leaves almost no false duplication in this cohort (0.04 Mb for 3.45), but the filter still
marks 23 records in half of the genome.

**The cause is stutter.** At chr1:65485, a run of 18 Gs, about one read in five shows another length
in nearly every sample. The filter allows 1 read in 100 to disagree with a genotype, and reads the
rest as an extra copy. Without segments the samples with only the variant allele rule that out. With
segments one-copy samples may carry either allele (§10), and nothing rules it out any more. **This
is in `principled` since the segments were merged.**

Checked with the inputs the filter reads at the 30 records of chr1 that score above 0. Computed again
outside pvc, all 30 scores come out as pvc's. With the share of other-length reads of each repeat in
place of 1 in 100, the 11 records it drops go from 7.8-37.1 to between -8.0 and -2.7; the cut is at
5.95. That share was estimated from the same reads; a correction would use the stutter rate pvc has
already fitted for the repeat, passed to the filter with the record.

### Limits

- Outbred cohorts at 3 reads lose 20 carriers of 324 against the merged detection.
- The 4.5 kb at 11.0575-11.062 Mb, almost at normal depth, are lost at 3 reads: 79% of the
  block around them is found, for 90% before.
- One false place at normal depth in the second outbred cohort at 10 reads, 2.746-2.755 Mb.
- Two tests were loosened: `a_patch_over_a_common_variant_is_found_at_three_reads`, and
  `a_repeat_family_most_samples_have_is_duplicated`, which now accepts one window more than the 60
  planted.
- Letting carriers teach the allele frequencies was tried twice and made 3 reads much worse.

Scripts: `scripts/segment_detection/tomato_arms.py`,
`scripts/segment_detection/tomato_hets_against_full_depth.py`.

## 21. Corrections after the code review (2026-12-31)

The review of the detection (`reviews/segments_detection_2026-12-31.md`) found formulas that were wrong. They are corrected because they were wrong; the results of the detection change little, except in very shallow cohorts.

- **How often copies differ at a place** was the differences the other carriers show in a whole window, divided by the bases this sample covers there. It is now divided by the bases where they could have shown one, uncovered bases left out.
- **Positions with alternative reads in one sample only** were scaled as if their evidence grew in proportion to how often copies differ; a strong position could count six times too much. They are now computed at the rate of each round.
- **Samples without reads** made a place that other samples lack look normal, since they are empty everywhere.
- **Smaller ones**: probabilities that never went down to 0 between rounds; a diversity that counted uncovered bases; rates fitted on 20 pieces however short the contigs; a wrong reference accepted without a word; ten states nothing could reach.

Carriers found of 162 and false bases of 120 Mb in the simulated cohorts of 30 samples. The tomato block at 3 reads is compared with the 71,885 windows called with all the reads.

| | before (56fc292c) | now |
|---|---:|---:|
| outbred `outlow`, 3 reads | 121; 102,504 | **113**; 104,844 |
| outbred `outhigh`, 3 reads | 99; 24,972 | 102; **36,145** |
| `outlow`, 10 reads | 136; 132,162 | 137; 128,291 |
| `outhigh`, 10 reads | 143; 372,462 | 143; 376,000 |
| inbred `new`, 3 reads | 162; 11,002 | 162; 10,002 |
| F2 at 1 read, 102 samples: Mb falsely duplicated | 0.75 | **0.43** |
| tomato: windows confirmed by all the reads; others | 60,682; 3,943 | 61,396; **5,594** |
| the outbred accession SRS3394598: same | 1,325; 88 | 1,432; 217 |

**Worse than before**: 8 carriers fewer in `outlow` at 3 reads, all in two places (one of 5 kb goes from 6 of 20 carriers to none), and 1,651 more tomato windows that all the reads do not confirm, for 714 more that they do. Most of those are single windows called patches of another copy's reads.

**Effect on the genotypes.** The 30 samples of `outlow` and `new` at 3 reads, with the segments of each version; fitted and called with one binary (56fc292c), without refinement, SNPs and indels against the simulated truth:

| | | variant genotypes right | wrong | of these, false heterozygotes | `./.` |
|---|---|---:|---:|---:|---:|
| `outlow` | segments of 56fc292c | 204,685 | 54,838 | 4,195 | 56,906 |
| | segments now | 204,429 | 54,991 | 4,055 | 56,523 |
| `new` | segments of 56fc292c | 92,463 | 6,416 | 53 | 40,580 |
| | segments now | 92,467 | 6,418 | 55 | 40,577 |

In `outlow`, 256 fewer right genotypes (1 in 800), 349 more variants missed and 140 fewer false heterozygotes. 44 sites are no longer in the calls and 5 are new, of 19,386; 24 of the changed ones are in the two places that lost carriers: most likely because, with no carrier known there, the final filter drops the site for all samples (not traced). In `new` nothing changes but a handful of genotypes.

**Still open** (`doc/devel/todo.md`, topic 20): two errors that partly cancel and must be corrected together, one against duplications at every variant and one in favour of them where many positions are seen in one sample only; and a detection that has not settled after its 30 rounds in the tomato. Genomes in contigs shorter than about 10 kb: see the limits in `ng/spec/segments_file.md`.

## 22. After the review: the corrections together (2026-12-31)

Branch `segments-review`: the corrections of how segments are used
([review](reviews/segments_use_2026-12-31.md)), of how they are found
([review](reviews/segments_detection_2026-12-31.md)), and of the final filter, which took stutter for an extra copy
([report](filter_stutter_2026-12-31.md)). STR genotypes at the variants of the truth, in samples with reads there.

**400 outbred samples** (`natural_F0`, 100 each at about 2, 5, 10 and 30 reads). Segments and parameters of e9bad67c,
whose detection is that of `principled` before the review; its fit converged after 25 h on 14 threads.

| | without segments | with, e9bad67c | with, all corrections |
|---|---:|---:|---:|
| records that pass the filter | 6,484 | 6,432 | 6,478 |
| STR right | 1,247,825 | 1,249,119 | 1,250,628 |
| STR wrong | 113,389 | 112,094 | 110,562 |
| SNP right | 1,005,202 | 1,005,682 | 1,005,682 |
| SNP wrong | 18,903 | 18,319 | 18,319 |
| STR wrong, with refinement | 8,159 | 10,836 | 8,403 |
| SNP wrong, with refinement | 1,498 | 1,484 | 1,534 |

**400 inbred samples** (`natural_F0.9`). Segments and parameters of the older detection (1deb25cb); one of the two fits,
at least, did not converge. The same cohort with the corrected detection is further down.

| | without segments | with, 1deb25cb | with, all corrections |
|---|---:|---:|---:|
| records that pass the filter | 6,215 | 5,920 | 6,264 |
| STR right | 1,310,875 | 1,279,091 | 1,310,995 |
| STR wrong | 24,056 | 54,922 | 22,820 |
| STR `./.` | 2,600 | 3,907 | 4,105 |
| STR right, with refinement | 1,332,464 | 1,296,427 | 1,332,071 |
| STR wrong, with refinement | 4,232 | 39,024 | 3,513 |

**Before the correction, segments made 302 records of the inbred cohort disappear; now 4 do.** The 20 that were looked
at are repeats. The defect was seven times larger here than in the outbred cohort.

**The inbred cohort whole with all the corrections (2027-01-01)**: detection, fit (9 h 42 min on 14 threads) and calling.
No duplications are simulated in it. The older detection marked 2.04 Mb as duplicated over the 400 samples; the corrected
one marks 1,497 bases.

| | without segments | with segments | without, refinement | with, refinement |
|---|---:|---:|---:|---:|
| records that pass the filter | 6,215 | 6,264 | 6,215 | 6,264 |
| STR right | 1,310,875 | 1,312,504 | 1,332,464 | 1,333,566 |
| STR wrong | 24,056 | 22,805 | 4,232 | 3,520 |
| STR `./.` | 2,600 | 2,611 | 835 | 832 |
| SNP right | 939,873 | 940,039 | 941,478 | 941,488 |
| SNP wrong | 2,140 | 1,974 | 631 | 620 |
| SNP `./.` | 96 | 96 | 0 | 1 |

Calls without segments are those of 1deb25cb, whose filter does not know of stutter; part of the difference at STRs may be
the filter's.

**Detection, fit and calling, each with its own version**, `principled` (56fc292c) against `segments-review`:

| variant genotypes | right, before → after | wrong, before → after |
|---|---:|---:|
| F2, 102 samples at about 1 read, SNP | 46,732 → 46,720 | 16,937 → 16,976 |
| the same, indel and STR | 63,936 → 63,975 | 33,032 → 33,116 |
| `outlow`, 30 outbred samples at 3 reads, SNP | 149,875 → 149,753 | 38,499 → 38,565 |
| the same, indel and STR | 54,810 → 54,676 | 16,339 → 16,426 |

(Wrong includes variants called reference.) In the tomato (63 accessions, 4 Mb, 3 reads) 22,138 genotypes of
3.61 million become `./.` and 7,810 stop being so. Half of the new ones, 11,129, are in windows that are duplicated with
all the reads too; the other 11,009 are the price of the extra windows that are not confirmed. The filter drops 2,598
records for 3,516.

**So**: the corrections of the filter and of the segments' edges are what matters. Those of the detection
make it right by its own formulas, and change the genotypes little in either direction.

### Tomato, chromosome 1, 63 accessions, whole commands (2027-01-01)

The code before the review (e9bad67c) and the merged code (08474623), each with its own segments, fit and
calls. Heterozygotes at SNPs with two alleles that pass every filter. One found at 3 reads is *confirmed*
when the same accession is heterozygous with all reads (merged code) outside its duplicated segments there.

| | 0–30 Mb, before | 0–30 Mb, merged | 60 Mb to the end, before | 60 Mb to the end, merged |
|---|---:|---:|---:|---:|
| heterozygotes, all reads | 58,524 | 58,212 | 51,931 | 51,247 |
| heterozygotes, 3 reads | 51,567 | 50,334 | 39,649 | 40,480 |
| of them confirmed | 30,450 | 30,004 | 24,847 | 24,833 |
| of them not confirmed | 21,117 | 20,330 | 14,802 | 15,647 |
| SRS3394598, all reads | 39,939 | 39,889 | 13,575 | 13,529 |
| SRS3394598, 3 reads | 30,728 | 30,345 | 10,272 | 10,344 |
| genotypes that differ between 3 reads and all, in 10,000 called at both | 10.7 | 10.2 | 13.6 | 13.5 |
| duplicated, Mb over all accessions, all reads | 153.4 | 158.6 | 71.4 | 74.4 |

The two versions are nearly equal here. At 3 reads the merged code is better in the first region (787 fewer
unconfirmed, 446 fewer confirmed) and worse in the second (845 more unconfirmed, 14 fewer confirmed), where
most of the added ones are in segments duplicated with all reads.
