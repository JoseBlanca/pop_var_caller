# What can make a genotype wrong

A genotype is not read off the sequencer: it is inferred from reads, and the reads are an imperfect
record of the sample's DNA. Some reads carry errors made by the sequencer or the PCR. Some come
from another place in the genome, or from another individual. And the caller also needs to know
what to expect before it sees a sample's reads: how common each allele is and how inbred the sample
is. When that expectation is wrong, genotypes are wrong too.

This page lists the problems a variant caller has to deal with, and for each one:

- what it is, and what it looks like in the reads;
- which kind of genotype error it causes;
- when it matters most: at which depth, in which cohorts, in which organisms;
- what pvc does about it today, and what it does not do.

[Methods](methods.md) gives the models in full; this page links to it rather than repeating it.

## Terms used on this page

- **False heterozygote**: a sample called heterozygous at a site where it is homozygous.
- **Missed heterozygote**: a heterozygous sample called homozygous.
- **False variant**: a site written as variable where no sample carries an alternative allele.
- **Wrong allele length**: at an STR, a sample called with a number of repeat units it does not
  carry.
- **Allele balance**: the share of a sample's reads at a site that show the alternative allele.
  A heterozygote in single-copy sequence is expected near one half.
- **Prior**: what pvc expects of a sample's genotype before it looks at that sample's reads. It is
  built from the allele frequencies in the rest of the cohort and from the sample's inbreeding
  coefficient ([Methods § 8](methods.md#8-calling)). The reads then move the call away from the
  prior; where there are few reads, the prior decides much of the call.
- **Read group**: one `@RG` line of the alignment header, usually one library sequenced on one
  lane. Several of pvc's error rates are estimated per read group.
- **Phred quality**: an error probability written as a whole number. Phred 20 is 1 error in 100,
  Phred 30 is 1 in 1,000.
- **STR path** and **generic path**: pvc calls short tandem repeats (STRs) as whole repeat
  sequences, on the STR path, and SNPs and indels everywhere else, on the generic path
  ([Methods § 4](methods.md#4-region-types-and-their-read-models)). A run of 8 or more identical
  bases counts as an STR by default.
- **Parameters file**: the numbers `estimate-parameters` measures on the cohort and calling uses
  as priors ([Estimated parameters](parameters.md)). Most of what pvc does about the problems
  below depends on it; with `--defaults`, built-in values are used instead.

## Summary

| Problem | What it mostly causes | What pvc does | Option |
|---|---|---|---|
| Sequencing errors | false heterozygotes and false variants | uses each read's base and mapping quality, corrected per read group; three QUAL penalties for artifacts | `--low-base-quality-weight` |
| Misread after a run of one base | false variants beside homopolymers | an extra error rate per read group, on the STR path only | none |
| STR stutter | false heterozygotes and wrong allele lengths at STRs | a stutter model fitted per class of repeat, with a factor per read group | none |
| Hidden duplications | false heterozygotes in every sample that carries the extra copy | a site filter that weighs depth and allele balance; it also removes heterozygous calls whose variant reads share another difference from the reference | `--hidden-dup-fdr`, `--hidden-dup-tag`, `--hidden-dup-window`, `--max-depth` |
| Copies elsewhere in the reference | false variants from reads placed on the wrong copy | drops reads of mapping quality below 20; a read is never trusted more than its mapping quality | none |
| Misalignments | false SNPs beside indels and in repeats; missed indels; reads counted for the reference that did not reach the variant | moves indels to one position; lowers the quality of mismatches a shifted alignment explains; uses some soft-clipped bases; realigns reads at STRs | none |
| Contamination | false heterozygotes, mostly in inbred samples | a contamination share per read group, off by default | `estimate-parameters --sequencing-batches` |
| Population structure | missed heterozygotes in outbred samples; some false ones | nothing in calling; the contamination estimate allows for it | none |
| Wrong inbreeding coefficient | false heterozygotes if set too low, missed ones if too high | estimates each sample's coefficient from the cohort | `estimate-parameters --inbreeding` |

## 1. Sequencing errors

**What it is.** The sequencer sometimes reads the wrong base. With each base it reports a quality
that states how likely that base is to be wrong. Those qualities are often optimistic: a library
makes more errors than its qualities claim, and libraries differ in how many more. The sequencer, and the PCR before it,
can also add or skip a base, which shows as a short insertion or deletion in the read.

**What it looks like.** A few reads at a site show a base the others do not, usually with low
base quality. A random error lands in different reads at different places, so it rarely repeats at
one site. Some errors do repeat: the same base misread in many reads, often late in the read, or
in reads of one strand only.

**The genotype error it causes.** A false heterozygote, or a false variant when the errors repeat
in several samples. At about 3 reads a position, one wrong read out of three can look like the
second allele of a heterozygote. At hundreds of reads, random errors are diluted, but errors that
repeat at one site are not: they grow with depth.

**What pvc does.**

- Each read's chance of being wrong at a site comes from its qualities: the error its base quality
  states or the one its mapping quality states, whichever is larger
  ([Methods § 2](methods.md#2-read-filters-and-read-fixes)).
- **Base qualities are recalibrated per read group.** `estimate-parameters` measures how many
  times more errors each read group makes than its qualities claim, and calling multiplies every
  read's error by that factor. It needs no list of known variants. With `--defaults` the factor is
  2, chosen on three human Illumina genomes.
- An indel error is charged the read's own error, without the factor, because the factor is
  measured on substitutions.
- Where the two mates of a pair overlap, they count once, not as two independent reads. Bases read
  past the end of a short fragment, into the adaptor, are ignored. Reads where more than 1 base in
  10 disagrees with the reference are dropped ([Preparing the inputs](inputs.md#read-filters)).
- An allele is considered only if some sample shows it in at least 2 reads and at least 10% of
  its reads ([Methods § 5](methods.md#5-candidate-alleles)).
- QUAL, the site's quality score in the VCF, is lowered by three tests for errors that repeat at one site: too few alternative reads for
  the genotypes called (`ABPEN`), alternative reads on one strand or at one end of the reads
  (`SPPEN`), and alternative reads with mostly low base quality (`BQPEN`, weighted by
  `--low-base-quality-weight`). See [The VCF § The three penalties](vcf.md#the-three-penalties).

**Limits.** The correction is one number per read group. It does not depend on the reported
quality, the position in the read or the surrounding sequence, as GATK's base-quality
recalibration does. pvc does not estimate an indel error rate of its own: an indel error is priced
only by the read's base quality. Reads the mapper aligned wrongly are a separate problem, in
section 6. `SPPEN` and `BQPEN` are not charged at 3 alternative reads or fewer, where they
cannot tell an artifact from a variant, so at low depth they do little.

## 2. Misreads just after a run of one base

**What it is.** After the sequencer reads through a long run of one base, such as `AAAAAAAAAA`, it
misreads the next base more often than its quality says, most often as one more base of the run.
The 20 bases after the run are misread somewhat more often too. Only reads sequenced through the
run are affected: reads that reach the same bases from the other side, on the other strand, are
not.

**What it looks like.** At the base after a run, reads of one strand show the run's base, and
reads of the other strand do not.

**The genotype error it causes.** A false heterozygote or a false variant beside a homopolymer. At
an STR, the run can look one base longer than it is, which gives a wrong allele length.

**What pvc does.** `estimate-parameters` measures, per read group, how much more often reads
sequenced through a run of 8 or more bases misread the bases after it than reads that reached
those bases from the other side. A true variant shows in both groups of reads and a misread in one
only, so the difference needs no known variants. On the STR path, calling adds that extra error to
the reads sequenced through the run. Where the fit has too few reads, a built-in table is used. On
the human sample HG002 at 30×, chromosome 20, with fitted parameters, this cut false calls inside
STRs from 118 to 100.

**Limits.** This correction acts on the STR path only. A SNP in the sequence beside a repeat is
called on the generic path, where the extra error is not charged; there, only the strand and
low-quality penalties of section 1 can catch it, and only from 4 alternative reads up. Runs shorter
than 8 bases get no correction.

## 3. STR stutter

**What it is.** When a repeat is copied, by the PCR of library preparation or in the cell, the
polymerase can slip and the copy gains or loses whole repeat units. A sample carrying 12 copies of
`AC` gives reads with 12 copies, and also some with 11 or 13.

**What it looks like.** At an STR, a spread of read lengths around each true allele, mostly one
unit shorter or longer. It is much stronger in PCR libraries than in PCR-free ones, and differs
between kinds of repeat and between libraries.

**The genotype error it causes.** A false heterozygote, when stutter reads are taken for a second
allele, and a wrong allele length. A caller without a stutter model calls more of these the deeper
the data are, because more stutter reads pass its thresholds.

**What pvc does.** pvc calls an STR as one locus whose alleles are whole repeat sequences, and
models stutter explicitly: how many reads slip, in which direction, and how quickly longer slips
become rarer ([Methods § The STR path and stutter](methods.md#the-str-path-and-stutter)).

- `estimate-parameters` fits the stutter rates per class of repeat (unit length × number of
  copies), with a factor per read group and unit length, because libraries stutter differently.
  It works with one sample too, because reads are pooled over all the repeats of a class.
- Repeats that are interrupted, or whose depth suggests a hidden duplication (section 4), are left
  out of the stutter fit, so they do not inflate it.
- A read that fits no candidate allele gets a small fixed weight, so one odd read cannot pull a
  genotype far.
- With `--defaults`, pvc uses HipSTR's built-in stutter rates.

On simulated STRs with PCR stutter, 50 samples at 30×, GATK and freebayes called a variant at about
120 of every 1,000 reference genotypes and pvc at 1 ([Accuracy § Simulated STRs](accuracy.md#simulated-strs)).

**Limits.** Slips by part of a unit are not estimated: their rate is fixed at one twentieth of the
fitted whole-unit rate. Repeats longer than 100 bases (satellites) are not called at all, because
short reads cannot span them. With `--generic-path-only`, repeats are called as ordinary indels
with no stutter model.

## 4. Hidden duplications

**What it is.** A stretch of sequence present in two or more copies in the sample but only once in
the reference. The copies may have arisen after the reference's lineage split off, or the
reference assembly may have collapsed them into one. The reads of every copy map to the one
place the reference has.

**What it looks like.** Every difference between the copies looks like a heterozygous site. The
carriers have more reads there than elsewhere, in proportion to the number of copies, and show the
other allele in a fixed share of their reads, such as one half for two copies. No carrier is ever
homozygous for it. Each read is correct, so nothing in the reads themselves is wrong.

**The genotype error it causes.** A false heterozygote, in every sample that carries the extra
copy, often at many neighbouring sites. It is most visible in inbred lines, where real
heterozygotes are rare. It matters in any organism whose individuals differ in copy number, at any
depth: more reads do not make it go away.

**What pvc does.** For every called site, a filter compares two explanations of the reads: a real
variant in single-copy sequence, and a hidden duplication that raises the carriers' depth and fixes
their allele balance ([Methods § 10](methods.md#10-site-filters)). Each sample's one-copy depth is
measured from its own reads, corrected for GC content. pvc estimates how common hidden duplications
are, genome-wide and in windows of 50 kb, because they cluster, and removes sites until 1 in 100 of
the removed sites is expected to be a true variant.

- `--hidden-dup-fdr` sets that share; `0` turns the filter off.
- `--hidden-dup-tag` keeps the removed sites and marks them `hiddenDup` instead.
- `--hidden-dup-window` sets the window; `0` uses one genome-wide rate.
- **A heterozygous call whose variant reads share another difference is removed.** Reads from
  another copy carry that copy's own differences from the reference, at other positions nearby;
  the reads of a real variant do not. Where two of a sample's read pairs that show the variant
  also show the same difference within 800 bases, at a position where pvc calls no variant, the
  call was probably made by reads of another copy. pvc removes such a record when the filter
  above gives it a probability of at least 1 in 1,000 of being a hidden duplication, and at
  least a quarter of the heterozygous samples it can judge there show such a shared difference
  ([Methods § 10](methods.md#10-site-filters)). This shared-difference rule is on by default and
  has no option of its own: `--hidden-dup-tag` keeps these records too, marked `foreignDiff`, and
  `--hidden-dup-fdr 0` turns it off with the filter. It does not judge STR records. On the human
  sample HG002, chromosomes 19 to 22, with the built-in parameters, it removed 192 of the 865
  false heterozygous SNP calls and 7 of the 141,851 true ones at 30×, and 89 of 2,148 false and
  9 of 128,817 true at about 10×. At about 3×, 14 of 1,373 false and 6 of 43,222 true. In 63
  tomato accessions over 8 Mb, with parameters estimated, it removed 538 of 180,627 records at
  about 11 reads a sample, and 465 of 162,585 at about 3; there is no truth to score these.
- A locus where any read group is deeper than `--max-depth` (1,000 reads) is not called, because
  depth that high usually means many collapsed copies.
- The parameter fit has a class of its own for duplicated positions, so they are not counted as
  ordinary heterozygous sites when the inbreeding coefficients and allele frequencies are
  estimated. The stutter fit leaves out repeats that look duplicated.

**Limits.** At low depth one site's depth is noisy, so the filter has less power: a two-copy site
and a one-copy site are hard to tell apart from 3 reads. The shared-difference rule needs two read
pairs of one sample to show the variant and the same other difference, which at about 3× is rare. It
also misses a duplication where pvc calls every difference between the copies as a variant. The filter removes
whole sites; it does not correct a genotype.

## 5. Copies the reference has elsewhere

**What it is.** The reference itself holds two similar copies of a sequence: a gene family, a
transposon, a segmental duplication. A read from one copy can be placed on the other, especially
where the sample's copy differs from the reference's.

**What it looks like.** Where the mapper cannot choose between the copies, it reports a low mapping
quality. Where the sample's copy has diverged, reads can be placed on the wrong copy with a good
mapping quality, and they bring with them the differences between the two copies.

A common form is a homozygous position that looks heterozygous: one allele is carried by a minority
of the reads, and those reads have a lower mapping quality than the rest. The minority reads come
from the other copy. Neither sign is enough on its own. An unbalanced heterozygote is often real,
and in duplicated regions a true heterozygote's reads often all have a low mapping quality. Together
they become telling, most of all at the extremes. In HG002 sequenced at 30x, among positions where
the minority allele was on 15 to 25 reads in 100, 90 in 100 were true heterozygotes when the
minority reads had a mean mapping quality of 50 or more, and 12 in 100 when it was under 30. Where
the minority allele was on fewer than 15 reads in 100 and its mapping quality was under 40, 1 to 4
in 100 were true heterozygotes. Between those ends, with the minority on 15 to 35 reads in 100 and a
mapping quality of 30 to 50, 37 to 77 in 100 were true heterozygotes, so these two signs alone
cannot decide those positions.

**The genotype error it causes.** False variants and false heterozygotes, at the positions where
the two copies differ.

**What pvc does.** pvc relies on the mapper's mapping quality. It ignores reads with a mapping
quality below 20, and treats each read as at least as likely to be wrong as its mapping quality
says ([Methods § 2](methods.md#2-read-filters-and-read-fixes)). Reads where more than 1 base in 10
disagrees with the reference are dropped. The parameter fit has a class for positions where reads
are mismapped, so that they do not inflate the error rates, and the contamination estimate leaves
those positions out.

**Limits.** At calling, pvc has no model of the other copy itself. A read placed on the wrong copy
with a good mapping quality is weighed down only if its own sample's other reads do not show its
differences (section 6, *A read with many unexplained differences counts for less*); otherwise it
is taken as correct. Mapping quality enters each read only as a chance of error, so a few reads
at a mapping quality of 30 still count as a real allele, and pvc only partly weighs the reads of
one allele mapping worse than the other allele's reads. In HG002 at 30x, pvc called a heterozygote
at 1,403 positions where the minority allele was on fewer than 25 reads in 100 with a mapping
quality under 40, and 994 of them were wrong. Regions where every read has a low
mapping quality get no call rather than a wrong one.

## 6. Misalignments

**What it is.** A read can come from the right place in the genome and still be aligned wrongly:
the mapper lays some of its bases against the wrong reference bases. This happens mostly near
indels and in repeats, where several alignments score almost the same. Mappers charge a gap much
more than a mismatch, so near the end of a read they often write an indel as a few mismatches
instead, or stop the alignment and leave the last bases unplaced. Those unplaced bases are
*soft-clipped*: they stay in the read but are not aligned to the reference. pvc also aligns reads
again itself at STRs, and its own alignment can be wrong too.

**What it looks like.**

- One indel written at different positions in different reads, for example at the left or the
  right end of a run of repeated bases.
- A read that ends a few bases past an indel, written with no gap. Its last bases lie against the
  wrong reference bases and show as mismatches near the read's end. Inside a tandem repeat, the
  read's end is laid against the neighbouring copy of the unit, and shows a mismatch wherever two
  copies differ.
- A variant near a read's end shown only in the soft-clipped bases, so the read looks as if it did
  not show the variant.
- A read that ends inside an indel or inside a repeat. It cannot show which allele it carries, yet
  the mapper writes it as matching the reference up to its end.
- At an STR, one allele written with different gaps in different reads: for example a 2-base
  deletion before the repeat and one more unit in some reads, a substitution and a 4-base
  insertion in others.

**The genotype error it causes.**

- False SNPs, mostly beside indels and in repeats: the mismatches of misaligned reads look like a
  second allele. At a true homozygote, a few such reads can make the call heterozygous.
- Missed indels, and missed SNPs near read ends: the reads that carry them are counted as reads
  without them, or not counted at all.
- Wrong allele balance: reads that ended before the bases that tell the alleles apart are counted
  for the reference. A homozygous deletion can then be called heterozygous.
- At an STR, two alleles where the sample carries one, or a wrong allele length.

It matters at every depth. At low depth one misaligned read is a large share of a sample's reads.
At high depth, a misalignment that the mapper repeats at one site does not average out.

**What pvc does on the generic path.** pvc does not align reads again there. It takes the mapper's
alignment and corrects it in these ways.

- **Indels are moved to their leftmost equivalent position**, so the reads that carry one indel
  show it in one place ([Methods § 2](methods.md#read-fixes)).
- **A locus with an indel covers every position the indel could take.** A read that stops before
  the last of those positions is a *partial observation*: it is compared with each allele only over
  the bases it shows, followed by the reference beyond the locus, and is not counted as a reference
  read ([Methods § 4](methods.md#the-generic-path)). A partial read whose bases cannot be placed
  against the alleles counts the same for every genotype, so it changes no call.
- **Mismatches that a shifted alignment explains get a lower base quality.** For each read with a
  mismatch, pvc asks whether moving part of the read, at least 8 bases of it, by 1 to 60 bases
  along the reference would fit the reference better. That is how a read looks when the mapper
  wrote it without the gap of an indel, or one repeat unit off. If it fits better, each mismatch
  the shift removes is charged at least the chance that the read is misaligned, whatever its base
  quality says. The read is not moved and no indel is added to it. When this was added, on GIAB's
  HG002 tandem-repeat benchmark (50,000 regions, one sample), it cut false SNPs from 961 to 725 at 30×
  and from 1,104 to 894 at 10×. It also lost 101 true SNPs at 30× and 48 at 10×, mostly in repeats
  where a real SNP makes one copy look like its neighbour.
- **A substitution in a soft clip can count as one more variant read.** At a SNP, a read whose
  soft-clipped bases cover the site is counted when all of these hold: the clipped bases are read
  where the alignment would have put them, with no search for a better place; the other clipped
  bases, at least one, match the reference; the clipped base has quality 20 or more; the same sample
  shows both the variant and the reference base in aligned reads; and no more clipped reads are
  counted than aligned reads showing the variant. So clipped reads can complete a heterozygote but
  never make a call alone. When this was added, on HG002 chromosome 20 with the built-in
  parameters, it added 584 true SNP calls and 7 false ones at 3×, and 22 true and 6 false at 30×.
- **At a long indel, the soft-clipped bases of reads that stop inside the locus are used.** Where an
  allele is 10 or more bases longer or shorter than the reference, a read that stops inside the
  locus keeps the bases its soft clip shows, and a read whose clip reaches into the locus is added.
  The bases are kept only when they match exactly the reference or that long allele. These reads
  stay partial observations. When this was added, indel errors on HG002 chromosome 20 at 30× fell
  from 270 to 256.
- **A read with many unexplained differences counts for less.** A read whose substitutions are not
  shown by the rest of its sample's reads is taken as more likely to be wrong at every position it
  covers, and never less likely than its mapping quality says. This is built for reads from another
  copy of the sequence (section 5), and it weighs down a misaligned read with several mismatches in
  the same way.
- `SPPEN` lowers QUAL where the alternative reads lie at one end of the reads more often than the
  reference reads do, from 4 alternative reads up (section 1).

**What pvc does at STRs.** pvc aligns each read again ([Methods § 2](methods.md#read-fixes)).

- The STR locus covers the repeat and up to 6 bases of the sequence beside it, on each side. A
  read's allele is its bases across that whole stretch, wherever the mapper put its gaps inside it,
  so reads of one haplotype written with different gaps make one allele.
- pvc aligns the read against that stretch and 15 more bases of flank on each side. A gap is cheap
  inside the stretch and costly in the flanks, so the flanks hold the ends of the stretch in place.
- Where the mapper wrote an indel in the read, the mapper's spelling of the stretch is kept: pvc's
  alignment only decides whether the read spans it. A read the mapper aligned with no gap, which is
  how a mapper often writes an allele much longer than the reference, is measured by pvc's
  alignment alone, over a longer stretch of the read if needed.
- A read that reaches the flank on one side only is a partial observation: it shows that the
  repeat is at least as long as the part it covers.

**Errors pvc's own STR alignment can make, and the guards against them.**

- **Counting a read as complete when it never reached the far flank.** An alignment can lay the
  read's last repeat bases against the flank as mismatches, and so report a length the read never
  showed. A flank counts as reached only when at least 5 read bases are aligned against it and at
  least 3 of the 5 flank bases nearest the locus match. Otherwise the read is a partial
  observation.
- **Reads that fit several alleles equally.** A read that ends inside the repeat often fits more
  than one allele. When candidate alleles are chosen, it counts for an allele only if it fits that
  one alone; a read that fits two or more counts for none. In the genotype likelihood it is used
  only as a lower bound on the allele's length.
- **Misreads in the flank bases.** A misread in the 6 bases beside the repeat makes a new
  sequence. A base there with quality below 20 is treated as unknown. When candidate alleles are
  chosen, reads that differ only at unknown bases count as one sequence.
- **Short flanks.** Near the end of a contig, a flank is judged on the bases it has, so fewer bases
  decide whether a read reached it.

**Limits.**

- On the generic path pvc does not reassemble reads into haplotypes, as GATK's HaplotypeCaller does
  ([Methods § 2](methods.md#what-pvc-does-not-do)). A read the mapper wrote without the gap of an
  indel has its mismatches weakened, but it is not counted for the indel.
- Shifts longer than 60 bases are not looked for.
- The soft-clip rules depend on the mapper clipping. In the tomato cohort, aligned with minimap2,
  a single mismatch is almost never clipped, and the SNP rule found next to nothing.
- Both soft-clip rules look at one sample's reads only. The SNP rule needs that sample to show the
  variant and the reference in aligned reads, so it cannot help a sample with one aligned read at
  the site. The long-indel rule needs one of the sample's reads to cross the whole locus showing
  the long allele. At about 3 reads a position that read is usually missing: in one tomato
  accession at 3×, the rule added one indel in 8 Mb.
- At an STR, only 6 bases each side of the repeat are read as part of the allele, fewer where
  another repeat lies within 21 bases. A misalignment that spreads further from the repeat shows as
  separate SNPs or indels, called on the generic path.

## 7. Contamination

**What it is.** DNA from another individual mixed into a sample's library, typically from another
sample prepared or sequenced in the same batch. It affects the whole genome, at the same share of
reads everywhere.

**What it looks like.** It shows only where the contaminant carries an allele the sample does not:
there, a few percent of the sample's reads show that allele. Across the genome this looks like the
same small error repeated at many sites, always at about the same share of reads.

**The genotype error it causes.** False heterozygotes, mostly in inbred or homozygous samples. At
low depth, one contaminant read among three can make a homozygote look heterozygous. At high
depth, a share of a few percent is too small to be called an allele, but it still pulls on the
genotype likelihoods.

**What pvc does.** Contamination is off by default: every sample is taken as uncontaminated. With
`estimate-parameters --sequencing-batches`, pvc estimates, for each listed sample's read groups,
the share of reads that came from another individual, drawn from the other samples of its batch
([Options § Material](options.md#material), [Methods § 6](methods.md#what-is-estimated-and-what-is-fixed)).
Calling then expects that share of each read group's reads to come from another individual,
carrying alleles at the cohort's frequencies (at an STR, the lengths common in that class of
repeat), so a few reads of another allele are less likely to make a
heterozygote. A sample much more heterozygous than the cohort predicts is not reported as
contaminated.

**Limits.**

- It needs a cohort: no estimate with fewer than 8 samples, and a batch needs at least two.
- The estimate is biased low. On a simulated panel of 40 samples, one sample contaminated at 3%
  was estimated at 2.6% at 30 reads a position and at 1.0% at 3 reads.
- At about 2 reads a position, contamination of a few percent is not detected, yet it still harms
  the calls. In simulated cohorts of 100 inbred lines at 2 reads, 10 contaminated at 5% and 10 at
  2%, every contaminated sample was estimated at 0, and 705 genotypes were called wrong against 323
  in the same cohort uncontaminated. A reported 0 at that depth does not show that a sample is
  clean.

## 8. Population structure

**What it is.** A cohort made of groups that differ in their allele frequencies: wild and
cultivated accessions, landraces from different regions, breeds, human populations. This is not
an error in the reads. It disturbs the prior.

**What it looks like.** An allele common in one group can be rare in the cohort as a whole, and an
allele absent from a group can be common elsewhere. Pooled over all groups, the cohort also has
fewer heterozygotes than its overall allele frequencies predict (the Wahlund effect), so outbred
samples look inbred.

**The genotype error it causes.** Mostly missed heterozygotes in outbred samples: the
heterozygote is less expected than it should be, both because the sample looks inbred and because
the allele looks rarer than it is in the sample's group. False heterozygotes are possible where
the cohort makes an allele look common that the sample's group lacks. Both matter most at low
depth, where the prior decides much of the call, and little at high depth, where the reads do.

**What pvc does.** In calling, nothing specific. The prior uses the allele frequencies of the
whole cohort, and there is no option to declare groups. Two parts of pvc allow for structure:

- The inbreeding coefficient is measured against the same pooled frequencies the prior uses, so
  it takes up the heterozygote deficit the structure causes ([Methods § 7](methods.md#7-inbreeding)).
  This makes the cohort's overall number of heterozygotes right, but it lowers the heterozygote
  prior at every site of a sample, not only where its group differs.
- The contamination estimate places each sample on the cohort's main axes of variation and
  expects the alleles of its own group. Without that, structure hides contamination.

The optional refinement ([Methods § 11](methods.md#11-refinement)) copies each sample from the
other samples that agree best with it, which tend to be samples of its own group.

## 9. Inbreeding

**What it is.** The inbreeding coefficient F is the probability that a sample's two copies at a
site are identical by descent. A selfed line has F near 1, an outbred individual near 0. It is not
a source of errors in the reads but an assumption of the prior: it sets how much more likely a
homozygote is than a heterozygote ([Methods § 7](methods.md#7-inbreeding)). When the assumed F is
wrong, the prior is wrong.

**The genotype error it causes.** An F too low makes false heterozygotes in inbred samples; an F
too high makes missed heterozygotes in outbred ones. In a simulated tomato cohort of 50 samples at
3×, assuming F = 0 made 4,122 homozygotes heterozygous in the 10 fully inbred samples, against 1
with F estimated. Stating F = 0.9 for every sample got 55% of the outbred samples' heterozygotes
right, against 71% with F estimated ([Accuracy](accuracy.md#simulated-inbreeding-does-a-wrong-f-cost-genotypes)).
The cost falls with depth.

**What pvc does.** `estimate-parameters` estimates F for each sample from how few heterozygous
positions it has compared with the cohort's allele frequencies. `estimate-parameters --inbreeding`
states one value for every sample instead. With one sample F cannot be estimated: it is set to 0
and marked `defaulted` in the parameters file, and you should state it for an inbred line called
alone.

**Limits.**

- F is one number per sample for the whole genome. A sample that is inbred in some stretches and
  not in others, such as a line with a recent outcross, gets an average in calling. Only the
  optional refinement models stretches where both copies are the same ([Methods § 11](methods.md#11-refinement)).
- F is at least 0. A sample with more heterozygotes than expected, such as an F1 hybrid or a
  clonal heterozygous crop, is given 0.
- F is below 1, so a fully inbred line can still be called heterozygous where its reads clearly
  show it. pvc refuses `--inbreeding 1`.

## Why these problems interact

Each of these problems can disturb every step of a run, not only the genotypes: the parameter fit,
the prior, the filters. A disturbance at one step is carried into the next.

- **The inbreeding estimate.** A hidden duplication or contamination makes a homozygous sample look
  heterozygous, so it pulls F down; population structure pushes it up. pvc's parameter fit has a
  class for duplicated positions, so they are not counted as heterozygous sites. It has none for contamination: F is
  fitted first, and contamination afterwards, using that F.
- **The error-rate estimate.** Mismapped reads and hidden duplications put repeated "errors" at
  some positions. The fit gives these positions classes of their own, so the error rate measured
  at ordinary positions stays clean.
- **The contamination estimate.** A real excess of heterozygotes, and population structure, can
  both look like contamination, and pvc checks for each (section 7). Mismapped positions are left
  out.
- **The stutter estimate.** Duplicated repeats look like strong stutter; they are left out of the
  fit. A read measured at a length it did not show also looks like a stutter read; the flank test
  of pvc's own STR alignment (section 6) stops one such case, a read counted as complete
  though it never reached the far flank.
- **The hidden-duplication filter** judges the single-copy explanation with each sample's F. In an
  inbred sample, a run of heterozygous sites stands out; if F has been pulled down, it stands out
  less.
- **Calling.** A wrong F or wrong allele frequencies change genotypes most at low depth, where the
  prior carries the most weight.

So the hardest case is one sample at low depth: there is no cohort to estimate F, contamination or
the allele frequencies from, and few reads to outweigh the prior. There pvc prefers to leave a
genotype uncalled, or a parameter marked `defaulted`, rather than write a confident value it has
no evidence for ([Methods § 13](methods.md#13-across-the-range-of-inputs)).
