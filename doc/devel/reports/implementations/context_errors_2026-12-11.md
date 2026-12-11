# False SNPs from errors tied to a position: what separates them, and a first model (2026-12-11)

*Branch `context-errors`, on `bq-into-principled` (`0ccfb2df`: `principled` with base-quality
recalibration merged). Data: GIAB HG002, one sample, about 30 reads a position (HiSeq 2500,
148-base reads, novoalign), GRCh38, GIAB v4.2.1 truth inside its confident regions. Every figure
below is from that one sample at that one depth unless it says otherwise. Scripts are in the
branch's `tmp/ce/` on the laptop and on rick (`~/pop_var_caller-context-errors/tmp/ce/`); `tmp/`
is not committed.*

## 1. Answer

**The 1,055 new false SNPs are not one kind of error, and about a third of them are one kind
that pvc can charge correctly per read.** That third sits at a base right after a run of G or C,
or between two such runs, and the variant base is the run's base: `GGGG[T]GGG` read as
`GGGG[G]GGG`. A read that has just been sequenced through a run of one base reads the next base as
one more base of the run far more often than its stated quality says.

**What I built (prototype, on this branch, behind no switch):** the recalibration's first pass now
also counts, per read group, the bases that repeat the base read just before them, by the length of
that run (1, 2, 3, 4–5, 6 or more bases), and each such class gets its own measured error. A base
in a class is given the quality whose error is the class's. This is a second covariate in the
recalibration table, as GATK's base recalibration has a context covariate, read off the read's own
bases in the direction it was sequenced.

**What it does**, scored offline on the reads (§5):

| | false SNPs (1,054 with reads) | true SNPs bq-recal gained (1,442) | truth SNPs in 12 Mb of random ground (15,007 called) |
|---|---:|---:|---:|
| fall below the QUAL cut (45.1) with the run class | **298** | **21** | **1** |

**In pvc itself** (§6), re-calling 149 Mb with each build: the prototype leaves 622 of the 1,055
false SNPs above that QUAL cut, against 991 for the same build without the run class, and 1,382 of
the 1,446 gained true SNPs, against 1,414. In 150 random 1-Mb windows it calls 629 false SNPs
against 950, misses 12 fewer true SNPs, and misses 6 more indels (347 against 341).

**What it leaves: 600 to 750 false SNPs that no per-read correction reaches (622 in pvc, 756 offline).** Most are in
segmental duplications and low-mappability ground (offline, 460 of the 756 left), where the variant reads
map worse than the reference reads (205) or carry other differences (the reads of a second copy);
148 have their variant bases bunched near the reads' ends. None of these separate from the true
SNPs bq-recal gained by any single measure at this one sample (§4.3).

**Decisions for you** (§8): whether to keep the run class as built (recommended), whether it
should also apply below 15 reads a position, and whether to put the measurement into the psp
header now or with the next format change.

## 2. The question and the data

The recalibration (`doc/devel/ng/spec/base_quality_recalibration.md`) replaced a fitted
multiplier on every base's error (6.34 for this sample) with a measured error per stated quality.
On HG002 at 30x, fitted parameters, it gained 1,444 true SNPs above the QUAL that holds its false
count at main's, and 1,055 false SNPs with no variant of any kind in the truth there. At main's
false count, vcfeval (genotype match) gives 33,130 SNPs missed against main's 30,342.

Compared here:

- **false SNPs** (`fp_notruth`, 1,055): bq-recal's new false SNP calls above that QUAL, no truth
  variant at the position;
- **gained true SNPs** (`new_tp_hi`, 1,446 rows in the file; 1,442 with reads that pass the
  filter below): bq-recal's new true SNP calls over the same QUAL range;
- **truth SNVs** (15,313): every truth SNV inside the 600 random 20-kb blocks of confident ground
  used for the background count below, of which 9,267 heterozygous;
- **background**: 4,000 random confident positions at least 10 bases from any truth variant, and,
  for rates, every read base at 11.2 million such positions (600 random 20-kb blocks, 352 million
  bases).

Reads are taken as pvc's walk takes them: mapping quality 20 or more, no secondary, supplementary,
duplicate or failed reads. For the background rates the recalibration's own counting rules apply
(at most 2 other differences of quality 30 or more, one mate of an overlapping pair, a position
dropped where one non-reference base is in 2 or more reads and a quarter of them).

## 3. What separates the false SNPs

### 3.1 The measures, side by side

Shares of sites. "Quality dip" is, averaged over the position's reads, the mean quality of the 5
bases either side in the same read minus the base's own quality: the sequencer marking that one
position as hard. Tests compare the variant reads with the reference reads at the same site
(Mann–Whitney, Fisher), at p < 0.01.

| measure | false SNPs | gained true SNPs | truth heterozygotes |
|---|---:|---:|---:|
| the variant base is the base of an adjacent run of 3 or more | 31% | 4% | 5% |
| the base sits between two G or C runs totalling 6 or more bases | 21% | 1.7% | 0.2% |
| quality dip above 3 | 47% | 20% | 0.6% |
| variant reads map worse than the reference reads | 20% | 2.2% | — |
| variant bases nearer the read's end, or at other cycles | 22% | 1.7% | — |
| variant reads on one strand more than reference reads | 10% | 5.3% | — |
| variant bases of lower quality than reference bases | 13% | 10% | — |
| in GIAB segmental duplications or low mappability | 46% | 27% | — |
| another site of the same set within 200 bases | 36% | 7.5% | — |
| median share of reads showing the variant | 0.39 | 0.31 | 0.48 |

The base quality of the variant bases does not separate the two sets: a median 23.6 at false SNPs
and 26.3 at gained true SNPs. The gained true SNPs are themselves hard sites, which is why main's
multiplier lost them: their variant bases are poorer than an ordinary heterozygote's (5 Phred below
the reference bases' at the median, against 0.2 above).

**Overlapping mates disagree at false SNPs.** Where both mates of a pair cover the site and one
shows the variant, the other shows the reference in 44 of 93 pairs at false SNPs and 11 of 64 at
gained true SNPs. Two reads of one molecule disagreeing means a misread, not the molecule; but only
8 in 100 false SNPs have such a pair at all.

### 3.2 The run's base: per read, and per position

**Per read.** Over the 352 million background bases, a base that repeats the base read just before
it (in the read's sequencing direction) and belongs to a run of 3 or 4 is wrong at 1.5 to 2.3 times
its stated rate at stated qualities 15 to 24; a base that repeats nothing, at 0.3 to 0.4 times. Above
quality 30 the class makes no difference.

Measured error as a multiple of the stated error, by stated quality and by the run the base
extends:

| stated quality | no run | run of 1 | 2 | 3 | 4–5 | 6+ |
|---|---:|---:|---:|---:|---:|---:|
| 10–14 | 0.36 | 0.53 | 0.76 | 1.09 | 1.62 | 2.62 |
| 15–19 | 0.41 | 0.59 | 1.26 | 1.96 | 2.28 | 1.56 |
| 20–24 | 0.28 | 0.37 | 0.86 | 1.52 | 2.22 | 1.83 |
| 25–29 | 0.47 | 0.48 | 0.52 | 0.74 | 1.00 | 0.70 |
| 30–34 | 0.46 | 0.41 | 0.34 | 0.37 | 0.38 | 0.26 |
| 35+ | 0.66 | 0.61 | 0.45 | 0.48 | 0.46 | 0.31 |

(HG002's qualities overstate the error at every class; what matters is the ratio between columns,
4 to 8 at qualities 15 to 24.) The errors are a property of the read's direction: reads that reach
a base after a G/C run of 4–5 show the run's base 5.0 times in 1,000, reads reaching it from the
other side 0.8 times.

**Per position, the run's base recurs far beyond what independent misreads give.** At random
confident positions between two G/C runs, the share of positions where the run's base is in at
least 2 reads and a quarter of them, against about 0.8 to 1.3 truth heterozygotes per 1,000
positions:

| G or C between two G/C runs, both runs together | 2–3 | 4–5 | 6–7 | 8–9 | 10+ |
|---|---:|---:|---:|---:|---:|
| positions looking heterozygous for the run's base, per 1,000 | 0.5 | 2.1 | 5.4 | 16.2 | 25.7 |

Between two A/T runs the figure stays at or below 0.4 per 1,000. With a per-read rate of 19 in
1,000 at runs of 8–9, independent misreads put the run's base in a quarter of 30 reads at about
1 position in a million, not 16 in 1,000. **Which positions recur is decided by more than the run
length**; the per-read class charges the average, not the worst position.

### 3.3 The quality dip

Positions whose reads all dip in quality are where the recurring errors are. At 11.2 million
background positions, positions looking heterozygous with no truth variant: 9.6 per million where
the mean dip is 1 or less, 337 per million at 1 to 3, 5,544 at 3 to 6, and 54,352 (one position in
18) above 6. Truth heterozygotes show the background's dip (90 in 100 at 1 or less). This is the
strongest single separator of a false SNP from an ordinary heterozygote, and still not usable on
its own (§4.3).

## 4. Which model charges these errors

### 4.1 What pvc already has

- **The low-base-quality test** (`low_base_quality.md`, weight 1): subtracts from QUAL when the
  variant reads hold more bases below quality 20 than the reference reads. At these false SNPs
  the variant bases are not poor enough: it charged a mean 18 Phred, against 16 at gained true
  SNPs.
- **The strand and read-position test**: a mean 44 Phred at false SNPs and 36 at gained true SNPs.
  The read-position half compares reads placed left of the site, which a late-cycle bias does not
  move (`low_base_quality.md` §7).
- **The misread after a long run** (`misread_context.rs`): STR path only, runs of 8 or more.
- **The mapping contrast** (`calling/likelihood/mapping_contrast.rs`): reads of a minority allele
  that map far worse than the majority's.
- **Not on this branch:** `em-next2`'s run-base factor in calling and its use of the fit's
  error-prone class of site (todo topic 2), and the gamma site factor proposed to replace that class
  (todo topic 3).

### 4.2 The candidates, scored offline

Each site's reads scored with pvc's formula (three genotypes, a heterozygote prior of 1 in 1,000,
a misread shared over the three other bases), under each error model. A site counts as removed when
pvc's own QUAL, moved by the model's change to the offline QUAL, falls below 45.1. The first row
checks the method: main's multiplier removes most of both sets, as main did.

| model | false SNPs removed (of 1,055) | gained true SNPs lost (of 1,446) |
|---|---:|---:|
| every error × 6.34 (main's fitted multiplier) | 829 | 1,255 |
| fit's error-prone class of site (1.07% of positions at 5.6% error) | 804 | 1,250 |
| site factor drawn from a gamma, shape 1 | 610 | 1,004 |
| run base charged `factor × ε/3`, `em-next2`'s factors | 352 | 29 |
| **run class in the recalibration table (built here)** | **298** | **21** |

**A class or a gamma of error-prone sites cannot tell these false SNPs from the true ones**: they
inflate every read's error at every site and remove true and false alike, at a worse ratio than the
multiplier did. **Charging the run's base does**: 12 to 14 false SNPs for each true one.

### 4.3 A site-level artefact component: measured, not recommended

The per-position recurrence (§3.2, §3.3) calls for a component of its own: a position either reads
true, or makes one wrong base in a share of its reads. I scored the obvious version, learned per
sample from its own positions that look heterozygous: the quality dip as the prior, and as evidence
the variant share and the variant bases' quality against the reference bases'. At P(artefact) > 0.5
it flags 424 of 1,039 false SNPs, **537 of 1,406 gained true SNPs, and 30 of 9,143 ordinary
heterozygotes** (3 in 1,000, about 7,000 genome-wide). The background artefacts it learns from have
variant bases 20 Phred below the reference bases; the called false SNPs only 2.4 below, and the
gained true SNPs 5.3 below. At one sample the false SNPs that survive to a call are exactly the
artefacts that look like real variants.

**What would separate them is the cohort.** An error tied to a position recurs, at a similar share,
in every sample sequenced on the same chemistry; a real variant follows the genotypes. That is
measurable only with many samples, and HG002 alone cannot test it.

## 5. The run class, as built

**Counting.** The first pass's rules are unchanged. Each counted base is also added to its run
class's tally when it repeats the base read just before it: `run_extension_class` in
`src/read/quality_errors.rs` walks the read's own bases backwards in its sequencing direction (left
for a forward read, right for a reverse one) and counts identical bases, up to 6. The same function
classes bases in the first pass and in the walk, so the two agree on what a class is.

**The table.** Where the read group's table is measured (15 reads a position, 100 mismatches), each
class with 100 or more counted mismatches gets its own table from its bases alone, by the spec's
§3.3 steps (curve, pull, monotone errors, the ¾ cap). A class short of 100 keeps the read group's
errors.

**Applying it.** The read preparer (`LeftAlignPreparer::prepare_read`) gives each base of a measured
class the highest quality whose error, in the read group's table, is at least the class's error at
the base's stated quality. Every place that turns a quality into an error then charges the class's
error, rounded up by at most one quality step: the mint, the mate-overlap rule, the low-quality
count of the base-quality test. A base of quality 0 keeps 0.

**Why this is the principled place.** The quantity is a calibrated base quality: the measured chance
that a base called in this context, at this stated quality, is wrong, counted on the sample's own
reads under the rules already measured for the table. It needs no truth, no other sample, and no
parameter set by hand. GATK's base recalibration measures the same kind of covariate (the bases
read before) in the same way.

**What it approximates.** One error per read is charged for any wrong-base hypothesis and for the
right-base one alike, as everywhere in pvc. A base that extends a run is more likely to be wrong
*toward the run's base*; charging it a larger error in general also makes a correct run base
slightly cheaper to dismiss. `em-next2` avoids that by charging the factor only on the wrong-read
side, inside calling, at the cost of scoring such observations per direction (about 2,000 lines).
Offline the two remove 298 and 352 false SNPs for 21 and 29 true ones.

**Unit tests** (all pass; `cargo test --lib -- base_quality_recalibration read::quality_errors
run::recalibration read::left_align`): the class of a base in either direction; runs of 4–5 and 6+
sharing classes; a class table setting the quality its error needs, quality 0 kept, no other base
given 0; no measured class leaving the table and the qualities untouched; a run base counted in its
class as well as its read group; a class with 100 mismatches measured, one with 99 not, none in a
shallow sample.

**Not done in the prototype.** The class tables are logged (`<sample>: read group N: a base extending
a run of …`) but not written to the psp header; doing so is a psp format change. The spec and the
parameters-file text do not mention the class.

## 6. Measured in pvc: regional re-call

**The runs.** Two builds were run on rick with HG002 30x: the base (`0ccfb2df`) and the prototype
(`ffcf17c1`). Each ran `generate-psps` over the same 149 Mb, then `call-from-psps` with the fitted
parameters from bq-recal's whole-genome run. That file says format 11 in bq-recal's numbering and
holds a multiplier of 1, `recalibrated`; the merge renumbered the same content as format 12, so I
changed only the number in a copy. The 149 Mb are 150 random 1-Mb windows of the calling regions,
plus 1 kb either side of every site of the two sets. Scoring was vcfeval with genotype match,
inside GIAB's confident regions.

**The regional base run is not bq-recal's whole-genome run.** The first pass draws its 100 blocks
inside the analysed regions, so each regional run measures its own table. At the 1,055 false SNPs,
the base run's QUAL is within 0.5 of the whole-genome QUAL at only 285. So compare the two regional
runs with each other, not with the whole-genome figures in §2.

**The run class's tables, as measured in the prototype run** (the log lines). Each cell is the
quality a base is given at the stated quality on the left. The given quality is on the read
group's own recalibrated scale, so a value equal to the stated one means "no change from the read
group's table":

| stated quality | run of 1 | 2 | 3 | 4–5 | 6+ |
|---|---:|---:|---:|---:|---:|
| 15 | 14 | 9 | 9 | 9 | 9 |
| 20 | 21 | 18 | 16 | 13 | 9 |
| 25 | 25 | 24 | 20 | 18 | 20 |
| 30 | 30 | 30 | 28 | 28 | 27 |
| mismatches counted | 158,435 | 75,354 | 32,703 | 23,356 | 16,648 |

**The two sets, at the genome run's QUAL cut (45.1).**

| | base run, above the cut | prototype, above the cut |
|---|---:|---:|
| false SNPs (of 1,055) | 991 | **622** (369 fewer) |
| gained true SNPs (of 1,446) | 1,414 | **1,382** (32 fewer) |

That is 11.5 false SNPs removed for each true one lost, against 14 offline (298 and 21).

**The 150 random windows alone** (150 Mb; they contain 63 of the false SNPs and 81 of the gained
true SNPs, about what their share of the genome predicts):

| | base run | prototype |
|---|---:|---:|
| false SNPs, every call | 950 | **629** |
| SNPs missed, every call | 1,142 | 1,130 |
| SNPs missed, at 629 false SNPs | 1,212 | **1,130** |
| false SNPs at QUAL ≥ 45.1 | 412 | **380** |
| SNPs missed at QUAL ≥ 45.1 | 1,476 | 1,468 |
| false indels, every call | 197 | 192 |
| indels missed, every call | 341 | **347** |

The prototype calls a third fewer false SNPs (950 to 629) and misses 12 fewer true ones. At equal
false SNPs it misses 82 fewer. Most of the false SNPs it removes were already below the QUAL cut:
above the cut it removes 32 of 412. **The cost is in indels: 6 more missed in these 150 Mb** (341
to 347), with 5 fewer false. Over all 149 Mb, 10 more indels are missed and 4 fewer are false. I
have not looked at which indels these are. They are likely indels in homopolymers, whose run bases
are now charged more.

## 7. Across the range of inputs

- **One sample to thousands.** Each sample's table is its own; nothing grows with the cohort.
- **Below 15 reads a position** the sample keeps its stated qualities, run class included (the
  recalibration's rule). The misread after a run happens at every depth. Offline, with the 30x
  table applied to sites thinned to 10 reads, the class lowers QUAL by 10 or more at 289 of 1,054
  false SNPs and at 5 of 1,442 gained true SNPs; at 3 reads, 63 and 0, and 10 more gained true SNPs
  pass the offline cut than without it (the bases that extend no run are charged less).
- **300 reads a position.** The first pass caps a position at 30 reads, so the table is measured as
  at 30x. A site's QUAL change grows with its number of run-base reads, as the site's QUAL does.
- **Other instruments.** The classes and their errors are measured per read group; a NovaSeq library,
  whose binned qualities make the stated error coarser, gets its own. Whether the classes needed
  differ (two-colour chemistry reads G as no signal) has not been measured.

## 8. For the owner

1. **Keep the run class in the recalibration?** Recommended: it is the one correction found that
   removes false SNPs at a cost of 1 true SNP for 12 or more false ones, and it is measured on the
   sample's own reads with no new parameter. If you would rather have `em-next2`'s calling-side
   version (charges only the wrong-read side), the measurements above favour it slightly (352 against
   298 removed, 29 against 21 lost) at much larger code.
2. **Apply it below 15 reads a position?** The class's correction is a ratio between bases of the
   same read group, which a shallow sample's own heterozygotes disturb less than the absolute rate.
   Not measured; I recommend leaving the 15-read rule as it is until a depth series says otherwise.
3. **Write the class tables into the psp header** (a format change, 1.4 to 1.5) now or with the next
   change to the format. Recommended: with the next change; the log carries them meanwhile.
4. **The indel cost.** 6 more indels missed in 150 random Mb is small, but I have not checked which
   ones. Before adopting the run class, someone should look at those indels. If they are
   homopolymer indels, the class should perhaps leave out bases inside a run the read ends up
   shortening or lengthening.
5. **A whole-genome run of the prototype** was not made. The regional figures above are the
   evidence; a genome run (about 6 hours on rick) would give the numbers to set beside §2's.
6. **The remaining 600 to 750.** No single-sample model found separates them from the true SNPs gained at hard
   sites. The cohort route (§4.3) is the principled one; for HG002 alone, the mapping contrast and
   the read-position test are where to look next (205 and 148 of them).
