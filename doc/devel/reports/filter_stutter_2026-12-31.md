# The hidden-duplication filter allows for stutter

Date: 2026-12-31. Branch `filter-stutter`, on commit 9adeaed3. Design:
[`hidden_paralog_filter.md`](../ng/spec/hidden_paralog_filter.md) §3.2, *What stutter moves between
reference and alternative*.

## The defect

The filter compares two explanations of a record: a variant at normal copy number, and a region that
some samples have in extra copies. In both it expected 1 read in 100 of a homozygote to show the
other allele, at repeats as at SNPs. At chr1:65485 of a simulated cohort of 400 outbred samples, a
run of 18 Gs, about one read in five shows another length in nearly every sample. The filter took
those reads for an extra copy. With `--segments` it dropped 43 records of that cohort, and none
without ([report](segment_detection_2026-12-26.md), §20).

## What was built

**The filter now expects the reads that stutter moves between the reference count and the
alternative count of each sample.** Two shares per sample and record:

- of the counted reads of reference molecules, how many are counted to an alternative;
- of the counted reads of alternative molecules, how many are counted to the reference.

**Why not the stutter rate itself.** `AD` counts a read only if it shows exactly the bases of an
allele the record lists. At 18 Gs with alleles 18 and 17, a read that gains a G is in no `AD` entry,
and the filter never sees it; only losses count. With alleles 18 and 10 almost no stuttered read is
counted. And the two shares differ: stutter loses repeats more often than it gains them, so at that
record about 164 reads in 1,000 slip, but 119 in 1,000 of the counted reads of an 18-G molecule show
17, and 37 in 1,000 of a 17-G molecule's show 18.

**Where they come from.** From the read model and the fitted stutter that calling used for the same
record: the read group with its own multiplier, the motif length, and the repeat count of the molecule,
or the default model where nothing was fitted. Nothing is estimated again and there is no new constant.
The shares are worked out when the record is built, when all of that is at hand.

- **Several alternatives.** The filter pools them. Each sample's alternative molecules are weighted by
  the expected copies of each alternative in its genotype posterior; a sample whose posterior holds no
  alternative takes the cohort's.
- **Several read groups.** The mean of their shares, weighted by the reads each has in `AD`.
- **The 1 in 100** for wrong bases and wrong mapping stays, on top of the shares.
- **Duplicated carriers** get the same treatment: with *m* of *T* copies alternative, each copy's reads
  move as its allele's do.
- **Shares of zero** use the factors computed before the pass, so SNPs, indels outside repeats and
  flank records keep their scores bit for bit.
- **Very high stutter.** When half of each allele's reads show the other, every explanation expects the
  same split, and only depth decides.

It applies with and without `--segments`. There is no option for it. The spill between calling and the
filter is now format 5; `resume-calling` refuses a spill of format 4 with a message.

Code: `src/run/stutter_moves.rs` (the shares), `src/stutter_shares.rs` (the pair),
`src/paralog/locus_score.rs` (the score), `src/run/paralog_filter/spill.rs`.

## Measurements

### The 400-sample cohort, run on rick

`natural_F0`: 400 simulated outbred samples, 100 each at about 2, 5, 10 and 30 reads. Both versions
(9adeaed3 and 82bf512c) called the same psps with the same fitted parameters and the segments of the older
detection (1deb25cb), without refinement. Genotypes at the STR variants of the truth, in samples with reads there:

| | with segments, before | with segments, after | without segments, before and after |
|---|---:|---:|---:|
| records that pass the filter | 6,434 | 6,477 | 6,484 |
| right STR genotypes | 1,246,722 | 1,248,118 | 1,247,825 |
| wrong STR genotypes | 111,626 | 110,191 | 113,389 |
| of them, in the samples at 30 reads | 1,718 | 1,133 | 1,146 |
| `./.` | 5,575 | 5,614 | 2,712 |

**All 43 dropped records are back**, and the excess of wrong genotypes that the segments caused at 30 reads is gone.
Counts of SNPs, indels and complex variants are the same before and after, and without segments every count is.
Not run again with refinement. The three recorded checksums hold on Linux (x86_64, rick).

### The records of the defect, scored by this build

The inputs that pvc's filter read at 30 records of chr1 of that cohort were scored again with this
build's scorer. The cohort's psps and its fitted parameters are not on the laptop, so the shares were
computed from the class rates fitted on another cohort of the same simulator, for a library of
average stutter. Four records could not be matched to a line of the VCF and have no shares.

- With shares of zero, the scores come out within 0.3 of pvc's (the inputs were written with 4 decimals).
- **The 11 dropped records go from 7.8–37.1 to between −6.6 and −2.2.** The cut is at 5.95.
- Of the other 15, 11 go from 0.8–5.5 to between −6.7 and −4.8. Four stay between 1.0 and 3.8, all
  below the cut: three at repeats that hardly stutter (shares under 0.03), and one (T, 14 to 19 copies)
  that rises from 0.3 to 1.0.

| record | alleles, in repeats (reference first) | before | after |
|---|---|---|---|
| chr1:65485 G | 18, 16, 17, 19, 20, 24 | 21.0 | −6.6 |
| chr1:59082 T | 25, 23, 24, 26, 27, 28 | 12.1 | −6.0 |
| chr1:108661 A | 24, 25, 23 | 13.4 | −2.8 |
| chr1:644655 A | 27, 28, 26 | 14.3 | −5.7 |
| chr1:989906 C | 21, 19, 20, 22 | 37.1 | −2.2 |
| chr1:359164 A | 21, 23, 22, 20 | 8.8 | −6.0 |
| chr1:934538 A | 22, 21, 20, 18 | 33.0 | −5.3 |
| chr1:465101 C | 17, 16 | 15.1 | −6.4 |
| chr1:687656 T | 16, 14, 15, 17 | 17.3 | −5.4 |
| chr1:810065 A | 26, 27, 25 | 9.6 | −5.2 |
| chr1:707635 A | 23, 24, 22, 21 | 7.8 | −6.4 |

### A simulated F2 of 102 samples, whole runs

Its libraries have their own stutter multipliers; its parameters are fitted, with and without
segments. The filter drops nothing here, before or after, so this shows only the scores. With segments,
one-base repeats scoring above 0 go from 17 to 9 of 304, and two-base ones from 7 to 1 of 285. No field
of any record changes except the filter's own score and probability.

### Tomato, 63 accessions at about 3 reads

chr1 5–7 and 10–12 Mb, parameters fitted on these psps, `--hidden-dup-tag`.

| | without segments, before → after | with segments, before → after |
|---|---|---|
| repeat records | 1,997 | 1,692 |
| of them dropped | 404 → 401 | 64 → 60 |
| dropped → kept | 5 | 4 |
| kept → dropped | 2 | 0 |
| other records | 123,620 | 58,182 |
| of them dropped | 70,415 → 70,417 | 3,161 → 3,160 |
| dropped → kept | 0 | 1 |
| kept → dropped | 2 | 0 |

(More than half of the SNPs without segments are dropped because much of these stretches is duplicated
in many accessions.) One-base runs of 8 to 12 copies slip 1 to 6 reads in 100 here, so little changes.
Fewer than ten repeats change in either direction; these are all of them.

**Dropped → kept.** Reads are given by allele, reference first; depth is relative to each sample's
median, and "duplicated in" counts accessions in the segments file.

| record | run | duplicated in | score | the reads |
|---|---|---|---|---|
| 5,251,167 | without | 6 | 1.3 → 0.1 | 51 `0/0` with 124,1; two `0/1` with 4,4 at 1.12 of the depth |
| 5,451,912 | without | 11 | 3.1 → 2.9 | 37 `0/0` with 81,0; one `0/1` with 3,4 at 2.75 of the depth |
| 5,712,210 | both | 0 | 7.1 → 3.7; 7.6 → 4.0 | 50 `0/0` with 102,6 at 0.90; three carriers with 0,4 |
| 5,899,837 | without | 1 | 2.2 → 2.0 | 46 `0/0` with 99 and 2 of the one-shorter allele |
| 6,162,586 | without | 32 | −0.8 → −1.4 | 49 `0/0` with 125,0; one `1/1` with 1,2 |
| 6,038,597 | with | 23 | 2.6 → −0.2 | 33 `0/0` with 73,0,1; two `0/1` with 1,6 |
| 6,040,365 | with | 23 | 0.9 → 0.5 | four samples at 3.9 of the depth, with 1,0,7,4 |
| 6,111,480 | with | 29 | 2.9 → 2.3 | 24 `0/0` with 51,2; two `1/1` with 0,3 |

5,712,210 is the defect in small: homozygotes with 6 reads in 108 one repeat short, at normal depth, in a
place nobody has duplicated. 6,040,365 and 5,451,912 may be real duplications now kept: their few carriers
have 2.8 to 3.9 times the depth. Both were near the cut and moved by less than 0.5.

**Kept → dropped**, both without segments, both where more than 40 accessions are duplicated: 10,917,254
(−3.0 → −2.4) and 11,114,225 (−3.0 → −2.2). The filter needs little evidence there, because its
expected rate of duplications is taken from the surrounding 50 kb. The scores rise because allowing for
stutter also weakens the evidence *against* a duplication: a homozygote for the alternative with 1
or 2 reads says a little less than before.

**The other records.** Without segments, 5,752,783 and 11,559,178: same score before and after, but the
target of 1 false in 100 is met over all the records together, and changing the repeats' scores moved
that cut in the sixth decimal of the probability. With segments, 6,012,331, the same (score 0.14 both times). In addition
about 200 SNPs show another score without changing sides: they were written out of a repeat record's
flank bases, and a SNP written so carries the repeat record's score.

**Duplications at repeats are not lost.** Repeat records in places that 10 or more accessions have
duplicated, without segments: 389 of 559 dropped before, 389 after. With segments: 61 of 270 before, 58
after; the three are in the table.

**On the default parameters** (`--defaults`: 5 reads in 100 lose a repeat and 5 gain one, at every
length) the changes are: without segments 401 → 407 repeats dropped, 6 newly; with segments 57 → 57, one
each way. Those rates are above the fitted ones for short runs. The largest rise is
at 6,099,007, −7.2 → 1.8, where 18 samples with two alternative lengths have 1.9 times the depth and
the SNP beside it scores 130: probably a duplication the filter used to miss.

### Cost, resuming, threads

| | before | after |
|---|---|---|
| F2, 102 samples, with segments, 3 threads | 21.2 s | 21.8 s |
| tomato, 63 samples, without segments, 3 threads | 48.7 s | 48.0 s |
| spill of the F2 run | 5.46 MB | 5.68 MB |

One run each, so the times show only that the cost is not over a few in a hundred. The spill grows by about
1.5 bytes a sample at each repeat record. Peak memory is the same within its spread (240 to 400 MB).
An F2 run stopped in its writing pass and resumed writes the records of an unbroken run, byte for byte;
so do 1 and 3 threads. Building the shares is not skipped when the filter is off.

## Tests

New tests cover the shares from the fit's three numbers (losses only, both neighbours listed, a far allele,
a substitution, no fit, a multiplier, two read groups, dropped alleles, bundles, flank deletions),
the score (homozygotes at 20% stutter are no duplication; a real one with raised depth is still found; any
stutter from 1 to 3,000 samples at 1 and 300 reads gives a finite score), the spill, and the way from
the record to the scorer, inside the test that stops and resumes a run.

**17 deliberate wrong changes were made, one at a time.** Among them: the two shares swapped (in three
places), the multiplier forgotten, one read group ignored, unlisted lengths left in the count, carriers
scored without the shares, the shares not handed on at each step. The tests caught 16. The one that
survived took every molecule's stutter at one repeat count; a test for it was added and catches it.

The whole suite passes on macOS (6,283 passed, 16 ignored). Three recorded checksums of small VCFs were
recorded again: only the score of their one repeat record moved (−4.47 to −4.60, for example), and in one the
header's cut with it. With no shares handed to the filter the old checksums return exactly. They were
recorded on macOS and hold on Linux too (rick).

## Limits

- **The stutter is the class's, not the locus's.** A locus that stutters well above other repeats of its
  length still shows reads the filter does not expect.
- Reads of the F2 and tomato tests are at 1 to 3 a sample. The defect shows at 30, which only the
  400-sample cohort covers.

## To compare on rick

Build 9adeaed3 (before) and this branch (after). Same psps, parameters and segments for both.

1. (Done without refinement, see above.) **`natural_F0`, 400 samples**, with segments and refinement, and without segments: records with
   `hiddenDup` (43 and 0 before); wrong STR genotypes over all samples (10,798 with segments, 8,327
   without) and in the samples at 30 reads (947 and 330). With segments they should come down to about the
   numbers without. List any record still dropped, with its reads and repeat.
2. **The stutter benchmark** (`str_stutter_benchmark.md`), PCR and PCR-free, each depth and cohort size:
   repeats dropped by the filter, and right STR genotypes. Also one sample alone.
3. **The simulated cohorts with planted duplications** (the filter's 20,411 → 86 false calls, and the F2 with
   segments): planted duplications still dropped, repeats and SNPs apart.
4. **HG002 genome**, one sample, and the trio: false and true STR, SNP and indel calls; how many
   records change `FILTER`, repeats apart. Every SNP outside repeats must have the same `PARALOG_LR`,
   except those written out of a repeat record's flank.
5. **Tomato, 63 accessions, whole genome**, with and without segments: as the table above. Always look at SRS3394598 apart.
6. Time, peak memory and spill size of 1 and 5.
7. (Done.) `cargo test --lib cross_platform_digests` on Linux, for the three new checksums.
