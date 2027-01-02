# Each read of a joined record keeps its own chance of being misplaced

*2027-01-02, branch `read-own-chance`, from `cruft-removal` (1de9f7622). It builds the fix recommended
in [`flat_likelihoods_with_good_reads_2027-01-02.md`](flat_likelihoods_with_good_reads_2027-01-02.md)
§6. "Before" is 1de9f7622 and "after" is eeefd9ae8.*

## 1. The result

pvc gives each read a chance of having been mapped here although it comes from another copy of the
sequence. Where a sample has several records inside one site, pvc follows each read from record to
record. Until now each read took the average chance of the reads that share its bases, so one read
from elsewhere spoiled the good reads beside it. Now each read keeps its own.

- **Tomato, 63 samples over 1 Mb:** 146 genotypes change, and 485 genotypes recover a PL margin that
  was half or less of what it is now. Of the 138 changed genotypes that can be compared with their read
  counts, 91 now agree and 39 agreed before.
- **HG002 at 10 reads a position, alone:** the VCF does not change, so no false call comes back.
  Called with its parents, PLs move slightly and no call or genotype changes.
- **Cost:** psps between 0.1% smaller and 2.0% larger; up to 1.6% more instructions. All psps must be
  made again.

The **PL margin** is the second smallest PL: how much worse the second genotype is than the best.

## 2. What was built

**Each observation lists the reads its totals do not describe.** An observation is one sequence that
reads of one read group showed at a record, with the totals of those reads. Beside the totals it now
names:

- every read with a chance above 1 in 1,000 of coming from elsewhere, with that chance;
- every read whose *read class* is not the commonest one in the observation. A read class is a band of
  mapping quality plus where the mate lies, and it sets the part of the chance that comes from
  mapping quality.

When records are joined, a read that is listed takes its own values. A read that is not takes the
mean of the well-placed reads, which are all below 1 in 1,000
(`SequenceObservation::ln_placed_of` and `class_of`, `src/locus_generation/singled_out.rs`).

**Two overlapping mates count as one read, and take the worse of the two.** pvc already treats such
a pair as one read. At some records of the site it may be seen through one mate and at some through
the other, and each mate has its own chance and class. The pair takes the higher chance, and the
class with the lower mapping quality, as it already takes the lower base quality.

**The class had the same fault, and is fixed with the same list.** On the 63 tomato samples over 1 Mb,
478,012 of the 7,798,000 reads followed across records (6 in 100) had been given a class that was not
theirs.

**Nothing changes where nothing is joined.** One sample alone, and a site that is one record in the
sample, use the totals as before.

### How much the short list loses

The exact rule would store every read's chance. On the 63 samples over 1 Mb, the list against the
exact rule gives:

| | result |
|---|---|
| genotypes that change | none |
| genotypes with any PL that differs | 7,035 of 171,995 in multi-base records |
| largest difference in one genotype's PLs | 1 for the median genotype, 6 at the 99th percentile, 29 at most |
| difference in the PL margin | 0 for the median genotype, 1 at the 99th percentile, 4 at most |

So 1 in 1,000 is a fine enough limit.

### The psp, version 1.9

- **Added:** the list, as the last field of each record.
- **Removed:** the marks of which read pair shows which difference, and the totals of the reads'
  stated errors per read group. I checked that the totals served only to confirm that they and the
  fitted error rates named the same read groups, and that no fit or call read their values. With
  them goes one byte of the same summary that was always zero. Each removal is its own commit. All
  VCFs and parameters files stayed the same, except for the digests of the psps that they quote.
- **Old psps are refused**, and the message says to run `generate-psps` again.
- The filter's temporary file keeps layout number 6. It holds VCF lines and the scores' inputs, no
  observations, so its layout has not changed (`src/run/paralog_filter/spill.rs`).

The list first held each read's position in the observation's read list, and HG002's psp at 300 reads
a position grew by 6.5%. A position changes whenever an earlier read ends. The list now holds the
read's identifier, which stays the same from record to record and so compresses well. The growth from
the list fell to 2.2%.

## 3. Tomato: what changes

Calls with the default parameters, except the 16 samples, which use fitted ones.

| | 63 × 1 Mb | 63, 300 kb | 16, 100 kb | 315, 30 kb |
|---|---:|---:|---:|---:|
| genotypes with reads in multi-base records | 171,995 | 45,236 | 4,259 | 37,223 |
| any PL differs | 15,974 | 1,846 | 137 | 381 |
| margin was half or less of the new one (new one 10 or more) | 485 | 63 | 5 | 10 |
| margin was under 10 and is now 20 or more | 182 | 22 | 2 | 3 |
| margin is now half or less of the old one (old one 10 or more) | 36 | 3 | 0 | 0 |
| written genotype changes | 146 | 7 | 2 | 1 |
| records only before / only after | 25 / 28 | 3 / 5 | 0 / 0 | 0 / 1 |
| QUAL up / down by more than a tenth | 134 / 26 | 20 / 2 | 9 / 0 | 2 / 0 |

Every difference is in a multi-base record. Most of the records written only before or only after are
the same position with another list of alleles: counted by position, 8 are lost and 11 gained in
the 1 Mb.

The own chance accounts for 144 of the genotype changes. Adding the class fix on top changes 5 more
genotypes and 9,894 PLs, half of them by 4 or less, and lowers QUAL by more than a tenth at 31
records.

### The three examples

| site | sample | reads (ref, alt) | before | after |
|---|---|---|---|---|
| SL4.0ch01:3496401 `TGA>TGG` | SRS3394713 | 0, 6 | `./.`, PL 0,0,0 | `1/1`, PL 221,18,0 |
| SL4.0ch01:18792974 `TAA>CAA` | SRS3394594 | 7, 1 | `1/1`, PL 1,2,0 | `0/0`, PL 0,21,267 |
| SL4.0ch01:32991027 `TAAA>TCAA` | SRS3394698 | 11, 1 | `./.`, PL 0,0,0 | `0/0`, PL 0,33,415 |

The first is from the 16-sample run, the other two from the 63 samples over 1 Mb.

### Are the changed genotypes better?

There is no truth for tomato. As a rough check, I compared each changed genotype with its read
counts: two alleles if the second has 20 reads in 100 or more, otherwise one. This comparison covers
the 63 samples over 1 Mb.

| | genotypes |
|---|---:|
| agrees with the counts after, not before | 91 |
| agreed before, not after | 39 |
| agrees neither time | 8 |
| to or from `./.`, not compared | 9 |

(These add to 147 and not 146, because the two scripts pick genotypes slightly differently: this one
also takes those without reads or a PL.)

Some of the 39 look worse, and the cause is probably the site and not this change. At 2223894
`GAAAA>GAATA`, one sample has 45 reads for the reference and 8 for the variant. It was `0/0` and is
now `0/1`, PL 23,0,1487. At 15083971 about 4 reads in 10 show the variant in most of these inbred samples,
which looks like a hidden duplication. There the old fault had been hiding false heterozygotes.

## 4. HG002 against the truth

Counted by position and alleles against GIAB v4.2.1. Every number is the same before and after.

| HG002 called | reads a position | regions | SNPs: true / false / missed | indels: true / false / missed | rows that differ |
|---|---:|---:|---:|---:|---:|
| alone | 10 | 1,000 | 6,511 / 25 / 341 | 1,052 / 20 / 157 | 0 |
| with its parents | 10 | 100 | 717 / 5 / 64 | 126 / 1 / 13 | 0 |
| with its parents | 5 | 100, other set | 438 / 3 / 50 | 55 / 1 / 3 | 1 |
| with its parents | 10 | same | 481 / 1 / 7 | 56 / 1 / 2 | 2 |
| with its parents | 30 | same | 488 / 1 / 0 | 58 / 0 / 0 | 5 |
| with its parents | 300 | same | 488 / 0 / 0 | 58 / 0 / 0 | 43 |

In the rows that differ, only PLs and the numbers computed from them move. No genotype changes.

**The benchmark of 67fa410d could not be repeated as it was.** That was HG002 at 10 reads a
position over 151 Mb, and its data are not on this machine. Two things say its false calls do not
come back:

- HG002 was called alone there, and a sample called alone has no joined records. All of my
  single-sample VCFs are the same before and after.
- The report of that day gives the 300 fewer false SNPs (5,251 to 4,943) to a limit on how small a
  read's error may be, and says the commit's own rule for joined records did not change the count
  ([`read_weight_2026-12-11.md`](../implementations/read_weight_2026-12-11.md) §4). That limit is untouched.

**Not measured:** human samples in a large cohort, where more records are joined.

## 5. Cost

Medians of three runs of each build, in alternating order, at two threads (`generate-psps` has no
thread setting). Other work was running on the machine, and the time of one build varied by more than a
quarter between runs, so **the instructions are the measure to read**. The timed check is still to be done.

| command | data | instructions | wall time, s | memory, MB |
|---|---|---:|---:|---:|
| `generate-psps` | 1 tomato, 1 Mb | +1.3% | 2.5 → 2.4 | 321 → 326 |
| | 63 tomatoes, 1 Mb | +1.6% | 92.4 → 88.5 | 478 → 477 |
| | 315 tomatoes, 30 kb | +0.5% | 9.8 → 10.8 | 62 → 62 |
| | HG002 at 10 | +0.5% | 11.5 → 12.1 | 144 → 139 |
| | HG002 at 300 | +0.7% | 27.5 → 28.3 | 129 → 127 |
| `call-from-psps` | 1 tomato | +0.1% | 1.3 → 1.3 | 196 → 192 |
| | 63 tomatoes | +1.4% | 14.6 → 14.8 | 361 → 379 |
| | 315 tomatoes | +0.4% | 3.1 → 3.0 | 304 → 316 |
| | HG002 at 10 | 0.0% | 6.0 → 5.9 | 216 → 223 |
| | HG002 at 300 | −0.1% | 5.0 → 5.0 | 523 → 533 |
| `call-from-alignments` | HG002 at 10 | +0.9% | 12.9 → 13.4 | 141 → 150 |
| | 63 tomatoes, 300 kb | +1.6% | 12.5 → 13.3 | 2,223 → 2,225 |
| | 315 tomatoes, 30 kb | +1.0% | 6.3 → 6.7 | 716 → 721 |
| | HG002 and parents at 300 | +0.8% | 57.5 → 62.0 | 691 → 708 |

**Memory is not settled to within 2%.** Several rows rise by 2 to 6%, but runs of one build differ by
as much: `call-from-psps` on 63 tomatoes took 356 to 376 MB before and 360 to 390 MB after, and the
trio at 300 took 659 to 696 MB before and 679 to 736 MB after. The lists themselves are not the cause. I built
pvc without keeping them, and the trio at 300 took as much memory as with them (693 and 713 MB).

| psps | before, bytes | after, bytes | change |
|---|---:|---:|---:|
| 1 tomato, 1 Mb | 10,805,689 | 10,839,771 | +0.3% |
| 63 tomatoes, 1 Mb | 649,776,799 | 653,845,736 | +0.6% |
| 315 tomatoes, 30 kb | 57,132,741 | 57,099,289 | −0.1% |
| HG002 at 10, 1,000 regions | 44,329,887 | 44,402,893 | +0.2% |
| HG002 at 300, 100 regions | 20,795,531 | 21,214,507 | +2.0% |

At 300 reads a position, most of the list's growth is the read classes: the list adds 1.8% with the
classes alone, and 0.3% with the chances alone.

## 6. Checks

- `scripts/code_quality_oracle.sh --identity` exits 1, as intended. The VCFs of hg002, tomato1 and
  tomato3x are the same apart from the digests of their psps. So is every parameters file, segments
  file and coverage histogram. The VCFs of tomato16, tomato63 and tomato315 differ. The coverage windows of
  tomato63 and tomato315 differ because they have one line for each written record.
- `call-from-psps` and `call-from-alignments` write the same records for tomato16 and tomato315, and
  for the 63 samples over 1 Mb.
- Two new tests fail under the old rule: one misplaced read among good ones in a joined record, and a
  pair whose two mates have different chances.
- The fuzz fixture's psps were of version 1.1, so those targets had been testing only the refusal
  of an old file. They are made again. The fuzz crate compiles. The targets were not run, because
  `cargo fuzz` is not installed here.

## 7. Other things that were waiting for a new psp version

None is included, because none is both small and without effect on calls.

- The table of misreads by length of the preceding run, in the psp's header. Today it is only in the
  log (`context_errors_2026-12-11.md` §8, `runclass_shallow_2026-12-11.md`).
- How many of the reads that cover only part of a repeat are on each strand (`str_context_error.md`).
- The names of the reads behind each repeat allele, or their flanking bases
  (`issue1_str_neighbour_split_2026-11-28.md`).
