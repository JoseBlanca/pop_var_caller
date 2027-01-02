# Bugs found by running pvc, January 2027

Items 2.3, 2.4 and 2.5 of the [cleanup plan](../../cleanup_plan_2027-01.md). Branch `cruft-bug-hunt`,
from commit 70ac3234a of `cruft-removal`, 2027-01-02. pvc was built with debug assertions and overflow
checks on (`cargo build --profile soak`).

## Summary

**Calls do not depend on the number of threads, on how the genome is cut, or on the route, and without
genotype refinement they do not depend on the order of the samples.** No assertion failed in any normal
run. Three bugs were found and fixed, and three more need a decision.

| what | effect for a user | state |
|---|---|---|
| Calling at ploidy above about 10 can fill the memory | 12 tomatoes at 3 reads and `--ploidy 16` passed 24 GB before I stopped it. The manual offers ploidy 1 to 16 | fixed |
| A damaged resume point gives other calls, or a crash | One changed digit in `resume.json` or `coverage-histograms.tsv`: `resume-calling` ends normally with other calls | fixed |
| A segments file that contradicts itself was read | Inbreeding segments listed for a sample marked as not having them were ignored in silence | fixed |
| Samples without reads raise QUAL in some records beside repeats | SL4.0ch01:13832100 has QUAL 185.3, of which 74.9 comes from samples that have no read there | decision |
| `--refine-genotypes` depends on the order of the samples | 12 tomatoes at 3 reads, files listed backwards: 256 of 37,512 genotypes differ | decision |
| `PARALOG_LR` below about −35 is rounding | The number written is wrong, and changes with the order of the samples. No call or filter changes | decision |

## Data

| name here | samples | reads a position | ground |
|---|---|---|---|
| tomato, shallow | 12 accessions, and one of them alone | about 3 | 3 regions of 100 kb: SL4.0ch01:3406886, SL4.0ch01:13806669, SL4.0ch02:2182899 |
| tomato, as sequenced | the same 12 | 3 to 27 | the same |
| tomato, three lanes | one of the shallow accessions dealt into 3 read groups, alone and with 4 others | about 3 | the same |
| GIAB, deep | HG002, HG003 and HG004, and a half-depth copy of each; HG002 alone | about 290, and half | 12 benchmark regions, 107,989 bases |
| tiny | 8 samples cut from HG002 and HG003 | deep | 2 contigs of 10 kb; only for the damaged files |

## Fixed

### 1. High ploidy could fill the memory

An STR record and a SNP or indel record that overlap are joined into one. A sample heterozygous in
both has to be told which copy of one goes with which copy of the other. pvc listed every order of
the copies and dropped the repeated ones: 2 orders in a diploid, 40,320 at ploidy 8 and 2 × 10¹³ at
ploidy 16. The list was kept whole.

Copies that carry the same allele can change places, so almost all those orders are the same. Eight
copies of each of two alleles on both sides have 9 different pairings. pvc now goes through the
different ones only (`for_each_pairing`, `src/run/edge_deletion_gathering.rs`). A test compares them
with the full list for every genotype of up to 5 copies, over three alleles: same pairings, same order.

The 12 tomatoes at ploidy 16 now take 3.1 seconds and 293 MB. At ploidy 4 and 8 the calls are the same as
before the change.

### 2. A damaged resume point gave other calls, or a crash

A run that fails after calling keeps its calls in a directory, and `pvc resume-calling` finishes it.
The finished calls in that directory already had checksums. The two small files beside them did not.

I damaged each file at random and resumed: numbers changed, lines lost, repeated or moved, text cut.

| file | trials | before: crash or very large memory | before: other calls, no message | after the fix (new trials) |
|---|---|---|---|---|
| `resume.json` | 3,000 | 3 crashes, and 1 run that reached 1.7 GB | 136 | 1,500: none of either |
| `coverage-histograms.tsv` | 800 | 0 | 52 | 500: none of either |

The crashes were an overflow in `src/neighbour_evidence/peak.rs` from a huge margin and an impossible
allocation from a huge count of records. The other calls came from valid but different values: one digit
of an inbreeding coefficient, a segment's position, a sample's name.

Both files now carry a checksum, and a file that fails it is refused with a message naming it. A
directory written by an earlier pvc, without checksums, is still read. In the trials on the histograms
before the fix, the size recorded in `resume.json` was corrected after each damage, so that the damage
reached the reader; a change of size was already refused.

### 3. A segments file that contradicts itself

`<parameters>.segments.tsv` gives each sample an outcome, and inbreeding segments only when the outcome is
`segments`. A file with `not_inbred` and segments for the same sample was accepted, and the segments were
ignored. It is refused now.

This matters only for a file edited by hand and given to `estimate-parameters --segments`. In calling,
a checksum in the parameters file already protects the segments file.

### Two scripts

- `scripts/run_invariance_oracle.sh` still fitted today's commands, but ended without a message when a
  command failed. It now says which and why. It also compares psps written from files in another order,
  `dev detect-segments`, refinement, and a run stopped and resumed.
- `scripts/read_transform_oracle.sh` ended in silence too. And on macOS its sample without reads lost the
  library name from its header, because macOS's `sed` does not read `\t` inside brackets. One of its checks no
  longer holds at depth, for a good reason (see "Reads changed in known ways" below), so that check can now be
  run as a measurement.

## For a decision

### 4. Samples without reads raise QUAL in records cut from a repeat's window

pvc calls a repeat together with the few bases beside it, and then writes the SNPs beside the repeat as
records of their own. Where two alleles of the repeat share the same SNP, the QUAL of the SNP's record is
computed again: it is the chance that no sample carries the SNP (`src/vcf/str_split.rs`, line 979).

A sample without reads enters that product with the probability it gets from the cohort's allele frequency.
Where the alternative is common, each such sample adds to QUAL, although it says nothing. In all other records
pvc leaves these samples out (`reads_said_nothing`, `src/calling/quality/mod.rs`).

At SL4.0ch01:13832100 (`C>T`, 12 tomatoes at 3 to 27 reads), 3 samples are called `1/1` and 9 are `./.`, with
`PL` `0,0,0`. Each of those adds about 8. QUAL is 185.3, and would be 110.4 without them. It never goes above
the QUAL of the whole window, which limits the error. It should grow with the number of samples without reads,
so it matters most in large shallow cohorts; that was not measured.

**Proposed: leave out of the product the samples whose `PL` are all equal.** It is one condition. I tried it and
then removed it, because it changes QUAL in files that are correct otherwise:

| cohort | records with another QUAL | largest fall | any other field |
|---|---|---|---|
| 12 tomatoes at 3 reads | 9 of 3,126 | 8.8 | none |
| the same at 3 to 27 reads | 15 of 3,706 | 74.9 | none |

I recommend it. It was found by adding a sample without reads to five tomatoes: QUAL rose by 2 to 4 in 4 of
2,283 records.

### 5. Refined genotypes depend on the order of the samples

This is written in the specs (`neighbour_evidence_pass.md` §3.3, `neighbour_evidence_phasing.md` §5), but
its size was not known. Each sample's random draws are seeded by its place in the list, and samples equally
alike are taken in list order. With `--refine-genotypes` and the psps listed backwards:

| cohort | genotypes that differ | of these, one side is a no-call | GQ of 20 or more on one side |
|---|---|---|---|
| 12 tomatoes at 3 reads | 256 of 37,512 | 174 | 49 |
| the same at 3 to 27 reads | 44 of 44,460 | not counted | not counted |

At SL4.0ch02:2251829, sample SRS3394709 has 2 reads with the reference and 11 with the alternative. In one
order it is `1/1` with GQ 4, and in the other `0|1` with GQ 38.

The two routes differ for the same reason: `call-from-psps` takes the samples by name, and
`call-from-alignments` in the order of the command. Two people calling the same data can get different
genotypes without knowing why.

**Proposed: seed the draws and break the ties by sample name.** The order would then not matter. It costs
one sort. It changes refined calls once, by about the numbers above, so I did not do it. Accuracy should not
change, because both orders are equally arbitrary, but that was not measured.

### 6. `PARALOG_LR` below about −35 is rounding, not evidence

`PARALOG_LR` says how much better a hidden duplication explains a site than a real variant does. In the
deep GIAB cohort, 36 of 214 records have exactly −37.3118, and −37.7343 when the psps are listed
backwards. They are unrelated sites where all six samples are `1/1`, such as chr11:5795002.

The score needs the probability that at least one sample carries the duplication. pvc computes it as one
minus the probability that none does (`polymorphic_duplication_log_likelihood`,
`src/paralog/locus_score.rs`). When that second number is 1 to all the digits the computer keeps, what is
left is rounding, about 10⁻¹⁶, whose logarithm is −37. On six samples like those of chr11:5795002, adding
the same terms without the subtraction gave −111 where pvc gave −37.

Nothing else changes: at −37 or −111 the probability of a duplication is written as 0. In 8 other records
with a score between −24 and −34 the two orders differed by 0.0001 to 0.015.

**Proposed: leave the computation and say in the VCF header and the manual that values below −30 mean only
"far below".** The exact sum needs more work in the filter's inner loop, for a number nobody uses. Writing
−30 for anything lower is the other cheap option, and it changes the output. The script above ignores the
differences below −20 between two orders of the samples.

## What was compared

"Same" means every record equal, byte for byte. Sample columns were put in one order, and the header lines
with the command and the log's name were left out.

| comparison | data | result |
|---|---|---|
| `estimate-parameters`: 1, 2 and 4 threads; psps listed backwards; parameters and segments | all but the lanes | same |
| `dev detect-segments`: threads, order, and against the file of `estimate-parameters` | the cohorts | same |
| `estimate-parameters --segments` against its own search | shallow and as-sequenced tomatoes, deep GIAB | same |
| `call-from-psps`: threads, building regions of 7,919 bases, windows of depth read by each record | all but the lanes | same |
| `call-from-psps`: building regions of 100 bases and of 100 Mb | shallow tomatoes | same |
| `call-from-psps`: psps listed backwards | all but the lanes | same, but for `PARALOG_LR` in deep GIAB (finding 6) |
| `call-from-alignments`: threads, order; against `call-from-psps` with the same parameters | all but the lanes | same |
| regions called together or one by one, filter off | all but the lanes | same |
| refinement: threads, building regions, stopped and resumed | the cohorts | same |
| refinement: order | the cohorts | differs (finding 5) |
| refinement against none | the cohorts | same sites; an alternative that no sample keeps is dropped, as specified |
| contamination fit and its calls: threads and order | shallow tomatoes, deep GIAB | same |
| one sample in three files: order of the files, three files or one, both routes | three lanes | same calls |
| `generate-psps`: alignments listed backwards | shallow tomatoes, one of them | same, but for the command and the date in the header |
| without the repeat model (`--generic-path-only`): threads; one route against the other | shallow tomatoes | same |
| `repeat-catalog`: 1, 2 and 4 threads | 35 Mb of tomato, an empty contig, one of 1 base and one that is all repeat | same |

`call-from-psps` with refinement and `call-from-alignments` with refinement gave the same calls on deep GIAB,
where the files of both were in the same order.

### Reads changed in known ways

`scripts/read_transform_oracle.sh`, with five shallow tomatoes, and with the GIAB trio at 290 reads and at 30.

| change | expected | found |
|---|---|---|
| a sample without reads added | nothing changes | GIAB: nothing. Tomatoes: finding 4, and the last written digit of `AF` in 216 of 2,283 records and of `GP` in 7 genotypes |
| every read given twice | no QUAL falls, no sure genotype changes | 30 reads: held. 290 reads: QUAL falls in 88 of 224 records. It is near its limit of 9,999 there, and only the penalties can grow. Of the 24 falls that the script lists, 23 are below 26 and one is 121; no sure genotype changes |
| the strand of every read changed | genotypes stay | tomatoes: held. 290 reads: 5 genotypes change. 30 reads: 2 change |

The strand result is not a bug. Since December 2026 pvc corrects the quality of a base by the run of equal
bases that the sequencer read before it, and changing the strand moves "before" to the other side. With that
rule made blind to the strand in a trial build, no genotype changed at 290 reads. At 3 reads there are too few
mismatches to measure the correction, so nothing changes.

Because of finding 4 and of the last digit of `AF`, the script still reports the added sample as a failure on
shallow tomatoes.

Refinement was also found to change QUAL in 10 of 3,126 records, which the spec said it never does. All are
records cut from an STR window where alleles were joined, whose QUAL is computed again from the refined
genotypes (SL4.0ch01:3429386, 26.3 to 57.5). I corrected the spec, not the program.

**Every option of calling, and the main ones of `generate-psps` and `estimate-parameters`,** ran on shallow
tomatoes, one shallow tomato, deep GIAB and HG002 alone: ploidy 1, 4, 8 and 16, satellites, depth and allele
limits, declared inbreeding, batches, small refinement windows. Apart from ploidy 16 there was no crash, no
`NaN`, and no failure without a clear message.

**Damaged parameters and segments files**, 3,000 trials each on the real program: no crash, no hang, no large
memory. Of the parameters files 2,126 were refused, 757 gave the same calls and 36 other calls. Of the
segments files, whose checksum I corrected after each damage, 2,588 were refused, 258 gave the same calls and
63 other calls. The files that gave other calls held values a user could have written. The parameters file is
meant to be edited, so it has no checksum. The remaining trials left the file unchanged.

Two seeded tests stay in the suite: 20,000 damaged segments files (`src/segment_detection/file.rs`) and 2,000
damaged copies of each file of the resume point (`src/run/paralog_filter/resume/tests.rs`).

## Not covered

- Cohorts of hundreds or thousands of samples, and whole genomes.
- CRAM input, except in `scripts/code_quality_oracle.sh`; every other input was BAM.
- Damaged psps, catalogs and alignment files: `fuzz/` covers psps, and the others were not tried.
- Duplicated segments on real data at depth: the search needs five samples, and here three of the six GIAB
  samples are copies. Segments covering a whole contig were tried on the tiny cohort only.
- Whether any of these calls is right. These runs compare pvc with itself.

## Checks before finishing

`cargo test --lib --tests` passed (6,158 library tests). `cargo clippy --all-targets` and `cargo doc` gave no new
warning. `scripts/code_quality_oracle.sh --identity` exited 0: all 71 checksums match. No inner loop was touched.
