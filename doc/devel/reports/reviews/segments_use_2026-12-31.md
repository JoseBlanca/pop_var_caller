# Review: using the duplicated and inbred segments in the fits and the calling

*2026-12-31. Reviewed: `git diff 28032e73..56fc292c`, the part that uses the segments file
(`--segments` in `estimate-parameters` and `call-from-psps`, refinement, `resume-calling`, the final
filter). How the segments are found was reviewed by somebody else. Production code was not changed.*

## Summary

**One error writes wrong genotypes with high confidence, and should be fixed before the segments are
used for results (B1).** It is at the ends of the segments, so it is rare: 8 genotypes in 4 Mb of 63
tomatoes. Three more things should be fixed (M1–M3), and five are small.

| id | severity | what | changes output |
|---|---|---|---|
| B1 | Blocker | a carrier whose record crosses the end of its segment is called reference, from half of its evidence | yes, at segment ends |
| M1 | Major | `call-from-alignments` accepts parameters fitted with a segments file, without a word | a refusal |
| M2 | Major | a segments file with no segment in it changes the final filter | yes, for cohorts under 5 samples |
| M3 | Major | eight of nine wrong uses of the segments, made on purpose, pass every test | no |
| Mi1 | Minor | the parameters copied from a run's log no longer say that they were fitted with segments | a refusal |
| Mi2 | Minor | impossible positions in the file are accepted | refusals |
| Mi3 | Minor | the resume manifest changed and its format number did not | a refusal |
| Mi4 | Minor | specs and one message do not say what the code does | no |
| Mi5 | Minor | the segments file is read twice, once for its digest and once for its lines | no |

What was tried and is right is in *Checked, and right*. It includes the coordinates, the sample order,
1 to 3 threads, one chromosome at a time without refinement, and `resume-calling`.

Data: *F2* is the simulated cohort of 100 samples at 1 read and their 2 parents at 30, 4 Mb, with known
genotypes. *Tomato* is the 63 accessions cut to about 3 reads, 4 Mb of chromosome 1 (5–7 and 10–12 Mb),
called with `--defaults` and with the segments `detect-segments` finds in them. The program was built
with debug assertions and overflow checks on.

## Blocker

### B1. A record that crosses the end of a segment is called reference

- `src/run/psp_source.rs:676` (the records dropped), `src/run/cohort_merge/build.rs:1895` (the rule
  that no longer holds)
- **Confidence:** High
- **Problem.** On the generic path a psp holds a record for every position the sample's reads covered. Each
  of a carrier's records that touches its segment is dropped, and those before it stay. When a deletion or an insertion makes the cohort's record several
  bases long and the segment starts in the middle of it, the carrier keeps its first few positions. The
  merge fills the missing ones with the reference: it takes a position without a record as one where the
  reads did not differ. That was true until records began to be dropped.

  **SL4.0ch01:11070998, `TAATAAAAAAATG` → `TAATAAAAAAAATG`.** The segments of 8 accessions start at
  11,071,001, the fourth base of the record:

  | accession | without segments (GT, GQ, reads ref,alt) | with segments |
  |---|---|---|
  | SRS3394606 | `0\|1`, 41, 4,2 | `0/0`, 40, **8,0** |
  | SRS3394594 | `0/1`, 12, 1,3 | `0/0`, 36, **5,0** |
  | SRS3394579 | `1/1`, 4, 0,4 | `0/0`, 47, **4,0** |

  All 8 change to `0/0`, at a GQ from 20 to 47. The site goes from QUAL 328.0 to 5.1, and its AF from
  0.149 to 0.009, for the whole cohort.
- **How often.** In the tomato 177 genotypes of a carrier are at a record that crosses an end, and 144
  are called. Of the 93 that can be compared with the run without segments, 8 changed genotype.
  In the F2, with 45,591 segments whose ends were placed inside multi-base records, 1,356 crossing
  genotypes were called and 336 changed. With the simulated truth, 45 went from right to wrong and 8
  from wrong to right. chr1:575481 `CTAG` → `CT`, sim026: three reads show the deletion (`1/1`, GQ 25),
  and with segments the call is `0/0`, GQ 26, reads 3,0.
- **Evidence.** `tmp/edges.py`, `tmp/f2.sh`, `tmp/tom.sh` make the runs; `tmp/inside.py` and
  `tmp/change.py` count them (in this worktree, not committed).
- **Proposed fix.** Judge the sample at the cohort's record and not at its own: once a locus is
  closed and its span known, leave out every member of a sample one of whose segments touches the span.
  Dropping the records at the psp can stay, because it saves work. The fix has not been tried. The carrier is then `./.` in the whole
  record, which is what `segments_file.md` says and what refinement already assumes
  (`neighbour_evidence/stage.rs:786` tests the written `REF`). The first pass of `estimate-parameters`
  uses the same merge and is fixed with it. Test: a carrier homozygous for a deletion, its segment
  starting one base after the record's start.
- **Changes output:** yes, only at records that cross a segment's end.

## Major

### M1. `call-from-alignments` accepts parameters fitted with a segments file

- `src/cli/call_from_alignments.rs:637`, `src/cli/inbreeding_segments.rs` (`line_of_a_command_without_segments`)
- **Confidence:** High
- **Problem.** `segments_file.md` §5 says that such parameters are refused by a run given no segments
  file. Only `call-from-psps` checks. `call-from-alignments` cannot take segments, so it calls the
  duplicated segments under numbers that describe the samples without them. It does not log it either:
  the line it has for inbred segments is written when `[autozygosity]` holds rows, and here it holds none.
- **Evidence.** The test `review_parameters_fitted_with_a_segments_file_are_refused` in
  `tmp/review_tests.patch` fails: *"the run went on and wrote its calls"*, and no line of the log names
  segments.
- **Proposed fix.** Call `refuse_parameters_fitted_with_other_segments(parameters, None)` there, with
  a way out that fits: fit again without `--segments`, or call with `call-from-psps`.
- **Changes output:** a refusal where there were calls.

### M2. A segments file without segments changes the final filter

- `src/cli/call_from_psps.rs:515` (`with_the_carriers_left_out(args.segments.is_some())`)
- **Confidence:** High
- **Problem.** Below 5 samples `detect-segments` writes a file with no segments, and says that *"the fits
  and the calling do what they do without segments"*. The filter does not. It changes to the model in
  which one-copy samples may carry either allele because the option was given, not because anybody was
  left out. That model needs the carriers to be gone.
- **Evidence.** Tomatoes SRS3394549, 550 and 551, `--defaults --hidden-dup-tag`, with and without the
  file `detect-segments` wrote for them. 28,423 records in both; `PASS` 2,631 without the file and
  **2,186 with it**, `hiddenDup` 25,663 and 26,164. In three samples at 30 reads, one of each genotype
  and all at normal depth, the score goes from −28.3 to −6.5.
- **Proposed fix.** Use the other model only where segments were looked for: no sample of the file has
  the outcome `too_few_samples`. Not "some sample has a duplicated segment": a cohort that was looked at
  and has none is a different case, and is the owner's to decide.
- **Changes output:** yes, for cohorts under 5 samples given a segments file.

### M3. Wrong uses of the segments that no test notices

- `src/cli/call_from_psps/tests.rs`, `src/run/psp_source.rs`, `src/neighbour_evidence/stage/`,
  `src/parameter_estimation/joint/census.rs`
- **Confidence:** High
- **Problem.** Nine wrong changes were made on purpose, one at a time. **The tests noticed one**: the
  segments given to the samples in reverse order. These eight pass:

  | wrong change | where |
  |---|---|
  | the final filter never uses the model for carriers left out | `call_from_psps.rs:515` |
  | the inbreeding in the segments file is not used | `call_from_psps.rs` |
  | the file's inbreeding replaces a coefficient the user gave for a sample | `segments_of_the_run.rs`, `inbreeding` |
  | a psp record is dropped by its first base only, not by any base in a segment | `psp_source.rs:676` |
  | refinement leaves a carrier out by the record's first base only | `neighbour_evidence/stage.rs:786` |
  | the shallow tables of the first pass are made with the carriers' reads in | `estimate_parameters/inbreeding_segments.rs` |
  | the loci left out of the fit are those of another sample | `joint/census.rs` |
  | the repeats in a carrier's segments are not left out of the fit | `joint/census.rs` |

- **Evidence.** `tmp/mut.py` (the changes) and `tmp/mut.out`. Then the eight together, with
  `cargo test --lib --tests`: 6,147 library tests and all the integration tests pass
  (`tmp/mutall.log`). Whether each change alters a real run's output was not measured.
- **Why.** The calling fixture has two samples, a file without inbred segments, no filter score,
  and a segment of one base or of a whole contig. The test at the psp source has records that never cross
  the start of the segment. The tests of the loci left out stop before the fit's own reading of the census.
- **Proposed fix.** A test for each row. The first three and the last three can compare two runs or two
  fits; the fourth and fifth need a record several bases long, as B1 does.
- **Changes output:** no.

## Minor

### Mi1. Parameters copied from a run's log lose the segments file's digest

- `src/calling/parameters_file/from_run_parameters.rs:462` (`autozygosity: None`)
- **Confidence:** High
- **Problem.** A calling run writes its parameters in its log, to be *"passed back with `--parameters`"*.
  The section with the digest is not among them. Those of a run fitted with segments then pass for
  parameters fitted without.
- **Evidence.** The block copied from the F2's `call/c.log` is accepted without `--segments`, given
  `--no-inbreeding-segments`; the parameters file that run had read is refused by the same command. Given
  another segments file it is accepted too, with the warning that it *"was fitted without them"*, which is
  false.
- **Proposed fix.** Carry `segments_file` through `TheRunsNumbers`, as the fit's other origins are.
- **Changes output:** refusals only.

### Mi2. Impossible positions in the segments file are accepted

- `src/segment_detection/file.rs` (`parse`), `src/cli/segments_of_the_run.rs:71`
- **Confidence:** High
- **Problem.** The file has what is needed to notice an edit, and it is not used. Each case below was
  one line changed in a file of the F2:

  | change | result |
  |---|---|
  | first position 0 | accepted |
  | last position 99,000,000 on a contig of 1,003,117 | accepted; the log then counts 98.5 Mb more |
  | a whole segment beyond its contig | accepted: it does nothing |
  | an end moved, so the bases no longer add up to the `sample` line's | accepted: that field is not read |
  | copies `NaN`, probability `-7` | accepted |
  | a sample that is not in the run added at the end | accepted |
  | the first `inbreeding` line of a contig at 900,000 | accepted, and used from position 1 |
  | last position 18446744073709551615 | overflow in `last + 1 - first`: a panic with overflow checks, a wrong count in a release build |

  Refused with a clear message, and the line's number: an empty file, one cut in half, one with a
  blank line at the end, a byte-order mark, spaces for tabs, another version, an unknown contig, ends
  the wrong way round. CRLF line ends are read correctly.
- **Proposed fix.** Pass the contigs' lengths to `parse`; require 1 ≤ first ≤ last ≤ length, the first
  `inbreeding` line of a contig at 1, the bases to add up, and no sample left over.
- **Changes output:** no, for a file `detect-segments` wrote.

### Mi3. The resume manifest changed and its format number did not

- `src/run/paralog_filter/resume.rs:52`
- **Confidence:** High for the effect; it only reaches runs stopped by one build and resumed by another
- **Problem.** `RESUME_FORMAT` is *"raised whenever a field is added, removed or read differently"*.
  `duplicated` and `carriers_are_left_out` were added and it is still 1. An older build ignores the new
  field, and this build takes its absence as "no segments": both fill the carriers' `./.`.
- **Evidence.** The F2's chromosome 1 stopped in its writing pass, `duplicated` removed from
  `resume.json`, resumed: exit 0, and 2,808 of the 4,515 genotypes inside the carriers' own segments
  are written.
- **Proposed fix.** Raise it to 2 and drop the two `serde(default)`.
- **Changes output:** a refusal for scratch directories of older builds.

### Mi4. Documents and a message behind the code

- `doc/devel/ng/spec/hidden_paralog_filter.md` has nothing about the second model, which
  every run with `--segments` uses. It is only in the plan's §3 and in comments.
- `doc/devel/ng/spec/neighbour_evidence_pass.md` does not say that a sample is left out of the records in
  its duplicated segments.
- `src/cli/detect_segments.rs`, the warning below 5 samples: false until M2 is fixed.
- `call-from-psps --help`, `--segments`: seven facts in one paragraph, one source line of 160 characters.
  "looks for the duplications still left, also where the samples without one differ among themselves" is
  hard to follow. Proposed: "the hidden-duplication filter then also considers duplications at sites where
  the samples with one copy carry both alleles".

### Mi5. The segments file is read twice

- `src/cli/segments_of_the_run.rs:52` and `src/segment_detection/file.rs` (`read`)
- **Confidence:** High that it is so; the harm is inferred
- **Problem.** The digest is taken from one read and the segments from another. A file replaced
  between the two gives a digest of one and the segments of the other.
- **Proposed fix.** `file::read` takes the text already read. The second error for an unreadable
  file goes too.

## Checked, and right

- **Inside its segments a carrier has nothing.** In the F2 with 5,911 planted segments, none of the
  23,894 carrier genotypes at records inside them has a read or a call; nor in the tomato, of 385,168.
  After refinement the same holds. AN, AC and DP add up to the columns in every record.
- **Threads.** The same bytes, header lines aside, at 1 and 3 threads in the F2, with and without
  refinement, and at 1, 2 and 3 in the tomato.
- **One chromosome at a time**, without refinement: the four together are the whole run's records, all
  columns but INFO compared.
- **Another order of the samples.** With the psps named in reverse, the same samples are left out.
- **`resume-calling`.** Killed (`kill -9`) as soon as the run can be resumed and 1 second later without
  refinement, and at 0, 4 and 10 seconds with it, then resumed at 1 or 3 threads: the VCF differs from an
  unbroken run's only in its command line and log name.
- **The fits.** An F2 without its parents, with 56 Mb of segments: 27.9 million positions and 41,580
  repeats left out, and the bases compared at repeats never go below zero. The order of the repeats
  agrees with the census writer's by reading.
- **Without `--segments`**: the pinned digests of `cross_platform_digests` were not changed since
  28032e73, and its five tests pass. The two builds were not run against each other.
- **The filter's score** is finite for 1 and 3 samples, 1 to 300 reads, and for 3,000 samples.

## Observations outside the findings

- **With refinement, one chromosome at a time does not give the whole genome's genotypes, with or without
  segments.** Chromosome 1 is the same and chromosome 2 is not. It is older than this feature.
- **What a carrier teaches the others in refinement was measured, and the answer is mixed.** Inside its
  segment a carrier used as a template says each allele is equally likely. The cohort's frequencies in
  its place were tried on 8 blocks of 200 kb, each duplicated in 35 of the 100 samples. Wrong genotypes of
  the samples that do not carry them went from 228 to 182 with the two deep parents in the cohort, and
  from 240 to 283 without them; `./.` from 1,637 to 1,417 and from 2,135 to 2,886. No change is proposed.

## Not checked

- Contamination and genetic groups with segments, beyond reading: both read the census through the
  function that leaves the loci out. No fit with `--sequencing-batches` was run.
- Real data with refinement, resumed or not; the tomato fit (stopped after its evidence was read).
- Samples at 15 reads or more: the F2 has two, and the tomato none.
- `cargo clippy` and `cargo doc` were not run. The whole test suite was run only with M3's eight changes
  in, where it passes.

## What was done about each finding (2026-12-31)

All nine were accepted and fixed on the branch `review-seg-use`. The measurements are on the F2 and the
tomato described above, with the same parameters and segments files as before.

| finding | commit | effect measured |
|---|---|---|
| B1 | 13e8a0d6 | F2: 1,356 genotypes of carriers at a segment's end, called before, are `./.` now; tomato: 144 |
| M1 | 515e4c3f | refused, with the two ways out |
| M2 | 66be48d0 | three tomatoes and a file without segments: the records are those of the run without a file |
| M3 | 66251447, 66be48d0, 13e8a0d6 | each of the eight wrong changes now fails a test |
| Mi1 | 515e4c3f | the parameters in a run's log keep the segments file's digest |
| Mi2 | 3ddb17b3 | the values listed are refused, with their line |
| Mi3 | 6dc9284e | a manifest of format 1, or without one of the two fields, is refused |
| Mi4 | a4ef35ee | three specs and the help of `--segments` |
| Mi5 | 3ddb17b3 | one read of the file |

### B1: how it was fixed

The rule has one home, the walk that closes the cohort's loci (`LocusCloser`,
`src/run/cohort_merge/close.rs`); [`cohort_merge.md`](../../ng/spec/cohort_merge.md) §4.7 is its spec. Once the records
of every sample have closed a locus, each sample with a duplicated segment touching it is left out
whole, and the records of the others are closed again. What the coordinator asked to check:

- **An allele only a left-out sample showed** is not a candidate: the records of the others are collated
  as in a cohort without it. A test compares 150 random layouts with a merge from which the sample's
  records of the locus were deleted by hand, at several region widths and numbers of regions in flight,
  coverage windows included.
- **Nobody left:** the locus is too quiet, and no record is written.
- **AN, AC, DP, candidates, phase, the final filter and the coverage windows** see a sample without
  records, because its records leave before any of them is made.
- **Repeats** have one record each, so they had no half evidence; the same rule leaves the carrier out.
- **The first pass of `estimate-parameters`** uses the same merge and is fixed with it.
- **The census has no such problem** (by reading). Its reads are counted during the walk, position by
  position, before any segment is known; what is left out is whole positions and whole repeats.
- **Without `--segments`** the added work is one look at an empty list for each locus.

One thing had to be added. A locus closed again can begin further on than the whole cohort's, past the
region it belongs to, so with segments the merge reads half a coverage window past the last locus that
begins in the region. Without that, a sample's coverage there depended on the region width (the test
above fails).

### B1: before and after

The program before the fix is 56fc292c. Both are without refinement unless it is said.

| | F2, segments ending inside records | tomato |
|---|---:|---:|
| records, before and after | 2,651 and 2,651 | 59,654 and 59,654 |
| genotypes of carriers at a segment's end, called before → after | 1,356 → 0 | 144 → 0 |
| records that differ and touch a segment's end | 117 | 12 |
| records that differ and do not | 53 | 391 |

**The records that differ and touch no end differ only in `PARALOG_POST`**, which is computed from the
records around: by 0.0015 at most, and no record passes or fails the filter for it. No genotype changes
outside the records at a segment's end.

Against the F2's truth, for the carriers at the ends:

| the carrier's call without segments → with them | before the fix | after |
|---|---:|---:|
| right → wrong | 45 | 0 |
| wrong → right | 8 | 0 |
| right → right | 254 | 0 |
| wrong → wrong | 120 | 0 |
| right → `./.` | 2,795 | 3,094 |

So the fix also gives up 254 right calls and one that a run without segments missed. Before it, of the
428 carriers' calls at the ends that the truth holds, 165 were wrong.

**The other samples change at those same records**, because the cohort's allele frequency no longer has
the carriers' false reference reads: 382 genotypes, of which, in the records that the truth holds, 68 go
from wrong to right and 66 from right to wrong; 5 more become `./.`. No net gain at 1 read a sample. In
the tomato no other sample's genotype changes.

With refinement the F2 changes further, because each sample is re-called from the others: 1,404
genotypes go from right to `./.` and 1,360 from `./.` to right; 350 from wrong to right and 371 from
right to wrong. All are within 20 kb of a record at a segment's end. This file has 45,591 segments in 4
Mb, put there to cross records. With the 5,911 planted without that aim, 15 genotypes were at an end, all
already `./.`, and the output has the same bytes before and after the fix.

At 1 and 3 threads the output is the same bytes, header lines aside, in the F2 with and without
refinement and in the tomato.

### Without `--segments`

**Before and after the fixes: the same bytes**, `##commandline` and `##pvcLog` aside, in the F2 with and
without refinement and in the tomato.

**Against 28032e73, built and run on the same psps: no genotype, QUAL, GQ or read count changes; the
hidden-duplication filter's scores do.**

| | F2 | tomato, `--hidden-dup-tag` |
|---|---:|---:|
| records in the old and the new run | 2,679 and 2,680 | 125,651 and 125,652 |
| records whose `PASS`/`hiddenDup` changes | 0 | 430 |
| records with another phase (`PS`, or `\|` for `/`) | 0 | 266 |
| samples with a coverage model | 102 and 102 of 102 | 62 and 63 of 63 |

One change explains all of it: the fit of each sample's coverage no longer takes the windows where no two
reads overlap, whose depth is exactly 1, for the one-copy peak (`without_windows_of_single_reads`,
`src/paralog/coverage_model.rs`). It came with efbbe61c and was changed by 74269fd4 and 3c70e1c8. **With that
one call undone in today's code, the output is 28032e73's, byte for byte**, in both data sets. The extra
record of the F2, chr4:374419, was removed by the old filter. That of the tomato, SL4.0ch01:11,677,467, is
a SNP beside a repeat, written apart when the repeat's own record is marked, as it is now. The phase
changes are at records near those that changed filter status, by the look of it; this was not
traced. Both data sets are shallow, 1 and 3 reads; deeper samples were not compared.

### M2

SRS3394549, 550 and 551 with the file `detect-segments` wrote for them (no segment): every record is now
the same as without the file. Before, 2,186 passed the filter against 2,631. `resume-calling` reads the decision from the
manifest; a test checks what the manifest holds for a cohort looked at, one not looked at, and no file.

### M3

Each wrong change was made again, in two groups that touch different tests, and undone afterwards. Every one
fails its test:

| wrong change | the test that fails |
|---|---|
| the filter never uses the model for segments | `the_filter_takes_its_model_for_segments_only_where_they_were_looked_for` |
| the file's inbreeding is not used; it replaces the user's | `the_segments_files_inbreeding_is_used_unless_the_user_supplied_one` |
| a psp record judged by one of its ends | `the_records_inside_a_duplicated_segment_are_dropped_and_those_across_its_ends_are_not` |
| refinement judges a record by its first base | `a_record_is_left_alone_where_a_segment_touches_any_of_its_reference` |
| the first pass reads the carriers | `the_first_pass_leaves_a_sample_out_in_its_duplicated_segments` |
| the census of another sample; repeats not left out | `each_sample_of_a_cohort_is_left_out_at_its_own_loci` |

So do four wrong changes to the new code: carriers not left out of the whole locus, no reading past the
region's loci, the digest lost from the logged parameters, `call-from-alignments` not refusing. The test
of the first pass looks at the likelihoods it writes, and not at the shallow samples' tables: the
fixture is too small to fit any.

### Mi2: a sample that is not in the run

It is refused. `segments_file.md` §5 already said that a file made from more or fewer psps is refused,
and the digest does it, so a subset of the cohort never gets as far as this check. With the run's own
digest, one more sample means that the file was altered.

**`detect-segments` could write positions past a contig's end**, because its last window of 500 bases
reaches past it: an older file of the F2 has segments to 1,003,500 on a contig of 1,003,117. It now
writes the contig's end. A file already written with such a segment is refused and has to be made again.

### Seen on the way, not changed

- **Refinement can fill a left-out carrier** where the records of the others, closed again, lie outside its
  segment: it is then a sample without reads at that record, filled from the records around it by the
  usual rules. `neighbour_evidence_pass.md` §4.4 says so.
- The resume manifest keeps its older `default` fields (`core_floor_bases`, `core_floor_given`,
  `margin_density_thousandths`, `walked`). No manifest that lacks them can be read since format 2.

### Tests and lints

`cargo test --lib --tests` at a4ef35ee: 6,159 library tests and 98 integration tests pass, none fails, 16
are ignored. `cargo clippy --lib --tests` says nothing of the lines changed here. It does stop, with 13
errors in test code that these fixes did not touch: `f64::exp`, `ln` and the like used directly in the tests
of `local_inbreeding/model.rs`, `paralog/coverage_model.rs` and `segment_detection/tests.rs`.
