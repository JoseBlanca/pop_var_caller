# Would the tests of the newest code catch a defect in it? 2026-12-25

*Branch `principled` at 56438546. Worktree `../pop_var_caller-review-tests`, branch
`review-tests`, eleven commits, 918dc8ff to 7755f1a2, all of them tests; no line of program code
is changed. Every count below was measured in this review by running the tests, unless the
sentence says it was read and not run. All runs were on the laptop, in the dev container, without
`--release`.*

## Summary

**I made 285 small deliberate wrong changes to the newest program code, one at a time, and ran
the tests against each. 181 made some test fail. 104 made none fail. After this review 253 make
a test fail. Of the remaining 32, 9 cannot change any result, 11 can change one only in a case a
real run does not produce or where several fields would have to be wrong together, and 12 are
real gaps that are described here and not closed.**

- **No defect was found in the program code.** Each change that survived was compared with what
  the code does today; in no case was today's code the wrong one.
- **54 tests were added and 4 corrected**; four more were given further assertions. 16 files,
  2,045 lines added.
- **The weakest module was the read-end rule** (`src/read/indel_read_end.rs`): 48 of 79 wrong
  changes passed every test. 31 of them now fail one.
- **The gap with the largest consequence was in `pvc estimate-parameters`**: the step that fits
  the inbreeding segments could have dropped the `[misplacement]` rows of the shallow samples
  from the parameters file it writes, and every test passed
  (`src/cli/estimate_parameters/inbreeding_segments.rs:178`). A test now pins it.
- **Three tests compared nothing or passed for a reason other than their name.** Two compared
  two VCF files that hold no record; one checked a spelling that the rule would have left alone
  anyway. All three are corrected.
- **Final test run on the clean tree:** 5,991 library tests passed, none failed, 15 ignored;
  every other test binary passed (last section).

How a wrong change was tried: a line was replaced by a plausible wrong one (`<` for `<=`, a
constant for a looked-up value, a guard removed, one table for another), the tests of the
module, and for the changes that survived those the whole library suite, were run, and the line
was put back. A change is *caught* when at least one test fails. To avoid one build a change,
each change sat behind a switch read from an environment variable, in a temporary helper that
was never committed; `git status` is clean and `grep -rn "crate::w(" src` finds nothing.

## Counts by module

| Code | tried | caught before | not caught | caught now | cannot change a result | cannot in a real run | still a gap |
|---|---|---|---|---|---|---|---|
| Read-end rule (`read/indel_read_end.rs`, and where the walk calls it) | 79 | 31 | 48 | 31 | 5 | 2 | 10 |
| Recorded psp settings (`run/read_preparation_provenance.rs`, `run/psp_caller.rs`, `cli/call_from_psps.rs`) | 45 | 41 | 4 | 4 | 0 | 0 | 0 |
| Inbreeding segments (three files) | 77 | 53 | 24 | 15 | 2 | 5 | 2 |
| Shift check (`read/shift_check.rs`) | 45 | 35 | 10 | 8 | 2 | 0 | 0 |
| Group membership (`genetic_groups/membership.rs`) | 25 | 20 | 5 | 5 | 0 | 0 | 0 |
| Claims of the test reading, below (seven files) | 14 | 1 | 13 | 9 | 0 | 4 | 0 |
| **All** | **285** | **181** | **104** | **72** | **9** | **11** | **12** |

Line numbers below are in the tree at 7755f1a2.

## 1. The read-end rule

The rule decides, for a read that ends near an indel other reads of the sample write, whether
the end is rewritten to carry the indel, clipped, or left as the aligner wrote it.

**What the 31 newly caught changes show the tests did not pin before** (each has a test now):

- the longest indel proposed (a deletion or insertion of the longest length allowed, and none
  longer);
- the reach from a read's end within which an indel is looked for, and the 20-base margin that
  says whether a base is shown away from a read's end, on both sides of each bound;
- that a read is no witness of its own substitutions, and that a substitution is weighed without
  the reads that show it at their ends;
- every step of the left end's choice between "the sample's own substitutions explain this end"
  and "an indel explains it": four conditions could each be removed or inverted;
- the base beside the indel: a mismatch on it, a substitution kept on it after a rewrite, and
  the exact base where the restored qualities stop, for the left and the right end;
- that an end already clipped at the indel is not counted as changed, that a clipped end is
  counted as clipped and not as rewritten, and that a reset between chromosomes forgets the
  three things the rule holds;
- the limit on a leading clip, and a clip that matches the reference not counting as evidence.

**Still caught by nothing, and a gap (10):**

| Where | The wrong change | What it would do in a run |
|---|---|---|
| `locus_generation/pileup/generator.rs:1920` | the walk stops telling the rule to give rewritten ends their qualities back | Ends the shift check lowered to quality 2 and the rule then rewrites would keep quality 2, so the indel they now carry has no weight from those bases. The rule's own tests catch the setting inside the rule; no test covers the walk handing it over. It needs a test at the walk or the binary with a read whose end the shift check lowers and the rule rewrites. The binary test added here checks that the setting is *recorded*, not that it is applied |
| `indel_read_end.rs:860` | the position where the depth is read for "does the sample carry this indel" is no longer held inside the read | When the indel's anchor is outside the read the depth can be unknown, which is read as 0, so the indel is judged carried on fewer reads |
| `:916` | a clip longer than 20 bases can be explained by the sample's substitutions | A long clip that happens to match known substitutions would stop the end being rewritten |
| `:325` | of several indels that fit, the one the sample carries is chosen even when the end as aligned is also explained | A rewrite where today the end is clipped |
| `:1208` | a left end with no base before a deletion counts as fitting it | A read that shows only reference bases is rewritten to carry a deletion |
| `:1313` | with several fitting indels and none chosen, the left end is clipped at the first fit's position, not the one furthest right | Bases of a fitting indel are kept in the read |
| `:1187` | a deletion slid along a repeat is checked against the walk's deletions at the unslid position | A deletion the walk does not hold is accepted, or one it holds refused, in repeats |
| `:269` | two `N` bases count as equal | An end of `N`s fits any insertion that holds `N` |
| `:1031` | the longest fitting indel is the last one found, not the longest | The 20-base margin is applied for a shorter indel than it should |
| `:796` | a read is counted as a witness of its own substitution at a shifted position | One read more on the side of "the sample carries it" |

All but the first and the `N` case need two indels that fit one end, or an indel inside a
repeat that slides. I did not manage to build those fixtures in the time; each is one test.

**Caught by nothing because it cannot change a result (5)**, with the reason: `:605`, the kept
depth is the larger of two counts and the two are never different in a walk in position order;
`:661`, the order of two reads with the same start does not matter to anything read from the
list; `:975`, the bound is reached only when the next guard already returns; `:1184`, the two
guards after it refuse the same case; `:1721`, the bases hashed come from a BAM, where they are
upper case. **Not in a real run (2):** `:996` and `:1240` differ only when a second indel fits
the same end at the same anchor.

## 2. The recorded psp settings

A psp file records how its reads were prepared; `call-from-psps` refuses a cohort whose files
disagree and lists what they record. 41 of 45 changes were caught before. The four that were
not, each caught now:

- the list of settings the files agree on could come out unsorted
  (`read_preparation_provenance.rs:472`);
- a fractional setting could be printed rounded to a whole number (`:610`);
- the setting "rewritten ends regain their qualities" could be left out of what a psp records:
  the library tests saw it, the test that runs the `pvc` binary did not. New binary test
  `pvc_records_whether_rewritten_ends_regained_their_qualities`;
- a caller could be opened over files prepared under different settings when it is built
  directly rather than through the command (`run/psp_caller.rs`).

## 3. The inbreeding segments

`estimate-parameters` fits, for each sample, the stretches of each chromosome where it is
inbred, and writes them to a segments file that calling reads.

**Caught now (15), the ones that matter most first:**

- **the first pass's `[misplacement]` rows were not checked to reach the parameters file**
  (`estimate_parameters/inbreeding_segments.rs:178`). With the line removed, the shallow samples'
  rows are absent and calling falls back on the defaults for them, silently;
- 5 samples is the fewest for which the cohort's allele frequencies are used; 4 or 6 passed
  (`:422`);
- a sample with no read at a site, the first site of a new chromosome, and two records at one
  position were each handled by a line no test needed (`:465`, `:470`, `:481`);
- a sample whose coefficient the user declared could be fitted anyway (`:516`);
- the listing of samples whose segments are not to be trusted could list the trusted ones
  (`cli/inbreeding_segments.rs:325`);
- in the segments file: the first segment's start, the format number, a block cut short, a
  coefficient outside 0 to 1, two segments starting at one position, and the sample's
  genome-wide share written as 0 (`calling/local_inbreeding/segments.rs:116, 336, 374, 437, 441,
  276`).

**Still a gap (2):**

- `estimate_parameters/inbreeding_segments.rs:85`: `PVC_AUTOZYGOSITY_CLUSTERS=off` could do
  nothing. It is a measurement switch read from the environment; a test of it needs a child
  process, as the switch is read once.
- `:265`: the first pass could stop putting the cohort in sample-name order. I did not establish
  what that changes downstream; the test cohorts are already in name order, so no test can see
  it. A cohort given in another order would settle it.

**Cannot change a result (2):** `:428`, the number of samples fitted in one batch (speed only);
`:182`, the fingerprint is taken of a file that differs from the one named only in what the step
itself adds, and the new test shows the two fingerprints are equal. **Not unless several are
wrong together (5):** `cli/inbreeding_segments.rs:270–278`, five fields that identify a psp
(sample name, three footer sizes, the index checksum): leaving one out changes nothing while the
others still differ between two files.

## 4. The shift check

The check lowers the quality of mismatches at a read's end that a small shift of the end would
explain. 35 of 45 caught before; 8 more now.

- **The defaults were pinned by no test**: the reach of 500 bases and the shortest span of 10
  could have been 60 and 8, the older values still in the file as constants, with every test
  passing (`shift_check.rs:169, 191, 311`). One new test,
  `with_no_switch_set_the_check_runs_at_its_default_reach_and_span`, catches all three.
- The first base of the window (`:342`), the lowest quality that counts, 10 against 9 (`:357`),
  a shift that makes as many mismatches as it explains (`:489`), and forgetting the list of
  lowered bases between reads (`:269`).

**Cannot change a result (2):** `:437` and `:459` skip work whose result is discarded two lines
later.

## 5. Group membership

20 of 25 caught before, two of those only by tests outside the module. The five now caught: a
table of no samples accepted (`membership.rs:140`), the tolerance on a row's sum ten times wider
(`:162`), a table longer than the run accepted as covering it (`:263`), a negative share in a row that sums to one, and the bound below which a row's sum is
taken as rounding and above which the row is divided by its sum, a million times wider.

## 6. Reading the tests

The test-only code no review had read, and the tests added since f1916c5a, were read for
assertions that cannot fail. Fourteen of the claims that came out were then checked by making
the wrong change the claim names.

**Confirmed by the wrong change passing, and now tested (9):**

| Claim | Wrong change that passed | Fix |
|---|---|---|
| The mean error of a class of misplaced reads was tested with two equal errors | the last observation replaces the mean (`parameter_estimation/misplacement_table.rs:1007`) | `a_classes_error_is_the_mean_over_its_reads` |
| The first pass was only run with outbred parameters, so "it reads no inbreeding coefficient" was untested | it reads each sample's (`summarise_condition.rs:2867`) | `the_first_pass_reads_no_samples_inbreeding_coefficient` |
| The re-read of a spelling cut short was tested at the right border only | the two sides swapped (`run/records.rs:615, 658`) | a left-border test |
| …and never at a tie in read counts | `<` to `<=` (`:674`) | a tie test |
| The one-base re-read was not shown to follow the setting handed in | a constant (`:273`); the binary test did not catch it either | `the_one_base_reread_follows_the_read_end_rule_it_is_handed` |
| The lowest mapping quality a walk admitted was compared with the default | the default in place of the psp's value (`run/psp_caller.rs:330`) | `the_lowest_mapq_admitted_is_each_psps_own` |
| In the frequency of reference reads among foreign ones, every sample covered every position | all samples counted, not the covering ones (`joint/reference_in_foreign.rs:155`) | `a_sample_without_reads_at_a_position_is_not_counted_in_its_frequency` |
| Mates that overlap were only combined under a recalibration table that changes nothing | that table always (`pileup/genome_walk.rs:2178`) | `overlapping_mates_are_combined_by_the_errors_their_table_charges` |

**Confirmed, and not in a real run (4):** the second mate's error read from the first mate's
table, and the kept mate's from the loser's (`genome_walk.rs:2309, 2325`): two mates share a
read group and so one table. A partly observed read counted at a misplacement site
(`run/misplacement_sites.rs:171, 198`): these sites are one base long, where a read cannot be
partly observed; this is by reasoning, I did not show it on data.

**Refuted (1):** the claim that nothing tests the low-base-quality penalty being spared when an
indel allele is written. Removing the sparing fails a test.

**Tests that passed for the wrong reason, corrected:**

- `explaining_loci_writes_the_explanation_and_the_same_vcf` and
  `regions_equal_to_the_psps_ground_call_what_no_regions_calls`
  (`cli/call_from_psps/tests.rs`) compared VCFs from a cohort that calls no variant, so they
  compared two headers. Both now run on a cohort that varies. The first now fails under
  eight of the wrong changes in the table above.
- `a_spelling_one_base_shorter_than_the_longer_allele_is_left_alone` (`run/records/tests.rs`)
  passed because none of its reads lay on the cut side, not because of the length. It now puts
  the reads where the rule would act.
- `parameters_that_name_another_cohorts_samples_are_refused` accepted an error that names
  either sample; it now asks for both.

**Read and not run; left as they are** (each names what to do):

- The two golden parameters files, `calling/parameters_file/testdata/every_shape.toml` and
  `every_shape_as_written.toml`, hold neither an `[autozygosity]` nor a `[misplacement]` section
  (checked with `grep`). Those sections are tested only by writing and reading back, so a key
  renamed in writer and reader together would make files already written unreadable with no test
  failing. Recommended: add both sections to the golden files. Not done because re-recording a
  golden file is the owner's call.
- The fixture cohort `a_varying_cohort_built` (`cli/test_fixtures.rs`) puts every read of an
  alternative allele in one read group and every reference read in the other. No test on it can
  see a defect that needs one allele's reads in two groups. Changing it moves the digests in
  `cross_platform_digests.rs`, so it is described, not done.
- Four loose assertions in `locus_generation/pileup/tests.rs`: `reads_of_the_pair <= 1` (0
  passes), `kept_quality <= 37.0` (any lower value passes), a tie between mates tested with the
  reference base on the first mate, and one test run only under one of the two mate rules.
- `a_cohort_is_called_under_the_repeat_settings_its_psps_were_written_with` asserts only that
  the run succeeds.
- `one_cohort_called_both_ways_under_misplacement_tables_gives_one_vcf`
  (`cli/mode_equivalence.rs`) shows the tables matter by comparing with a run from alignments
  under defaults, not with the same parameters file without the tables.
- The sampling key of the misplacement sites has its chromosome term untested (one chromosome in
  the fixture), and a read group not declared to the gatherer is skipped with no test.

**Dependence on the environment** (read, not run). The in-process tests that run a whole command
(`mode_equivalence`, `call_from_psps`, `estimate_parameters`, `generate_psps`, the five digest
tests) read some thirty `PVC_*` switches, each once per process. With any of them set in the
shell these tests fail or, worse, test something else. `tests/call_from_psps_recorded_settings.rs`
strips them from its child runs; the in-process tests cannot. Recommended: one test that fails
when any of them is set, so that the dependence is loud. Six variables that name a dump file
make tests write outside the tree if set. The fixtures use the system's temporary directory. No
dependence on the clock, on thread timing or on test order was found.

**Ignored tests.** 16 carry `#[ignore]`. Fifteen print a measurement or re-record a file and
assert nothing about the caller; they should stay ignored. Two of those rewrite the golden
parameters files in the source tree, so `cargo test -- --include-ignored` re-records them
silently; they should be gated on an environment variable. One,
`the_errors_mean_what_they_say` (`joint/fit/information.rs`), is the only check that the fit's
standard errors cover the truth; it takes about 35 minutes, and a three-cohort form of about a
minute exists (`NG_FIT_PRECISION_COVERAGE_COHORTS=3`; both times are from its comment, not
measured here). Recommended: run the short form in the suite.

**Spec promises.** I did not go through the five specs promise by promise. The promises met
while writing the tests above are pinned; a systematic pass is not done.

## What was not covered

- The 12 gaps in the table: ten in the read-end rule, two in the segments step.
- The items listed as read and not run.
- A promise-by-promise check of `indel_read_end.md`, `local_autozygosity.md`,
  `run_streaming.md` §6, `psp_file_format.md` and `parameters_file.md`.
- Wrong changes were tried only in the files named; 285 is not every line of them.
- rick was not used.

## Final test run

`./scripts/dev.sh cargo test --lib --tests` on the tree at 7755f1a2, with every deliberate change
removed (this report and the entry in `doc/devel/todo.md` were added after it and change no
code). Every test binary passed, none failed. The library:

    test result: ok. 5991 passed; 0 failed; 15 ignored; 0 measured; 0 filtered out; finished in 141.18s

Before the review the same run gave 5938 passed, 0 failed, 15 ignored: 53 library tests more.
The 54th new test is in `tests/call_from_psps_recorded_settings.rs` (3 passed). The other
binaries: `inbreeding_segments` 8 passed, `module_architecture` 4 passed and 1 ignored,
`call_from_psps_regions_refusal` 1, `ng_calling_loop_calls_genotypes` 19,
`ng_candidate_selection_truth_recall` 4, `ng_repeat_catalog_differential` 14, and the two
examples 2 and 27.
