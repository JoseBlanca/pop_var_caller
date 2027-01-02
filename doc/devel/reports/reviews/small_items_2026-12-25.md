# The small items three reviews of 2026-12-25 left

Three reviews of 2026-12-25 each ended with a list of small things that change no call:

- the review of the tests (`tests_of_the_new_code_2026-12-25.md`): §8.2, 30 statements of the
  specs that no test holds, and §8.3, sentences where a spec and the code disagree;
- the review of pvc's behaviour across its range of inputs
  (`behaviour_across_input_range_2026-12-25.md`, on branch `review-behaviour`): a sample whose
  every read is filtered out, and one refusal that reads badly;
- the review of the move of the inbreeding-segment estimate into `estimate-parameters`
  (`segments_in_estimate_parameters_2026-12-25.md`): §11, three benchmark scripts the move
  stopped.

This report says what was closed, what is left as a decision, and what was not run. The work
is on branch `review-small`, made from `review-tests`: five commits and this report, not merged.

**No genotype, VCF record, psp or parameters file changes.** The program code that changed
prints one new warning and rewords one refusal. Every number below was measured in this work
unless it says otherwise.

## Summary

| item | result |
|---|---|
| 1. Sentences where a spec and the code disagree | 8 sentences corrected in the specs after reading the code again for each; the descriptions of two removed types marked as history; one comment corrected. 3 points left as decisions (§1.2) |
| 2. A sample whose every read is filtered out | `call-from-alignments` and `generate-psps` warn, on the terminal and in the log, with the reads each filter dropped; one line whatever the cohort's size |
| 3. The refusal "…does not have in this run" | reworded; 3 tests adapted, 1 added |
| 4. The three stopped benchmark scripts | all three run again; all three were run for real on a small simulated cohort on the laptop. A fourth file, `emissions.py`, could not read the file today's pvc writes, and now can |
| 5. Statements of the specs without a test | 11 tests added, for 10 of the 30 entries and part of an eleventh; each failed against a wrong change of the code; none found the code doing other than the spec says. 19 entries still have no test (§5.2) |

## 1. Where a spec and the code disagreed

The review of the tests listed nine sentences. The first was corrected there. Of the other eight,
five had been reported by searches and not read again in the code. I read the code for all eight.
In each the code does what its own comments and tests say, and the sentence was the slip.

### 1.1 Corrected in the specs

| spec | the sentence said | what the code does, and where | now |
|---|---|---|---|
| `local_autozygosity.md` §3.5, fewer than 5 samples | "The segments are still fitted and recorded" | the model is fitted and the sample's `[autozygosity]` row holds the fitted values; the decision answers *not inbred* without a cohort (`judge_sample`, `src/calling/local_inbreeding/model.rs`), and a sample found not inbred gets no segment line (`fit_every_sample`, `src/cli/estimate_parameters/inbreeding_segments.rs`) | says that the row is recorded and no segment is |
| `local_autozygosity.md` §3.1, §3.6, §6 | a sample whose coefficient the user declared "is not evaluated" | the model is fitted for it and its row holds the fitted values; only its outcome (`declared`) and the absence of segments differ (same function) | says what is left out: the decision and the segments |
| `local_autozygosity.md` §4.3, `parameters_file.md` (note of 2026-12-12) | "No calling run reads it" / "Calling reads no value from it" | `call-from-psps` reads whether the section has rows, and each untrustworthy sample's `expected_switches_per_mb` and `decided_share` for its warning (`segments_for_calling_under`, `untrustworthy_samples_listing`, `src/cli/inbreeding_segments.rs`) | says that no genotype prior is read from it, and what is |
| `local_autozygosity.md` §4.3 | "any edit outside `[autozygosity]` … changes the `parameters-digest`" | the digest is of the file parsed and written again (`parameters_digest_of`), so an edit that reads back to the same values does not change it | "any change of a value", with that explanation |
| `local_autozygosity.md` §6 | `PVC_AUTOZYGOSITY=off` described for `estimate-parameters` only | a calling run that would call with segments and has the variable set to `off` is refused, naming `--no-inbreeding-segments` (`SwitchedOffForAnotherCommand`); a run that calls without segments anyway is not | the refusal is described |
| `local_autozygosity.md` §3.6 | `PVC_AUTOZYGOSITY_PRIOR` "forces one outcome on every sample" | a declared sample stays `declared`: the declaration is looked at before the forced outcome | "on every sample but a declared one" |
| `local_autozygosity.md` §6 | `PVC_AUTOZYGOSITY_KEEP_EMISSIONS` "keeps" the file | the value is not read (`std::env::var_os(…).is_some()`): `0` keeps the file, and so does the variable set to nothing | says so (and see §1.2) |
| `parameters_file.md`, note of 2026-12-12 | "A run reads format 12 and 13" | 12 to 15, as the same spec says further down | the note says that was so on its date |

Also:

- **`PileupIdentity` and `Freshness`.** The code has neither: both went when the census moved
  into the psp as its trailer. The review placed their descriptions in `psp_file_format.md`;
  they are in `run_streaming.md` §6.1 (three places). The paragraphs are kept, since they
  explain why the header holds what it holds, and are marked as describing the code of
  2026-09-03, with what judges a census today (`CensusVerdict`, `src/run/census_freshness.rs`).
  `psp_census_pair.md` names the two types as things to delete, which was true when it was
  written and is a record of the plan. It is left as it is.
- **`build.rs:2`** named `src/build_commit.rs`, which does not exist. It now names
  `BUILD_COMMIT` in `src/cli/provenance.rs`. A comment only.
- **`src/calling/parameters_file/to_toml.rs:676`** is left: its text is written into every
  parameters file, so correcting it moves the recorded checksums. For the next time they are
  recorded again.

### 1.2 Left as decisions

None of these changes a call. Each changes what a file holds or what a measurement switch
does, so none was changed here.

1. **`PVC_AUTOZYGOSITY_KEEP_EMISSIONS=0` keeps the file, and so does the variable set to
   nothing.** `PVC_AUTOZYGOSITY`, `PVC_AUTOZYGOSITY_PRIOR` and `PVC_AUTOZYGOSITY_CLUSTERS` all
   read an empty value as unset and refuse a word they do not take.
   *Recommendation: make it read as they do*: unset or empty leaves the file out, `1` keeps
   it, any other word is refused when the command starts. The scripts in the repository set
   `1`. The spec now describes today's behaviour, and would lose that sentence.
2. **`PVC_AUTOZYGOSITY_PRIOR` does not change a declared sample.** *Recommendation: keep the
   code.* §3.6 opens with "the user chooses first", and the switch exists to measure what the
   fit's decision costs; a sample the user took the decision away from is not part of that
   measurement. The spec now says it.
3. **The model is fitted for samples that will get no segment whatever it finds**: a declared
   sample, and every sample of a cohort of fewer than 5. The rows it writes are read by nothing
   for these samples. Skipping the fit would save its time (for HG002 alone the step took
   calling from 14 s to 29 s when it ran inside calling; figure from `local_autozygosity.md`
   §7, not measured here) and would leave those rows out of the parameters file, which changes
   that file's bytes and the section's rule of one row a sample. This is finding 10 of the
   review of the move, already with the owner. *Recommendation: leave it* until the first pass
   is no longer needed below five samples for another reason (the read-stray tables), which
   §7 of the spec lists as open.

## 2. A sample whose every read is filtered out

**Before.** A file without base qualities, with every mapping quality at 0, or with every read
marked a duplicate gave an empty VCF and exit status 0. The reason was in the log at its most
detailed level only.

**Now.** The two commands that read alignments warn, on the terminal and in the log:

```
warning: every read of the sample sim000 (4526 reads: 4526 mapping quality too low) was dropped by the read filters, so the psp holds no evidence for it
```

That line is from a real run of `generate-psps` on one simulated sample of §4's cohort with
the mapping-quality floor set above every read (`PVC_MIN_MAPQ=61`).

- **`call-from-alignments`**: the line is part of the run report, which already had the counts;
  the report's lines that begin `warning:` are printed on the terminal.
- **`generate-psps`**: nothing read its walk's read-filter counts before. The walk now hands
  them back, each sample's log gets a line with its counts (`reads: 0 reads kept, 4526 dropped
  by the read filters (…)`), the report in the log lists every sample's, and the warning
  follows.
- **`estimate-parameters` and `call-from-psps` are unchanged and cannot say this**: a psp
  records no count of reads, so they cannot tell such a sample from one that had no read. On
  the psp route the warning is `generate-psps`'s.

**Scale.** One line whatever the number of samples, as `command_line.md` §7.2 asks of a warning
that would repeat per sample. Up to 3 such samples are each named with their counts. With more,
the line gives how many samples, the reads each filter dropped summed over them, and the first
3 names; each sample's counts are in the log. Tested at 1, 3, 4 and 3,000 samples (2,000 of
them emptied: one line).

**A sample with no read at all is not warned about.** That is a different thing to check (the
sample sheet, not the filters), and the report already tells the two apart.

**The count can exceed the number of records in the file.** The sample above has 4,268 records
(`samtools view -c`) and the warning counts 4,526. A read lying over ordinary sequence and over
a repeat is read once by each of the two readers, and each counts it. The report's existing
per-sample lines count the same way. The warning's subject is which filter dropped the reads,
which this does not change, and the spec says it. Counting each read once would need the count
taken where the file is read and not where each kind of ground reads it; not done.

**Tests.** The words of the warning at the four cohort sizes (`src/run/report/tests.rs`); a
`generate-psps` walk of a sample whose reads are all duplicates
(`src/cli/generate_psps/tests.rs`); and `tests/every_read_filtered_out.rs`, which runs the
binary on a sample whose 120 reads all have mapping quality 0, through both commands, and
checks the terminal, the log, exit status 0 and that the output file is still written. With
the warning taken out of either command, the tests of that command fail (checked once).

The spec: `command_line.md` §7.2 has a new paragraph.

## 3. The refusal that read badly

A parameters file fitted for three samples and used with two was refused with:

```
fitted_from.samples is 3 samples ("HG002", "HG003", "HG004") in the file and 2 samples
("HG002", "HG003"); the file was fitted for 1 of its own ("HG004") this run does not have in
this run
```

The clause naming the samples sat inside the value that the sentence closes with "in this run"
after. The clauses now follow "in this run", after a colon:

```
fitted_from.samples is 3 samples (…) in the file and 2 samples (…) in this run: the file was
fitted for 1 of its own samples ("HG004") that this run does not have
```

One sample is also written "1 sample" where it was "1 samples". Which files are refused does
not change. Three tests of `src/calling/parameters_file/bindings.rs` were adapted and one
added for the case the review met. (The first example above is the review's; the second is the
new wording with the review's names, and the tests hold it with the fixture's names.)

## 4. The three benchmark scripts

Since 2026-12-24 `call-from-psps` refuses a parameters file that does not say whether the
inbreeding segments were estimated, and one whose segments file is not beside it. Three scripts
ended in that refusal.

| script | what stopped it | what it does now | what that keeps |
|---|---|---|---|
| `scripts/ng_str_stutter_benchmark.sh`, the true-stutter run | its parameters file is the `--defaults` run's numbers with the simulator's stutter, written by no `estimate-parameters` | calls with `--no-inbreeding-segments` | the run is the defaults run with the right stutter, as before: neither has segments |
| the same script, the fitted run, and `FIT_FROM` | a fit copied from another depth's run has no segments file for this run's psps | the fitted run calls with `--no-inbreeding-segments`, whether the fit is its own or copied | the three pvc runs the benchmark compares (defaults, true stutter, fitted) differ in the stutter model and the fitted numbers alone. `estimate-parameters` still estimates the segments; this run does not read them |
| `scripts/ng_str_accuracy/call_and_score.sh` | the same true-stutter file | `--no-inbreeding-segments` | as the first row |
| `benchmarks/cohort_groups/run_emissions.sh` | it set `PVC_AUTOZYGOSITY=estimate` on `call-from-psps`, a word the variable no longer takes | runs `PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1 pvc estimate-parameters`, which is what writes the likelihood file now | the same file of per-sample likelihoods. It no longer takes a parameters file: the likelihoods are computed under the parameters the same command fits, which are those the old script gave when it was handed these psps' own fit |

**A choice in the second row.** The other way to make the fitted run work was to let it call
with its own segments. That would make the fitted run differ from the two it is compared with
in a second thing besides the stutter model, and `FIT_FROM` would still be refused. If the
benchmark should measure today's default sequence, segments included, the flag comes out of
the fitted run and `FIT_FROM` has to go or to copy nothing.

**`run_emissions.sh`, two more changes.** `samples.txt` listed the psps in the shell's order;
the file's samples are in sample-name order by bytes, which is how `estimate-parameters` sorts
a cohort, so the script now sorts the names so (`LC_ALL=C`). And it uses `/usr/bin/time` only
where there is one: the dev container has none, and the script stopped there.

**A fourth file: `benchmarks/cohort_groups/emissions.py`,** which reads what `run_emissions.sh`
leaves, refused every file of today's pvc: it accepted the layout named `PVCAZEM2`, and pvc has
written `PVCAZEM4` since 2026-12-14. Layout 3 added a table of genetic groups and layout 4 took
it out again (commits 369f69a6 and 402186d5), so 4 is 2's layout. The reader now takes both.

### What was run

On the laptop, in the dev container, with a build of this tree (`--profile profiling`: optimised as
the release build is, without its whole-program optimisation, which `CLAUDE.md` puts at about
5 minutes a build):

| run | result |
|---|---|
| `bash -n` on the three scripts | no error |
| `ng_str_stutter_benchmark.sh`, whole, on a simulated cohort of 5 samples, one contig of 60 kb, 18 STR segments, 10 reads a position (`design=pcr samples=5 depth=10 segments_per_period=3 bundles=0 genome_bp=60000 contigs=1`) | every stage ran, GATK and HipSTR included, and the scorer wrote its tables; 57, 57 and 56 records in the defaults, true-stutter and fitted VCFs |
| the same at 5 reads a position with `FIT_FROM` set to the first run | ran to the end; the log says the fit was copied |
| the two old calls, without the flag, on those runs | both refused, with the messages the review quoted |
| `call_and_score.sh` on the first run | called and scored, exit status 0 |
| `run_emissions.sh` on the first run's psps | wrote the likelihood file (963 bytes), the parameters and the segments file |
| `emissions.py` on that file | read it: 42 sites, 5 samples |

### What was not run

- None of the three on the cohorts they were written for, which are on rick. The small cohort
  shows that each script runs against today's commands; it measures nothing about accuracy.
- The `MAIN_BIN` stages of `ng_str_stutter_benchmark.sh`, which call a build of `main` with
  this branch's parameters files. They were not changed. A build of `main` may not know
  `--no-inbreeding-segments` or read today's parameters files; not looked at.
- `scripts/windowed_f/*.sh`, the fourth row of the review's list: their `README.md` already
  says they no longer run.

## 5. Tests for statements of the specs

### 5.1 Added

The review recommended an order; the first four rows follow it. Each test was run once against
a wrong change of the code it covers, and failed; the change was then taken out. All eleven
pass on the code as it is.

| spec | statement | test | wrong change tried |
|---|---|---|---|
| `local_autozygosity.md` §3.6 | both commands warn about a sample whose segments cannot be trusted, naming it; also `estimate-parameters`' log at its default name, and the samples counted by outcome in both logs | `both_commands_warn_about_a_sample_whose_segments_cannot_be_trusted` | the warning taken out of `estimate-parameters`; then out of `call-from-psps` |
| `local_autozygosity.md` §4.3 | the parameters file is never on disk without its segments file | `a_parameters_file_is_not_written_when_its_segments_file_cannot_be` | the two writes in the other order |
| `run_streaming.md` §6.1 | the recorded commit's three forms | `the_script_prints_the_last_commit_of_the_sources_and_marks_uncommitted_changes` (`tests/source_commit.rs`), `the_commit_this_build_records_is_one_of_the_three_forms` | the short commit in place of the whole one; `-dirty` not added; `unknown` printed outside a repository |
| `run_streaming.md` §6.1 | the defaults of the recorded settings, as literal values (all 13) | `a_psp_written_with_no_switch_set_records_the_thirteen_defaults` | the shift check's prior moved from 60 to 59 |
| `local_autozygosity.md` §3.6 | `PVC_AUTOZYGOSITY_PRIOR` forces `not_inbred`, or `segments` | `the_prior_variable_forces_one_outcome_on_every_sample` | the variable's answer ignored |
| `local_autozygosity.md` §6 | `PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1` keeps the likelihoods; unset, nothing is left | `the_first_passes_likelihoods_are_kept_only_when_asked_for` | never kept |
| `local_autozygosity.md` §3.6 | `--inbreeding` through the binary: every sample `declared`, no segment, no warning | `a_declared_coefficient_leaves_every_sample_declared_and_without_segments` | the declaration ignored |
| `local_autozygosity.md` §3.2, §3.6 | the decision's numbers as literals: 0.02 a site, 5 switches a megabase, 0.75 of sites decided, 5 samples, 100 kb | `the_decision_uses_the_numbers_the_spec_gives` | 0.02 to 0.03; 5 to 6; 0.75 to 0.7 (the last two literals are plain equalities and were not changed) |
| `run_streaming.md` §6.2 | the settings are compared before the reference is read | `psps_under_different_settings_are_refused_before_the_reference_is_read` | the reference read first, in each command in turn |
| `run_streaming.md` §6.1 | psps of two builds in one cohort are called, and the log names both | `psps_written_by_two_builds_are_called_and_the_log_names_both` | several builds reported as the first one |

Sixteen wrong changes in all, in four builds. One of them showed more than it was meant to: with
the switch limit moved from 5 to 6, the first test also failed, because the warning prints the
limit and the test holds "at most 5". That hid the change made to `call-from-psps`' warning in
the same build, which was tried again alone.

**The cohort the first rows use.** A sample has to come out *inbred and not trustworthy* from
the real fit, and no switch forces that outcome. On two chromosomes of 600 bases: five samples
heterozygous at 54 sites, and a sixth that is heterozygous along the first chromosome and
homozygous along the second but for its first site. The fit finds 8.4 of evidence over 54 sites
(the bar is 0.02 a site, 1.08) and 17.5 expected switches a megabase (the limit is 5).
Two simpler designs, tried with 36 sites, did not give the outcome. Homozygous along the whole
second chromosome, the sample is trusted (0.04 expected switches a megabase). Heterozygous in
the first half of each chromosome and homozygous in the second, it is found not inbred
(evidence of −14.2): the fit put its inbred segments at 50,000 bases, and a stretch of 300 is
not found.

**Two limits of these tests.**

- The `unknown` form: the test shows that the script prints nothing and fails outside a
  repository, and that this build's own record has one of the three forms. The lines of
  `build.rs` that turn the failure into `unknown` are not run by any test; a build script is
  not reachable from one.
- The thirteen defaults were checked against one wrong change, of one default. The other
  twelve lines of the assertion are the same comparison of the same list.

### 5.2 Still without a test: 19 of the 30 entries

- **`indel_read_end.md`, all 6 entries.** Their tests belong in
  `src/read/indel_read_end.rs`, which another branch is changing; not touched.
- **`local_autozygosity.md`, 4 of 10, and part of a fifth:** the parameters file at a ploidy
  other than 2; no first-pass `[misplacement]` rows under `PVC_AUTOZYGOSITY=off` (the small
  cohort's samples are all deep, so it has no first-pass row to lose); the first pass running at
  the built-in options whatever the command line says; more than one batch of the fit, and a
  mixture of 0 written without segments. Of the entry about the decision's definitions, the
  definition of `decided_share` and the 100 kb rule's effect on a count of switches are not
  tested; the five numbers are.
- **`run_streaming.md` and `psp_file_format.md`, 3 of 7:** `command_line` in a psp `pvc`
  walked; the warning's words "write it again"; the read-end rule `off` beside a psp that
  records no rule.
- **`parameters_file.md`, all 7 entries.** Not started.

## 6. Findings

No test added here found the code doing other than a spec says. What the work did find:

1. **`emissions.py` could not read any file of today's pvc** (§4). Corrected.
2. **`PVC_AUTOZYGOSITY_KEEP_EMISSIONS` reads no value**, so `0` and the empty value keep the
   file (§1.2, with a recommendation).
3. **The read counts of the new warning, and of the run report before it, count a read once
   for each kind of ground it lies over**: 4,526 for a file of 4,268 records (§2). Described
   in the spec; not changed.
4. **The review of the tests placed the descriptions of `PileupIdentity` and `Freshness` in
   `psp_file_format.md`; they are in `run_streaming.md` §6.1** (§1.1).
5. **A psp whose sample lost every read still stores loci**: 18 in the run of §2, which is the
   number of STR segments of the simulated reference. Seen, not looked into; it is why the
   warning says the psp "holds no evidence" for the sample and not that it is empty.

## 7. What was not run

- rick was not used, and nothing that needs its data was run (§4).
- No golden file and no checksum was recorded again. `src/vcf/str_split.rs`,
  `src/cli/cross_platform_digests.rs` and `src/read/indel_read_end.rs` were not touched.
- `doc/user/` was not edited. It does not mention the new warning.
- The wrong changes of §5 were made to the new tests of items 2 and 5. The reworded refusal of
  item 3 was not checked that way: its tests compare the whole sentence.
- The release build was not made: the scripts of §4 ran with a `--profile profiling` build.

## 8. Final test run

`./scripts/dev.sh cargo test --lib --tests` on the tree of commit e3bdfee7 with nothing uncommitted
but this report and the entry in `doc/devel/todo.md`, which change no code. Every test binary
passed, none failed. The library:

    test result: ok. 6012 passed; 0 failed; 15 ignored; 0 measured; 0 filtered out; finished in 143.20s

That is 9 library tests more than the 6,003 of the review of the tests. The other binaries:
`inbreeding_segments` 15 passed (10 before), `call_from_psps_recorded_settings` 9 (6 before),
the new `every_read_filtered_out` 2 and `source_commit` 1, `module_architecture` 4 passed and
1 ignored, `call_from_psps_regions_refusal` 1, `ng_calling_loop_calls_genotypes` 19,
`ng_candidate_selection_truth_recall` 4, `ng_repeat_catalog_differential` 14, and the two
examples 2 and 27.
