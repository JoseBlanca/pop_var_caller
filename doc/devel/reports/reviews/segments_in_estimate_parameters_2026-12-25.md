# Code review: the inbreeding segments estimated by `estimate-parameters`, 2026-12-25

*Review of the change merged on 2026-12-24 that moved the estimate of each sample's inbreeding
segments from `call-from-psps` into `estimate-parameters`, with the command-line and user-guide
changes around it: commits 92540875, 208289e1, 1d2a545a (the option the move then removed, and the
user-guide texts) and 30508df1, 15b63ec9, d851fe28, 695823dd (the move), on branch `principled` at
9533808b. Line numbers are at 9533808b. The code was run: each finding names the input that shows
it, and a finding that was only reasoned says so. The fixes are on branch `review-segments`, one
commit a finding. Scratch for the runs is under `tmp/review/` of the review's worktree.*

An *inbreeding segment* is a stretch of a sample's genome where its two chromosome copies are
identical because both come from one recent ancestor. `estimate-parameters` writes them to a
*segments file* beside the parameters file, `<parameters>.autozygosity_segments.tsv`.

## Summary

**The move does what its author reported. The old and the new sequence of commands give the same
bytes on every cohort tried here, including one built to cover the case the author had flagged as
not compared by bytes. What was weak is what a user is told when the two files no longer fit**:
one refusal gave advice that throws the user's edit away, and one environment variable changed
meaning without a word.

Twelve findings. Five are fixed, one commit each, none of which changes a call or a byte of any
output file. Seven are described for the owner and not built.

| # | severity | place | finding | state |
|---|---|---|---|---|
| 1 | Medium | `src/calling/local_inbreeding/segments.rs:195–229`; `doc/user/parameters.md:82` | A parameters file edited by hand, which the user guide tells the user to do, is refused by `call-from-psps`. The refusal said only to run `estimate-parameters` again, which loses the edit. Three other refusals of the segments file named no way on at all | fixed, 7b1e66e7; one design question left, §1 |
| 2 | Medium | `src/cli/environment_switches.rs:68`; `src/cli/inbreeding_segments.rs:352` | `PVC_AUTOZYGOSITY=off` set on a `call-from-psps` run is accepted and ignored: the run calls with the segments. Until 2026-12-24 the same line called without them | fixed, f0faeeb9 |
| 3 | Low | `src/cli/call_from_alignments.rs:597–633` | `call-from-alignments` given a parameters file that has segments calls without them, by design, and its log does not say so | fixed, dfdc0d68 |
| 4 | Low | `src/cli/inbreeding_segments.rs:264`; `src/cli/estimate_parameters/inbreeding_segments.rs:99, 434` | Two `estimate-parameters` runs given one `--output` share three scratch files; one of the two runs fails. The fit does not check that the scratch file it reads holds what was written | fixed, 24a4c928 |
| 5 | Low | `src/calling/parameters_file/to_toml.rs:676` | Every parameters file with a `[misplacement]` section still says, in its own comment, that `call-from-psps`'s first pass wrote the shallow samples' rows | owner's decision, §5: the fix moves the bytes of every such file |
| 6 | Low | `scripts/code_quality_oracle.baseline` | The gate's recorded baseline predates the move: it has no entry for the step and the two files the move added | owner's action, §6 |
| 7 | Low | `src/cli/estimate_parameters.rs:128` | `estimate-parameters --help` says `--force` replaces the parameters file and the log; it replaces the segments file too | fixed, 5806ce98 |
| 8 | Low, design | `src/cli/estimate_parameters/inbreeding_segments.rs` | At thousands of samples `estimate-parameters` now needs about the time and memory of a calling run over the whole genome, in one job that cannot be split by chromosome. Reasoned, not measured | owner's decision, §8 |
| 9 | Low | `src/cli/inbreeding_segments.rs:352–398` | A pair of files written before 2026-12-24 by a calling run over one chromosome is accepted for a run over another chromosome | owner's decision, §9 |
| 10 | Nit | `src/cli/estimate_parameters/inbreeding_segments.rs:472–500` | The fit of six starts runs for every sample whose coefficient the user declared with `--inbreeding`, and its result is not used | owner's decision, §10 |
| 11 | Nit | `scripts/ng_str_stutter_benchmark.sh`, `scripts/ng_str_accuracy/call_and_score.sh`, `benchmarks/cohort_groups/run_emissions.sh` | Three scripts hand `call-from-psps` a parameters file the new rules refuse, or set a word the variable no longer takes | listed, §11 |
| 12 | — | `doc/user/` | Five places in the user guide that are incomplete or read unclear. Not rewritten | listed, §12 |

## What the author reported, checked

| reported | checked here | result |
|---|---|---|
| The old and the new sequence give byte-identical segments file, parameters file and VCF | Run again with both builds, §13 | Confirmed on 16, 63 and 315 tomato samples and on one tomato sample at 3 reads. HG002 alone was not run again |
| The case not compared by bytes: a cohort with a shallow sample whose misplacement table the pass fits | A cohort built for it, §13 | Byte-identical: parameters file (147,171 bytes, five fitted tables in it), segments file, and VCF (1,261 records) |
| `[autozygosity]` says whether the step ran; no section is refused unless `--no-inbreeding-segments` | Run on six samples, §14; tests `a_run_whose_segments_are_missing_is_refused_and_told_what_to_do` | Confirmed |
| A parameters file is tied to its psps by a digest | One psp written again from other reads; five of six psps, §14 | Confirmed: both refused, the second by the parameters file's own list of samples before the digest is reached |
| Both files are written through a temporary file renamed into place | Read; two runs at once, §4 | Confirmed, and the temporary name was shared between runs (finding 4) |
| `PVC_AUTOZYGOSITY` takes only `off` | Read; the tests `the_variable_takes_off_and_nothing_else` and `a_run_whose_segments_are_missing_is_refused_and_told_what_to_do` | Confirmed for the removed words. `off` itself on a calling run is finding 2 |

## 1. Medium, fixed — an edited parameters file is refused, and was told to throw the edit away

**What the user guide says.** `doc/user/parameters.md`, "Changing a value": *"Edit the file and
pass it to the calling step with `--parameters`."*

**What happened.** The segments file records a digest of the parameters file it was estimated
under. An edit to any number changes the digest. On the test suite's cohort of six samples, with
the six samples' inbreeding coefficients changed by hand from 4.26e-10 to 0.5:

```text
$ pvc call-from-psps --reference genome.fa --psp psps/ --parameters x/edit/cohort.parameters.toml ...
error: x/edit/cohort.parameters.toml.autozygosity_segments.tsv was computed from a parameters file
other than this run's (file 76994ba15a4a6e73, run 6c4153da6b439475): run `pvc estimate-parameters`
again for this run's psps, which writes the parameters file and its segments together
```

The refusal is right: the segments were estimated under the numbers the file held before the
edit. The advice is wrong for this user. `estimate-parameters` fits every number anew, so running
it again writes a file without the edit. The flag that calls with the edited file,
`--no-inbreeding-segments`, was not named. Before the move this file was called, with segments:
the calling run estimated them itself under whatever file it was given.

Three more refusals of the same file gave a cause and nothing to do: a file cut short (*"line 9:
the last block ends before its segment count"*), a sample with no block, and a contig the reference
does not have.

**Fix (7b1e66e7).** Every refusal of the segments file now ends with the two ways on: run `pvc
estimate-parameters` again, or give `--no-inbreeding-segments`. The refusal for another parameters
file says what makes the digests differ (an edit, a replaced file, another build of pvc), that the
flag calls with the file as it is, and that running `estimate-parameters` again keeps no edit:

```text
error: the inbreeding segments in x/edit/cohort.parameters.toml.autozygosity_segments.tsv were
estimated under other numbers than this run's parameters file holds (digest 76994ba15a4a6e73 in
the segments file, 6c4153da6b439475 for the parameters file): the parameters file was edited or
replaced after `pvc estimate-parameters` wrote the two files, or they were written by another
build of pvc. Segments hold only for the numbers they were estimated under. To call with the
parameters file as it is now, give --no-inbreeding-segments: every sample is then called with its
genome-wide inbreeding coefficient. Or run `pvc estimate-parameters` again, which writes both
files anew and keeps no edit
```

*"Another build of pvc"* is a real cause. The digest is taken of the file as this build writes it,
explanatory comments included, so a build that changes one of those comments no longer matches
segments files written before it (finding 5 is such a change).

The user guide's sentence was false for a file with segments. One sentence was added after it,
saying that `call-from-psps` refuses such a file and naming the flag. The spec records the refusal
in `local_autozygosity.md` §4.3.

Tests: `every_refusal_names_both_ways_on` (unit), and
`an_edited_parameters_file_is_refused_and_told_how_to_call_with_the_edit`, which runs the binary
and failed before the change.

**What the digest covers, since the brief asked.** `parameters_digest_of`
(`src/cli/inbreeding_segments.rs:155`) hashes the whole parameters file as this build writes it,
after removing three things: the `[autozygosity]` section, the `[misplacement]` rows the pass over
the psps fitted (those of samples under 15 reads a position), and the format number. Those are
exactly what the step writes into the file after the fits, which the byte comparison of §13
confirms: the file `estimate-parameters` ends with matches its own segments on a cohort that has
all three. Everything else is covered, including numbers that cannot shape a segment, such as the
stutter rates. Two consequences:

- An edit to a stutter rate is refused, though the segments do not depend on it. This errs on the
  safe side.
- An edit to one of the first-pass `[misplacement]` rows is *not* refused, and calling scores the
  shallow sample's reads with the edited row. The digest says whether the segments fit the file. It
  is not a check that the file is as `estimate-parameters` wrote it.

**Design question for the owner: segments for an edited file.** There is now no way to get them.
`estimate-parameters` refits every number, and `call-from-psps` no longer estimates. Recommendation:
leave it so. A user who edits a number is running an experiment, and calling it with each sample's
genome-wide coefficient is a defined, stated behaviour. If the owner wants segments under an edited
file, the route that keeps "two tasks, two commands" is an `estimate-parameters` that runs only the
last step under a file it is handed; that is a new option and was not built.

## 2. Medium, fixed — `PVC_AUTOZYGOSITY=off` on a calling run calls with the segments

**Until 2026-12-24** `PVC_AUTOZYGOSITY=off pvc call-from-psps ...` called with each sample's
genome-wide inbreeding coefficient. The comparison runs of the last two weeks used that line for
their runs without segments (`scripts/windowed_f/structsim_contam.sh:50`, and the two oracles
before 15b63ec9).

**After the move** the variable is read by `estimate-parameters` only. The three words that chose
what a calling run did (`estimate`, `use`, `estimate-and-call`) were made refusals, *"a script
still setting one is told"* (`src/cli/environment_switches.rs:65–68`). `off` stayed a legal word.
So a calling run that sets it is accepted, and calls with the segments. On the six-sample cohort,
every sample given segments:

```text
$ PVC_AUTOZYGOSITY=off pvc call-from-psps ... --parameters cohort.parameters.toml ...
(exit 0; from its log:)
DEBUG setting: environment PVC_AUTOZYGOSITY = off
INFO  inbreeding segments: 6 of 6 samples are called with their segments (16 segments), ...
```

A script written before the move labels that VCF "without segments".

**Fix (f0faeeb9).** `call-from-psps` refuses the run where it would call with segments, naming the
parameters file and `--no-inbreeding-segments`. With the flag, or with a parameters file that says
no segments were estimated, the variable changes nothing and the run goes on:

```text
error: PVC_AUTOZYGOSITY=off is set, and it no longer makes call-from-psps call without the
inbreeding segments: since 2026-12-24 only estimate-parameters reads it. This run would call with
the segments stored beside cohort.parameters.toml. Give --no-inbreeding-segments to call without
them, or unset PVC_AUTOZYGOSITY to call with them
```

The second case is
what `PVC_AUTOZYGOSITY=off` exported over a whole benchmark run gives: `estimate-parameters` leaves
the segments out, and the calling runs after it are not refused.

Test: `the_variable_set_to_off_on_a_calling_run_is_refused_where_segments_would_be_used`, which
runs the binary and failed before the change.

## 3. Low, fixed — `call-from-alignments` does not say that it leaves the segments out

`call-from-alignments` has no segments, by design (`local_autozygosity.md` §2), and the user guide
says so (`doc/user/methods.md:651`). Given the parameters file of the six-sample cohort, with every
sample given segments, it wrote 14 records, 2 of them different from the records `call-from-psps`
wrote with the same file. Its log held no line about segments. Nothing in either log told a reader
which command a VCF came from, short of the command line.

**Fix (dfdc0d68).** One line in the log where the file has segments:

```text
INFO  inbreeding segments: not used. cohort.parameters.toml has them, and call-from-alignments
calls every sample at its genome-wide coefficient; `pvc call-from-psps` calls with the segments
```

Test: `call_from_alignments_says_that_it_does_not_use_the_segments`, which failed before.

`call-from-psps --defaults`, and a run at a ploidy other than 2, also write no line about
segments. They were left alone: a `--defaults` run has no parameters file, so there are no
segments to leave out, and `estimate-parameters` fits ploidy 2 only, so no file it writes is
called at another ploidy (`--ploidy 4` with such a file is refused: *"--ploidy 4 disagrees with
cohort.parameters.toml, whose numbers were fitted at ploidy 2"*).

## 4. Low, fixed — two `estimate-parameters` runs on one output share their scratch files

`estimate-parameters` wrote three scratch files under names fixed by `--output`:
`<output>.autozygosity_emissions.bin`, the per-site genotype likelihoods its pass over the psps
writes and its fit reads back; and `<output>.partial` and
`<output>.autozygosity_segments.tsv.partial`, the temporary files its two results are written
through. The lock that `call-from-psps` held while it estimated went with the move, and nothing
replaced it. The log file stops a second run only when both use the same log and neither has
`--force`.

**Measured** on the six-sample cohort: 30 pairs of runs started together, each pair with one
`--output`, `--force` and its own `--log`. In 28 pairs one run stopped, with one of:

```text
error: renaming into place x/both.toml.autozygosity_segments.tsv: No such file or directory (os error 2)
error: reading x/both.toml.autozygosity_emissions.bin: No such file or directory (os error 2)
```

In all 30 pairs the two files left were byte-identical to a single run's. So the failure is loud
and the result right; what is wrong is that a run stops with a message that says nothing about a
second run.

**A silent failure that was possible, and was not observed.** The reader of the emission file
takes a file that ends between two of its chunks (4,096 sites each) as complete
(`src/calling/local_inbreeding/emission_file.rs:307`), and the fit did not compare the number of
sites it read with the number the pass wrote. A file cut or replaced by another process at a chunk
boundary would have given segments estimated from the first part of the genome.

**Fix (24a4c928).** The scratch names carry the process id. The fit refuses an emission file that
does not hold the number of sites the pass wrote. The emissions are also removed when a run fails
in the pass or the fit, where they were left before; with `PVC_AUTOZYGOSITY_KEEP_EMISSIONS` they
are moved to the name they always had.

Tests: `the_fit_refuses_an_emission_file_shorter_than_the_pass_wrote` (unit; with the comparison
taken out it fails), and `two_estimates_of_one_output_started_together_both_end_well`, six pairs
of runs, which failed before the change.

**What two runs can still do.** Each run renames its two files into place whole, the segments file
first. Two runs of the same cohort write the same bytes, so any interleaving leaves a correct
pair. Two runs of *different* cohorts given one `--output` by mistake can leave the segments of
one beside the parameters of the other, and calling refuses that pair by the digest.

## 5. Low, owner's decision — the parameters file's own comment still names `call-from-psps`

The comment `to_toml` writes above `[misplacement]` (`src/calling/parameters_file/to_toml.rs:676`)
ends, in every file written today:

```text
# ... `fitted_by` says which command
# wrote the row: `estimate_parameters`, for each read group of a sample of 15
# reads a position or more, fitted from the site sample its psp's census keeps;
# or call-from-psps's first pass, where the key is left out.
```

Since 2026-12-24 both kinds of row are written by `estimate-parameters`, and `call-from-psps`
writes nothing. The text is false, in a file the user reads.

**Not fixed, because the fix moves bytes in three places**: every parameters file that has the
section; the checksums of parameters files recorded in the test suite and in the gate's baseline;
and the digest of every existing segments file whose parameters file has a deep sample's row,
because the digest is taken of the file's text with its comments (finding 1). After the change,
`call-from-psps` refuses each such existing pair, with the refusal of finding 1.

Recommendation: make the change together with the next change that moves the format or the
recorded checksums anyway, and take the comments out of the digest at the same time, so that a
reworded comment never again invalidates segments. Proposed text: *"or its pass over the psps'
records, for a shallower sample, where the key is left out"*.

## 6. Low, owner's action — the gate's baseline predates the move

`scripts/code_quality_oracle.sh` gained a step (`tomato16-estimate-with-segments`) and two compared
files (`hg002/parameters.toml.autozygosity_segments.tsv`,
`tomato3x/parameters.toml.autozygosity_segments.tsv`) in 15b63ec9, whose message says *"The
baseline has to be recorded again"*. `scripts/code_quality_oracle.baseline` was last recorded on
402186d5 (commit 11369ebc) and holds none of the three. Until it is recorded again the gate cannot
pass a behaviour-preserving change on `principled`, this review's fixes included.

Not done here: recording takes five timed passes on the owner's laptop while it is quiet, and the
baseline names its host. The fixes of this review were checked by the test suite and by the runs
of §13 instead.

## 7. Low, fixed — `--force` on `estimate-parameters` also replaces the segments file

`estimate-parameters --help` said of `--force`: *"Replace the parameters file and the log if they
are already there."* It replaces the segments file beside the parameters file too. The help now
says so (5806ce98); `the_help_names_the_flag_and_the_output_is_required` reads it.

## 8. Low, design — thousands of samples: one job, the size of a calling run

**Reasoned from the code and from the figures the spec already holds. The largest cohort run
here is 315 samples over 30 kb (§13), which says nothing about a genome.**

Before the move `estimate-parameters` read only the small summary at the end of each psp. It now
also reads every psp's records once, through calling's own locus building, and fits a model per
sample. What that adds:

- **Time.** One pass of calling's locus building and likelihoods over everything the psps cover,
  without genotypes or records. The cluster recipe splits *calling* into one job per chromosome
  because the cohort is too large for one job; this pass is one job over the whole genome and
  cannot be split, because `estimate-parameters` takes no `--regions`.
- **Memory of the pass.** About a calling run's over the same psps, which the user guide says
  grows with the number of samples above about 1,000 (`doc/user/recipes.md:170`). Measured here on
  63 tomato accessions over 200 kb, in the Linux container: `estimate-parameters` peaked at 125 MiB
  where the build before the move peaked at 47 MiB, and `call-from-psps` over the same psps at
  161 MiB; on 315 samples over 30 kb, 208 MiB against 48 MiB, and 279 MiB for the calling run. On top of calling's own memory the pass holds one chunk of 4,096 sites at 3 bytes a
  sample: 61 MB at 5,000 samples.
- **Memory of the fit.** One batch of samples' likelihoods, capped at 2 GB
  (`FIT_BATCH_BYTES`); the sites' positions and frequencies, 24 bytes a site; and, for each sample
  being fitted, about 73 bytes a site (`local_autozygosity.md` §7), one sample a thread. The
  spec's own example, 7 million sites on 48 threads, is about 25 GB; at the recipe's `--threads
  16` it is about 8 GB.
- **Memory of the result.** Every sample's segments are held until the end, and so is the whole
  text of the segments file. At the largest count measured so far, 10,600 segments a sample
  (`local_autozygosity.md` §4.2), 5,000 samples are about 0.85 GB of segments and about 1.3 GB of
  text.

None of these is a defect. Together they mean that step 2 of the cluster recipe is no longer a
small job, and the user guide does not say what to give it (§12). The spec lists the case as open
(§7, "Thousands of samples"). Recommendation: measure the step on the 2,176-sample tomato cohort
on rick before the next archive-scale run is planned, and give the recipe the figures. If the pass
turns out to be the long step, the place to split it is the pass itself, one emission file per
chromosome joined before the fit; that was not designed here.

## 9. Low, owner's decision — files written before the move by a one-chromosome calling run

Before the move a `call-from-psps --regions chr01.bed` run estimated the segments from chromosome
1 alone and wrote them, with the `[autozygosity]` section, beside the parameters file. The digest
does not record the regions (`local_autozygosity.md` §7). Such a pair is read by the new
`call-from-psps` as "estimated", and a run over chromosome 2 is accepted and calls every sample
there at one coefficient, its genome-wide mixture from chromosome 1.

Reproduced on the six-sample cohort: the build at 1d2a545a over `chr01`, then the new build over
`chr02` with the pair it left: exit 0, *"6 of 6 samples are called with their segments (8
segments)"*, all 8 on `chr01`. On that cohort the 7 records of `chr02` came out the same as with
segments estimated over both chromosomes, so no changed call is shown; the two chromosomes of the
fixture carry the same reads.

This is the hazard the review of 2026-12-23 described, carried over for files that already exist.
It cannot arise with files written since the move. Recommendation: do nothing in the code, and
run `estimate-parameters` again for any cohort whose parameters file was last written by a
`--regions` calling run before 2026-12-24.

## 10. Nit, owner's decision — the fit runs for samples whose coefficient was declared

With `estimate-parameters --inbreeding 0.99` every sample is `declared` and none gets segments.
The pass over the psps still runs, which it must for the shallow samples' misplacement tables. The
six-start fit of every sample runs too (`fit_every_sample`, lines 472–500: `fit_sample` is called
before `declared` is looked at), and only its numbers in `[autozygosity]` are kept. The same holds
below five samples, which the spec already lists as open (§7). Skipping the fit changes the rows of
`[autozygosity]`, so the bytes of the parameters file; for the owner, together with that item.

## 11. Nit, listed — scripts the move stops

Each of these now ends with a refusal, so none can give a wrong result unnoticed. None was changed.

| script | what it does | what happens now |
|---|---|---|
| `scripts/ng_str_stutter_benchmark.sh:226–231`, `scripts/ng_str_accuracy/call_and_score.sh:36` | call with `true_stutter.parameters.toml`, made from a `--defaults` run's logged parameters | refused: the file does not say whether segments were estimated. Needs `--no-inbreeding-segments` |
| `scripts/ng_str_stutter_benchmark.sh:204` (`FIT_FROM`) | copies a parameters file from another run's directory, without its segments file | refused: no segments file beside it |
| `benchmarks/cohort_groups/run_emissions.sh:13` | sets `PVC_AUTOZYGOSITY=estimate` on `call-from-psps` to keep the emission file | refused: the word is no longer taken. The emission file is now kept by `PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1 pvc estimate-parameters` |
| `scripts/windowed_f/*.sh` | the measurement runs of 6 to 14 December | their `README.md` already says they no longer run, and what to run instead |

## 12. The user guide: statements checked, and what reads incomplete or unclear

Every statement about the segments in `doc/user/recipes.md`, `options.md`, `parameters.md` and
`methods.md` §7 was checked against `--help` of the built binary and against the runs of §14. One
was false and was corrected (finding 1). The commands of the two recipes parse and run as written.

Listed for the owner, not rewritten:

1. `parameters.md`, "What a parameters file is bound to". The table has no row for the two new
   bindings: `call-from-psps` also refuses a file when one of the psps was written again from
   other reads, and when the file was edited, unless `--no-inbreeding-segments` is given.
2. `parameters.md:30`: *"inside and outside them `call-from-psps` uses its own values instead of
   this one"*. "Its own" can be read as `call-from-psps`'s; the values are the segments'.
3. `recipes.md`, step 2 of the cluster recipe. It does not say that this job now reads every psp's
   records once, nor what time and memory to give it (finding 8). The example gives it
   `--threads 16` and the calling jobs `--threads 48`.
4. `recipes.md:143`: *"If the psps change, repeat step 2"*. It does not say that a calling job
   started with the old pair is refused only when its own psps differ from the ones the pair was
   estimated on; jobs still queued when step 2 is repeated read whichever pair is on disk when
   they start.
5. `doc/user/calling.md:180`: *"No command overwrites an existing output or log without
   `--force`"*. `estimate-parameters` without `--force` replaces a segments file left beside a
   parameters file that is no longer there (a run killed between its two writes leaves one). Run:
   a file holding the word `junk` under that name was replaced, exit 0. Harmless, and the sentence is outside the texts this review was asked to check.

## 13. The old and the new sequence, by bytes

**How.** Two builds, both `--profile profiling` in the dev container: the sources at 1d2a545a, the
last commit before the move, and `principled` at 9533808b. The psps were written once. Old
sequence: `estimate-parameters`, then `call-from-psps`, which at that commit estimated the
segments and rewrote the parameters file. New sequence: `estimate-parameters`, then
`call-from-psps`. Both at `--threads 4`, the psps named as one directory. Compared: the final
parameters file and the segments file with `cmp`, the VCF with `diff` after removing the
`##commandline=` line. Script: `tmp/review/bytes.sh`.

| cohort | parameters file | segments file | VCF | samples by outcome |
|---|---|---|---|---|
| 16 tomato accessions, 100 kb | identical, 209,631 bytes | identical, 1,024 bytes | identical, 1,782 records | 14 with segments, 2 untrustworthy |
| 63 tomato accessions, 200 kb | identical, 692,247 bytes | identical, 5,057 bytes | identical, 5,164 records | 61 with segments, 2 untrustworthy |
| one tomato sample at about 3 reads a position, 400 kb | identical, 60,719 bytes | identical, 152 bytes | identical, 247 records | 1 not inbred |
| 315 samples at about 3 reads a position, 30 kb: the gate's cohort, five copies of each of the 63 accessions each with 30% of its reads | identical, 2,694,222 bytes | identical, 20,254 bytes | identical, 766 records | 197 with segments, 84 not inbred, 34 untrustworthy |
| one deep sample and five shallow copies of it, 1 Mb (below) | identical, 147,171 bytes | identical, 356 bytes | identical, 1,261 records | 6 not inbred |

HG002 alone was not run again.

**The cohort built for the case the author flagged.** The pass over the psps fits a misplacement
table for a sample under 15 reads a position only at sites the *other* samples settle: sites where,
leaving the sample out, the cohort is homozygous for the alternative allele with probability 0.999
or more. None of the gate's cohorts has such sites: over 100 kb, each of the 13 shallow samples of
the 16 accessions had 0. So those rows had been compared by unit tests only.

The cohort made here is accession SRR7279482 whole (26 reads a position, deep) and five copies of
it each holding a different 30% of its reads (8 reads a position), renamed as five samples, the way the gate makes its
315-sample cohort (`tmp/review/shallow_inputs.sh`), over the first ten regions of the tomato
benchmark (1 Mb). Every position where the accession is homozygous for the alternative allele is
settled for each copy. The pass fitted a table for each of the five copies from 741 to 750 sites,
with fitted classes and a floor, and the deep sample's rows came from the census fit over 1,256
sites. Both kinds of row are in the parameters file, and the file is byte-identical between the
two sequences, as are the segments file and the VCF.

**Peak memory of `estimate-parameters`**, old build against new, as each run's log reports it (Linux
container): 25 → 71 MiB on the 16 accessions, 47 → 125 MiB on the 63, 48 → 208 MiB on the 315
samples, 25 → 49 MiB on the one sample, 81 → 116 MiB on the six. `call-from-psps` over the same
psps peaked at 79, 161, 279, 49 and 119 MiB: the new `estimate-parameters` stays at or below the
calling run in each. The author's figures (37 → 101 MB and 77 → 271 MB) were measured
natively on the laptop.

## 14. What else was run, and held

All on the test suite's six-sample cohort (`tests/inbreeding_segments.rs`), every sample given
segments with `PVC_AUTOZYGOSITY_PRIOR=segments`, with the debug build.

| input | result |
|---|---|
| five of the six psps, with the six-sample parameters file | refused, by the parameters file's own binding: *"fitted_from.samples is 6 samples ... and 5 samples"* |
| one psp written again from six sevenths of its reads | refused: the segments were estimated from other psps |
| the segments file cut after 9 of its lines | refused: *"the last block ends before its segment count"* |
| `--ploidy 4` with the fitted file | refused: the file was fitted at ploidy 2 |
| `--defaults`, with and without `--no-inbreeding-segments` | both run; neither log mentions segments |
| one, three, four and five of the six samples, each estimated and called | all run. With one to four samples every sample is `not_inbred` and its row says `own_genotype_frequencies`; with five, `cohort_frequency`, as `methods.md` §7 says |
| `estimate-parameters --inbreeding 0.9` | all six samples `declared`, 0 segments; the calling log says *"0 of 6 samples are called with their segments ... declared 6"* |
| a calling run from another directory | writes nothing beside the parameters file (test `estimate_parameters_writes_the_segments_and_calling_leaves_them_untouched`) |
| two per-chromosome calling runs started together | the records one run over both chromosomes writes (test `per_chromosome_runs_started_together_call_what_one_run_calls`) |

**A run stopped half-way.** Reasoned from the order of the writes
(`src/cli/estimate_parameters.rs:502–511`), not run with a kill: the segments file is renamed into
place first, then the parameters file. A run killed between the two leaves the new segments beside
the earlier parameters file, or beside none. With the earlier file, calling compares the digests:
it refuses the pair if the earlier file's numbers or psps differ from the new run's, and accepts it
if they are the same, in which case the pair is a correct one. With `PVC_AUTOZYGOSITY=off` the
earlier segments file is removed before the parameters file is written; a kill between the two
leaves a parameters file that says "estimated" with no segments file, which is refused. No
half-way state was found that calling reads without refusing.

**The segments file's own values are not protected.** With the two digest lines kept and every
coefficient of the file changed to 0.9, `call-from-psps` ran and 14 records differed. The digests
tie the file to its parameters file and psps; they are not a checksum of its contents. Not a
defect: the file is text so that it can be read and, if the owner wants, changed.

**Estimating on part and calling on another part.** `estimate-parameters` takes no `--regions` and
walks everything the psps cover, and `call-from-psps --regions` accepts only regions the psps were
written over, so with files written since the move the estimate always covers what a calling run
names. The one way to the mismatch is finding 9.

## 15. What was read, and what was not

Read in full: `src/cli/inbreeding_segments.rs`, `src/cli/estimate_parameters/inbreeding_segments.rs`,
`src/cli/estimate_parameters/first_pass_misplacement.rs`,
`src/calling/local_inbreeding/segments.rs`, `src/calling/local_inbreeding/emission_file.rs`,
`tests/inbreeding_segments.rs`, `doc/user/recipes.md`, `doc/user/parameters.md`, and
`doc/user/methods.md` §7.

Read as far as the change touches them: `src/cli/estimate_parameters.rs` (the diff of 30508df1 and
`run_estimate_parameters`), `src/cli/call_from_psps.rs` (lines 100–180 and 620–800),
`src/cli/call_from_psps/misplacement.rs`, `src/cli/calling_run.rs` (`run_parameters_from_text`),
`src/cli/environment_switches.rs` (the variable's entry), `scripts/code_quality_oracle.sh` and
`scripts/run_invariance_oracle.sh` (the diff of 15b63ec9 and the header of each),
`doc/devel/ng/spec/local_autozygosity.md` §2, §4 to §7, and the passages of `command_line.md`,
`parameters_file.md` and `read_stray.md` §3.3 that name the segments or the first pass.

Not read: the model and its fit (`src/calling/local_inbreeding/model.rs`), which the move did not
change and the review of 2026-12-20 read; the walk itself (`src/run/callers/two_allele_sites.rs`);
`src/cli/call_from_psps/tests.rs` and `src/cli/estimate_parameters/tests.rs`;
`src/cli/cross_platform_digests.rs` beyond its comments on the variable.

Not run: HG002; the two oracle scripts (finding 6: the gate has no baseline for the new steps, and
both build natively in release); anything on rick; any cohort above 315 samples, and none of
more than 63 over more than 30 kb.

## 16. Tests

`./scripts/dev.sh cargo test --lib --tests` on `review-segments` at 5806ce98, in the dev container:

```text
unittests src/lib.rs: ok. 5931 passed; 0 failed; 15 ignored; finished in 141.87s
tests/call_from_psps_recorded_settings.rs: ok. 2 passed; 0 failed; 0 ignored; finished in 0.11s
tests/call_from_psps_regions_refusal.rs: ok. 1 passed; 0 failed; 0 ignored; finished in 0.03s
tests/inbreeding_segments.rs: ok. 8 passed; 0 failed; 0 ignored; finished in 4.15s
tests/module_architecture.rs: ok. 4 passed; 0 failed; 1 ignored; finished in 0.98s
tests/ng_calling_loop_calls_genotypes.rs: ok. 19 passed; 0 failed; 0 ignored; finished in 0.00s
tests/ng_candidate_selection_truth_recall.rs: ok. 4 passed; 0 failed; 0 ignored; finished in 0.01s
tests/ng_repeat_catalog_differential.rs: ok. 14 passed; 0 failed; 0 ignored; finished in 0.18s
unittests examples/ng_psp_open_cost.rs: ok. 2 passed; 0 failed; 0 ignored; finished in 0.00s
unittests examples/ng_str_stutter_benchmark.rs: ok. 27 passed; 0 failed; 0 ignored; finished in 5.46s
2 more test binaries hold no test: ok
```

Exit status 0. The tests of `src/cli/cross_platform_digests.rs`, which hold the recorded checksums
of parameters files and VCFs, are among those of `src/lib.rs` and passed unchanged, which is the
evidence that the five fixes move no output.

Each of the four new tests that run the binary was also run against the sources at 9533808b, with
only `tests/inbreeding_segments.rs` taken from the branch: all four failed there, and the four
tests the file already had passed. `cargo clippy --lib --tests` gave one warning in this crate's
own code, a needless lifetime in `tests/inbreeding_segments.rs`, removed in b82c2ac7; after that
commit the file's eight tests were run again and passed.
