# Code review: recorded psp settings, restored base qualities, membership rows — 2026-12-25

*Review of three changes merged into branch `principled` on 2026-12-24, as they stand at 9533808b:*

- *A. A per-sample file (`.psp`) records the build that wrote it and thirteen read-preparation
  settings; a cohort of files that record different values is refused; calling takes the
  read-end rule from the files (`src/run/read_preparation_provenance.rs`, `build.rs`,
  `scripts/source_commit.sh`, `scripts/dev.sh`, `src/cli/call_from_psps.rs`,
  `src/cli/estimate_parameters.rs`, `src/run/psp_caller.rs`, `src/run/records.rs`).*
- *B. A read end rewritten to carry an indel takes back the base qualities the shift check had
  lowered (`src/read/indel_read_end.rs`, `src/read/left_align.rs`, `src/read/misplacement.rs`,
  `src/locus_generation/pileup/generator.rs`).*
- *C. A sample's shares in the genetic groups are divided by their sum when loaded
  (`src/genetic_groups/membership.rs`).*

*Fixes are on branch `review-psp-settings`, one commit a finding. Everything was built and run on
rick (podman, the dev image); measurements are of GIAB HG002, bwa-mem2, 30 reads a position,
chromosome 21 (46 Mb), and are facts about that sample and depth. Scratch on rick:
`~/dv-gap-day/review-psp-settings/` and `~/dv-gap-day/harness/runs/rps-chr21-*`.*

## Summary

**None of the three changes is wrong in what it set out to do.** The recorded settings cover
every switch that changes a psp's records. The restored qualities land on the bases the rewrite
moves, at both ends, also when both ends of one read are rewritten. The division of the
membership rows removes the sums that are not one.

Three defects were found and fixed, and none changes a call on a run of one group:

- a cohort of files that record fewer settings than this pvc has was called with nothing said
  about the missing ones (the files of 24 December that record twelve are the case today);
- the library's psp caller took the read-end rule from the environment unless its user set the
  files' rule by hand, which the two commands did;
- a membership row was divided by its sum again at every reading, so about 1 row in 20 of a
  cohort of three groups or more was not the same after the parameters file was read back.

The statement in the brief, that a file recording only some of the settings counts as not
recorded and is called as `one-base`, **is not what the code does**: such a file is called by
the rule it records. Tests now pin that.

The repeated judging of reads in `generate-psps` is real work and not only logging. Each read
is held in a buffer until the reads that overlap it have arrived (the *look-ahead*,
`MisplacementLookahead`), and is then judged by the read-end rule; on HG002's chromosome 21 a
read goes through that 3.2 times on average (§7). It cannot be
removed without changing the output, so it is described and not changed.

| # | severity | finding | where | shown by | state |
|---|---|---|---|---|---|
| 1 | Medium | A setting this pvc records and none of the cohort's files does is not mentioned: twelve-setting files are listed as twelve settings and called, though they were written before rewritten ends regained their qualities | `src/run/read_preparation_provenance.rs`, `what_the_psp_files_record` | unit test, §1 | fixed, a5c8896f |
| 2 | — | "A file that records only some of the settings counts as not recorded" | same | unit tests, §2 | not a defect; pinned by tests in a5c8896f |
| 3 | Low | `PspVariantCaller` starts from this process's `PVC_INDEL_READ_END`; only the two commands' own `with_settings` gave it the files' rule | `src/run/psp_caller.rs:715`, `src/run/callers.rs:251` | unit test, §3 | fixed, 7d3f03cf |
| 4 | Low | The recorded build commit is stale in a container shell kept open across edits, and is `unknown` for every binary built from a copied tree, which is how the harness on rick builds | `scripts/dev.sh:188`, `build.rs` | run on rick, §4 | owner's decision |
| 5 | Low | A refusal names five files a value and counts the rest; with thousands of files nothing says which ones to write again | `read_preparation_provenance.rs`, `named` | 5,000 headers, §5 | owner's decision |
| 6 | — | Every switch and option that changes a psp's records is recorded | table, §6 | read; `PVC_FAST_COLUMN=0` run | not a defect; three notes |
| 7 | Low | `generate-psps` hands each read to the look-ahead and the read-end rule once for every non-repeat segment it reaches: 25.7 million times for 8.1 million reads | `src/locus_generation/pileup/generator.rs`, `move_to_region` and `next` | counters, §7 | described; no fix that keeps the output |
| 8 | Low | 337 of 29,697 changed read ends are changed in two different ways, in the streams of two segments | same | log, §7 | described |
| 9 | Low | At a left end the restore also covers the bases between the indel as written and the point the read stops following the reference, which the rewrite does not move; the documentation says only moved bases are restored | `src/read/indel_read_end.rs:1408` | scratch unit test; 0 of 16,671 on chr21, §8 | owner's decision |
| 10 | Low | After a right end is changed, the left end's test of "is this read its own witness" uses the read's new last base | `src/read/indel_read_end.rs:759–776`, `is_interior` | reasoned, not run, §9 | described |
| 11 | Medium | A membership row that does not sum to exactly one is divided at every reading; the parameters file written back is not what the next run holds | `src/genetic_groups/membership.rs:141` | unit tests, §10 | fixed, 9114e26f |
| 12 | Low | The group fit rounds shares to four decimals "for the reader of the parameters file", and the division then writes sixteen digits for about 28 rows in 100 of three groups | `src/genetic_groups/mod.rs:478–487` | simulation, §11 | owner's decision |

## 1. Medium, fixed — a setting no file of the cohort records went unsaid

**What a run from psp files reports.** When `call-from-psps` or `estimate-parameters` opens its
files it lists, in the log, each read-preparation setting the files record, with what this pvc
would write where that differs, and repeats the difference on the terminal as a note
(`run_streaming.md` §6.2). The list is built from the keys the files hold.

**What was missing.** A setting this pvc has and no file holds is in no file's keys, so it was
in no line. Builds between e3830a02 and 9a2ed554, both of 24 December, wrote twelve settings;
the thirteenth, `read-preparation-rewritten-ends-regain-quality`, came with the change reviewed
in §8, which is on by default. So a cohort written by one of those builds was prepared with
rewritten ends keeping their lowered qualities, this pvc would prepare them otherwise, and the
run listed twelve settings, noted nothing and called. The same will be true of every file
written today on the day a fourteenth setting is added.

**Shown by** `a_setting_no_file_records_is_listed_as_not_recorded`
(`src/run/read_preparation_provenance.rs`): two headers recording twelve settings. Before the
fix the log held fifteen lines, none about the thirteenth setting, and no note. After it:

```
  read-preparation-rewritten-ends-regain-quality = not recorded (this pvc would write false)
```

and the note *"the psp files that record their read-preparation settings do not record
read-preparation-rewritten-ends-regain-quality: they were written by a build that did not have
the setting, and this pvc would write false; they are called as they are"*. (`false` because the
test's own settings are chosen away from the defaults; a real run prints `true`.)

**Also in the commit.** Files that record settings but not the read-end rule, which no build has
written, were reported with the line *"read-end rule … one-base (recorded in the psp files)"*.
They are now warned about, and the line says no file records one. The module's first paragraph
said the settings were "refused over by nothing", and two specs said twelve entries; corrected.

**Not changed: such files are called.** A file missing a setting is not refused when every file
of the cohort misses it. Refusing would make every psp unusable on the day a setting is added,
and the files are sound; what they lack is a statement. Beside a file that does record the
setting they are refused, as before (§2).

## 2. Not a defect — a file that records some of the settings is called by the rule it records

The brief quotes: *"A file that records only some of the settings counts as not recorded, and is
then called as written before the read-level rule (`one-base`)"*. The code does not do that. A
file counts as recording when its header holds **any** key beginning `read-preparation-`
(`what_the_psp_files_record`, the `records_settings` closure), and the read-end rule is then
read from its own key.

Three tests added in a5c8896f pass on the code as it was merged:

| cohort | what happens | test |
|---|---|---|
| two files recording twelve settings, read-end rule `reads-only` | called by `reads-only`; no warning | `files_recording_some_of_the_settings_are_called_by_the_rule_they_record` |
| a twelve-setting file beside a thirteen-setting file | refused: *"read-preparation-rewritten-ends-regain-quality is not recorded (twelve.psp) and false (thirteen.psp)"* | `files_recording_twelve_settings_beside_files_recording_thirteen_are_refused` |
| a file recording settings without the read-end key | called as `one-base`, with a warning (new in a5c8896f) | `files_recording_settings_without_the_read_end_rule_are_warned_about` |

So the behaviour the brief expected to have to build is the behaviour that exists: a file is
called by the rule it records, and a setting one file records and another does not is compared
as `not recorded` and refused. The second row refuses also when the recorded value is the one
the older build acted under (`false` beside a twelve-setting file, which regained nothing).
That is the simple rule, and it errs on the side of writing a file again.

## 3. Low, fixed — the psp caller took the read-end rule from the environment

**The rule and where it comes from.** Calling re-reads an indel that a read end cut short, and
how it does so depends on whether the read-level rule ran when the reads were collected
(`indel_read_end.md` §5). For psp files that is a fact about the files. `call-from-psps` and
the inbreeding-segments pass of `estimate-parameters` both read it from the headers and set it
on the caller.

**What was left.** `PspVariantCaller::open` built its settings from `CallingSettings::default()`,
whose rule is `IndelReadEndSetting::from_environment()`. The files' rule arrived only because
each command wrote `read_end_rule: written.read_end_rule` into the settings it passed. A third
user of the caller, or a test that builds settings as `CallingSettings { …, ..default() }` (two
in `src/run/psp_caller.rs` do), called the files by the environment it ran in.

I found no path in the shipped commands that got it wrong: `OpenPspCohort::open` has three
callers outside tests (`call_from_psps.rs:527`, `estimate_parameters.rs:959`,
`estimate_parameters/inbreeding_segments.rs:248`), the census fits do not re-read indels, and
no example opens a `PspVariantCaller`. Refinement works on called records, not on psps.

**Shown by** `the_caller_takes_the_read_end_rule_from_its_files` (`src/run/psp_caller.rs`): two
fixture files with no record, so `one-base`. With the fix undone the test fails with
`left: Reads, right: OneBaseAtCalling` (run on rick).

**The fix.** `open` reads the rule from the cohort's headers and `with_settings` keeps it
whatever it is given; the two commands no longer set it. `open` therefore also refuses a cohort
whose reads were not prepared alike, for a caller that did not ask first.

## 4. Low, owner's decision — when the recorded build commit is stale or `unknown`

How it is meant to work: `scripts/source_commit.sh` prints the last commit that changed anything
the binary is compiled from, with `-dirty` when one of those files has an uncommitted change;
`scripts/dev.sh` runs it on the host at every invocation and hands the answer to the container
in `POP_VAR_CALLER_SOURCE_COMMIT`; `build.rs` reads the variable and runs the script itself only
when the variable is not set.

What was checked, and what it gave:

| case | result | how checked |
|---|---|---|
| a commit of documents only | the script's answer does not move, so the variable does not, so nothing is rebuilt | the commit that adds this document: the script's answer on rick was 9114e26f before and after, and the test build that followed compiled nothing |
| a source edit, not committed | `-dirty` | the instrumented build on rick recorded `30508df1…-dirty` |
| a git worktree | the host answers; the container could not | read; the laptop's builds were not available to this review |
| a merge commit | the answer is a commit whose sources are the build's: git follows the parent the sources came from, and names the merge itself when both parents changed them | reasoned from `git log -1 -- <paths>` |
| no git, or a tree copied without `.git` | the script exits 1, the variable is not set, `build.rs` records `unknown` | the script run in a copy without `.git` on rick: exit 1 |
| **a container shell kept open** (`./scripts/dev.sh` with no command) | **stale**: the variable is the answer of the moment the shell was opened | below |
| a new source file not yet added to git, named by a committed file | recorded as the clean commit, which does not hold the file | read: the script passes `--untracked-files=no` |

**The stale case, run on rick** in a clone of the review branch:

```
handed-in: 9114e26fbfde7f068cc6d5f31e48206ca7d7828e
after-an-edit-the-variable-still-says: 9114e26fbfde7f068cc6d5f31e48206ca7d7828e
the-script-now-says: 9114e26fbfde7f068cc6d5f31e48206ca7d7828e-dirty
```

A `cargo build` in that shell after the edit compiles the edited source, and `build.rs` does not
run again, because it watches only the variable. The binary records the clean commit. One-off
commands (`./scripts/dev.sh cargo build …`), which is how the builds of this project are run,
are not affected.

**The `unknown` case is the harness's normal case.** `~/dv-gap-day/harness/build.sh` builds from
a tree copied to rick without `.git`. Its binaries therefore record `unknown`, and so does every
psp they write; the commit is kept beside the binary, in `.harness_commit` and
`bin/pvc-<name>.info`, where a psp cannot see it.

**Recommendation.** Two small changes, neither built because the first cannot be tested without
a build on the laptop:

1. In a container whose project directory is a whole clone, git answers inside the container
   too (it did on rick). `build.rs` could then ask the script first and fall back to the
   variable, and watch the sources so that it runs again after an edit. A worktree would still
   depend on the variable. Risk to check first on macOS: whether git inside Apple's container
   sees the same file modes as the host; if it does not, every build would be `-dirty`.
2. Let `scripts/dev.sh` pass on a `POP_VAR_CALLER_SOURCE_COMMIT` its caller set when git has no
   answer, so that the harness's `build.sh` can hand in the commit it already knows.

Until then, a psp whose header says `unknown` or names a clean commit is not proof of either;
the settings beside it are what a run compares.

## 5. Low, owner's decision — which files to write again, in a cohort of thousands

**Time and memory of the comparison are not a concern.** 5,000 headers recording thirteen
settings each are compared in 13 ms (a scratch test on rick, not kept); the comparison holds one
short string a file and a setting.

**The texts.** A refusal names the first five files of each value and counts the rest:

```
the psps were written under different read-end rules: read-preparation-indel-read-end is
reads-only in sample_00000.psp, sample_00002.psp, sample_00004.psp, sample_00006.psp,
sample_00008.psp and 2495 more, while sample_00001.psp, sample_00003.psp, sample_00005.psp,
sample_00007.psp, sample_00009.psp and 2495 more record no read-preparation settings and are
taken as written before the read-level rule, as `one-base`; …
```

That is the right length for a terminal. But the instruction is "write the psps without the
record again", and nothing says which the other 2,495 are: the run stops before it writes more
to its log. The same holds for the warning about files with no record, and for a setting with
two values.

**Recommendation:** keep five names in the message, and write the whole list of each value's
files to the run's log before stopping. Not built: it changes what the refusal type carries.

Read for wording, and found sound: the three refusals, the warning and the notes say what
differs, in which files, and what to do. `ReadEndRuleNotKnown` lists the rules this pvc has
(`on, reads, reads-only, one-base, off`), which match `IndelReadEndSetting::parse`.

## 6. Not a defect — every setting that changes a psp's records is recorded

Each `PVC_*` switch of `src/cli/environment_switches.rs`, each other environment variable read
under `src/`, and each option of `generate-psps` was followed to where it is read. *Records*
means the bytes a psp holds for its loci and reads.

**Environment switches.**

| switch | verdict | where |
|---|---|---|
| `PVC_INDEL_READ_END` | recorded: `indel-read-end` | `src/read/indel_read_end.rs:187`; the walk reads the same once-a-process value |
| `PVC_SHIFT_RESTORE` | recorded: `rewritten-ends-regain-quality` | `indel_read_end.rs:235` |
| `PVC_MATE_OVERLAP` | recorded: `mate-overlap` | `src/locus_generation/pileup/mod.rs:380` |
| `PVC_SHIFT_PRIOR_PHRED`, `PVC_SHIFT_REACH`, `PVC_SHIFT_MIN_SPAN` | recorded: the three `shift-check-*` keys | `src/read/shift_check.rs:125, 165, 187` |
| `PVC_CLIP_MISMATCH` | recorded: `clip-mismatches` | `src/read/misplacement.rs:344` |
| `PVC_MISPLACE_REF_AT_HOM` | recorded: `reference-at-homozygous-variants` | `misplacement.rs:1204` |
| `PVC_SOFTCLIP`, `PVC_SOFTCLIP_MIN_MATCH`, `PVC_SOFTCLIP_ENDS` | recorded: the three `clipped-snp-*` keys | `pileup/clipped_snp_evidence.rs:119–129` |
| `PVC_EXP_PARTIAL` | recorded: `partial-read-rescore-min-indel-bp` | `pileup/generator.rs:179` |
| `PVC_FINGERPRINT_OWN` | recorded as a count only: `own-variant-positions` | `pileup/shared_differences.rs:55`; note 1 below |
| `PVC_MIN_MAPQ` | recorded elsewhere: `read-filter-min-mapq` | `src/read/filtering.rs:102` |
| `PVC_READ_STRAY` | recorded elsewhere: the header's `read-stray`; a mixed cohort is refused | `misplacement.rs:278`, `src/run/psp_caller.rs:342` |
| `PVC_FAST_COLUMN` | changes no record: two routes to the same records | `pileup/genome_walk.rs:1035`; run, note 2 below |
| `PVC_INDEL_READ_END_LOG` | changes no record: prints and counts | `indel_read_end.rs:1533, 1567, 1676` |
| `PVC_DUMP_READ_WEIGHTS`, `PVC_MISPLACEMENT_SITES` | change no record: side files written during the walk | `pileup/fast_column.rs:209`, `src/run/misplacement_sites.rs:53` |
| `PVC_READ_WEIGHT`, `PVC_READ_WEIGHT_U`, `PVC_FIXA`, `PVC_FIXA_SPREAD` | calling only | `src/calling/likelihood/generic.rs:1251`, `mapping_contrast.rs:119` |
| `PVC_LBQ_SNPS_ONLY` | calling only (VCF evidence) | `src/run/records.rs:381` |
| `PVC_READ_STRAY_SITE`, `PVC_READ_STRAY_FOREIGN_Q` | calling only | `src/calling/read_stray.rs:97, 109` |
| `PVC_FINGERPRINT_FLOOR`, `PVC_FINGERPRINT_SET_ASIDE`, `PVC_MISPLACEMENT_DUMP`, `PVC_MISPLACEMENT_KEPT_SITES` | `estimate-parameters` only | `src/parameter_estimation/misplacement_table.rs:103`, `src/cli/estimate_parameters/misplacement.rs:371` |
| `PVC_ARTIFACT_*`, `PVC_ALLELE_BALANCE_PENALTY`, `PVC_PENALTY_CONTAMINATION_SCALE` | calling only (site quality) | `src/calling/quality/artifact_correction.rs:1188–1310` |
| `PVC_FOREIGN_GATE`, `PVC_FOREIGN_SHARE` | calling only (hidden-duplication filter) | `src/run/paralog_filter/shared_differences.rs:96, 132` |
| `PVC_AUTOZYGOSITY*` | `estimate-parameters` only | `src/cli/inbreeding_segments.rs:107` |
| `PVC_JOINT_FIT_TRACE` | a trace file of the fit | `src/parameter_estimation/joint/fit_trace.rs:39` |
| `PVC_PARITY_CASES`, `PVC_DETERMINISM_*`, `PVC_BIN`, `PVC_EVAL_PYTHON`, `PVC_GIAB_BENCH_DIR` | tests and benchmarks | — |
| `PVC_SHIFT_REACHH` | not a switch: the file's example of a mistyped name | `environment_switches.rs:15` |

Other variables read under `src/` (`NG_TRACT_DISCOVERY`, `NG_WINDOW_COVERAGE_FILE`, `RUST_LOG`,
`MIMALLOC_PURGE_DELAY`, and the probes' own) act at calling or in tests.

**Options of `generate-psps`.** It has fifteen, and no option for threads, read filters, read
groups, compression or a seed.

| option | verdict |
|---|---|
| `--reference` | recorded: name, checksum and contig table; a psp against another reference is refused |
| `--alignment` | recorded: input names and the read-group table |
| `--catalog`, `--regions` | recorded by content (the catalog's own header; the analysed regions), compared across the cohort; their paths are only in `command-line` |
| `--call-satellites`, `--generic-path-only`, `--min-copies`, `--min-period`, `--max-period`, `--min-purity`, `--max-str-len`, `--max-str-bundle-len` | recorded in the header's segmentation inputs, compared across the cohort and against the run |
| `--max-depth` | recorded: `max-reads-per-position`; note 3 |
| `--output-dir`, `--force`, `--quiet` | change no record |

Base-quality recalibration has no switch; its tables are fitted before the walk, applied during
it and written into the header. `ReadPreparation::in_force` takes each of the thirteen values
from the accessor the walk itself reads, so a recorded value cannot differ from the one acted on
within a process.

**Notes.**

1. *`PVC_FINGERPRINT_OWN` is recorded as how many positions the list held.* Two lists of equal
   length give different per-read annotations and equal headers. It is a research switch and a
   list is one sample's by nature, so the cohort comparison has nothing to say about it; as a
   record of what the file is, a checksum of the list would be complete.
2. *`PVC_FAST_COLUMN=0` was run*, because no test compares the two routes: HG002 chromosome 21
   written both ways. The first 516 MB of the two files' last 524 MB, which is every record
   block, are byte-identical. The remaining 7.5 MB (the census and the index, which hold file
   offsets) differ in 412 bytes, as they do, in 408, between two files written under the same
   settings, because the header's length moves with the time it records. The general route took
   649 s against 497 s.
3. *Recorded but refused over by nothing:* the read filters (among them `PVC_MIN_MAPQ`) are
   reported where files differ, and `max-reads-per-position` is used file by file to thin a
   file to the run's cap. "Reads prepared two ways are not the same evidence" is the reason
   given for refusing over the thirteen, and a cohort mixing two minimum mapping qualities is
   the same case. That the read filters are only reported is an earlier decision
   (`read_filter_provenance.rs`); it is named here because the refusal now makes the difference
   in treatment visible.

## 7. Low, described — reads pass through the look-ahead and the read-end rule once a segment

**The cause.** `generate-psps` walks the ground that is not tandem repeat one segment at a time,
and each segment has its own read stream: `move_to_region` empties the look-ahead and the
read-end rule and points the cursor at the segment widened by 5,000 bases either side. Every
read that reaches the segment is then held, compared with the reference, judged and handed to
the walk, whatever earlier segments did with it. The repeat catalog cuts the ground into many
short pieces, so one read reaches several.

**Measured** on HG002 chromosome 21 with counters added to a scratch build (30508df1 plus the
counters; `rps-chr21-scratch`):

| | |
|---|---:|
| segments the stream was pointed at | 85,987, covering 46.2 Mb |
| of them 10 bases long or shorter | 57,426 |
| of them longer than 500 bases | 18,276 |
| distinct reads handed to the look-ahead | 8,105,953 |
| times a read was handed to the look-ahead | 25,651,519 (3.2 a read) |
| times a read was judged by the read-end rule | 22,555,971 |
| reads handed in once | 4,057,836 |
| reads handed in four or five times | 2,442,922 |
| reads handed in more than 40 times | 617; the most, 91 |
| preparations (left-alignment and shift check) reused from the previous segment | 19,096,381 |

So it is real repeated work, with one part already avoided: a read's preparation is kept across
a segment boundary (`RecentlyPreparedReads`) and was reused 19.1 million times. The look-ahead's
comparison of each read with the reference and the rule's judgement are not kept, and cannot be
as the code stands: both depend on the other reads in the stream and on the segment's bounds
(`IndelReadEnds::walk_within`), which differ from segment to segment.

**What it costs.** Three runs side by side on rick, each using about 1.2 cores, with the
machine's load near 9: 497 s with the read-end rule, 422 s without it (`PVC_INDEL_READ_END=one-base`). The rule
is therefore about 75 s of 497, and 64 judgements in 100 are of a read already judged, so the
repeats of the rule are at most about 50 s of 497 (one tenth). The look-ahead's own repeats run
with the rule off too and were not timed apart.

**Finding 8: the same read end can be changed two ways.** With `PVC_INDEL_READ_END_LOG=each`
the log holds 125,257 changes of 29,697 distinct read ends (4.2 each). For 337 of those ends
(11 in 1,000) the changes are not all the same: 174 are clipped in one segment's stream and
rewritten to an insertion in another's, 49 clipped and rewritten to a deletion, 22 rewritten to
an insertion in one and to a deletion in another. Example: read
`HISEQ1:20:H9V1RADXX:1:2112:16083:55896`, aligned 7,938,210–7,938,357 as `148M`, has its right
end rewritten to a 5-base insertion after 7,938,342 in six streams and clipped at 7,938,342 in a
seventh. Each segment writes only the records that start inside it, so no record mixes the two
readings; but two records a few bases apart, in two segments, can count the same read end in two
ways. Whether any call depends on it was not measured.

**Why nothing was changed.** A stream that ran across segment boundaries would judge each read
once, with the reads of both sides in view, and would give some ends another outcome than they
have today: the output would change. A fix of that size is a design question
(`run_streaming.md` §4), and the saving is about one tenth of one step.

## 8. Low, owner's decision — the restore, checked; one stretch it covers that does not move

Terms, as the code uses them. The *shift check* runs on each read as the aligner wrote it and
lowers the quality of a mismatch that would disappear if part of the read were moved along the
reference; `PreparedRead::shift_lowered` keeps the quality each such base had. The read-end rule
*rewrites* an end to carry an indel another read writes. At a right end the *anchor* is the last
reference base before the indel. At a left end the *pivot* is the first reference base from
which the read is left as the aligner wrote it.

**What was checked, and holds.**

- *Right end* (`apply_right`): the bases restored are those after the anchor's base, counted
  from the read's last base as `run − (anchor − run_start + 1) + trail`. They are the bases the
  rewrite moves: the tail beyond a deletion, the inserted bases and the tail beyond an
  insertion, and a former soft clip, which the rewrite aligns.
- *Left end* (`apply_left`): the bases restored are those before the pivot's base, index
  `lead + (pivot − first)`.
- *Both ends of one read*: the right end is applied first and the left end's first run then
  ends at the right anchor, so the two stretches cannot overlap. The indices are into the
  read's bases, which a rewrite does not change, so the first rewrite does not shift the
  second's.
- *A clipped end* gets nothing back, as documented.
- *Later readers.* Only `indel_read_end.rs` reads `shift_lowered`. The restored `bq_baq` is read
  by the walk, including the mate-overlap rule, as any quality is.
- *Order.* The rule's counts of witnesses (`shown`) and depths are filled when a read enters the
  look-ahead, from its qualities as the shift check left them, before any read is judged. A
  restored base therefore never becomes a witness for a read judged later, and the result does
  not depend on the order reads with one start arrive in beyond the file's own order.
  `generate-psps` walks a sample on one thread.
- *Across segments.* The preparation kept for the next segment is the read as prepared, before
  it is judged, so a restore in one segment's stream is not carried into the next.
- *Memory.* 24 bytes a read for the empty list, and 8 bytes a lowered base on the 1 read in 80
  that has one (280,907 of 22.6 million judgements); the list stays with the read through the
  walk. At 5,000 reads a position that is 120 kB a position's worth of reads.

**The one difference from the documentation.** `restoring_lowered_qualities` says: *"every base
the rewrite lays anew … takes back the quality … The read's other bases keep what the check gave
them: they lie where the aligner put them."* At a left end the indel is written where other
reads write it, `slide` bases left of the point where this read stops following the reference
(the indel slid right through a repeat). The bases in between keep their positions: the rewrite
moves only the bases before the indel. `apply_left` restores up to the pivot, which includes
them.

**Shown by a scratch test** (run on rick, not committed): reference `C AAAAA G` at
149–155, one read writing the deletion of base 150 with a gap, and a second read of the same
haplotype starting at 147 and aligned without the gap as `103M` from 148. The rule rewrites it
to `3M 1D 100M` from 147. Its base 4 is an `A` at position 152 before and after. Lowered to
quality 3 beforehand, it comes back as 30.

**How often.** A lowered base is a mismatch the shift would remove. In that stretch a mismatch
stays a mismatch at the same position after the rewrite, and the rule accepts the end only if
the sample's other reads show the same substitution. Counted on HG002 chromosome 21: of 16,671
lowered bases in the stretches left-end rewrites changed (repeats of §7 included), **none** lay
in the unmoved part.

**Recommendation:** leave the code and correct the sentence, to "the bases from the read's
end to the point where its own alignment resumes". The alternative, restoring only up to the
indel, would change a psp where the case occurs, and on this chromosome it does not occur.

## 9. Low, described — after a right end changes, the left end's witness test uses the new end

`substitution_is_carried` leaves the read itself out of the witnesses of a substitution when the
read shows it "away from its ends": 20 bases or more from both (`is_interior`). The witnesses
were counted when the read entered the look-ahead, with its ends as the aligner wrote them.
`reread` applies the right end first, which moves `alignment_end` (shorter after a clip or an
insertion, longer after a deletion), and then judges the left end with the new value. A
substitution that was 20 bases or more from the old last base and is fewer from the new one was
counted as the read's own witness and is then not taken out, so the read can stand as a witness
for itself.

It needs the left end's stretch (60 bases from the start) to reach within 20 bases of the
changed right end, so a read of about 80 aligned bases or fewer. Not reproduced and not counted:
the reads here are 148 bases. It predates the change under review (the rule of 22 December) and
is noted because the brief asks about a read rewritten at both ends. A fix would keep the read's
ends as aligned for the whole of `reread`; it can change which ends are rewritten, so it would
need measuring.

## 10. Medium, fixed — a membership row was divided again at every reading

**The change under review.** A row of shares is accepted when it sums to within 0.001 of one.
Since 9bb9590d it is then held divided by its sum, "a row that sums to exactly one … held as
written".

**The defect.** A divided row sums to one only to the last place or two. The parameters file is
written from the held rows, with every digit (`a_toml_float` prints the shortest text that reads
back to the same number). Read again, a row whose sum is not exactly one is divided again, and
its shares move by a unit in the last place; for some rows this never settles.

Simulated on 20,000 rows of uniform random shares rounded to four decimals, as the group fit
writes them (`tmp/norm.py` of the review's worktree, plain double arithmetic):

| groups | divided at the first reading | changed again at the second | still changing after 50 |
|---:|---:|---:|---|
| 2 | 0 | 0 | — |
| 3 | 5,604 (28 in 100) | 1,084 (5 in 100) | some |
| 4 | 7,933 | 2,134 | some |
| 5 | 9,602 | 3,025 | some |

Two groups are unaffected: two four-decimal shares that sum to one do so exactly.

**What it touches.** `estimate-parameters` writes the rows the fit's membership holds; any later
run reads them. So in a cohort of three groups or more, the shares `call-from-psps` held
differed, in the last place, from the ones the fit held and wrote, and a file written back
(`--start-from`) differed from the file read. The same function rounds each pair's F_ST as the
file writes it *"so a run that fits and calls in one go calls as one that reads the file"*
(`src/genetic_groups/mod.rs:488`); the shares did not meet that. A difference of one unit in the last place of a share would
rarely reach a written digit of a call; it was not looked for in calls.

**Shown by** two tests in `src/genetic_groups/membership.rs`. With the fix undone (run on rick):
`a_membership_read_back_from_its_own_rows_does_not_change` fails with 68 of 1,000 three-share
rows changed at the second reading, and `a_row_that_sums_to_one_but_for_rounding_is_held_as_written`
fails with `[0.42010000000000003, 0.27830000000000005, 0.30160000000000003]` for the row
`[0.4201, 0.2783, 0.3016]`.

**The fix** (9114e26f). A row whose sum is within 10⁻¹² of one is held as written; a row
further off is divided once, as before, and is then inside that bound. A membership built from
its own rows is the same to the bit.

**It can change a number, and why it was not measured on the two human samples.** A row such as
`[0.4201, 0.2783, 0.3016]`, whose sum is one with a floating-point remainder, was divided and is
now kept: its shares differ by one unit in the last place from what 9bb9590d held. That only
exists in a cohort split into three groups or more. HG002 and HG06807 are called alone, a run of
one group holds no rows (`GroupMembership::try_new` returns the whole-cohort value), and the
changed line is not reached. The commit's subject carries the mark.

**Readers and writers checked.**

| place | what it does with the shares |
|---|---|
| `GroupMembership::try_new` | the only constructor of a split membership; divides |
| `ParametersFile::group_membership` (`to_run_parameters.rs:367`) | the file's rows → `try_new` |
| `fit_groups` (`genetic_groups/mod.rs:493`) | the fit's shares, rounded to four decimals → `try_new` |
| `population_structure_of` (`from_run_parameters.rs:598`) | writes `shares_of` back: the held values, so the divided ones, not the given ones |
| `calling/scratch.rs:890` | reads `shares_of` for the prior |
| `validate.rs:1459` | the 0.001 test on the file's rows |

So a hand-written row `[0.6005, 0.4]` comes back in a rewritten file as
`[0.6001999000499751, 0.39980009995002497]`. That is what the run used, and it is stable from
there on.

## 11. Low, owner's decision — four decimals in the fit, sixteen in the file

`fit_groups` rounds each share to four decimals, with the comment that the digits past the
fourth "are noise a reader of the parameters file would have to look past". Rounding moves a
row's sum to 0.9999 or 1.0001 for about 28 rows in 100 of three groups (§10's table), and the
division then gives `[0.211978802119788, 0.41725827417258277, 0.37076292370762925]` for the
fit's `[0.212, 0.4173, 0.3708]`. The file shows the sixteen digits.

**Recommendation:** round in the fit so that the row sums to one, by giving the rounding's
remainder (one or two units of the fourth decimal) to the largest share. The rows then pass
`try_new` as written, the file holds four decimals, and nothing is divided. Not built: it
changes the shares a fit of three groups or more writes, by up to 0.0001 in one share a row.

## What was read, what was run, and what was not

**Read in full:** `src/run/read_preparation_provenance.rs`, `build.rs`,
`scripts/source_commit.sh`, `scripts/dev.sh`, `src/genetic_groups/membership.rs`, and in
`src/read/indel_read_end.rs` the rule's state, `observe`, `judge`, `reread`, `apply_right`,
`judge_left`, `apply_left`, `note_lowered` and the witness tests (lines 330–1530).

**Read in the parts the changes touch:** `src/psp/header.rs` (the commit and the parameters
table), `src/run/psp_caller.rs` (`open`, `with_settings`, `how_the_files_were_written`,
`read_stray`), `src/run/callers.rs` (`CallingSettings`), `src/run/records.rs` (the re-read and
its two settings), `src/cli/call_from_psps.rs` and `src/cli/estimate_parameters.rs` where they
open the files, `src/cli/estimate_parameters/inbreeding_segments.rs` (the pass over the psps),
`src/read/left_align.rs` (`prepare_read`), `src/read/misplacement.rs` (`release_to_read_ends`,
`weigh`, `pass_on`), `src/locus_generation/pileup/generator.rs` (the per-segment read stream,
lines 600–1200 and 1880–1940), `src/read/shift_check.rs` (where a quality is lowered), and the
readers and writers of the membership shares listed in §10.

**The table of §6** was assembled by a second reader working from the code and checked here for
the switches that act during the walk; the calling-only verdicts rest on its trace of who calls
each accessor.

**Run on rick:** the unit tests of the three fixes, each also with its fix undone;
`generate-psps` on HG002 chromosome 21 five ways (as shipped, with counters, with
`PVC_FAST_COLUMN=0`, with `PVC_INDEL_READ_END=one-base`, with `PVC_INDEL_READ_END_LOG=each`);
`estimate-parameters` once and `call-from-psps` twice on the chromosome-21 psp, with the base
binary (30508df1) and the review branch's (9114e26f) from one parameters file: 65,357 records
each, the two VCFs identical below their header lines; and the whole test suite, without
`--release`, on the final tree: 5,935 unit tests passed, none failed, 15 ignored (measurements
marked to be run by hand), and the ten integration and example test programs passed (77 tests,
1 ignored).

**Not done.**

- No run on the five chromosomes at two depths: no fix here changes a call of a one-group run
  (§10 says why for the one marked commit). What was run in its place is the comparison above:
  one sample, one chromosome, 30 reads a position, no call changed.
- Nothing was built on the laptop, so the macOS container's view of git (§4) is untested.
- `tests/call_from_psps_recorded_settings.rs` was run, not reviewed line by line.
- The specs `indel_read_end.md` §5–7 and `psp_file_format.md` were read only where the code
  cites them; `run_streaming.md` §6.1–6.2 was read in full and corrected in two places.
- A cohort that mixes `max-reads-per-position` or read filters (§6, note 3) was not called.
- Whether finding 8 or finding 10 changes any call was not measured.
- Tomato, or any cohort of several groups, was not run: §10 and §11 rest on unit tests and a
  simulation of the arithmetic.
