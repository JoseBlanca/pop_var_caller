# The experiment switches of pvc: which to delete

*2027-01-02. Survey for item 1.1 of [`cleanup_plan_2027-01.md`](../../cleanup_plan_2027-01.md),
branch `cruft-removal` at 34c74668. No code was changed and nothing was run: every statement about
behaviour comes from reading the code, and every measurement is quoted from the report named.*

A *switch* here is an environment variable that makes pvc behave differently in one run, so that two
ways of calling can be compared with the same program. An ordinary run sets none of them. Deleting a
switch keeps what pvc does today and removes the other way of doing it.

## Summary

pvc knows 45 variables named `PVC_…` (`src/cli/environment_switches.rs`). **I recommend deleting 31,
keeping 10, and asking the owner about 4.** Outside that table, one more switch should go
(`NG_TRACT_DISCOVERY`), and so should two command-line options that exist only to say they were
removed. Three of the 45 are read only by tests, as the plan supposed.

**Size:** about 1,700 lines of program and 900 of tests go or are rewritten. This is a rough
estimate from line ranges, not a count.

**No live script, benchmark or example in the repository sets any of the 31.** One is set by a script
that no longer runs (`scripts/windowed_f/queue_calls.sh`), and some by tests. Scripts on rick may set
others: I could not look.

**What needs the owner:**

1. **Soft-clipped mismatches in a read's weight** (`PVC_CLIP_MISMATCH`, off). Built, never adopted.
   On five chromosomes of HG002 and HG06807 it trades true SNPs for false ones: 47 and 154 fewer false
   for 19 and 97 more missed at 30 reads, 219 and 816 for 104 and 303 at 10 reads. At 3 reads it loses
   more than it gains. Two known defects must be fixed before it can be adopted. *Recommendation:
   delete*; commit 0be51c0c brings it back. Keep it only if that work is planned: the gain at 10
   reads is the argument for it.
2. **The lowest mapping quality a read may have** (`PVC_MIN_MAPQ`, 20). The report of 23 December
   advises against 5 for now, and says to repeat the experiment after looking at the quality
   penalties. *Recommendation: keep.* It is about 15 lines and the question is open.
3. **Weaker penalties in a contaminated sample** (`PVC_PENALTY_CONTAMINATION_SCALE`, off). With 10 in
   100 foreign reads it cuts missed variants from 1,687 to 555 and raises false ones from 41 to 325.
   Its constant was chosen on the same runs, and it was measured on one sample only. *Recommendation:
   delete*; the measurement stays in the spec.
4. **The misplaced-read model switched off** (`PVC_READ_STRAY=off`). The model has been the default
   since 20 December. The other side is a complete second way to weigh reads, in about ten files.
   *Recommendation: delete, but last*, after the next accuracy suite, in case that run asks for the
   comparison.
5. **A script that sets a deleted switch gets a warning, and then measures the default under the
   wrong label.** *Recommendation: make pvc refuse a `PVC_…` name it does not know*, before the first
   deletion. `todo.md:656-657` already has this question open.

**One policy for the settings written in each psp file: keep writing all thirteen, as constants.**
Dropping one would make new psps refused beside old ones (see "The settings recorded in a psp").

## The table

"Unset" is what every ordinary run does, and what stays. Evidence and code places are under
"Details", in the same order. In the "who sets it" column, "nobody" means no script, benchmark,
example or test in this repository.

### Delete: 31 of the 45, and 3 more

| switch | unset (stays) | what the other values do (goes) | is the question settled? | who sets it |
|---|---|---|---|---|
| `PVC_ARTIFACT_ODDS` | the three artifact penalties are subtracted from QUAL | `on`: the same tests are weighed as odds | yes: measured 2026-12-14, worse without contamination | nobody |
| `PVC_ARTIFACT_PRIOR` | 0.01 a kind of artifact | other rates, only with the odds on | with the odds | nobody |
| `PVC_ARTIFACT_DUMP` | no file | a line a site, to fit the odds | with the odds | nobody |
| `PVC_ARTIFACT_PENALTIES` | charged | `off`: none of the three is charged | measured 2026-12-24 at 10 reads: 1,245 false for 993 | nobody |
| `PVC_ALLELE_BALANCE_PENALTY` | charged | `off`: that one is not charged | comparison arm only | nobody |
| `PVC_LBQ_SNPS_ONLY` | loci with an indel allele are spared the low-base-quality penalty | `off`: every locus is charged | default since 2026-12-20 | nobody |
| `PVC_FIXA` | a minority of badly mapped reads at a site counts less | `off` | merged 2026-12-07 | nobody here; rick scripts |
| `PVC_FIXA_SPREAD` | 10 | another spread of mapping quality | with the above | nobody |
| `PVC_READ_WEIGHT` | each read weighs by its chance of belonging here | `off`: every read belongs here | merged 2026-12-12 | nobody |
| `PVC_READ_WEIGHT_U` | a read from elsewhere favours no genotype | `reference`: it speaks for the other copy's base | yes: rejected in the spec | nobody |
| `PVC_READ_STRAY_SITE` | the other copy carries a variant at 3 sites in 100 | `off` or another rate | owner, 2026-12-14 | nobody |
| `PVC_READ_STRAY_FOREIGN_Q` | a foreign read shows the variant 1 time in 3 | `off` or another rate | owner, 2026-12-14 | nobody |
| `PVC_MISPLACE_REF_AT_HOM` | reference bases at a homozygous variant count against the read | `off` | yes: decided on, `read_stray.md` §4 | nobody |
| `PVC_FINGERPRINT_OWN` | no read is marked | a file of positions; reads that share differences elsewhere are marked as from another copy | yes: rejected | nobody |
| `PVC_FINGERPRINT_FLOOR`, `PVC_FINGERPRINT_SET_ASIDE` | no effect without marked reads | two variants of that fit | with the above | nobody |
| `PVC_FOREIGN_SHARE` | off | `nocall` or `ref`: a sample's genotype is changed where half its variant read pairs look foreign | yes: rejected, 691 fewer false for 996 more missed | nobody |
| `PVC_FOREIGN_GATE` | 0.001 | `off` or another gate for the live rule (`foreignDiff`) | rule adopted, owner 2026-12-06 | nobody |
| `PVC_MATE_OVERLAP` | two overlapping mates count as one read | `sum`: as two (before 2026-12-20); `fragment`: as one, with an older rule where they disagree | default since 2026-12-20; `sum` gives 1,263 false for 993 at 10 reads | nobody; tests use the rules directly |
| `PVC_SHIFT_PRIOR_PHRED` | 60 | `off` or another prior for the check that a read end belongs some bases along | measured 2026-12-03 | nobody |
| `PVC_SHIFT_REACH` | 500 bases | another reach | default since 2026-12-23 | 3 tests |
| `PVC_SHIFT_MIN_SPAN` | 10 bases | another shortest part | default since 2026-12-23 | nobody |
| `PVC_SOFTCLIP` | a clipped read may support a SNP that an aligned read shows | `off`, or `capped`: one condition less | owner, 2026-12-07: kept at every depth | nobody |
| `PVC_SOFTCLIP_MIN_MATCH`, `PVC_SOFTCLIP_ENDS` | 1 base; both ends | another floor; the read's start only | the second dropped, 2026-12-07 | nobody |
| `PVC_EXP_PARTIAL` | reads that stop inside an indel of 10 bases or more are scored with their clipped bases | `0`: they are not | merged in December | nobody |
| `PVC_AUTOZYGOSITY_CLUSTERS` | short heterozygous clusters inside inbred segments are modelled | `off` | yes: without it 46 and 59 of 63 runs would stop | 1 test; scripts that no longer run |
| `PVC_DUMP_READ_WEIGHTS` | no file | each read's weight at SNP columns | measurement of 2026-12-11 done | nobody |
| `PVC_MISPLACEMENT_DUMP`, `PVC_MISPLACEMENT_KEPT_SITES`, `PVC_MISPLACEMENT_SITES` | no file | the sites the misplaced-read fit uses | fit merged 2026-12-20 | nobody |
| `NG_TRACT_DISCOVERY` *(outside the 45)* | an STR allele one sample shows often enough becomes a candidate | `0`: it does not | owner, 2026-09-03 | nobody |
| `--skip-contamination` *(hidden option)* | – | refused, saying it was removed | removed, owner 2026-11-30 | 1 test |
| `--str-param-estimates-at-once` *(hidden option)* | – | refused, saying it was removed | removed, owner 2026-10-14 | 1 test |

### Owner's decision: 4

| switch | unset | other values | recommendation |
|---|---|---|---|
| `PVC_CLIP_MISMATCH` | `off` | `on`, `confirmed`: mismatches inside a soft clip count against the read | delete |
| `PVC_MIN_MAPQ` | 20 | another floor | keep while the question is open |
| `PVC_PENALTY_CONTAMINATION_SCALE` | off | `on`: penalties weaken as the foreign share grows | delete |
| `PVC_READ_STRAY` | on | `off`: mapping quality acts as an error of each base, as before 2026-12-20 | delete, last |

### Keep: 10 of the 45, and others

| switch | what it is for | why it stays |
|---|---|---|
| `PVC_INDEL_READ_END` | which rule re-reads a read that ends just past an indel (unset: `reads`) | the default is "at least temporarily" (owner), and no cohort has been measured: `todo.md:679-683` |
| `PVC_SHIFT_RESTORE` | whether a re-read end gets its base qualities back (unset: yes) | part of the same rule; not measured on the genome or a cohort: `todo.md:690-693`. Tests use it |
| `PVC_INDEL_READ_END_LOG` | prints what that rule did | used on 2026-12-24 and 25; useful until the rule is final |
| `PVC_JOINT_FIT_TRACE` | the SNP/indel fit, pass by pass | the fit's slowness is an open item: `todo.md:960-961` |
| `PVC_AUTOZYGOSITY_PRIOR` | forces every sample to have, or not have, inbred segments | five tests build their cohort with it |
| `PVC_AUTOZYGOSITY_KEEP_EMISSIONS` | keeps the likelihoods of the inbred-segment step | `benchmarks/cohort_groups/run_emissions.sh:29` uses it |
| `PVC_FAST_COLUMN` | `0`: every position takes the general route instead of the fast one | the only way to check that both give the same records. No test does. Replace it with a test, then delete |
| `PVC_DETERMINISM_CHILD`, `PVC_DETERMINISM_PARENT`, `PVC_PARITY_CASES` | read only in test code | tests |
| `NG_WINDOW_COVERAGE_FILE` | writes the coverage windows each locus used | three checking scripts compare the file |
| `--refine-window-max`, `--refine-core-max` *(hidden options)* | shorter refinement windows | refinement cannot be measured on a short chromosome without the first. Nobody passes the second today; it is about 20 lines and goes if refinement is settled |
| `RUST_LOG` | detail of the log | the usual logging variable |

Read only by tests, and no concern of pvc: `REWRITE_GOLDEN_FILES`, `NG_PSP_KILLED_WRITER_TARGET`,
`PROBE_POSITIONS`, `NG_FIT_PRECISION_COVERAGE_COHORTS`, `PERF_SAMPLES`, `PERF_LOCI`, `PERF_LINES`.
`FREQ_LOOP_INPUT` and `FREQ_LOOP_OUTPUT` belong to an ignored test of 147 lines
(`src/calling/freq_loop_probe.rs`) for the research of 10 December, which is finished. It can go with
its script, `benchmarks/sfs_shape/loop_parity_check.py`.

## The settings recorded in a psp

Each psp file records how its reads were prepared: thirteen keys `read-preparation-…`
(`src/run/read_preparation_provenance.rs`). `call-from-psps` compares them over the cohort and
**refuses files that differ**. It collects the keys from the files and not from its own list, so a
file without a key that another file has counts as different ("not recorded").

If a deletion also dropped its key, two things would follow: new psps would differ from today's byte
for byte, and a new psp beside an old one would be refused although both were prepared the same way.

**Recommended policy, for all:** go on writing the thirteen keys, in the same spelling, each with the
constant the code now uses. Take the value from that same constant, never from a second copy. Drop
the keys that can no longer vary at the next change of the psp format, when old files are refused
anyway. The same holds for `read-filter-min-mapq` and `read-stray`, which the header also carries.

A cohort with psps made under a deleted value is still refused, or listed as written under another
setting. That is right, and it needs the reader's side to stay.

After packages A to J, nine of the thirteen keys are constants. Four can still vary: the two about
read ends, which are kept; `clip-mismatches`, until the owner decides; and
`reference-at-homozygous-variants`, which follows `PVC_READ_STRAY` until package K.

## Deletion packages

Every package also removes its rows from `src/cli/environment_switches.rs`, and its values from the
tests there. Two packages done at once will therefore conflict in that file, trivially. Lines are
program / tests.

| package | switches | main files | lines |
|---|---|---|---|
| **A. Site quality** | the five `ARTIFACT`/`ALLELE_BALANCE` ones, `LBQ_SNPS_ONLY`; `PENALTY_CONTAMINATION_SCALE` if agreed | `calling/quality/artifact_correction.rs`, `run/records.rs`, `calling/read_stray.rs` (one call) | 400 / 170 |
| **B. Read likelihood** | `FIXA` ×2, `READ_WEIGHT` ×2, `READ_STRAY_SITE`, `READ_STRAY_FOREIGN_Q` | `calling/likelihood/mapping_contrast.rs`, `calling/likelihood/generic.rs`, `calling/read_stray.rs` | 90 / 0 |
| **C. Marked reads** | `FINGERPRINT` ×3 | `locus_generation/pileup/` (`shared_differences.rs`, `open_record.rs`, `genome_walk.rs`, `mod.rs`), `parameter_estimation/misplacement_table.rs`; then `read/read_class.rs`, `calling/read_stray.rs`, `calling/parameters_file/` | 350 / 250 |
| **D. Foreign pairs** | `FOREIGN_SHARE`, `FOREIGN_GATE` | `run/paralog_filter/` (`shared_differences.rs`, `pass_two.rs`, `pass_three.rs`) | 165 / 70 |
| **E. Counting reads at a position** | `MATE_OVERLAP`, `SOFTCLIP` ×3, `EXP_PARTIAL` | `locus_generation/pileup/` (`mod.rs`, `genome_walk.rs`, `open_record.rs`, `clipped_snp_evidence.rs`, `generator.rs`, tests) | 155 / 250 |
| **F. Preparing reads** | `SHIFT_PRIOR_PHRED`, `SHIFT_REACH`, `SHIFT_MIN_SPAN`, `MISPLACE_REF_AT_HOM`; `CLIP_MISMATCH` if agreed (about 200 more) | `read/shift_check.rs`, `read/left_align.rs`, `read/misplacement.rs`, `tests/call_from_psps_recorded_settings.rs` | 125 / 60 |
| **G. Side files** | `DUMP_READ_WEIGHTS`, `MISPLACEMENT_…` ×3 | `locus_generation/pileup/fast_column.rs`, `cli/estimate_parameters/misplacement.rs`, `run/misplacement_sites.rs` | 180 / 0 |
| **H. STR discovery** | `NG_TRACT_DISCOVERY` | `cli/calling_run.rs`, `calling/inference/mod.rs`, `calling/allele_candidates/ssr.rs`, `doc/user/options.md:119` | 70 / 15 |
| **I. Inbred segments** | `AUTOZYGOSITY_CLUSTERS` | `cli/estimate_parameters/inbreeding_segments.rs`, `calling/local_inbreeding/model.rs`, `tests/inbreeding_segments.rs` | 40 / 50 |
| **J. Removed options** | the two hidden options | `cli/estimate_parameters.rs`, and seven places in tests that fill in their fields | 40 / 70 |
| **K. The old read model** (owner) | `READ_STRAY` | `read/misplacement.rs`, `psp/header.rs`, `run/psp_caller.rs`, `run/gatherer.rs`, `calling/likelihood/generic.rs`, others | not estimated |

**Order.** D, G and H touch no other package's files, and can go at any time. These must go one after
another:

- **A, then B**: both edit `calling/read_stray.rs`.
- **C, then E, then F**: C and E share the files of `pileup/`, and all three edit
  `run/read_preparation_provenance.rs`. C also edits `calling/read_stray.rs`, so start it after B.
- **I, then J**: both edit `cli/estimate_parameters/inbreeding_segments.rs`.
- **D's second commit (below) after A**: both edit `run/records.rs`.
- **K last**: it touches files of B and F.

A single order that always works: A, B, C, E, F, with D, G, H and I, J beside them, then K.

### Traps in each package

- **A.** The call at `run/records.rs:1141` passes the arguments of the dump only; the line above
  it, which corrects the quality, stays. One test near the end of the file (`:2546`) also uses
  the odds.
- **B.** Several switches are *on* when unset: the surviving branch is the one **with** the term. For
  `READ_STRAY_SITE` and `READ_STRAY_FOREIGN_Q` the surviving values are 0.03 and 1/3, not "none".
  The "none" case must stay in the types, because tests call `with_uniform_elsewhere`.
- **C.** In the fit, when no read is marked, the unset branch and `whole` set aside the same sites.
  Keep the simpler one. The parameters file writes its `fingerprint` field only when it is true, so
  removing the field changes no file. Do the walk first and the read classes after.
- **D.** `pass_two.rs:416-417` combines both switches; what stays is the gate at 0.001.
- **E.** The cost is in the tests. Five tests go through `drive_walker_under_the_sum_rule`, and five
  more places in `pileup/tests.rs` name the `fragment` rule. Each has to be rewritten for today's
  rule, or dropped with a reason. The walk compared with the previous caller's frozen output
  (`pileup/parity.rs:1674`) needs the clipped-SNP rule to remain switchable from inside the code.
- **F.** Three tests make a psp "written with another setting" through `PVC_SHIFT_REACH=60`
  (`tests/call_from_psps_recorded_settings.rs:298, 772, 978`). Use `PVC_SHIFT_RESTORE=off`, which
  stays, and change the setting the tests expect to be named. `todo.md:675` wants the cost of the
  shift check measured again (15 % of read collection): a profile gives that without the switch.
- **K.** The refusal of a cohort that mixes both models has one test, which sets the switch
  (`tests/call_from_psps_recorded_settings.rs:840, 848`).

### One thing these packages leave behind

The rule behind `PVC_FOREIGN_SHARE` needs to know which read pairs show which difference. Every psp
stores that, and calling carries it through the merge, the records and the filter's temporary file,
with no other use: the only program code that reads it to decide anything is
`samples_held_by_share` (`run/paralog_filter/shared_differences.rs:160`). Once D is done:

- **calling can stop carrying it**, with the same output and less memory. I recommend doing this as a
  second commit of D (`cohort_observation.rs`, `run/cohort_merge/build.rs`, `run/records.rs`,
  `vcf/assemble.rs`, `vcf/mod.rs`, `run/paralog_filter/spill.rs`; about 100 lines). **Done
  2027-01-02**: the positions stay, which the live shared-difference rule reads; the pairs go, and
  the filter's temporary file is layout 6, so `resume-calling` refuses an older one;
- **the psp can stop storing it** only with a new psp format. Leave it for the next one.

## Details

### Site quality

- *Odds.* Read at `artifact_correction.rs:1186`, `:1194` and `:1217`; the code is at `:955-1182`, its
  tests from `:2000`. The spec's status line says "Not adopted: it does worse than the penalties where
  there is no contamination" (`site_quality_artifact_odds.md:3-4`). In 63 Mb rich in duplications,
  penalties leave 4,093 false and lose 753; odds leave 7,511 and lose 212 (`:367`). At 10 reads a
  position it is worse on both counts (`false_snps_10x_fitted_2026-12-24.md:406-409`).
- *Penalties off.* `:1300` and `:1308`. Measured at 10 reads: 1,245 false and 3,754 missed, against
  993 and 3,757 (`false_snps_10x_fitted_2026-12-24.md:192, 200`). `todo.md:485` keeps an idea "if the
  penalties are opened again"; it needs new code, not this switch.
- *Contamination scale.* `:1262-1296`, fed by `calling/read_stray.rs:211`. Figures:
  `site_quality_artifact_odds.md:408, 419`. It keeps the run's foreign share in a variable shared by
  the whole process, one number for all samples. I found no decision about it.
- *Indel loci spared.* `run/records.rs:378`. `calling_quality.md:682-687`: 23 missed indels found in
  HG002 for no false one, and 95 in HG06807 for 7. Not measured on a cohort.

### Read likelihood

- *Mapping-quality contrast.* `mapping_contrast.rs:116`. Merged with candidate-main (`todo.md:20-28`).
  `todo.md:658` says the rick scripts must drop `PVC_FIXA=ref-only`, a value pvc already refuses.
- *Read weight.* `generic.rs:1249`, `:1260`, `:1278`. The `reference` value is argued against in
  `read_likelihoods.md:279-287`. Weight off at 10 reads: 1,017 false for 993.
- *What a read from elsewhere shows.* `read_stray.rs:96` and `:108`. Owner-approved 2026-12-14
  (`read_stray.md:176`).

### Marked reads and foreign pairs

- Rejected in `todo.md:404-407`; figures in `handoff_2026-12-17_dv_gap.md` §3.3 and §3.4, and
  `read_stray_fingerprint.md:187-196`: each variant loses two to five times as many true SNPs as it
  removes false ones.
- Code: `pileup/shared_differences.rs:52` and `:304`; `open_record.rs:1503-1745`;
  `misplacement_table.rs:132`, `:733`, `:771`. Share rule: `paralog_filter/shared_differences.rs:112-222`.
  Gate: `:95`; the owner's choice is at `hidden_paralog_filter.md:958`.

### Collecting and preparing reads

- *Mates.* `pileup/mod.rs:344`. `locus_generation_pileup.md`, "Overlapping mates count as one read".
- *Clipped SNP evidence.* `clipped_snp_evidence.rs:113`. `todo.md:1058-1060`: the owner agreed to keep
  it at every depth.
- *Partial reads.* `generator.rs:178`; `dv_gap_partial_v2_2026-12-05.md:22`.
- *Shift check.* `shift_check.rs:125`, `:165`, `:187`; review
  `shift_check_and_group_posterior_abort_2026-12-23.md:12`.
- *Reference bases at homozygous variants.* `misplacement.rs:1201`; decision at `read_stray.md:732`.
- *Clip mismatches.* `misplacement.rs:341`, `:364`, `:794`. Open defects: `todo.md:695-700`. Latest
  measurement and "keep as a switch; not default yet": `day_2026-12-19_together.md` §4 (the rows with
  the misplaced-read model on) and §8, on branch `dv-gap`.
- *Mapping-quality floor.* `filtering.rs:99`. A review of 5 December said to delete it
  (`code_review_fix1_misplace_2026-12-05.md:191`). The later report `day_2026-12-23_mapq.md` §8, on
  branch `dv-gap`, asks for the experiment again. Genome at 30 reads, floor 5 against 20: 374 fewer
  SNP errors in HG002 and 243 more in HG06807. At 10 reads it gains in both samples. `todo.md:527`
  suggests refusing a cohort that mixes floors; that matters only while the switch exists.

### The misplaced-read model

`read/misplacement.rs:276`, and both treatments side by side at `:973`. On by default, merged
2026-12-20 (`todo.md:372`). The latest comparison at 10 reads shows little between the two: 974 false
and 3,758 missed with it off, 993 and 3,757 with it on (`false_snps_10x_fitted_2026-12-24.md:192,
197`). Its case is contamination and poorly mapped sites (`todo.md:386-391`).

### STR discovery, inbred segments, hidden options

- `calling_run.rs:280, 571`; adoption at `tract_accuracy_program_report.md:907`. It is not checked by
  the switch table. The user guide mentions it (`doc/user/options.md:119`): delete that entry.
- `inbreeding_segments.rs:135`; figures at `local_autozygosity.md:334-339`. These variables do nothing
  in a default run of five samples or more.
- `estimate_parameters.rs:197`, `:241`, `:686`. Removal decided at `command_line.md:347` and
  `str_penalised_fit.md:959`. The second decision asked for an error that explains. With one user and
  no script left that passes them, the usual "unknown option" error is enough.

## Comments and documents that disagree with the code

For item 3.3 of the plan, or to fix with the package named.

- `locus_generation_pileup.md:551-556` says clipped SNP evidence is "built, not adopted" and "not
  merged". It is the default (E).
- `locus_generation_pileup.md`, end of "Overlapping mates…", says a psp does not record the mate rule.
  It does since 2026-12-24 (E).
- `clipped_snp_evidence.rs:70` offers the value `het`, which the switch table refuses (E).
- `generator.rs:145` says "on by default on this branch" (E).
- `impl_plan/read_stray.md:38` says the mapping-quality contrast is on everywhere. It is off where a
  read group has a fitted table (B).
- `handoff_2026-12-13_false_snps.md:140` and `read_weight_2026-12-11.md:313` leave
  `PVC_MISPLACE_REF_AT_HOM` off. It is on. Both are dated reports: leave them.
- The note pvc writes in the parameters file says "Read by calling under PVC_READ_STRAY=on"
  (`to_toml.rs:677`; `todo.md:439`). Correcting it changes the file's bytes and recorded checksums, so
  it is a change of its own.
- `recorded_windows.rs:16-17` says nothing reads its file. Three scripts do:
  `code_quality_oracle.sh`, `run_invariance_oracle.sh`, `ng_mode_equivalence_oracle.sh`.
- `allele_candidates/ssr.rs:497` says discovery is switched on by `NG_TRACT_DISCOVERY=1`. It is on
  unless that is `0` (H).
- **Code and specs cite reports that are not on this branch**: the `day_2026-12-19` to `23` reports
  exist only on `dv-gap`, which is not merged. Three of the decisions above rest on them. Bring the
  reports over before `dv-gap` is ever removed.

## What was not checked

- Scripts on rick and kimura.
- That the output is byte-identical after each deletion: that is each package's own test
  (`scripts/code_quality_oracle.sh --identity`).
- Line counts, which are estimates.
