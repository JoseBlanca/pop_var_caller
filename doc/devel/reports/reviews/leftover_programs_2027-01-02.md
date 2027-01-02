# Leftover programs, scripts, comparisons with the older caller, and worktrees: survey

*2027-01-02. Items 0.3, 1.5, 1.6 and 1.7 of `doc/devel/cleanup_plan_2027-01.md`. Read on branch
`cruft-removal` at 34c74668. Nothing was changed, built or run.*

## Summary

| part | looked at | delete | keep |
|---|---|---|---|
| Programs in `examples/` | 43 (the plan says 41) | 27 programs, 19,198 lines, and 3 shared files nothing includes, 1,011 lines | 16 |
| Comparisons with the deleted older caller | 12 source files and one data table | none | all |
| Measurements kept inside `src/` as ignored tests | 16 | 7, about 380 lines | 9 |
| `scripts/` | 39 files and 7 folders | 13 files, 2,355 lines, and one of 143 lines in `research/`; 6 of the 14 cannot run, because what they call was deleted | 26 files, and the rest of the folders |
| Laptop worktrees besides the protected ones | 18, one of them inside another | 7 now; 7 more once their commits are under an archive tag | 4 |
| Local branches without a worktree | 10 | 7, two of them after an archive tag of their own | `cq-read-length`, `cq-str-edge-fixes`, `benchmarks` |

**Disk.** `du` gives about 371 GB for the seven merged worktrees, 78 GB for the unmerged ones, and
33 GB for the build directories of `dup-inbred-segments`: about 480 GB of the 1.3 TB in use. Files that
APFS shares between copies are counted more than once by `du`, so the space freed may be less.

**Library code.** I found five library functions with no caller but an example and, for some, their own
tests: `refine_window`, `SampleFit::is_frozen`, `misplacement_table::fit_read_group`,
`window_count` (`src/segment_summary/mod.rs:215`) and `last_window`
(`src/neighbour_evidence/stage.rs:675`). The last two serve programs I recommend keeping. The feature flags `bench-fixtures` and `dhat-heap` both stay: a
benchmark, a test and `src/main.rs` use them.

**Decisions for the owner**

1. **May the scratch of the unmerged worktrees go?** An archive tag keeps every commit, but not
   `tmp/`: 25 GB in `error-model`, 25 GB in `stray-reads`, 20 GB in `windowed-f-en2`, 6 GB in
   `multiplier-check`. I recommend yes. The scripts that read them belong to closed questions or no
   longer run.
2. **Copy the reports that exist only on those branches into `main`?** `todo.md` cites 11 of them as
   evidence (list in part 4). I recommend yes, before any branch goes.
3. **`cq-read-length`: merge or close?** It replaces `main`'s assumption that every read is 150 bases.
   In simulation it was right in 131 to 159 of 160 samples with reads of 250 and 1,000 bases, where
   `main` had 90 to 112, and a little worse with 100-base reads (118 against 131). It changes the psp
   format. `todo.md` does not mention it. I recommend keeping the branch and adding a topic.

**How far to trust this.** "Nothing uses it" comes from searching the tracked files, and the `tmp/`
scripts of the main, `principled` and `dv-gap` worktrees. "Calls something that no longer exists" was
checked against the tree. I did not run any script, so "works" is never claimed. The library-code
finding comes from a name search, which misses a method that shares its name with another; the
compiler pass of item 1.4 settles it.

## Part 1. `examples/`

The deletion of 2026-10-31 (0f9281c5) removed the examples that needed library code pvc cannot reach.
What it left includes programs that carry their own copy of an estimator and never touch pvc.

**How to keep a citation working.** The specs already have a convention: a deleted file is cited as
`<commit>:<path>`, which `git show` opens (`doc/devel/ng/spec/synthetic_validation.md:13-17`). Use
`50d5d9f3:examples/<name>.rs`.

### Delete

"Own copy" means the program does not use pvc's code, so it protects nothing that ships.

| program | lines | question | where it was closed | who names it today |
|---|---:|---|---|---|
| `ng_multilib_key_harness` | 3,057 | is a multi-library cell key unbiased? Own copy | the route was removed 2026-09-11 (`spec/parameter_prepass_generic.md`, note at the top) | that spec `:1201`; `arch/parameter_prepass_generic.md:1613`, `:1664` |
| `ng_multilib_key_sweep` | 454 | the same, by comparing draws | same | nothing |
| `ng_str_stutter_harness` | 2,046 | is the first STR stutter estimator unbiased? Own copy | that fit was replaced 2026-10-16 (`spec/parameter_prepass_ssr.md`, note at the top) | that spec `:1943`; `arch/parameter_prepass_ssr.md:999` |
| `ng_joint_fit_harness` | 2,011 | which description of allele frequency recovers the truth? Own copy | `ng/reports/joint_fit_estimator_2026-08-12.md` | `spec/parameter_prepass_joint_loci.md:419` |
| `ng_duplicated_class_harness` | 1,742 | what does a duplicated position cost the fit? Own copy | `ng/reports/duplicated_class_identification_2026-08-13.md` | reports only |
| `ng_joint_str_harness` | 1,455 | does the STR half of the joint fit recover the truth? Own copy | `ng/reports/joint_str_estimator_2026-08-12.md`; that fit was replaced too | `spec/parameter_prepass_joint_fit.md:1851` |
| `ng_depth_term_family` | 1,250 | is a position's read count Poisson? | `ng/reports/depth_term_family_2026-08-14.md` | reports only |
| `ng_joint_contamination_harness` | 1,077 | is population structure read as contamination? Own copy | `ng/reports/joint_contamination_2026-08-12.md` | `spec/parameter_prepass_joint_fit.md:1460` |
| `ng_prior_moment_estimators` | 924 | do two direct estimators recover diversity? | `reports/ng_ordinary_site_prior_moments_2026-08-27.md` | reports only |
| `ng_prior_moment_one_sample_inbreeding` | 526 | can one genome give its own inbreeding? (no) | same report, §3.4 | `spec/ordinary_site_prior_moments.md:247` |
| `ng_joint_duplicated_drifting` | 494 | the duplicated class under drifting frequencies | `ng/reports/duplicated_class_on_real_reads_2026-08-14.md` | reports only |
| `ng_joint_duplicated_in_fit` | 464 | the duplicated class in the shipped fit, by panel size | `ng/reports/contamination_floor_and_duplicated_class_2026-08-13.md`; a unit test holds the direction and size at one panel | comments at `src/parameter_estimation/joint/fit.rs:5398`, `:5654`: cite the report instead |
| `ng_joint_sample_count_sweep` | 383 | from how many samples does the joint fit pay? | `ng/reports/joint_fit_against_truth_2026-08-13.md` | `spec/ordinary_site_seed.md:273`, as the model for a sweep that was made (`PROJECT_STATUS.md:945`) |
| `float_libm_vs_std` | 640 | the cost of portable maths functions | `reports/implementations/portable_float_A2_libm_vs_std_2026-09-14.md` | reports only |
| `float_exp_check` | 189 | speed and accuracy of our `exp` | `…/portable_float_D_table_exp_2026-09-15.md`; tests in `src/float/table_exp.rs` hold it to `libm` within one step | `scripts/float_exp_accuracy.py`, which goes with it |
| `refine_pipeline_probe` | 372 | refinement's wall time on a drawn cohort | `…/refine_pipeline_build_2026-11-24.md` | reports only |
| `vcf_genotype_diff` | 180 | how far two VCFs differ, for one change of refinement | `…/refine_review_fixes_2026-11-24.md` | reports only |
| `segment_summary_probe` | 362 | what would a segment summary hold and cost? Written before the code | `spec/segment_summary.md` §4 | that spec `:108` |
| `inbred_stretch_probe` | 270 | which sites break up an inbred stretch? | same spec, §4 | that spec `:246` |
| `autozygosity_reliability` | 133 | when is a sample's segment fit trustworthy? | `reports/windowed_inbreeding_2026-12-06.md` | `scripts/windowed_f/reliability_sim.py`, which its README says no longer runs |
| `ng_synthesize_stress_reads` | 320 | reads on which three left-aligners disagree | its partner `ng_normalizer_screen` was deleted 2026-10-31. Has 3 tests, of itself | `spec/synthetic_validation.md:6`, `:278-280`, `:317`, `:370`, a design not built |
| `ng_neighbour_pass_probe` | 292 | refinement over a finished VCF, before it was part of a run | refinement is in pvc | three scripts in `doc/devel/ng/research/neighbour_evidence/` read its output |
| `ng_str_read_group_multipliers` | 210 | does the fit recover each read group's stutter? | `reports/ng_stutter_per_read_group_2026-11-03.md` | nothing |
| `ng_str_distinct_rows_by_read_group` | 87 | what does stutter per read group cost? | `spec/str_library_stutter.md` | that spec `:228` |
| `misplacement_fit_check` | 108 | the misplacement fit against its Python prototype | inputs were in `tmp/rs/` of a removed worktree; the fit's stop rule has changed since | nothing |
| `ng_catalog_window_probe` | 91 | does reading part of a catalog save time? | answered at the build | reports only, in passing |
| `ng_inbreeding_sensitivity` | 61 | how far does a wrong inbreeding move diversity? Prints a formula | `ng/reports/inbreeding_sensitivity_of_the_seed_2026-08-23.md` | reports and a plan |

Paths starting `spec/`, `arch/` and `ng/reports/` are under `doc/devel/ng/` (or `doc/devel/` for the
last); `reports/` is `doc/devel/reports/`.

**Shared files nothing includes:** `examples/shared/stutter_model.rs` (611 lines), `stutter_table.rs`
(296) and `witness_side.rs` (104). `stutter_table.rs` includes the first; no program, benchmark or
test includes any of them.

**What goes with them**

- `Cargo.toml`: the `[[example]]` entries of `ng_joint_sample_count_sweep`,
  `ng_joint_duplicated_in_fit`, `ng_joint_duplicated_drifting` and
  `ng_prior_moment_one_sample_inbreeding` (lines 361 to 381, leaving `dhat_ng_joint_fit`), and the
  comment above them. `rustix`'s `time` feature in `[dev-dependencies]` (line 305) is used only by
  `refine_pipeline_probe`. The comments at lines 250, 278 and 304 name programs deleted earlier.
- Library functions then used only by tests: `refine_window` (`src/neighbour_evidence/refine.rs:556`)
  and `is_frozen` (`src/neighbour_evidence/fit.rs:72`), after `ng_neighbour_pass_probe`;
  `fit_read_group` (`src/parameter_estimation/misplacement_table.rs:349`), after
  `misplacement_fit_check`. Mark them `#[cfg(test)]`, as 0f9281c5 did, so that their tests stay.

### Keep

| program | lines | why |
|---|---:|---|
| `ng_str_stutter_benchmark` | 5,444 | simulator of the benchmark suite; 27 tests |
| `ng_typed_region_dump` | 218 | the suite, `benchmarks/lib/` and `scripts/` call it |
| `ng_str_bundle_runs` | 146 | `scripts/ng_str_stutter_benchmark.sh` calls it |
| `ng_tract_simulator` | 1,235 | `benchmarks/lib/run_tract_qual_experiment.sh:201` calls it |
| `ng_generic_loci_dump` | 1,815 | 13 tests over committed inputs, run by CI. A CI comment says two failed on `main` in September (`.github/workflows/ci.yml:90`); not checked |
| `segment_detection` | 148 | runs the detection with other settings; the open detection items of `todo.md` topic 20 need it |
| `segment_summary_read` | 190 | checks a psp's summary against its records; used on 2027-01-01 in `principled`'s `tmp/` |
| `ng_str_tract_spread` | 186 | how reads spread from repeat to repeat: the open item "loci that stutter more than their class" (`todo.md:917`) |
| `dup_filter_allele_balance_grid` | 139 | prints the filter's score by depth and balance; item 2.2 changes that filter |
| `bq_recal_first_pass` | 175 | the recalibration table of any alignment file; `tools/bq_recal/run_tomato_deep10.sh` calls it |
| `refine_replay`, `spill_slice`, `refine_mem_probe` | 331, 140, 534 | repeat refinement on a real run's records, or a drawn cohort, without calling again; item 2.6 will need its memory |
| `ng_psp_open_cost` | 167 | memory of each open psp, which multiplies by the cohort; item 2.6 |
| `dhat_ng_joint_fit` | 526 | where the fit's memory goes, with no data needed; used in three reviews; item 3.2 splits that fit |
| `autozygosity_probe` | 83 | reads the file `PVC_AUTOZYGOSITY_KEEP_EMISSIONS` keeps. **Goes with that switch** if item 1.3 deletes it |

## Part 2. Comparisons with the older caller, and measurements in `src/`

### Recorded answers of the older caller: keep all

None runs the older caller; each compares today's code with answers written down before it was deleted.

| file | live code it protects | would anything else notice? |
|---|---|---|
| `src/calling/genotype_table_parity.rs` | genotype order, coefficients (27,384 rows) | only in part; a wrong order would mislabel every `PL` silently |
| `src/calling/loop_parity.rs` | the frequency loop, which still calls what the exact posterior does not | no other recorded answers |
| `src/calling/quality_parity.rs` | `QUAL` and its corrections | the other tests check properties, not values; kept up to date, last on 2026-12-06 (9de89c54) |
| `src/calling/genotype_prior/testdata/dirichlet_multinomial_production.tsv` | the genotype prior (1,904 values) | no other recorded values |
| `src/paralog/production_parity.rs` | the hidden-duplication score (6,494 values) | the only recorded values; needed by item 2.2 |
| `src/alignment/delimit_parity.rs` | the STR aligner (11,992 cases) | its header says it is the only such check |
| `src/read/left_align_parity.rs` | left alignment of reads (8 reads, two references) | the only check field by field |
| `src/window_coverage/old_caller_windows.rs` | coverage windows (200 streams) | unit tests cover the named cases only |
| `src/locus_generation/pileup/parity.rs` | now mostly tests of today's walk: same bytes in a second process, order, errors on bad input | nothing else compares two processes |
| `src/scanner_parity.rs`, `src/golden_catalog.rs`, `src/production_post_filter.rs` | the repeat scanner against `trf-mod`'s catalog | used also by `region_typing/mod.rs:3537`, `region_typing/segment_criteria.rs:2143` and `repeat_catalog/anchor.rs:259` |
| `src/calling/allele_candidates/ssr_production_differential.rs` | the length ladder behind STR candidates, on 269 real tomato tracts | the weakest case, below |

**The weakest case.** `ssr_production_differential.rs` rebuilds four rules pvc no longer has and
compares the result with the older caller. It still runs pvc's own ladder on real reads, and its last
test pins what the shipped rules give on those 269 tracts (658 sequences). One test of the shipped
rules against recorded output would do that in a tenth of the code, but it would record today's
answer as the right one. Not worth doing now.

**One small correction.** `PVC_PARITY_CASES` in `delimit_parity.rs:338` can now only lower the number
of cases: answers exist for the default number only. The variable can go from that file, not from
`pileup/parity.rs:833`, where it still works. It belongs to item 1.3.

### Ignored tests and measurements

| test | lines | recommendation |
|---|---:|---|
| `src/calling/freq_loop_probe.rs` | 147 | **delete**: checked a Python copy of the loop, and the exact posterior was built on the answer (`reports/freq_loop_2026-12-10.md`). `benchmarks/sfs_shape/loop_parity_check.py` reads its output: add the commit to its header |
| `site_quality_at_cohort_scale`, `calling/quality/mod.rs:1823` | 34 | **delete**: `benches/ng_site_quality_perf.rs` times the same at 63 to 3,000 samples |
| `pair_fst_against_break_even`, `groups_invented_without_structure`, `genetic_groups/mod.rs:976-1041` | 66 | **delete**: the owner fixed the margin and the minimum cohort on 2026-12-10 (`todo.md`, topic 8) |
| `span_tables`, `read/shift_check.rs:1158` | 22 | **delete**: its table is in `shiftcheck_ends_2026-12-05.md`; asserting tests stay |
| `small_batch_table`, `joint/contamination.rs:2758` | 19 | **delete**: its table is in `review_decisions_2026-12-05.md`; the test above it asserts |
| `the_joint_fits_coefficient_for_shallow_samples_in_groups`, `joint/fit.rs:7173` (`PROBE_POSITIONS`) | 61 | **delete**, with `draw_cohort_in_groups` (`:4863`), which only it uses. The result is in its comment and in `todo.md:779`: put the figures there |
| `measure_the_thin_class_rule_against_drawn_truth`, `penalised_fit.rs:5428` | 84 | keep: cited at `spec/str_penalised_fit.md:782`, and it is the only check of that rule against truth |
| `measure_the_fit_time_against_the_read_groups`, `penalised_fit.rs:5339` (`PERF_SAMPLES`, `PERF_LOCI`) | 82 | keep until item 2.6: how the fit grows with read groups |
| `the_errors_mean_what_they_say`, `fit/information.rs:5504` (`NG_FIT_PRECISION_COVERAGE_COHORTS`) | 65 | keep: it asserts, and a review calls it the only check that the fit's standard errors are right (`tests_of_the_new_code_2026-12-25.md:255`) |
| the two `regenerate_…golden_file`, `record_the_stream_digests`, `print_the_module_graph`, the two `the_report_a_person_sees` | small | keep: they write or print what other tests check |

## Part 3. `scripts/`

### Delete

| script | lines | why |
|---|---:|---|
| `promote_ng_oracle.sh`, `promote_ng_oracle.baseline` | 491 | item 0.3, below |
| `ng_vcf_parser_gate.sh` | 92 | **broken**: runs the example `ng_vcf_fixture`, deleted 2026-10-31. The review of 2026-12-24 lists it as usable but did not run it |
| `ng_str_library_survey.sh` | 460 | **broken**: needs `ng_str_stutter_by_library`, deleted. Its spec says the method does not work (`parameter_prepass_ssr.md:1457-1462`). **`CLAUDE.md:41` names it** as the example of looking for the newer of two builds: point to `ng_mode_equivalence_oracle.sh` |
| `ng_str_stutter_rate_survey.sh` | 259 | **broken**: needs `ng_str_stutter_rate`, deleted |
| `ng_census_route_cost.sh` | 92 | **broken**: needs an example of the same name, deleted |
| `ng_census_agreement_mutations.sh` | 117 | **broken**: edits `src/run/census_from_psp.rs`, deleted |
| `portable_float_baseline.sh` | 224 | finished measurement; its `benches` mode calls the deleted `ng_psp_perf`. `code_quality_oracle.sh` times whole runs |
| `float_exp_accuracy.py` | 87 | goes with `float_exp_check` |
| `ng_fit_stage_end_to_end.sh` | 227 | finished step; `code_quality_oracle.sh` runs the same three commands on more cohorts |
| `ng_str_stutter_first_pass.sh`, `ng_str_stutter_grid_summary.py` | 169 | one grid of October 2026, which its own header says it no longer reproduces as written; `benchmarks/suite/bench/stutter_sim.py` took over |
| `attribute_peak.py` | 137 | splits a heap profile by source folder; its last use was in August and September 2026 |
| `research/str_fit_grid.sh` | 143 | **broken**: needs `ng_str_fit_bench`, deleted. `research/str_fit_summarise.py` tabulates its output and stays with the record |

**Item 0.3: nothing uses `promote_ng_oracle.sh`.** No script, test or CI job calls it, and its last
recorded answers are of 2026-10-21, 7 of 7 stale. The review of 2026-12-24 proposed deleting the
baseline and keeping the script for its comparison of the two calling routes. That comparison is
`ng_mode_equivalence_oracle.sh`, which the script only wraps and which stays; `code_quality_oracle.sh`
makes it too. Delete both files, and replace the name where it is given as advice:
`src/cli/cross_platform_digests.rs:25`,
`ai/skills/rust-performance-review/performance_review/float_portability.md:13` and
`todo.md:479`. The other mentions record past runs.

### Keep

- **Live tools:** `dev.sh`, `claude.sh`, `rebuild-image.sh`, `container-entrypoint.sh`,
  `source_commit.sh`, `precommit-check.sh`, `check_float_ban.sh`. `peak_rss.sh` loses its
  only caller, `ng_census_route_cost.sh`, but measures any command's memory on macOS and Linux.
- **Checks for step 2:** `code_quality_oracle.sh` and its baseline, `run_invariance_oracle.sh`,
  `read_transform_oracle.sh` and `read_transform_compare.py`, `ng_mode_equivalence_oracle.sh`,
  `vcf_wellformed_check.py`. `genotype_read_support_check.py` is named nowhere, but counts genotypes
  the sample's reads do not support; decide after step 2. `ng_psp_concurrency_invariance.sh` is
  covered by `run_invariance_oracle.sh`; it can go when item 2.4 has run.
- **Until item 2.2 is decided:** the three `ng_paralog_filter_*`.
- **Generators:** `float_exp_table.py` writes the table in `src/float/table_exp.rs`;
  `msprime_haplotypes.py` and the other four `ng_str_stutter_*` files serve the benchmark suite.
- **Folders that record how a published figure was measured:** `call_satellites_accuracy`,
  `local_inbreeding`, `ng_str_bundles`, `research` (but for `str_fit_grid.sh`), `segment_detection`,
  `windowed_f`. `ng_str_accuracy` is also live: the suite uses it. `windowed_f/README.md` says its
  scripts no longer run and how to repeat each; the other folders have no such note.

## Part 4. Worktrees and branches

"Ahead" is commits not in `main`. All worktrees are clean unless stated. Names are without
`pop_var_caller-`.

**Activity.** Besides this cleanup's own build and recording, no process had its working directory in
any worktree but `dv-gap`, where three Claude sessions and editor tools are open. Files changed in the
last 24 hours: `principled` (172, of them 63 in `tmp/segment_search_2027-01-01`), `fit-with-segments`
(3,826, nearly all the checkout itself), `dv-gap` (1). A session working through absolute paths from
`dv-gap` would not show in the process list.

### Worktrees

| worktree (branch) | ahead | last change | size, GB (builds / `tmp`) | recommendation |
|---|---:|---|---|---|
| `filter-stutter` (`segments-review`) | 0 | 12-31 | 77 (72 / 4.8) | remove |
| `fit-with-segments` | 0 | 01-01 | 96 (95.5 / 0.1) | remove |
| `floor-hets` | 0 | 12-26 | 8.3 (8.2 / 0) | remove |
| `refine-with-segments` | 0 | 12-30 | 48 (45 / 3.1) | remove; the two beside it link to its psps, so all three together |
| `review-seg-use` | 0 | 12-31 | 70 (66 / 3.8) | remove |
| `review-seg-detect` | 0 | 12-31 | 63 (62 / 0.2) | remove **after saving** `tmp/rev/keep/` (2 files, 36 kB), which `reviews/segments_detection_2026-12-31.md:220` tells the reader to use |
| `misplacement-fit` | 2, both in `main` as equal changes | 12-25 | 8.4 (7.8 / 0.6) | remove; holds the next one in its `tmp/` |
| `misplacement-fit/tmp/trace` (`misplacement-fit-trace`) | 5 | 12-25 | in the above | archive tag, then remove first. Four drafts of the merged change and a trace marked "not for merging" |
| `em-next2` | 29 | 12-07 | 0.9 | archive tag, remove. `principled` took the base-quality recalibration instead (`handoff_2026-12-12_windowed_priors.md:46-47`). `todo.md` topic 2 still says "in progress" |
| `error-model` | 17 | 12-07 | 25 (0 / 25) | contained in `stray-reads`, so its tag covers it; remove |
| `stray-reads` | 27 | 12-07 | 25 (0 / 25) | archive tag, remove. Replaced by the misplaced-reads model (topic 13). `pop-structure`'s `tmp/donor` links into it |
| `windowed-f-en2` | 31 | 12-07 | 20 (0 / 20) | archive tag, remove. A comparison "not to merge" (same handoff, `:122`). `benchmarks/sfs_shape/` scripts read its `tmp/`; that question is closed (topic 11) |
| `multiplier-check` | 3 | 12-06 | 7.2 (0.9 / 6.3) | archive tag, remove. Untracked `target-mix/` is a build. `tmp/mixpatch/` holds 3 uncommitted patches of an experiment; the class of site they tried is in `error-model` |
| `pop-structure` | 2 | 12-07 | 0.1 | archive tag, remove. Parked in topic 8; genetic groups were built since |
| `sim-dup-introg` | 2 | 12-06 | 37 (0 / 14, results 23) | **keep**: topic "Smaller items" has the decision open, and `scripts/segment_detection/comparison/sim_cmp.sh:7` reads its simulated reads |
| `dup-inbred-segments` | 0 | 12-28 | 83 (33 / 50) | **keep the folder, delete the builds**: its `tmp/seg/sim` (25 GB) holds the simulated cohorts of the open items in topic 20, named by committed scripts and by `principled`'s |
| `accuracy-doc` | 1 | 12-07 | 0.1 | **keep**: topic 10 is parked and points to its `tmp/` |
| `principled` | 0 | 01-02 | 21 (20 / 1.3) | **keep** until its session is known to be over. Untracked `doc/devel/handoff_2026-12-26_review.md`: commit it or discard it |

The main checkout has four untracked documents (three `handoff_2026-12-08_*.md` and `scratch.md`), and
build output in `tools/mimalloc_settings/`. Not looked into further.

### Branches without a worktree

| branch | ahead | recommendation |
|---|---:|---|
| `filter-stutter` | 0 | delete |
| `em-next`, `lowdepth-gt`, `mate-overlap`, `overdispersion` | 17 to 25 | delete; all four are contained in `em-next2`, so its tag keeps them |
| `noisy-hq` | 22 | archive tag, delete. Topic 7 calls it "likely superseded" |
| `windowed-f-on-error-model` | 17 | archive tag, delete. Its four segment commits are in `main` in another form |
| `cq-str-edge-fixes` | 3, two in `main` | keep: `str_edge_research_handoff_2026-11-30.md:46` sends the reader to the third |
| `cq-read-length` | 10 | keep; decision 3 |
| `benchmarks` | 1 | keep: 13 changed lines in the suite's figures (2026-10-25), never merged. Its worktree `../pop_var_caller-benchmarks` is not on this laptop |

Once merged worktrees are gone, their branches (`segments-review`, `fit-with-segments`, `floor-hets`,
`refine-with-segments`, `review-seg-use`, `review-seg-detect`, `misplacement-fit`) go too.
Branches on `origin` were not part of this survey; eight old ones are there.

### Reports that exist only on branches to be archived

Cited by `todo.md` (topics 2, 5 to 9 and the robustness table):

- `em-next2`: `em_next2_build_2026-12-07.md`, `error_model_run_misread_2026-12-06.md`,
  `lowdepth_genotype_prior_2026-12-07.md`, `mate_overlap_2026-12-07.md`, `model_audit_2026-12-06.md`
- `stray-reads`: `stray_reads_2026-12-07.md`, `stray_reads_simulation_2026-12-07.md`,
  `duplicated_copy_test_2026-12-07.md`
- `multiplier-check`: `multiplier_verification_2026-12-06.md`
- `pop-structure`: `population_structure_2026-12-07.md`, and the design note
  `doc/devel/ng/spec/population_structure_prior.md`
- `noisy-hq`: `noisy_class_hq_fit_2026-12-07.md`

Not cited there, but the record of the same work: `error_model_steps_1_2_2026-12-06.md`,
`error_model_step3_2026-12-06.md`, `noisy_class_contents_2026-12-07.md` (all on `em-next2`).

## Packages

No file is in two packages, so A to D can run at the same time. E waits for decisions 1 and 2.

| package | what | files it touches |
|---|---|---|
| **A. Examples** | delete the 27 programs and 3 shared files; cite them by commit | `examples/`, `Cargo.toml`, `scripts/float_exp_accuracy.py`, `src/neighbour_evidence/{refine,fit}.rs`, `src/parameter_estimation/misplacement_table.rs`, the specs and arch documents listed in part 1, the mention of `ng_str_library_survey.sh` at `parameter_prepass_ssr.md:1460`, headers of the three `score_*.py` in `doc/devel/ng/research/neighbour_evidence/` |
| **B. Measurements in `src/`** | delete the 7 ignored tests. Also takes the two comments in `joint/fit.rs` that cite an example | `src/calling/{mod,freq_loop_probe}.rs`, `src/calling/quality/mod.rs`, `src/genetic_groups/mod.rs`, `src/read/shift_check.rs`, `src/parameter_estimation/joint/{fit,contamination}.rs`, `benchmarks/sfs_shape/loop_parity_check.py` |
| **C. Scripts** | delete the scripts of part 3 but `float_exp_accuracy.py` | `scripts/`, `CLAUDE.md` (one line), `src/cli/cross_platform_digests.rs` (a comment), `float_portability.md`, and `doc/devel/ng/spec/psp_census_pair.md`, which names two of the scripts |
| **D. Reports** | copy the 14 reports and the design note into `main`; save the 2 files of `review-seg-detect`; update `todo.md` for all packages | `doc/devel/reports/`, `doc/devel/ng/spec/population_structure_prior.md`, `doc/devel/todo.md` |
| **E. Worktrees and branches** | the manager, not an agent: first the 7 worktrees whose work is in `main`, with the one nested in `misplacement-fit` tagged and removed before it (after D has saved the 2 files), then tags, then the unmerged ones | no file in the repository |

Notes for E. `git worktree remove` deletes ignored files such as `tmp/` without asking. It refuses
`multiplier-check`, because `target-mix/` is untracked. Deleting only the builds of
`dup-inbred-segments` means deleting folders by hand; the settings deny `rm -rf`, so the owner should
do it or say how. A and B both touch code that item 1.1's switches are near: start them after the
switch table is settled, or keep item 1.3 out of those files.
