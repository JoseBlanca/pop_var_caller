# What the reviews of `principled` read, and a review of the rest, 2026-12-24

*Branch `principled` at f1916c5a, before it goes to `main`. Between 2026-12-20 and 2026-12-24
seventeen review documents were written about what `principled` adds over `main`, each about one
area. This document answers two questions: which of the added lines did none of them read, and is
anything wrong in those lines. It also settles one process question left by the last review:
which of the scripts that compare a build's output with a stored record can still do so. Worktree
`../pop_var_caller-review-rest`, branch `review-rest`. Scratch for the runs is under `tmp/rvx/` of
that worktree.*

## Summary

**`principled` adds 40,988 lines in 184 files under `src/`. About 2,200 lines of program code,
1 line in 20, had been read by no review, and 3,168 lines of test-only code besides. I read all
of the program code. One small defect was found and fixed; nothing found changes a call.**

- **What was unread.** 1,295 lines in 61 files that no review names (the largest is the table
  that checks the `PVC_*` environment switches, 542 lines, written as a fix by the review of
  2026-12-23 and read by nobody else; the other 60 files are small, most under 30 lines); about
  400 lines in 10 files that reviews read in part; and 499 lines of the genetic-group fit that
  were written on 2026-12-21 *after* the review of that fit (each sample's inbreeding
  coefficient measured against its groups, now a posterior mean under a prior fitted from the
  cohort). The 3,168 test-only lines are run by the suite and were not reviewed line by line.
- **Findings.** One Minor (fixed), four Nits (one fixed with a guard, one of two comments
  fixed, two described), and two process findings: the stored records of two comparison
  scripts are out of date (not re-recorded, as asked), and the lint step of
  `scripts/precommit-check.sh` could not pass on `main` or on `principled`, because one test
  and one benchmark that only build with optional features had stopped compiling (both fixed).
  The repaired test in turn shows a small cost in time, not in calls: where a sample is
  contaminated, each pass over a locus allocates two small buffers a sample (described, in a
  file another review holds).
- **Calls.** The fixes change no call: the 69 output checksums of the tomato and HG002 gate on
  the laptop are the same before and after, and so are the calls of HG002 and HG06807 on five
  chromosomes at 30x on rick (§4).
- **The same bytes on another processor.** The suite's test that pins the checksums of a fitted
  parameters file and its VCF, recorded on Linux arm64, passes on rick (Linux x86_64) and on
  macOS arm64 at head (§4).

## 1. Coverage map

**How it was made.** `git diff --numstat main..principled -- src` lists 184 files. For each I
took the scope statement of every review dated 2026-12-20 to 2026-12-24 — in `principled`, and
in the four worktrees not yet merged (`review-readend`, `review-params`, `review-dupfilter`,
`review-quality`) — and marked the file *read* only where a review says it read that file, or
the part of it the branch changed, line by line. A file a review mentions without having it in
its scope counts as not read. The six files the review in progress in `review-quality` holds
are counted as read.

**Three things the table cannot show, checked separately.**

1. *Code written after its area's review.* For each reviewed area I listed the commits that
   entered `principled` after the commit that review read. All but one group are either the
   review's own fixes or were read by a later review (the read-level indel rule and the shift
   check, both reviewed again on 2026-12-23). The exception is the genetic-group fit: its review
   read ac88569c, and commits ac173f9b and 1761312c of the same day then replaced how each
   sample's inbreeding coefficient against its groups is computed (499 lines changed in
   `genetic_groups/inbreeding.rs`, `genetic_groups/mod.rs` and three callers). The
   estimate-parameters review of 2026-12-23 skipped those files as "reviewed 2026-12-21". Read
   here (§2, finding 2 and 3).
2. *Fix commits.* A fix written by a review is read by its author only. The one large case is
   `cli/environment_switches.rs`. Read here (finding 1).
3. *Test support compiled into the program.* None: `cli/test_fixtures.rs`,
   `cli/mode_equivalence.rs`, `cli/cross_platform_digests.rs`, `calling/freq_loop_probe.rs` and
   every `*_for_tests` function are behind `#[cfg(test)]`.

**Totals.**

| | files | lines added |
|---|---:|---:|
| program code, read line by line by a review | 79 | 31,348 |
| program code, read in part | 10 | 2,667 (about 400 of them unread) |
| program code, read by no review | 61 | 1,295 |
| test-only files of a reviewed module | 8 | 2,510 |
| test-only files, not reviewed | 26 | 3,168 |
| all | 184 | 40,988 |

"Program code" files include the `#[cfg(test)]` module at their end, so the first row counts
tests too. "12-20" and so on are the review's date in December 2026; the review documents are in
this directory (`*_2026-12-2x.md`), the four unmerged ones in their own worktrees.

| file | lines added | kind | read line by line by |
|---|---:|---|---|
| `read/indel_read_end.rs` | 2296 | code | read-level indel rule 12-23; day ports A 12-20 |
| `parameter_estimation/misplacement_table.rs` | 1693 | code | read-stray fit 12-20; estimate-parameters route 12-23 |
| `calling/local_inbreeding/model.rs` | 1627 | code | windowed inbreeding 12-20; re-checked 12-24 |
| `calling/inference/exact_posterior/groups.rs` | 1471 | code | exact posterior groups/multiallelic 12-20; abort review 12-23 |
| `genetic_groups/mod.rs` | 1136 | code | genetic groups 12-21 |
| `base_quality_recalibration/table.rs` | 994 | code | base-quality recalibration 12-21 |
| `read/read_class.rs` | 993 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `calling/likelihood/generic.rs` | 971 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `read/misplacement.rs` | 917 | code | read-stray fit 12-20; day ports A/B 12-20; indel rule 12-23 |
| `calling/inference/exact_posterior/minor_alleles.rs` | 858 | code | exact posterior groups/multiallelic 12-20; abort review 12-23 |
| `calling/inference/exact_posterior.rs` | 806 | code | exact posterior core 12-20 |
| `cli/call_from_psps/autozygosity.rs` | 806 | code | windowed inbreeding 12-20; re-checked 12-24 |
| `calling/inference/exact_posterior/tests.rs` | 797 | test | exact posterior core 12-20 (tests: run, not reviewed) |
| `calling/parameters_file/validate.rs` | 720 | code | **partly** — by section: [population_structure] genetic groups 12-21; [misplacement] params 12-23; the multiplier recalibration 12-21; [autozygosity] windowed 12-20. Not read as a whole |
| `base_quality_recalibration/first_pass.rs` | 693 | code | base-quality recalibration 12-21 |
| `calling/parameters_file/mod.rs` | 688 | code | **partly** — by section: [population_structure] genetic groups 12-21; [misplacement] params 12-23; the multiplier recalibration 12-21; [autozygosity] windowed 12-20. Not read as a whole |
| `calling/inference/exact_posterior/groups/tests.rs` | 678 | test | exact posterior groups/multiallelic 12-20; abort review 12-23 (tests: run, not reviewed) |
| `base_quality_recalibration/position.rs` | 673 | code | base-quality recalibration 12-21 |
| `read/shift_check.rs` | 664 | code | shift check 12-23; recalibration 12-21 |
| `calling/inference/exact_posterior/minor_alleles/tests.rs` | 604 | test | exact posterior groups/multiallelic 12-20; abort review 12-23 (tests: run, not reviewed) |
| `calling/local_inbreeding/segments.rs` | 598 | code | windowed inbreeding 12-20; re-checked 12-24 |
| `psp/record.rs` | 593 | code | psp route 12-23 |
| `cli/cross_platform_digests.rs` | 588 | test | **none** |
| `cli/environment_switches.rs` | 542 | code | **none** |
| `calling/quality/artifact_correction.rs` | 537 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `calling/read_stray.rs` | 507 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `cli/estimate_parameters/misplacement.rs` | 507 | code | read-stray fit 12-20; estimate-parameters route 12-23 |
| `run/gatherer.rs` | 498 | code | psp route 12-23 |
| `cli/call_from_psps/misplacement.rs` | 496 | code | read-stray calling 12-20 |
| `run/records/tests.rs` | 488 | test | **none** |
| `calling/local_inbreeding/emission_file.rs` | 454 | code | windowed inbreeding 12-20; re-checked 12-24 |
| `read/quality_errors.rs` | 412 | code | base-quality recalibration 12-21 |
| `genetic_groups/membership.rs` | 408 | code | exact posterior groups/multiallelic 12-20; abort review 12-23 |
| `parameter_estimation/joint/census_file.rs` | 407 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `calling/inference/summarise_condition.rs` | 404 | code | **partly** — exact core (run_exact_posterior, the branch), windowed (two reads of the coefficient), quality (read counts). Not: two_allele_site_likelihoods, FinalPassScoring, the group-share claims |
| `psp/recalibration_section.rs` | 401 | code | psp route 12-23 |
| `base_quality_recalibration/read_differences.rs` | 393 | code | base-quality recalibration 12-21 |
| `calling/census_site_copies.rs` | 380 | code | read-stray fit 12-20; estimate-parameters route 12-23 |
| `cli/call_from_psps.rs` | 376 | code | psp route 12-23 |
| `calling/misplacement_collector.rs` | 364 | code | read-stray calling 12-20 |
| `locus_generation/pileup/tests.rs` | 339 | test | **none** |
| `run/records.rs` | 336 | code | day ports B 12-20; indel rule 12-23 |
| `locus_generation/pileup/open_record.rs` | 334 | code | day ports mate overlap 12-20; read-stray fit (class tally) |
| `run/recalibration.rs` | 333 | code | base-quality recalibration 12-21 |
| `run/misplacement_sites/tests.rs` | 321 | test | **none** |
| `calling/genotype_prior/group_cohort.rs` | 318 | code | genetic groups 12-21 |
| `calling/scratch.rs` | 302 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `genetic_groups/inbreeding.rs` | 300 | code | genetic groups 12-21 |
| `genetic_groups/separation.rs` | 290 | code | genetic groups 12-21 |
| `types.rs` | 280 | code | quality and likelihood 12-24 (the misplacement sums are the whole diff) |
| `parameter_estimation/joint/fit.rs` | 268 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `run/psp_caller.rs` | 260 | code | psp route 12-23 |
| `genetic_groups/axes.rs` | 243 | code | genetic groups 12-21 |
| `calling/inference/summarise_condition/tests/first_pass.rs` | 242 | test | **none** |
| `locus_generation/pileup/shared_differences.rs` | 242 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `run/misplacement_sites.rs` | 237 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `run/callers.rs` | 236 | code | **partly** — recalibration call site (12-21), exact core (test changes). Not: the non-diploid split-cohort refusal, read-group names |
| `calling/parameters_file/to_toml.rs` | 234 | code | **partly** — by section: [population_structure] genetic groups 12-21; [misplacement] params 12-23; the multiplier recalibration 12-21; [autozygosity] windowed 12-20. Not read as a whole |
| `calling/census_site_copies/tests.rs` | 233 | test | read-stray fit 12-20; estimate-parameters route 12-23 (tests: run, not reviewed) |
| `genetic_groups/admixture.rs` | 232 | code | genetic groups 12-21 |
| `base_quality_recalibration/mod.rs` | 231 | code | base-quality recalibration 12-21 |
| `cli/call_from_psps/tests.rs` | 229 | test | **none** |
| `parameter_estimation/joint/reference_in_foreign.rs` | 227 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `calling/parameters_file/from_run_parameters.rs` | 196 | code | **partly** — by section: [population_structure] genetic groups 12-21; [misplacement] params 12-23; the multiplier recalibration 12-21; [autozygosity] windowed 12-20. Not read as a whole |
| `run/psp_source/read_cap.rs` | 193 | code | psp route 12-23 |
| `parameter_estimation/joint/genetic_groups.rs` | 190 | code | genetic groups 12-21 |
| `locus_generation/pileup/genome_walk.rs` | 183 | code | day ports mate overlap 12-20; read-stray fit (class tally) |
| `genetic_groups/kmeans.rs` | 182 | code | genetic groups 12-21 |
| `run/paralog_filter/shared_differences.rs` | 182 | code | duplication filter 12-24 |
| `run/callers/two_allele_sites.rs` | 181 | code | read-stray calling 12-20 |
| `calling/local_inbreeding/mod.rs` | 167 | code | windowed inbreeding 12-20; re-checked 12-24 |
| `parameter_estimation/joint/contamination.rs` | 156 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `run/cohort_merge/build.rs` | 154 | code | read-stray calling 12-20 |
| `parameter_estimation/joint/census.rs` | 150 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `calling/freq_loop_probe.rs` | 146 | test | **none** |
| `calling/run_parameters.rs` | 141 | code | **none** |
| `psp/header.rs` | 129 | code | psp route 12-23 |
| `calling/likelihood/mod.rs` | 125 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `calling/inference/summarise_condition/tests/local_inbreeding.rs` | 117 | test | **none** |
| `run/census_fit.rs` | 117 | code | genetic groups 12-21 |
| `cli/estimate_parameters/tests.rs` | 114 | test | read-stray fit 12-20; estimate-parameters route 12-23 (tests: run, not reviewed) |
| `calling/inference/summarise_condition/tests/frequency_loop.rs` | 108 | test | **none** |
| `genetic_groups/similarity.rs` | 106 | code | genetic groups 12-21 |
| `genetic_groups/thinning.rs` | 105 | code | genetic groups 12-21 |
| `parameter_estimation/joint/reference_in_foreign/tests.rs` | 101 | test | **none** |
| `cli/mode_equivalence.rs` | 98 | test | **none** |
| `calling/inference/summarise_condition/tests/driver.rs` | 98 | test | **none** |
| `calling/parameters_file/to_run_parameters.rs` | 87 | code | **partly** — by section: [population_structure] genetic groups 12-21; [misplacement] params 12-23; the multiplier recalibration 12-21; [autozygosity] windowed 12-20. Not read as a whole |
| `read/prepared_read.rs` | 85 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `calling/frozen_parameters.rs` | 83 | code | **none** |
| `locus_generation/pileup/mod.rs` | 74 | code | day ports mate overlap 12-20; read-stray fit (class tally) |
| `calling/inference/exact_posterior/minor_alleles/fixtures.rs` | 70 | test | exact posterior groups/multiallelic 12-20; abort review 12-23 (tests: run, not reviewed) |
| `calling/parameters_file/testdata/every_shape_as_written.toml` | 66 | test | **none** |
| `locus_generation/pileup/fast_column.rs` | 63 | code | **partly** — recalibration 12-21 (the error conversion). Not: the read-weight dump, class tally |
| `cli/test_fixtures.rs` | 61 | test | **none** |
| `run/mod.rs` | 60 | code | **none** |
| `run/paralog_filter/pass_three.rs` | 58 | code | duplication filter 12-24 |
| `cli/estimate_parameters.rs` | 57 | code | read-stray fit 12-20; estimate-parameters route 12-23 |
| `read/left_align.rs` | 56 | code | shift check 12-23; recalibration 12-21 |
| `cohort_observation.rs` | 53 | code | read-stray calling 12-20 |
| `parameter_estimation/leave_one_out.rs` | 48 | code | read-stray fit 12-20; estimate-parameters route 12-23 (diff) |
| `calling/local_inbreeding/first_pass.rs` | 43 | code | windowed inbreeding 12-20; re-checked 12-24 |
| `parameter_estimation/joint/fit/inbreeding.rs` | 37 | code | genetic groups 12-21 |
| `run/paralog_filter/spill.rs` | 37 | code | duplication filter 12-24 |
| `locus_generation/pileup/clip_evidence_tests.rs` | 37 | test | **none** |
| `run/report.rs` | 36 | code | **none** |
| `locus_generation/mod.rs` | 34 | code | **none** |
| `locus_generation/pileup/generator.rs` | 34 | code | day ports mate overlap 12-20; read-stray fit (class tally) |
| `cli/call_from_alignments.rs` | 33 | code | read-stray calling 12-20 |
| `cli/estimate_contamination.rs` | 33 | code | **partly** — recalibration 12-21 (the error conversion). Not: the read-weight dump, class tally |
| `locus_generation/pileup/clipped_snp_evidence_tests.rs` | 32 | test | **none** |
| `calling/inference/mod.rs` | 29 | code | **none** |
| `calling/inference/summarise_condition/tests.rs` | 28 | test | **none** |
| `calling/genotype_prior/mod.rs` | 28 | code | **none** |
| `{parameter_estimation/joint => }/linear_algebra.rs` | 28 | code | **none** |
| `cli/inspect_psp.rs` | 28 | code | day ports mate overlap 12-20; read-stray fit (class tally) |
| `psp/block.rs` | 25 | code | **none** |
| `calling/genotype_prior/flank_change.rs` | 25 | code | **none** |
| `calling/parameters_file/defaults.rs` | 22 | code | **none** |
| `calling/parameters_file/testdata/every_shape.toml` | 20 | test | **none** |
| `main.rs` | 20 | code | **none** |
| `locus_generation/pileup/parity.rs` | 19 | test | **none** |
| `cli/calling_run.rs` | 19 | code | **none** |
| `calling/evidence_shaping.rs` | 16 | code | **none** |
| `locus_generation/pileup/clipped_snp_evidence.rs` | 15 | code | **none** |
| `run/psp_source.rs` | 14 | code | psp route 12-23 |
| `psp/mod.rs` | 9 | code | **none** |
| `calling/allele_candidates/deciding_partial_reads.rs` | 8 | code | **none** |
| `calling/mod.rs` | 8 | code | **none** |
| `parameter_estimation/mod.rs` | 8 | code | **none** |
| `run/paralog_filter/spill/tests.rs` | 8 | test | duplication filter 12-24 (tests: run, not reviewed) |
| `vcf/assemble.rs` | 8 | code | **none** |
| `psp/walk.rs` | 8 | code | **none** |
| `psp/writer.rs` | 7 | code | **none** |
| `read/input/read_groups.rs` | 7 | code | **none** |
| `run/report/tests.rs` | 7 | test | **none** |
| `read/aligned_read.rs` | 7 | code | **none** |
| `run/walker.rs` | 7 | code | **none** |
| `calling/parameters_file/what_was_fitted.rs` | 7 | code | **none** |
| `calling/parameters_file/bindings.rs` | 6 | code | **partly** — by section: [population_structure] genetic groups 12-21; [misplacement] params 12-23; the multiplier recalibration 12-21; [autozygosity] windowed 12-20. Not read as a whole |
| `cli/calling_run/tests.rs` | 6 | test | **none** |
| `read/left_align_parity.rs` | 6 | test | shift check 12-23; recalibration 12-21 (tests: run, not reviewed) |
| `parameter_estimation/joint/mod.rs` | 6 | code | **none** |
| `read/mod.rs` | 6 | code | **none** |
| `lib.rs` | 5 | code | **none** |
| `locus_generation/pileup/mock_reference.rs` | 5 | test | **none** |
| `locus_generation/pileup/active_read_set.rs` | 4 | code | **none** |
| `locus_generation/pileup/chain_id_allocator.rs` | 4 | code | **none** |
| `locus_generation/pileup/cigar_cursor.rs` | 4 | code | **none** |
| `locus_generation/pileup/decompose.rs` | 4 | code | **none** |
| `locus_generation/pileup/read_sampling.rs` | 4 | code | **none** |
| `locus_generation/ssr/tally.rs` | 4 | code | **none** |
| `vcf/mod.rs` | 4 | code | **none** |
| `run/paralog_filter/pass_two.rs` | 4 | code | duplication filter 12-24 |
| `calling/inference/summarise_condition/tests/cost.rs` | 4 | test | **none** |
| `calling/inference/summarise_condition/tests/final_pass.rs` | 4 | test | **none** |
| `calling/allele_candidates/mod.rs` | 3 | code | **none** |
| `calling/inference/repeat_tract_parameters.rs` | 3 | code | **none** |
| `calling/likelihood/ssr.rs` | 3 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `parameter_estimation/calibration.rs` | 3 | code | **none** |
| `parameter_estimation/misread_after_runs.rs` | 3 | code | **none** |
| `run/cohort_merge/close.rs` | 3 | code | **none** |
| `run/cohort_merge/mod.rs` | 3 | code | **none** |
| `run/cohort_merge/observation_cache.rs` | 3 | code | **none** |
| `run/depth_ceiling.rs` | 3 | code | **none** |
| `window_coverage/depth.rs` | 3 | code | **none** |
| `calling/inference/summarise_condition/tests/contamination.rs` | 3 | test | **none** |
| `calling/allele_candidates/flank_and_repeat_candidates.rs` | 2 | code | **none** |
| `calling/likelihood/mapping_contrast.rs` | 2 | code | quality and likelihood 12-24 (in progress); read-stray 12-20 |
| `calling/parameters_file/from_toml.rs` | 2 | code | **none** |
| `bam/alignment_input.rs` | 1 | code | **none** |
| `calling/loop_parity.rs` | 1 | test | **none** |
| `cli/mod.rs` | 1 | code | **none** |
| `locus_generation/ssr.rs` | 1 | code | **none** |
| `locus_generation/ssr/classify.rs` | 1 | code | **none** |
| `locus_generation/ssr/slide_reach.rs` | 1 | code | **none** |
| `read/filtering.rs` | 1 | code | **none** |
| `run/cohort_merge/serial.rs` | 1 | code | **none** |
| `calling/genotype_prior/seed_generic.rs` | 1 | code | **none** |
| `parameter_estimation/joint/fit/beta_quadrature.rs` | 1 | code | **none** |
| `parameter_estimation/joint/fit/standard_errors.rs` | 1 | code | **none** |
| `parameter_estimation/joint/ssr_fit/penalised_fit.rs` | 1 | code | **none** |
| `parameter_estimation/joint/ssr_fit/penalised_fit/curve.rs` | 1 | code | **none** |
| `float.rs` | 0 | code | **none** |

**What "read in part" left out, and what I found there.**

- `calling/inference/summarise_condition.rs` — unread: how the final pass takes each sample's
  posterior from the exact computation instead of scoring it again (`FinalPassScoring`,
  `:1472`), where each locus hands the samples' group shares to the calling scratch (`:2572`),
  and the function that gives the inbreeding step's first pass its genotype likelihoods
  (`two_allele_site_likelihoods`, `:2842`). No finding. The first pass does not claim group
  shares, and does not need to: preparing the scratch for a locus resets it to one group
  (`calling/scratch.rs:510`).
- `run/callers.rs` — unread: the refusal of a cohort split into genetic groups at a ploidy
  other than two (`:2328`). It is called by both commands (`callers.rs:329`,
  `psp_caller.rs:612`) before any file is opened, so the two assertions "written for diploid
  loci" in `summarise_condition.rs` cannot be reached by a parameters file, hand-edited or not.
  No finding.
- `calling/parameters_file/` — each section was read by the review of what it stores. Unread:
  the refusal of a file older than format 12 and the rule that a multiplier warranted
  `recalibrated` is 1. No finding in the code; one comment is inexact (Nit, §2).
- `locus_generation/pileup/fast_column.rs` — unread: the measurement switch
  `PVC_DUMP_READ_WEIGHTS` (see finding 4).

**Read by no review, read here, no finding:** `calling/run_parameters.rs` and
`calling/frozen_parameters.rs` (the run's parameters gained the group shares, the inbreeding
along the genome and the misplacement tables; every read group's base-quality multiplier is now
1), `calling/genotype_prior/mod.rs` and `flank_change.rs` (the cohort term moved to
`group_cohort.rs`, which the genetic-groups review read), `run/mod.rs` and `run/report.rs` (new
errors; the recalibration lines of the run report), `calling/inference/mod.rs` (the two
exact-posterior settings), `main.rs`, `linear_algebra.rs` (moved, visibility only), and about
forty files whose only change is three new fields set to "none" where a test or the repeat path
builds an observation.

## 2. Findings

| # | severity | finding | where (f1916c5a) | shown by | fixed in |
|---|---|---|---|---|---|
| 1 | Minor | The table that checks the `PVC_*` switches at start takes four values that the switch's own reader then stops on or reads as something else | `cli/environment_switches.rs:115`, `:143–165`, `:183–200` | test, and the program run | af389678 |
| 2 | Nit | A sample's inbreeding coefficient against its groups that came out "not a number" would be written to the parameters file as 0.99. No input is known to give one | `parameter_estimation/joint/fit/inbreeding.rs:100`; `genetic_groups/inbreeding.rs:240–257` | test | 3b07ace8 |
| 3 | Nit | In a cohort where no sample has any marker with two reads, every sample's coefficient against its groups is 0.495, the middle of the grid, written as fitted | `genetic_groups/inbreeding.rs:221–239` | reasoned | not built (§5) |
| 4 | Nit | Four measurement switches that take a path stop the run, or say nothing, when the path cannot be written or read | `calling/quality/artifact_correction.rs:1228`; `parameter_estimation/joint/fit_trace.rs:42`; `locus_generation/pileup/shared_differences.rs:58`; `fast_column.rs:210` | reasoned | left: three of the four files are held by other reviews |
| 5 | Nit | Two comments that no longer describe the code | `calling/freq_loop_probe.rs:1`; `calling/parameters_file/defaults.rs:42` | — | first: 0d40ec12; second: left (file held) |
| 6 | Process | The stored record of `scripts/code_quality_oracle.sh` matches head in 10 of 69 outputs, and that of `scripts/promote_ng_oracle.sh` in 0 of 7 | `scripts/*.baseline` | both run at head | not re-recorded (§3) |
| 7 | Process | `cargo clippy --all-targets --all-features`, the second step of `scripts/precommit-check.sh`, does not compile, on `main` either: a test built only with the `dhat-heap` feature and a benchmark built only with `bench-fixtures` name fields that changed | `tests/ng_calling_loop_allocation.rs:63`; `benches/ng_joint_fit_perf.rs:325` | the command, run | 9ea4fe39, 882edda7 |
| 8 | Nit (time, not calls) | At a locus with a contaminated sample, every pass of the frequency loop allocates two vectors a sample, where the design is that a pass allocates nothing | `calling/likelihood/generic.rs:1095` and `:1105` (in `main` since 2026-10-31) | the repaired test | left: the file is held by the quality review. The test now states the measured cost |

### Finding 1 (Minor, fixed): the switch table and the switches disagree on four values

pvc reads 45 environment variables named `PVC_…`, each where it acts. Since
2026-12-23 a table checks them all when a command starts, so that a mistyped value stops the run
at once and not hours in. The table restates what each switch takes, and in four places the
restatement was wrong:

| the environment sets | the table said | the switch's own reader | what a run did at f1916c5a |
|---|---|---|---|
| `PVC_SHIFT_PRIOR_PHRED=inf` (or `1e999`) | a number, 0 or more: taken | wants a finite number (`read/shift_check.rs:140`) | passed the check, then stopped with a panic at the first read prepared |
| `PVC_MIN_MAPQ=-0` | the whole number 0: taken | parses an unsigned number (`read/filtering.rs:105`) | passed the check, then stopped with a panic at the first read filtered |
| `PVC_SOFTCLIP_MIN_MATCH=-0` | the whole number 0: taken | cannot parse it, takes its default (`pileup/clipped_snp_evidence.rs:125`) | ran with 1, not 0, and said nothing |
| `PVC_SHIFT_REACH=` (empty; also `PVC_SHIFT_MIN_SPAN`, `PVC_SHIFT_PRIOR_PHRED`) | refused | reads an empty value as unset (`read/shift_check.rs:137`, `:211`) | refused a run the switch would have run at its default |

The first two are the defect the table exists to prevent. Run on the 3x tomato accession of the
gate (`generate-psps`, four regions), the build at f1916c5a answers
`PVC_SHIFT_PRIOR_PHRED=inf` with *"thread 'main' panicked at src/read/shift_check.rs:126:67:
PVC_SHIFT_PRIOR_PHRED=inf names no setting"* and exit status 134; the fixed build answers *"the
environment sets PVC_SHIFT_PRIOR_PHRED=inf, which that switch does not take: it takes a number,
0 or more, or nothing, \`off\`"* and exit status 1, before any file is opened. None of these
values is one anybody would set on purpose, which is why this is Minor.

**Fix.** Whole numbers are parsed unsigned, as every switch that takes one parses them; a number
must be finite; the three shift switches take an empty value. Test
`the_table_reads_a_value_as_its_switch_does` fails before (`tmp/rvx/test_env_before.log`) and
passes after.

**Checked and found consistent**: the other 40 rows, each against its reader, and the list of
names (every `PVC_…` name read under `src/` has a row; the suite's own test holds that). Three
rows — `PVC_PARITY_CASES`, `PVC_DETERMINISM_CHILD`, `PVC_DETERMINISM_PARENT` — are read by test
code only, so set on a real run they pass as known and do nothing. Left as it is: they are set
by the tests themselves.

`PVC_FIXA=ref-only` is refused by the table on purpose: this build's reader has no such setting
and would run it as `on` under a label saying otherwise (`calling/likelihood/mapping_contrast.rs:119`).

### Finding 2 (Nit, fixed): a coefficient that is "not a number" would be written as 0.99

Where `estimate-parameters` splits the cohort into genetic groups, each sample's inbreeding
coefficient is measured against its groups' allele frequencies: its likelihood is taken at 100
values of the coefficient from 0 to 0.99, a prior over those values is fitted from all the
samples, and the sample gets the mean of its posterior. The caller then caps that mean with
`coefficient.min(0.99)`. In Rust `min` of "not a number" and 0.99 is 0.99, so a failed
computation would have been written to the parameters file as *inbred at 0.99, fitted here*.

I found no input that gives one: every likelihood is floored above zero before its logarithm is
taken, and the prior cannot lose all its weight where a sample's likelihood is (each sample puts
its whole posterior back on its own values every round). So this is a guard, not a repair: two
assertions stop the fit with a message instead. Test
`a_likelihood_that_is_not_a_number_stops_the_fit` fails before and passes after.

**The rest of that code, read for the first time here, is sound.** The leave-one-out frequency
takes the sample's own expected copies out of each group before the sample is judged against it;
the prior's fit sums the samples in order and each sample's curve is computed independently, so
the result does not depend on the thread count; logarithms and exponentials go through the
portable implementations (`crate::float`), so it does not depend on the machine; memory is 4
bytes a sample a marker (100 MB at 5,000 samples and 5,000 markers). The parameters file of the
16-accession tomato gate, whose fit splits the cohort into two groups, is byte-identical at 1,
2, 3 and 6 threads and with the samples reversed (`scripts/run_invariance_oracle.sh`, run at
f1916c5a by the review of 2026-12-24 of the duplication filter).

### Finding 3 (Nit, not built): a cohort with no evidence gets the middle of the grid

A marker at which a sample has one read says nothing about its inbreeding (one read is equally
likely from either copy of a heterozygote). A sample with no marker of two reads therefore has a
flat likelihood and takes the cohort's prior: that is the design, decided 2026-12-21. If *no*
sample of the cohort has such a marker, every likelihood is flat, the prior stays at the flat
start it was given, and every sample is written as 0.495 ± 0.289 with the warrant `fitted_here`
and 0 observations. The number is the middle of the grid, not a measurement.

I do not think a real cohort reaches it. The group fit needs 8 samples and structure above
noise, and a cohort that shows structure has reads: at 0.1 reads a marker a sample still has
about 23 of 5,000 markers with two reads, and the prior is fitted from all samples together.
Recommendation in §5.

### Finding 4 (Nit, left): four measurement switches fail late on a bad path

`PVC_ARTIFACT_DUMP`, `PVC_JOINT_FIT_TRACE` and `PVC_FINGERPRINT_OWN` take a path and stop the
run with a panic, at the first site that uses them, when the path cannot be created or read;
`PVC_DUMP_READ_WEIGHTS` writes nothing and says nothing. They are aids for a measurement, set by
whoever runs it, and the table accepts any value for them. Three of the four readers are in
files other reviews hold, so nothing was changed. If it is ever wanted, the place is the start
check: try to open each path there.

### Finding 5 (Nit): two comments

- `calling/freq_loop_probe.rs:1` said the probe exists "on branch `freq-loop` only"; it was
  merged with that branch. Fixed (comment only).
- `calling/parameters_file/defaults.rs:42` says a parameters file written before base-quality
  recalibration "is of version 10 or older and is refused". The code refuses every file older
  than format 12 (`validate.rs`, `OLDEST_FORMAT_THIS_BUILD_READS`), and that is the right bar:
  format 11 was written both before and after recalibration. Left: the directory is held by the
  estimate-parameters review. One-line change.

### Finding 7 (Process, fixed): the lint step of the pre-commit check could not pass

`scripts/precommit-check.sh` runs five steps; the second is `cargo clippy --all-targets
--all-features -- -D warnings`, which compiles everything, including code the usual `cargo test`
leaves out. Two such files no longer compiled, on `main` as well as on `principled`:

- `tests/ng_calling_loop_allocation.rs` (built only with the `dhat-heap` feature) builds an
  observation — one allele's reads in one sample — by hand, and the observation has since gained
  seven fields (reads per strand as fractions, low-quality reads, fragments, two sums of mapping
  quality, the read-stray sums, the source row). Three compile errors. The file was last
  touched on 2026-10-22.
- `benches/ng_joint_fit_perf.rs` (built only with `bench-fixtures`) set
  `estimate_contamination: false`, a field removed on 2026-12-01 (980440a3) when contamination
  became off unless sequencing batches are declared.

So nobody can have run the pre-commit check to its end since at least 2026-12-01. Both are
repaired (9ea4fe39, 882edda7) and the command now ends with status 0. The test also needed one
more change to mean anything: it measures the frequency loop, and a locus with two or three
alleles now runs the exact posterior by default, so the test asks for the loop explicitly.

### Finding 8 (Nit, left): a contaminated pass allocates

The repaired test exists to hold one property: the frequency loop allocates no memory inside a
pass, because every buffer belongs to the worker and is sized once per locus. It calls a locus
of three samples and three alleles twice, with the number of passes capped at two and uncapped,
and compares the number of allocations. Without contamination the property holds. With a
contaminated sample it does not: 36 allocations at two passes, 54 at five, so 6 a pass, 2 a
sample. The two are the vectors `homozygote_of` and `per_copy` built each time one sample's row
of the genotype-likelihood table is assembled (`calling/likelihood/generic.rs:1095`, `:1105`),
and a contaminated pass assembles every row again. They came with the fix of the multi-allelic
likelihood on 2026-10-31 (02708c84), nine days after the test last compiled, which is why
nothing noticed.

This costs time, not correctness, and only in a run with fitted contamination (off unless
sequencing batches are declared), where every locus with a contaminated sample is called by the
loop. At 1,000 samples and five passes it is
10,000 small allocations a locus. The fix is to keep both vectors in the worker's scratch; the
file belongs to the quality review, so it is left, and the test's assertion now states the
measured two-a-sample-a-pass so that it passes at head and fails on any change, in either
direction.

## 3. The comparison scripts: which can be used at head

A script here is *usable* if a run of it at head can end in "identical". Two scripts compare
with a stored record; both records are out of date. The others compare two runs of one build
and need no record.

| script | compares with | at head (f1916c5a) | usable? |
|---|---|---|---|
| `scripts/code_quality_oracle.sh` | `code_quality_oracle.baseline`, recorded 2026-12-14 from 402186d5, 165 commits before head | 59 of 69 outputs differ (run here, `tmp/rvx/oracle_base.log`; the 10 that agree are inputs and the two repeat catalogs) | **Not against its record.** Usable to compare two builds: run `--identity` on each and compare the two `digests.txt` (done here and by the reviews of 2026-12-23 and 2026-12-24) |
| `scripts/promote_ng_oracle.sh` | `promote_ng_oracle.baseline`, last recorded 2026-10-21, 1,413 commits before head | all 7 checksums differ (run here on its usual slice: four tomato2 accessions, 20 regions; `tmp/rvx/promote.log`) | **Not against its record.** Its inner comparison still holds at head: the two calling routes write the same 6,994 records, parameters and window coverage |
| `scripts/ng_mode_equivalence_oracle.sh` | the two calling routes of one build | identical (it is the inner comparison above) | yes |
| `scripts/run_invariance_oracle.sh` | thread counts, sample order, regions, of one build | every comparison held on the 16-accession tomato gate (run at f1916c5a by the duplication-filter review; not repeated here) | yes |
| `scripts/ng_psp_concurrency_invariance.sh` | 1, 2, 4, 8 threads of one build | not run; the script above covers it | yes, no record |
| `scripts/read_transform_oracle.sh` | runs on changed reads, of one build | not run | yes, no record |
| `scripts/ng_vcf_parser_gate.sh` | bcftools reading a fixture | not run | yes, no record |
| `cli::cross_platform_digests` (in the suite) | checksums written in the test, last recorded 2026-12-20 | passes on Linux arm64, Linux x86_64 and macOS arm64 (§4) | yes |
| `scripts/portable_float_baseline.sh` | nothing: it measures time and memory | — | not a gate |

**What re-recording each would take.** Nothing was re-recorded.

- *`code_quality_oracle.baseline`*: `scripts/code_quality_oracle.sh --record` on the owner's
  laptop with nothing else running. It makes five passes (one took 190 s here) and stores
  time and memory with the checksums, for that machine at 4 threads, so a record made while
  another build runs would make the timing half of the gate useless. Its commit should say
  which outputs moved since 402186d5 and why; the list is long (165 commits: the exact
  posterior at three alleles, the inbreeding along the genome, the read-stray model, mates
  counted once, the read-level indel rule, the shift check at 500 bases), so "recorded at
  `<commit>` after the December reviews" with a pointer to the review documents is the honest
  form. Best done once, after the four unmerged review branches are in, since two of them change
  outputs the gate stores (the segments file's digest line in `review-dupfilter`).
- *`promote_ng_oracle.baseline`*: one run of the script with `PROMOTE_NG_BASELINE=none` (about
  three minutes natively, with the fit) and the seven lines copied in. See the question in §5:
  I recommend not re-recording it.

## 4. How the fixes were checked

| fix | commit | test that fails before |
|---|---|---|
| finding 1, the switch table | af389678 | `cli::environment_switches::tests::the_table_reads_a_value_as_its_switch_does` |
| finding 2, the guard | 3b07ace8 | `genetic_groups::inbreeding::tests::a_likelihood_that_is_not_a_number_stops_the_fit` |
| finding 5, the probe's header | 0d40ec12 | — (comment) |
| finding 7, the allocation test | 9ea4fe39 | the file itself: three compile errors before (`tmp/rvx/clippy.log`), runs and passes after (`tmp/rvx/test_alloc2.log`) |
| finding 7, the benchmark | 882edda7 | the file itself: one compile error before (`tmp/rvx/clippy2.log`), compiles after (`tmp/rvx/clippy3.log`) |

**No call changed.**

- **Laptop, the gate of `scripts/code_quality_oracle.sh --identity`**: 16, 63, 1 and 315 tomato
  accessions, one tomato accession at 3x, and HG002 at about 290 reads a position over 317 kb.
  The 16-accession case is fitted, and its fit splits the cohort into two genetic groups, so it
  runs the code of finding 2. All 69 checksums — every VCF, parameters file, psp and
  window-coverage file — are the same at f1916c5a and at 3b07ace8 (`tmp/rvx/digests_base.txt`,
  `tmp/rvx/digests_fix.txt`).
- **rick, HG002 and HG06807 at 30x, five chromosomes** (chr16, chr19, chr20, chr21, chr22),
  `call-from-psps` on the stored psps of the harness with one copy of the fitted parameters
  file each, 2 threads, the build of f1916c5a against the build of 3b07ace8; SHA-256 of the VCF
  without its `##` lines:

  | sample | records | SHA-256 of the VCF without `##` lines, f1916c5a | 3b07ace8 |
  |---|---:|---|---|
  | HG002 | 476,949 | 4d54dd37…fa4339 | the same |
  | HG06807 | 585,312 | 0e7d95fc…56e9 | the same |

  The two files of inbreeding segments are byte-identical between the builds as well. Both
  checksums at f1916c5a are also the ones the duplication-filter review got from its own build of
  that commit. The later commits were not built there: 0d40ec12 changes a comment in a test-only
  file, and 9ea4fe39 and 882edda7 change a test and a benchmark, which are not part of the
  program.

**The same bytes on three machines.** `cargo test --lib cli::cross_platform_digests` (five
tests: a two-sample cohort walked, fitted and called, the checksums of the parameters file and
the VCF compared with those recorded on Linux arm64, and the same at 1, 4 and 7 threads):

| machine | commit | result |
|---|---|---|
| dev container on the laptop (Linux arm64), within the whole suite | 0d40ec12 | 5 passed |
| rick (Linux x86_64), `cargo -j 2` | f1916c5a | 5 passed |
| rick (Linux x86_64), `cargo -j 2` | 3b07ace8 | 5 passed |
| the laptop natively (macOS arm64) | 0d40ec12 | 5 passed |

This is one two-sample fixture at about 18 reads a position, so it says the arithmetic agrees on
these three machines there; it is not a comparison of a real cohort across machines.

**The whole suite** (`./scripts/dev.sh cargo test --lib --tests`) at 0d40ec12: 5,935 passed, 0
failed, 16 ignored (`tmp/rvx/test_full.log`). The two commits after it touch only a test and a
benchmark that this command compiles to nothing, so it was not run again; the repaired test was
run by itself with its feature (1 passed). `cargo clippy --all-targets --all-features -- -D
warnings` fails to compile at f1916c5a (finding 7) and ends with status 0 at the head of
`review-rest`, 882edda7 (`tmp/rvx/clippy3.log`).

## 5. Questions for the owner

1. **Re-record the gate's record, and drop the other one?** I recommend: re-record
   `code_quality_oracle.baseline` once the four review branches are merged, on a quiet laptop;
   and stop comparing `promote_ng_oracle.sh` with a stored record (make `none` its default and
   delete `promote_ng_oracle.baseline`), keeping the script for its inner comparison of the two
   calling routes. The reason: the gate already stores the same kinds of output on more
   cohorts, it is the one the reviews use, and the second record has not been kept since
   October — a record nobody re-records tells every run "differs", which is worse than no
   record. If you would rather keep both, re-recording the second costs three minutes.
2. **A cohort with no evidence about inbreeding (finding 3).** I recommend leaving it, and
   noting it in `todo.md`. If you want it closed: where the cohort's samples together have
   fewer than some tens of markers with two reads, write each sample's coefficient from the
   joint fit as a cohort with one group does, instead of 0.495. Not built, because I could not
   make a cohort that both shows groups and has no such marker.

## 6. What should change in documents this review may not edit

- **`doc/devel/todo.md`**: under the open item on the gate's record (asked for by the
  duplication-filter review), add that `promote_ng_oracle.baseline` is out of date too (0 of 7)
  and the recommendation of §5.1; add finding 3 under the genetic groups (topic 17); add
  finding 4 under the environment switches; note that `PROJECT_STATUS.md` has not been updated
  since 2026-11-25, so the two review skills' instruction to update it is not being followed by
  any December review, this one included.
- **`doc/devel/todo.md`**, further: add finding 8 as a small performance item (two vectors a
  sample a pass at contaminated loci, `calling/likelihood/generic.rs:1095` and `:1105`; when
  fixed, the constant in `tests/ng_calling_loop_allocation.rs` goes to zero); and note that
  nothing runs the code behind the `dhat-heap` and `bench-fixtures` features except the
  pre-commit check, which is how both files rotted — either the check is run before a merge to
  `main`, or the suite's usual command should gain `--all-features` for a compile-only pass.
- **`src/calling/parameters_file/defaults.rs:42`** (held): "version 10 or older" should read
  "format 11 or older".
- **`doc/user/`**: nothing.
- **The gap overview**: nothing.
