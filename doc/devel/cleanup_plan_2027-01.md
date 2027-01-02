# Cleanup, bug hunt and code quality: the plan

Agreed with the owner on 2027-01-02. This file holds the order of the work and where each item
stands. Update it in the same commit that finishes an item. `doc/devel/todo.md` topic 21 points here.

**The order, and why.** First remove what pvc no longer needs, then look for bugs, then improve the
structure. Code that is going to be deleted should be neither searched for bugs nor tidied.

**Why the bug hunt runs pvc instead of reading it again.** The reviews of December 2026 read every
line `principled` added, and running pvc afterwards still found serious defects: on 63 tomato
accessions 96,751 of 2,742,453 genotypes carried `GQ` 99 without deserving it, and `resume-calling`
could delete a directory of results
(`reports/reviews/behaviour_across_input_range_2026-12-25.md`,
`reports/reviews/behaviour_groups_options_size_2026-12-25.md`).

## Rules for all of it

- Work happens on branch `cruft-removal`, made from `main` at 50d5d9f3, in the worktree
  `../pop_var_caller-cruft-removal`. Each agent has its own worktree and branch, and the manager
  merges them.
- A change that alters an output, slows a step or raises memory stops and goes to the owner with the
  evidence. Every other cleanup goes ahead without asking.
- `scripts/code_quality_oracle.sh --identity` passes on every commit that touches program code. The
  manager runs the timed check after merging, with nothing else running on the laptop.
- At most two agents build at once on the laptop, and nothing else runs during a timed check. Nothing
  runs on `rick` or `kimura` without the owner's word.
- Merging into `main` and pushing wait for the owner.

**Status words:** `open`, `in progress`, `waiting for owner`, `done` (with the commit), `dropped`
(with the reason).

## Step 0. Renew the safety check

| item | status |
|---|---|
| 0.1 `scripts/code_quality_oracle.sh`: leave the build's commit out of the comparison. Psp headers have carried it since 2026-12-24, so every commit would have looked like a changed output | done (34c74668) |
| 0.2 Record the baseline again on `main` (the old one is of 2026-12-14, with 59 of 69 outputs stale) | done, 2027-01-02: five passes, all identical, 170 to 175 s each |
| 0.3 Delete `scripts/promote_ng_oracle.sh` and its baseline (7 of 7 outputs stale; the review of 2026-12-24 recommended deleting the baseline), unless something still uses the script. Survey: nothing uses it; goes with 1.6 | done (3473f6bf) |

## Step 1. Remove what pvc no longer needs

Program code, without tests and comments, grew from about 75,000 to 102,000 lines between
2026-12-01 and 2027-01-02.

| item | status |
|---|---|
| 1.1 **Experiment switches**: table of the 45 `PVC_*` environment variables pvc reads (3 of them only in tests), and of any other variable read by the program. For each: what it does, the default, whether its question is settled and where, keep or delete. `reports/reviews/environment_switches_2027-01-02.md`: delete 31, keep 10, ask about 4 | done |
| 1.2 The owner looks over the table of 1.1 | done 2027-01-02: every recommendation agreed (decisions below) |
| 1.3 Delete the settled switches, with the code only they reach. Packages A to K of the report, in its order. The 13 settings a psp header records go on being written, as constants, so that psps do not change. First pvc refuses a `PVC_…` name it does not know | in progress: D, G, H, I, J done (c2a88985, 8a479cb4, 0d0f14af, 7c0a1a0a, f43ce220); unknown names refused (4abea17b); A, B, C, E, F done (08519ec8, 4ad3f813, 38c8b3da, b2a8fb14, a453b887); timed check passed (the one step flagged, the fit with segments, measured again with both builds in turn: medians 20.9 and 21.1 s, 284 MB both); K waits for the next accuracy suite |
| 1.3b Calling stops carrying the read-pair marks that only the deleted `PVC_FOREIGN_SHARE` read: same output, less memory. Dropping them from the psp waits for the next psp format | done (98d13a06); the temporary file shrinks by 0.3 to 0.5%, psps unchanged |
| 1.4 **Unreachable code**: ask the compiler what the `pvc` command cannot reach, as on 2026-10-31, and delete it . Known already: `CallingLoopConfig::validate` and its error are reached only by tests | done (443783f6, ef119f43, 8f36572c); merged tree: 6,237 tests pass, outputs identical, no step slower. tomato315-call-refined was flagged for memory (+7.7%); 12 alternating runs of each build give medians of 350 and 355 MB, with overlapping ranges, so noise |
| 1.4b Left by 1.4, designed but never reaching the user: the comparison of a parameters file with the census it was fitted on; counts collected and never printed; the rest of the old base-error multiplier (its totals are stored in the psp, so that part waits for a psp format change) | open |
| 1.5 **Programs in `examples/`**: survey done (`reports/reviews/leftover_programs_2027-01-02.md`, part 1): 43 programs, 27 to delete and 16 to keep | done (c148f484) |
| 1.6 **Scripts and tests of the deleted caller**: which one-off scripts, comparisons with the old caller and research probes still protect something. Survey done (same report, parts 2 and 3): keep every comparison with the old caller; delete 7 ignored tests that only measure, and 14 scripts. `CLAUDE.md` names one of the scripts, the owner agreed on 2027-01-02 to change that line and delete it too | done (6b683b73, 3473f6bf, 35d4ef17): 7 tests and 12 scripts; `attribute_peak.py` kept, a kept example needs it |
| 1.6b Copy into `main` the 14 reports that exist only on unmerged branches; `todo.md` cites 11 of them | done (1f3643a5, edf9fb32, e692bbfe, 22db5b52) |
| 1.6c The reports of 19 to 23 December that code and specs cite are only on `dv-gap`: bring them into `main` when that branch's work is finished | waiting for owner |
| 1.7 **Worktrees and branches**: remove the merged ones; archive tag for an unmerged one before its branch goes. Survey done (same report, part 4): 7 merged worktrees can go, 7 more after an archive tag, 4 stay | done 2027-01-02, agreed by the owner: 14 worktrees and 21 branches removed. The unmerged ones are kept as tags `archive/<branch>` |
| 1.8 **Two checks that already failed on `main`**: `cargo test --examples --all-features`, a CI step, does not compile (`examples/ng_generic_loci_dump.rs`); `cargo doc` with warnings as errors stops on 6 broken links | done (bde166db, 3700e348) |

**The owner's decisions of 2027-01-02** (numbers as in the switch report's summary):

1. `PVC_CLIP_MISMATCH`: delete.
2. `PVC_MIN_MAPQ`: keep; the experiment of 23 December is to be repeated.
3. `PVC_PENALTY_CONTAMINATION_SCALE`: delete.
4. `PVC_READ_STRAY`: delete, last, after the next accuracy suite.
5. An unknown `PVC_…` name: pvc refuses it, and this comes before the first deletion.

## Step 2. Bug hunt

| item | status |
|---|---|
| 2.1 Go through the open findings in `todo.md` (topics 14, 15, 17, 20), mark those already solved, rank the rest . `reports/reviews/open_findings_2027-01.md`: 19 unsolved defects, ranked by harm; its section 4 lists the solved ones `todo.md` still shows as open (for 3.4) | done |
| 2.2 The hidden-duplication filter's frequency grids were sized for tens of samples: at 5,000 samples a duplication carried by one sample scores −30.3 where a grid reaching 1 in 10,000 gives about +2.9. Changes calls . A finer grid may not be enough: +2.9 can still be below the cut the filter sets (5.95 in one simulated cohort of 400). Needs a simulated cohort of thousands first | open; ask before running on `rick` |
| 2.2b A sample whose written `PL` is 0 for every genotype always gets `./.` (**owner, 2027-01-02**). Today 5,417 such genotypes of 2,449,188 are called from the cohort's frequencies (63 tomatoes, 3 reads) and 9,469 are `./.`. Changes calls | merged into `cruft-removal`; baseline recorded again after it |
| 2.2b2 Found on the way: a few samples whose good reads count for almost nothing (SL4.0ch01:3496401, SRS3394713: 6 of 7 reads show the variant, and the three genotypes differ by 0.36 Phred). Find the cause | cause found (branch `flat-pl`, ebc45754): in a record joined over several bases each read takes the average misplacement chance of the reads sharing its base (`share_of_one_read`, `src/run/cohort_merge/build.rs`; from 67fa410d). **Owner, 2027-01-02: build the full fix, each doubtful read keeps its own chance; the psps will be regenerated.** Same format change: drop from the psp what 1.3b and 1.4b left waiting. Built and merged into `cruft-removal` (`reports/reviews/read_own_chance_2027-01.md`): 146 genotypes of 63 tomatoes over 1 Mb change, no single-sample VCF changes, psps up to 2% larger. Timed check of both fixes: instructions at most +1.9% in any step; no record of the one-sample VCFs changes. The false SNPs of HG002 at 10x were removed by the floor on the read error (a474f523) and not by 67fa410d, so this does not touch them |
| 2.2c Deep sample spread over several lanes: measure first how many true heterozygotes are lost, with HG002 and a deep tomato dealt into four read groups | measured: a defect with two causes (`reports/reviews/sample_over_several_read_groups_2027-01-02.md`); HG002 at 17.5 reads in 8 read groups keeps 1,215 of 4,089 true heterozygous SNPs. **Owner, 2027-01-02: build both fixes and try them**, A in calling and B in `estimate-parameters`, B in the same new psp version as 2.2b2. Built and merged into `cruft-removal` (`reports/reviews/lanes_fix_2027-01.md`): 4,084 in 8 read groups, 4,088 in its 24 real lanes (898 before); one read group unchanged. Owner approved merging into main 2027-01-02; every psp is to be made again |
| 2.2h `estimate-parameters` grows with the square of the read groups of a sample: a pass takes 0.25 s with 1, 3.0 s with 96, 42 s with 400 (`InformationSums::add_position`). Skip the read groups without reads at a position | open |
| 2.2d `resume-calling` and the calling commands keep the finished calling when a later step fails | done (fe8df109): the directory is kept and the error and the log give the `resume-calling` command. Calling is still lost with `--hidden-dup-fdr 0`, when the disk fills during calling, and in the case of 2.2f |
| 2.2e Overlapping deletions past the 5,000-base limit: leave out the read that passes it, count it, go on. Also the abort on an insertion over 65,535 bases beside an STR | done (30c43021, e8a54ecd): the read is left out around the deletion, and counted in the log. Timed check to be run when the laptop is quiet |
| 2.2f Reserve at the start of a run the disk space that the files for resuming need, so that a disk full at the end of calling does not lose it. Also `resume-calling --keep-tmp-on-error`, which now does nothing: remove it | open |
| 2.2g Text for `doc/user/`, to be approved by the owner together: `methods.md` ~712 (`./.` where `PL` is 0 throughout), `calling.md` 196 and `options.md` 99 (a failed run keeps its calls), `inputs.md` 75 (reads left out past 5,000 bases). Also wrong today (found by 3.3): `methods.md` 117 and `error_sources.md` 85 (overlapping mates: one is kept, charged the chance that it is wrong if they disagree; at STRs both count); `methods.md` 145-155, 247, 278, 464, 482, 497, `error_sources.md` 79-84 and `parameters.md` 49 (one error factor per read group, where pvc now measures an error rate for each stated quality in samples of 15 reads or more); `vcf.md` 69 (`PARALOG_LR` below about −30 says only "far below") | open |
| 2.3 Give deliberately damaged files to the readers of the segments files, which `fuzz/` does not cover | done (`reports/reviews/bug_hunt_by_running_2027-01.md`): damaged resume points gave other calls silently (e3a29f72), a contradictory segments file was read (c0c4fef1) |
| 2.4 The comparisons that must not change a call: sample order, thread count, regions split or whole, psp route against direct route (`scripts/run_invariance_oracle.sh`, `scripts/read_transform_oracle.sh`), on today's code | done (`reports/reviews/bug_hunt_by_running_2027-01.md`): calls do not depend on threads, regions or route, nor on sample order without refinement. Two findings for the owner: samples without reads raise QUAL in some records cut from a repeat's window; `--refine-genotypes` depends on sample order (256 of 37,512 genotypes at 3 reads) |
| 2.5 The same runs with debug assertions and overflow checks on (`--profile soak`), including the segment detection | done (`reports/reviews/bug_hunt_by_running_2027-01.md`): no assertion failed; `--ploidy 16` filled the memory (619a625a) |
| 2.5b `PARALOG_LR` below about −35 is rounding: say so in the spec and the code; the sentence for the manual goes with 2.2g | done; the sentence for the manual is left to 2.2g |
| 2.6 Sizes never run: thousands of samples; large cohorts at 300 reads a position. The largest cohort so far is 1,008 files, clones of 63 accessions. Needs `rick` | open |
| 2.7 Deliberate wrong changes, one at a time, to code no such test has covered: segment detection and the performance work of January 2027. Then the 181 wrong changes the review of 2026-12-25 left uncaught | done: 226 tried, 88 failed a test before and 96 more do now; 16 cannot change a result and 26 are still not caught, listed in `reports/reviews/deliberate_wrong_changes_2027-01.md`. No wrong result found. 115 of the 181 not tried |
| 2.7b Segment detection counts the chance variation in the number of reads twice, so at high depth a window's depth weighs less than it should (mean squared deviation 0.40 at 30 reads a base, should be 1). Correcting it changes segments and calls: try it on a branch and score it on the benchmarks | open; ask the owner |

## Step 3. Code quality

| item | status |
|---|---|
| 3.1 Look for the same logic written twice in the code added since 2026-12-01 | open |
| 3.2 Split or reorder a file only where a reader gains by it. First candidate: `src/parameter_estimation/joint/fit.rs`, about 2,550 lines of program code | open |
| 3.3 Comments and specs that describe deleted code, switches or branches as current . Known: `ng/arch/calling_em_loop.md` still names `DiscoveryConfig` and `DiscoveryMode` | done, except in `src/run/cohort_merge`, `src/psp` and their specs |
| 3.4 `doc/devel/todo.md`: move finished topics to Closed. Known to be out of date: topic 9 says parked, but recalibration per base quality is built; topic 1 keeps an old "next: merge"; "Smaller items" lists the overlapping mates that disagree as open (changed by 24fb193f); `ng/spec/base_quality_recalibration.md` says "not built". Topics 2, 5, 3 and 7: ask the owner whether to drop them | done; topics 2, 3, 5 and 7 wait for the owner |
| 3.5 Left by 3.3 because those files were being changed: comments in `psp/varint.rs` 90, `psp/record.rs` 34, `cohort_merge/close.rs` 634, 763, 1781, 2376, `cohort_merge/build.rs` 59, 613, `observation_cache.rs` 345, 1431; "No code yet" in `cohort_merge.md`, `cohort_merge_psp_path.md`, `psp_census_pair.md`. After 2.2b2 is merged | open |
| 3.6 `todo.md` topics for the owner: drop 2 (replaced by the recalibration) and 7 (calling no longer uses that class); keep 3 as an idea inside topic 18; keep of 5 only the measurement in the homozygous blocks of tomato | waits for the owner, with the next batch |

## Log

- **2027-01-02** Plan agreed. Worktree and branch created. Steps 0.1, 0.2 and the surveys of step 1
  started.
