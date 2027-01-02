# Handoff: the windowed priors into `principled` (2026-12-12)

*For a fresh session. It says what exists, what principled has changed underneath it, and what is
left before the two windowed priors are in principled. Every claim names the file or commit it rests
on; check them, since this note is a snapshot.*

## 1. The goal

The owner wants the two **windowed priors** in branch `principled`, the branch that gathers the
improvements to be compared with main together:

1. **Windowed inbreeding** ("inbreeding segments", "local autozygosity"): a hidden Markov model per
   sample along each chromosome, each stretch inbred (both copies identical by descent) or not.
   Calling gets each sample's inbreeding coefficient at every site from it, **in place of** the
   sample's genome-wide coefficient.
2. **Windowed spectrum**: the allele-frequency spectrum estimated per window of about 500 expected
   variable sites (at least 50 kb), pulled toward the genome-wide one. Calling reads a seed per
   window in place of the genome-wide seed.

**Neither is in principled today.** The owner believed both were, so expect to explain this:

| | what principled holds | where the work is |
|---|---|---|
| windowed inbreeding | nothing | branches `windowed-f` (930c6819) and `windowed-f-en2` (d8ebf207), neither merged anywhere |
| windowed spectrum | spec, plan and research results (merge 5aeb33b2); **no Rust** | the plan's milestones R5–R7, then A–F, are not started |

The spectrum's build depends on windowed-f's first pass (plan, "Preconditions"), so the order is:
**windowed inbreeding first, then the spectrum.**

## 2. What principled has that windowed-f was not built on

`windowed-f` branches from candidate-main `0550ddaf`, which is an ancestor of both main and
principled. Since then principled has gained (first-parent history, `git log --first-parent
main..principled`):

- **base-quality recalibration with the run-length class** (a83f4491, a353f449): parameters-file
  format 12;
- **the per-read misplacement weight** (1a460694): the psp format changed;
- **genetic groups** (83af2177): the cohort split into groups, a group-weighted genotype prior, and
  each sample's inbreeding coefficient measured against its groups' frequencies rather than the
  cohort's;
- **one group always** (d99ab4bc): every run is called with groups; an unsplit cohort is one group;
- **the exact leave-one-out posterior** in place of calling's frequency loop at generic sites: two
  alleles (c3863a51), split cohorts (3c5f959b), three or more alleles (430dccfa).

**em-next2 is not in principled.** It was the read-error-model batch that `windowed-f-en2` was
rebased onto; principled took base-quality recalibration instead. So:

- **merge `windowed-f`, not `windowed-f-en2`.** The latter would drag em-next2 in;
- **the blocker the spectrum plan names may not apply.** The plan says windowed-f "waits on
  SRS3394709's segments under em-next2": on em-next2 that tomato sample's expected switches rose
  from 2.5 to 39.5 a megabase, so the reliability rule stopped the run for it. What matters now is
  that sample on principled's error model, which nobody has measured.

**Trial merge** (`git merge-tree --write-tree principled windowed-f`, 2026-12-12): one textual
conflict, in `src/parameter_estimation/joint/fit.rs`. Eight more files merge automatically but are
where the designs meet: `summarise_condition.rs` and its tests, `calling/mod.rs`, the
parameters-file bindings, `from_run_parameters.rs` and `to_toml.rs`, `run/callers.rs`, `run/mod.rs`
and `run/psp_caller.rs`.

## 3. Where the designs meet: work the merge does not do by itself

Each of these needs a decision or a check. Where a choice is the owner's, bring a recommendation.

1. **The first pass must read principled's likelihoods.** windowed-f's dedicated first pass has
   tests that it reproduces calling's numbers to the bit (commit b0444d79). Principled changed those
   numbers (recalibrated qualities, read weight), so those tests are the check that the merge is
   right. **The first pass also runs calling's frequency loop** with every coefficient at 0 to get
   each site's cohort frequency (`first_pass.rs`, spec §"The allele frequency, and why it is not
   calling's"). Principled no longer runs that loop at generic sites; the exact posterior does. The
   first pass only needs a point frequency at coefficient 0, so the loop may stay there. But say so in
   the spec, and check that the loop's code path survived principled.
2. **Inbreeding against groups.** On principled a sample's genome-wide coefficient is measured
   against its genetic groups. The segment model's emissions use the whole cohort's frequency at
   random mating (spec `local_autozygosity.md` on the branch, same section). In the simulation the segments' known failure is exactly
   this: outbred samples lose 176 (10 samples) and 847 (50 samples) true heterozygotes at 3x,
   "because other samples' introgressions read as autozygosity in them" (report §1). Group-weighted
   frequencies in the emissions are the obvious candidate. **Owner decision; measure first.**
3. **The exact posterior takes a coefficient per row** (`inbreeding: Vec<f64>` in
   `src/calling/inference/exact_posterior.rs`), so a per-site, per-sample value from the segments
   fits its interface. Check every route: two alleles, groups (`exact_posterior/groups.rs`), and the
   minor alleles at three or more (`exact_posterior/minor_alleles.rs`, which also builds share rows
   with each sample's coefficient).
4. **Parameters-file format.** windowed-f adds an `[autozygosity]` section and a segments file beside
   the parameters file; principled is at format 12. Pick the next number. The oracle's digests will
   move.
5. **One sample.** Owner (2026-12-06): don't estimate a single sample's coefficient, trust
   `--inbreeding`. The branch already judges a lone sample not inbred (report §12.7, `judge_sample`
   in `src/calling/local_inbreeding/model.rs`). Keep it.
6. **Default on or off.** The report recommends "not as a default yet": the segments earn their
   cost at about 3x to 5x, do little at 30x, and a run takes 3 to 5 times as long as calling alone.
   **Owner decision after the re-measurement.**

## 4. Suggested order, with the owner's checkpoints

1. Branch `windowed-priors` from principled, worktree `../pop_var_caller-windowed-priors`. Merge
   `windowed-f`, resolve `fit.rs`, make the tests pass. Keep the feature behind its switch
   (`PVC_AUTOZYGOSITY`; `estimate-and-call` turns it on). With it off, principled's outputs must be
   byte-identical: run the oracle.
2. Settle items 1, 3, 4 and 5 of §3 (mechanical). Bring item 2 to the owner with a measurement.
3. **Re-measure on principled**, laptop first, on the inputs of report §12 and §14: the simulation
   (1, 10, 50 samples; 3x, 10x, 30x), tomato1 at about 3x and at full depth, tomato2, HG002 chr20.
   Report SRS3394709's switches first: they decide whether the old blocker is gone. Scripts:
   `scripts/windowed_f/` on the branch (`queue_*.sh`, `summarise_*.py`).
4. **Checkpoint: the owner decides** adoption and the default.
5. Windowed spectrum: R5–R7 on rick (needs the owner's go-ahead per batch), the spec's final
   revision (R9), the owner's approval, then milestones A–F of
   `doc/devel/ng/impl_plan/windowed_spectrum.md`, on top of step 1's branch.

## 5. Files

**On `windowed-f`** (laptop worktree `../pop_var_caller-windowed-f`, clean; not on principled):

- spec `doc/devel/ng/spec/local_autozygosity.md`, and its changes to `calling_priors.md`;
- report `doc/devel/reports/windowed_inbreeding_2026-12-06.md`. Read §1, §12 (the owner's four
  changes of 2026-12-07, current where it differs from §1) and §13 (where it stopped, with the exact
  next steps);
- code `src/calling/local_inbreeding/` (`first_pass.rs`, `emission_file.rs`, `model.rs`, `mod.rs`);
- scripts `scripts/windowed_f/`; measurement scratch in the worktree's `tmp/` (30 GB, listed in §13).

**On `windowed-f-en2`** (`../pop_var_caller-windowed-f-en2`): report §14, the same measured on
em-next2. Use it to compare, not to merge.

**On principled:**

- `doc/devel/ng/spec/windowed_spectrum.md`, `doc/devel/ng/impl_plan/windowed_spectrum.md`;
- reports `doc/devel/reports/sfs_shape_2026-12-08.md` and `sfs_shape_2026-12-10_r.md`;
- research code `benchmarks/sfs_shape/`;
- open topics `doc/devel/todo.md`, topic 4 (inbreeding segments) and the windowed-spectrum entry.
  Update it when a topic moves.

## 6. A simulation that fits this work, already running

On rick, overnight 2026-12-12 to 13, `~/pop_var_caller-principled-ma/tmp/structsim/` holds the
structured cohort of `benchmarks/cohort_groups/structured_sim/`:

- 48 samples in three groups (24, 16 and 10): inbred lines carrying 1 Mb autozygous segments,
  outbred, admixed and contaminated samples;
- F_ST 0, 0.05 and 0.25; 3x, 10x and 30x;
- called by main (165dbe91) and by principled (430dccfa) at their defaults, and scored against the
  truth. Driver: `tmp/run_structsim_compare.sh`; log `tmp/structsim/compare.log`.

Its reads and truth can be reused as a third arm, principled with segments, which tests item 2 of §3
directly. **Don't touch the runs going on rick**: the accuracy suite in
`~/pop_var_caller-principled-ma` and this simulation.

## 7. Standing rules that bite here

- Ask before launching anything on rick (read-only ssh is fine), and check its load first.
- Don't push to GitHub. Don't merge into main.
- Work in phases and stop at each checkpoint of §4.
- Run `cargo` through `./scripts/dev.sh`, and tests without `--release`.
- Run rustfmt on touched files only, never `cargo fmt`.
- Scratch goes in the worktree's `tmp/`.
- Laptop: one heavy job at a time, under about 2 GB.
- Report in chat following `ai/skills/reporting-in-chat/SKILL.md`; write documents following
  `ai/skills/clear-technical-writing/SKILL.md`.
