# Handoff, 2026-12-09: build the base-quality recalibration

Written for a fresh assistant session. Its job is to **build** the base-quality recalibration and
then have the code reviewed. **Before writing anything to the owner, read `CLAUDE.md` and both
writing skills** (`ai/skills/clear-technical-writing/`, `ai/skills/reporting-in-chat/`); every reply
that reports a result or asks a decision goes through an outside reader first (a fresh agent, not a
fork, given the owner's message, the draft and the reporting skill).

## What to read

1. The spec: `doc/devel/ng/spec/base_quality_recalibration.md`. Settled with the owner; every rule
   in §3 is decided. §2 holds the measurements behind it.
2. The plan: `doc/devel/ng/impl_plan/base_quality_recalibration.md`. Milestone A (spec) is done.
   **Start at Milestone B** (the counting rules as plain functions, with tests).
3. The amendments it brings: `read_likelihoods.md` §3.2 and `parameters_file.md` §3.3 (boxed notes
   dated 2026-12-09).
4. `doc/devel/todo.md`, topic 2, the last bullets: how the design was reached.

## Decisions the owner made (2026-12-08 and 2026-12-09)

- Count misreads on the caller's reads only, and only reads with at most 2 other differences from
  the reference (mismatches at quality ≥ 30; each insertion or deletion counts once).
- Recalibrate only samples averaging ≥ 15 reads a position; below, keep the stated qualities. The
  old fitted scale (about 5 on tomato) and its 2.0 default no longer apply anywhere.
- No rule on the number of samples; no cohort input.
- A first pass over 100 random blocks of 100 kb (fixed seed) before the psp is written; the table
  is applied when a quality is converted to an error; psp format 1.3 → 1.4.
- Overlapping mates: first mate only. At most 30 reads a position, chosen by lowest hash of read
  name and position. No error raised above ¾. A fifth warrant state for the multiplier.
- Recalibration is independent of contamination and sequencing batches; extra false heterozygous
  calls it may cause are for other modules.

## Where things are

- **main** is at the commit that added this handoff; not pushed. Do not push without the owner.
- **Branch and worktree to create:** `bq-recal` at `../pop_var_caller-bq-recal`, from main.
- **Prototype** (Python, reference numbers for Milestone C's check): `tmp/en2_judge/rf_measure.py`,
  `rf_score.py`, results `tmp/en2_judge/rates/rf2hq.tsv` (main checkout's `tmp/`, untracked). Run
  with `uv run --with pysam python ...` from `tmp/en2_judge/`.
- Tomato inputs: `tmp/code_quality_oracle/in/tomato/` (CRAMs, reference, `regions80.bed`).
- `em-next2` is unmerged and also changes the error-rate scale; whichever merges second reconciles.

## Constraints

- rick: ask before launching anything; read-only ssh is fine. Milestone G runs there only with the
  owner's yes.
- Laptop measuring runs: at most 6 threads, one heavy job at a time, under about 2 GB.
- Pause for the owner between milestones.
