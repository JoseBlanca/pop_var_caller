# Handoff, 2026-12-10: calling's frequency loop against the exact posterior

Written for a fresh assistant session that investigates one question for the owner. Open topic 12
in `doc/devel/todo.md`.

**Before writing anything to the owner,** read `CLAUDE.md` and both writing skills
(`ai/skills/clear-technical-writing/`, `ai/skills/reporting-in-chat/`). Every reply that explains a
result or asks for a decision goes through an outside reader first: a fresh agent, not a fork, given
only the owner's message, your draft and the reporting skill. The owner considers unclear writing
the most pressing limit on this work.

**This is research, not a build.** Nothing goes into pvc's calling code. Measure, write the report,
recommend, then stop for the owner.

## 1. Why this question

**The project's phase (owner, 2026-12-08):** a review of pvc's statistical models, to replace them
with better-principled ones. Judge a proposal by whether its model is right for the data across the
whole range of inputs (one sample to thousands; a few reads to hundreds), not by benchmark gains.

**The finding that raised it.** While measuring the windowed spectrum (spec
`doc/devel/ng/spec/windowed_spectrum.md`, report `doc/devel/reports/sfs_shape_2026-12-10_r.md`, R1),
the same prior turned into genotype calls two ways gave quite different calls:

- **calling's loop** — what pvc does (`doc/devel/ng/spec/calling_priors.md` §3, §6): each sample's
  prior is a Dirichlet-multinomial whose concentration is the seed plus the other samples' *expected*
  allele copies under their current posteriors, iterated from a flat first pass;
- **the exact posterior** — the leave-one-out posterior over the population frequency: for sample j,
  the prior on f is the spectrum times the likelihood of every other sample's reads at f, and the
  genotype prior is that averaged over f (`benchmarks/sfs_shape/sfslib.py`, `genotype_posteriors`).

Given the **same prior** (the exact posterior using the seed's own Beta as its spectrum, so the only
difference is the machinery), wrong genotypes per 1,000 true non-reference genotypes, plus false
variant calls per 1,000, at 3 reads a position:

| cohort | exact posterior: wrong + false | calling's loop: wrong + false |
|---|---|---|
| neutral, 5 samples | 271.7 + 13.7 | 233.0 + 24.1 |
| refintro, 5 samples | 148.2 + 11.0 | 124.9 + 11.3 |
| crop, 63 samples | 77.8 + 9.8 | 72.9 + 10.0 |
| refintro, 63 samples | 113.3 + 11.1 | 110.8 + 11.2 |

Against the exact posterior with the fitted full spectrum (not the Beta), the loop gets about half
as many true singletons wrong at 3 reads (251 against 472 per 1,000, neutral, 5 samples) with up to
three times the false calls; at 10 reads its wrong-plus-false total is slightly worse (18.6 against
17.3, neutral, 5 samples). Full tables: the report's R1 section.

**Why it matters.** If the exact posterior is the right model, the loop is wrong and its apparent
gain at 3 reads must come from somewhere specific — and may be paid for in false calls that the
measurement undercounted (§3). If the loop is genuinely better, the reason is worth knowing, because
the windowed spectrum, the group prior and the inbreeding segments all feed into it.

## 2. The question

1. **Which is right, and why do they differ?** The leading hypothesis: the loop adds the other
   samples' expected copies to the concentration, so many small probabilities from uncertain samples
   (at 3 reads, a sample with no non-reference read still carries some expected copies) sum to real
   support for a variant. The exact posterior weighs each sample's evidence by its likelihood under
   each frequency, so weak evidence stays weak. Check this, don't assume it.
2. **Across the range:** 1, 5, 63, 500 samples; 1, 3, 10, 30 reads; outbred and inbred.
3. **Calibration, not just counts:** is a genotype called at 99% right 99% of the time under each?
   The owner's rule: no call beats a wrong call; confidence must be honest.
4. **What would the principled version of calling's update be**, and what does it cost at thousands
   of samples? The exact posterior costs grid × samples × 3 per site; calling's loop is cheap. A
   recommendation must say what it costs.

## 3. Traps already known

- **The false-call count left out the coarse rows.** The simulations keep every variable position,
  all invariant positions with two or more non-reference reads (weight 5), and 1 in 100 of the rest
  (weight 100). The "false" columns above count only rows of weight under 50. A false call on a
  weight-100 row stands for 100 positions, so the loop's extra false calls there were not counted.
  **Fix first:** count false calls on every row, or simulate a small genome keeping every invariant
  position (weight 1).
- **The loop is a Python copy, not pvc.** `seed_vs_grid.py`'s `dm_loop` follows `calling_priors.md`
  §3 and §6 (flat first pass; α′ = seed + max(0, cohort expected copies − own); identical-by-descent
  branch at F; up to 50 passes, tolerance 1e-6). pvc's loop has floors (`MIN_ALT_CONCENTRATION`),
  its own pass count and convergence rule (`run_frequency_loop`,
  `src/calling/inference/summarise_condition.rs` about line 799; `score_one_sample` about 209;
  `fill_sample_concentration`, `src/calling/genotype_prior/mod.rs` about 731;
  `fill_inbreeding_mixture_log_priors`, `src/calling/genotype_prior/dirichlet_multinomial.rs:266`).
  **Before trusting any number, check the copy against pvc** — for example, run pvc on a small
  simulated cohort and compare its genotype posteriors with the copy's on the same likelihoods.
- **The likelihoods are simulated:** no mapping errors, contamination or paralogs; three base
  qualities. The exact posterior may be more or less robust to real errors than the loop.
- **Argmax counts reward boldness.** Counting wrong genotypes at true variants favours a method that
  calls variants readily; count false calls with the same care, and report calibration.

## 4. What exists to start from

All on branch `principled` (merged from `sfs-research`, 5aeb33b2), in `benchmarks/sfs_shape/`:

| file | what |
|---|---|
| `simulate.py` | cohorts from msprime: scenarios neutral, bottleneck, crop, structured, admixed, refintro; any depth; F per sample (comma list) with autozygous segments recorded; error stratum (args 8–9) |
| `sfslib.py` | frequency grid, spectrum fits (theory curve, blend), `genotype_posteriors` (exact), per-site-F versions |
| `seed_vs_grid.py` | per window: the exact posterior with the full spectrum and with the seed's Beta, and `dm_loop` (calling's loop); scored per arm |
| `summarize_seed_vs_grid.py` | tables from its JSON |
| `run_guarded.sh`, `run_queue.sh` | one job under a memory cap, one thread; a sequential queue with `.done` markers |

Earlier outputs (simulation `.npz` and JSON) are in `/Users/jose/devel/pop_var_caller-sfs-research/tmp/`
(`r1/`, `r1b/`, `fitsize/`, `regions/`): read them, don't rewrite them.

Specs to read first: `doc/devel/ng/spec/calling_priors.md` (§2 on marginalising over the frequency,
§3, §6), `doc/devel/ng/spec/calling_quality.md` §5.4 (site quality uses the same seed), and the group
prior on this branch, `doc/devel/ng/impl_plan/cohort_groups_prior.md` (its concentration is
`α_seed + n_i · f′_i`, so it inherits whatever the loop does).

## 5. Rules for this work

- **Worktree:** `../pop_var_caller-freq-loop`, branched from `principled`. Scratch in that worktree's
  `tmp/`, never `/tmp` or the harness scratchpad.
- **Python via `uv run --no-project --with numpy --with scipy [--with msprime]`**; Rust (if you need
  pvc runs) via `./scripts/dev.sh`.
- **Laptop memory: one heavy job at a time, each under about 2 GB** (`run_guarded.sh`, `LIMIT_GB`);
  never several heavy jobs together, and never queue a heavy job automatically behind running ones.
  The owner's laptop halted once from this. Timed runs: at most 3 threads.
- **rick** (`joxi@rick.comav.upv.es`, podman, `uv`): read-only ssh is fine; **ask the owner before
  every batch you launch**, check its load first, and keep your threads plus everyone else's near
  30. **kimura: run nothing.**
- **Laptop `rm` is refused:** list files for the owner to delete.
- **Every reply that reports a result or asks for a decision** goes through an outside reader (§0).

## 6. Deliverable

A report in `doc/devel/reports/` answering §2's four points with numbers, the range each number
covers, and a recommendation: keep the loop, replace it, or change it, with what that costs at
thousands of samples. Update topic 12 in `doc/devel/todo.md`. Then stop for the owner.
