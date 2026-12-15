# The allele-frequency spectrum per window — implementation plan

**Closed, 2026-12-15: measured, not built** (owner's decision). A spectrum per window does not call
genotypes better than the genome-wide one: in 28 simulated cohorts (20 to 500 samples, 3 and 30
reads) no window gained more than 2 wrong genotypes per 1,000, and on tomato1 at 3 reads, scored
against full depth, each region's own spectrum made 0.5 more errors per 1,000 with no better
calibration (report `doc/devel/reports/sfs_shape_2026-12-10_r.md`, R8 and its tomato1 addendum).
Calling keeps the genome-wide spectrum. Milestone R was done; milestones A to F will not be built.

**Status (before closing):** draft, 2026-12-10, revised the same day after an adversarial review. The build order for
[`../spec/windowed_spectrum.md`](../spec/windowed_spectrum.md).

**Progress (2026-12-10):** R0–R4 done (report `doc/devel/reports/sfs_shape_2026-12-10_r.md`); R5–R7
need rick. R4 removed the spectrum step's dependence on the segments file: wherever a step below
reads the segments for F, it reads each sample's genome-wide F instead, and B4 (cross-fitting) is
dropped by R2. R9 rewrites the milestones accordingly.

**The spec is not settled:** seven questions were open (spec §9, R1–R7). Milestone R answers them in
the research harness and revises the spec. Milestones A to F are the build, and **start only after
the owner approves the revised spec** (checkpoint R). They are written against the spec as it
stands; step R9 rewrites them if R's answers change the design (for example, if R1 shows calling
needs the grid rather than a seed per window, E is replaced by a new plan). An architecture document
(`doc/devel/ng/arch/`) is written at R9, once the design is settled, before A1.

*Why R is in this plan rather than a research plan of its own:* every R step answers a question that
decides a build step below, and the build cannot be ordered until they are answered. Kept together,
the dependency is visible.

---

## Scope

**In:**

- research measurements R1–R7 (Python, `benchmarks/sfs_shape/`), and the spec revision they lead to;
- the spectrum's types and file;
- the fit: theoretical curve, genome-wide blend, window blend;
- the window cut;
- the first-pass changes of spec §5.2;
- the step inside `call-from-psps`, after the segment model;
- calling reading each window's seed (spec §6), if R1 confirms the seed;
- the on/off rule (spec §4);
- verification.

**Out (later plans):**

- **The grid as calling's prior.** Its own spec and plan, if R1 or F1 shows the seed loses calls.
- **Per-group spectra.** With the grouping study (todo topic 8).
- **`call-from-alignments`.** With `windowed-f`'s support for it.
- **The theoretical curve in `estimate-parameters`.** A separate change to
  `parameter_prepass_joint_fit.md`.
- **`--regions` jobs.** Decided with `windowed-f` (spec §2.1); until then the step refuses
  `--regions`.
- **Windows below 5 samples.** Spec §11.

## Principles (how the order was chosen)

- **Measure before building.** R1 decides whether calling changes a little (a seed) or a lot (the
  grid); R3 whether and how the first pass changes; R6 the grid's size; R2 whether every fit is done
  twice. Each costs hours in Python and days in Rust.
- **The research code is the oracle.** `sfslib.py` fits exactly this model. It is first changed to
  follow the spec's exact rules (R1), then every piece of Rust mathematics is checked against it on
  fixed inputs (B), and the whole step against a Python rerun (D5).
- **The algorithmic heart before the plumbing.** The fit and the cut are pure functions of sites,
  likelihoods and F, built and tested before any file is read or calling is touched.
- **A change to calling is first shown to change nothing.** E2 lands the lookup with every window
  holding today's seed and requires a byte-identical VCF.
- **Silent steps in their own commits**, oracle green before and after: B3, C2, D2, E2.
- **Types first, then implementation**, within every milestone (project rule).
- **Container builds**: `cargo` through `./scripts/dev.sh`; tests without `--release`.

## Preconditions

**Before R1:**

- the research harness on branch `sfs-research` runs; `fit_size.py` reproduces the window-size table
  of spec §3.6 from the JSON in `tmp/fitsize/`;
- `uv` on the laptop; rick only with the owner's go-ahead for each batch.

**Before A1:**

- checkpoint R passed;
- branch `windowed-f` (or its em-next2 rebase `windowed-f-en2`) merged into main, or this work branches
  from it. As of 2026-12-10 it is not merged: it waits on SRS3394709's segments under em-next2 (todo
  topic 4).

---

## Milestone R — settle the open questions (Python, no Rust)

- ✅ **R0. Record the evidence.** Add the window-size measurements of 2026-12-09/10 (spec §3.6 and §4
  tables; `tmp/fitsize/` is not committed) to `doc/devel/reports/sfs_shape_2026-12-08.md`, with the
  scripts that made them. *Depends:* —. *Source:* spec header.
- ✅ **R1. Exact fitting rules, and seed against grid.** Change `sfslib.py` to spec §3.3–3.4's exact
  rules (alternate-site split, c ladder with 0, 10⁻³ pseudocount, stopping rule, curve starts and
  bounds). Regenerate the simulation inputs (the 3- and 1-read `.npz` files were not kept; seed 11).
  Add the per-window seed (a Python copy of `seed_from_population_moments` and calling's leave-one-out
  Dirichlet update) to `fit_size.py`. Run cohorts of 5 and 10 samples, `crop_n63_d3`, and a simulated
  500 or more. Report wrong genotypes, singletons separately, and QUAL calibration.
  *Depends:* R0. *Source:* spec §3.3, §3.4, §6, §9 R1.
- ✅ **R2. In-sample against cross-fitted.** `fit_size.py` calls the sites it fitted; compare with the
  held-out numbers, and GQ calibration. *Depends:* R1. *Source:* spec §3.5, §9 R2.
- ✅ **R3. Positions the emission file leaves out.**
  - Check whether the psps' window coverage gives, per window, the never-candidate position count and
    each sample's depth distribution.
  - Rerun `expected_count.py` from emission-file-like rows: 0.5-copy threshold, sub-threshold rows
    added, depth-distribution likelihood for the rest.
  - Compare the genome-wide blend's seed with the parameters-file seed on tomato1 and tomato2.
  
  *Depends:* R1. *Source:* spec §3.6, §5.2, §6, §9 R3.
- ✅ **R4. Per-site F.** Extend `simulate.py` with inbred blocks of known boundaries (F around 0.5 and
  near 0.99), and `sfslib.py` with F per site and sample. Fit with the genome-wide F, the true per-site
  F, and segment-file-style values. *Depends:* R1. *Source:* spec §2, §3.1, §9 R4.
- ☐ **R5. Range of cohorts.** `fit_size.py` at 20, 63 and 500 samples, F > 0, 30 reads.
  *Depends:* R1, R4. *Source:* spec §4, §9 R5.
- ☐ **R6. Grid of 20.** R1's fits on 20 cells at 63 and 500 samples. *Depends:* R1.
  *Source:* spec §3.1, §9 R6.
- ☐ **R7. Cost probe.** Time the site-by-cell matrix with sample patterns grouped (spec §8) on the
  500-sample simulation, in numpy, to check that the grouping gives the saving claimed.
  *Depends:* R1. *Source:* spec §8.
- ☐ **R8. Report** the answers, as a section of the research report.
  *Depends:* R1–R7.
- ☐ **R9. Revise the spec** (close §9's rows; settle §3.5, §4, §5.2, §6, the grid), rewrite milestones
  A to F to match, and write the architecture document. *Depends:* R8.

> **Checkpoint R:** the owner reads R8 and the revised spec and plan. Pause for review. Nothing below
> starts without it.

## Milestone A — types and the file

- ☐ **A1. Types.** `SpectrumGrid` (the cell frequencies, a constant), `WindowSpectrum { contig, start,
  end, pull, seed, regime, weights }`, `GenomeSpectrum`, `SpectrumWindows` (per-contig sorted windows,
  `window_at(contig, position)`, and a test constructor that sets every window's seed). Module
  `src/calling/spectrum_windows/`. *Depends:* R9. *Source:* spec §3.1, §6, §7.
- ☐ **A2. The file.** Writer and reader for `.spectrum_windows.tsv`: three digests, shortest
  round-trip floats, and the refusals of spec §7. Tests: round trip (seeds equal to the bit), each
  refusal. *Depends:* A1. *Source:* spec §7.

> **Checkpoint A.** Pause for review.

## Milestone B — the mathematics, against the research code

Fixtures: `fit_size.py`, under R1's exact rules, writes the inputs and outputs of a few windows of
three cohorts (neutral 5 samples at 10 reads, crop 63 samples at 3 reads, an R4 cohort with inbred
blocks) as JSON under `tests/data/spectrum_windows/`. Tolerances: spec §10.1.

- ☐ **B1. Site-by-cell log-likelihoods,** with F per site and sample, samples grouped by identical
  (Phred triple, F). *Depends:* A1. *Source:* spec §3.1, §8.
- ☐ **B2. The theoretical curve fit.** *Depends:* B1. *Source:* spec §3.3.
- ☐ **B3. The blend:** expectation–maximisation, the alternate-site split and the choice of c.
  **Own commit, do not bundle:** a wrong split gives a plausible c and plausible weights.
  Oracle: the fixtures' c (exact) and log-likelihoods. *Depends:* B1, B2. *Source:* spec §3.4.
- ☐ **B4. Cross-fitting** (only if R2 chose it): each half's spectrum from the other half.
  *Depends:* B3. *Source:* spec §3.5.
- ☐ **B5. The seed of a window,** with the guard of spec §6. Tests: a window whose moments break each
  assertion takes the genome-wide seed and is marked. *Depends:* B3. *Source:* spec §6.

> **Checkpoint B:** parity on all three fixtures. Pause for review.

## Milestone C — the window cut

- ☐ **C1. Expected variable sites per site,** under the genome-wide blend, with F per site and R3's
  treatment of left-out positions. *Depends:* B1, R3 (through R9). *Source:* spec §3.6, §5.2.
- ☐ **C2. The cut:** 500 expected variable sites, 50 kb floor, chromosome ends, the short last window
  joined to the one before. **Own commit, do not bundle:** an off-by-one moves sites between windows
  and changes nothing visible. Oracle: a Python cut of the same sites, window by window.
  *Depends:* C1. *Source:* spec §3.6.

> **Checkpoint C.** Pause for review.

## Milestone D — the step inside `call-from-psps`

- ☐ **D1. Gating** of spec §2.1: refusals (no `PVC_AUTOZYGOSITY`, `--regions`), the declared-F and
  ploidy cases, the off rule of spec §4 with the run log's reason. *Depends:* A1.
  *Source:* spec §2.1, §4.
- ☐ **D2. The first pass writes the spectrum's input**: sites under 0.5 expected copies, and the
  left-out positions' counts and depth distributions as R3 settled. **Own commit, do not bundle:** the
  segment model's emission file must stay bit-identical; test
  `the_first_pass_reads_calling_s_likelihoods_and_frequency_at_random_mating` green before and after.
  *Depends:* R9. *Source:* spec §5.
- ☐ **D3. Keep the emission file** until the spectrum fit has read it. *Depends:* —.
  *Source:* spec §5.1.
- ☐ **D4. The driver:** genome-wide blend on up to 60,000 evenly spread sites; first sweep for the
  cut; second sweep fitting each window; write the file. One window in memory at a time. Under
  `PVC_SPECTRUM_WINDOWS=estimate`. *Depends:* A2, B5, C2, D1, D2, D3 (B4 if cross-fitting).
  *Source:* spec §2, §5, §7, §8.
- ☐ **D5. Python reproduction:** a script reads the kept emission, input and segments files and writes
  the spectrum file; compared with D4's window by window, c included. *Depends:* D4.
  *Source:* spec §10.3.

> **Checkpoint D:** the step runs on tomato1 at 3 reads and on a simulated cohort; D5 matches;
> window counts, sizes, c and seed regimes reported. Pause for review.

## Milestone E — calling reads the window's seed

- ☐ **E1. The lookup, proven to change nothing.** Calling takes the locus's window seed in the three
  places of spec §6. Test: `SpectrumWindows` from the test constructor with every seed equal to
  `parameters.prior_seed()` gives a VCF byte-identical to a run without windows, on the oracle
  cohorts. **Own commit, do not bundle:** a wrong window per locus is a silently different prior.
  *Depends:* A1. *Source:* spec §6, §10.2.
- ☐ **E2. Reading the file** under `PVC_SPECTRUM_WINDOWS=use`; seed regimes counted in the run log.
  *Depends:* A2, E1. *Source:* spec §6, §7.
- ☐ **E3. `estimate-and-call`:** the step and calling in one run. *Depends:* D4, E2.
  *Source:* spec §2.

> **Checkpoint E:** the byte-identity test green; a first real run's changed calls counted. Pause for
> review.

## Milestone F — verification

- ☐ **F1. Simulated cohorts with truth** (inbreeding simulation and sim-dup-introg; 5, 20 and 63
  samples; 3 and 10 reads): wrong genotypes per 1,000 true non-reference genotypes against main, and
  QUAL calibration. On rick, with the owner's go-ahead. *Depends:* E3. *Source:* spec §10.4.
- ☐ **F2. tomato:** tomato1 at full depth and at 3 reads; QUAL calibration on concordance; changed
  calls. *Depends:* E3. *Source:* spec §10.5.
- ☐ **F3. Cost:** wall time, peak memory and disk of the step against the segment model's fit, on
  tomato2 and on a simulated cohort of at least 1,000 samples. *Depends:* E3. *Source:* spec §8.
- ☐ **F4. Report** in `doc/devel/reports/`. *Depends:* F1–F3.

> **Checkpoint F:** the owner decides adoption. Pause for review.

---

## Verification summary

| milestone | proven by |
|---|---|
| R | numbers on the research simulations; the owner's review of the revised spec |
| A | round trip to the bit; each refusal |
| B | parity with the research code on three fixtures (spec §10.1) |
| C | window boundaries identical to a Python cut |
| D | emission file bit-identical (D2); Python reproduction of the spectrum file (D5) |
| E | VCF byte-identical with every window at today's seed (E1) |
| F | wrong genotypes and QUAL calibration against truth in simulation; tomato calibration; cost against the segment model's |

## Out of scope (next plans)

- The grid as calling's prior — its own spec and plan, if needed.
- Per-group spectra — with the grouping study.
- `call-from-alignments` — with `windowed-f`.
- The theoretical curve in `estimate-parameters` for runs without windows.
- `--regions` jobs — with `windowed-f`.
- Windows below 5 samples — after an HG002-alone measurement.
