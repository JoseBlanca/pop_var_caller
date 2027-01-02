# Performance Review: call-from-psps
**Date:** 2026-12-05
**Reviewer:** rust-performance-review skill (orchestrator, no sub-agents)
**Scope:** `pvc call-from-psps` with a parameters file, refinement off (`--refine-genotypes` not given), the hidden-duplication filter at its default
**Verdict:** Apply the listed wins (two applied on branch `perf-call`; ideas for the owner in section 5)
**Hot-path evidence:** sampling profiles (`sample`) of whole chromosome 20 and of 63 tomato accessions over 8 Mb, counters in a throwaway build, instruction counts and peak memory (`/usr/bin/time -l`) for every change

---

## Summary

Two changes, each committed separately on `perf-call` (from `perf-combined` at d14ebdcc). Every
output is byte-identical: the oracle's 66 checksums, and the VCF bodies of every run below.

**The large one is outside the calling itself.** Before calling its first locus, every run checks
the reference FASTA against its index by reading all of it and taking each contig's MD5. On the
human reference that is 3.1 GB of MD5 on one core, about 3.3 s, before every run, however small. The
contigs are now hashed several at a time while the check reads the file (commit 5301a08d). That takes
a quarter off a one-sample chromosome run and half off a small cohort run; on a long cohort run it
is the same 3 s, so it hardly shows.

Before (d14ebdcc) and after (72414ebb), 4 threads, one run each:

| input | samples, depth | instructions | wall | peak footprint |
|---|---|---|---|---|
| HG002 chromosome 20, fitted | 1 at 30× | 343.0 G → 352.0 G (+2.6%) | 11.64 → 8.56 s (−26%) | 140 → 141 MB |
| tomato315, `--defaults` | 315 at about 3× | 61.2 G → 62.9 G (+2.8%) | 2.06 → 1.17 s (−43%) | 311 → 312 MB |
| tomato63, 8 Mb, fitted | 63 at 2 to 30× | 2,873.5 G → 2,852.2 G (−0.7%) | 49.66 → 47.90 s (−3.5%) | 342 → 354 MB |

*Instructions* are the CPU instructions the process retired; two runs of one binary agree to about
1 in 1,000, so they are the measure a change is judged on. *Wall* varied by 2 to 4 in 100 between
identical runs tonight: two processes outside this work (a test runner of another project, idle at
100% of a core for two days, and the system's media indexer) took one to two of the laptop's six
fast cores throughout. *Peak footprint* is the memory the process itself dirtied, as macOS counts
it; on tomato63 identical runs of one binary ranged 343 to 358 MB, so the 12 MB above is within
noise.

**Instructions rise where wall falls**, and that is the price of the first change: each contig is
read a second time, by the thread that hashes it. 9 G on the human reference, 2.6 G on the tomato
one.

**Where the calling time goes is different at each end of the range**, and neither end has a
single dominant cost left:

- *one deep sample*: one thread reads the sample's psp and is 95% busy for the whole calling pass,
  while the genotyping threads idle. More threads do not help.
- *a cohort*: the pool is busy, and the time is spread over reading the psps (about a third),
  building each locus from the stored records (a quarter), genotyping (a quarter) and preparing
  the records for the duplication filter (a sixteenth).

---

## 1. Scope and constraints

- **Reviewed:** what `call-from-psps` runs with a parameters file and refinement off — the
  reference check and the startup, the psp reading and decoding (`src/run/psp_source.rs`,
  `src/psp/`, `src/run/cohort_merge/`), the per-locus likelihoods, priors and posteriors on both
  paths (`src/calling/`, including fix 1's misplacement term and X1c's STR changes, which the
  profiles name only in small shares), the site quality, the duplication filter's spill and
  scoring, the VCF writing, and thread scaling. `call-from-psps` runs no parameter fit.
- **Against:** `perf-combined` at d14ebdcc (the accuracy fixes of `dvgap-all`, the psp-generation
  speed-ups of `perf-psp`, and the read-cache report). Worktree `pop_var_caller-perf-call`, branch
  `perf-call`. Oracle baseline recorded there first (five passes, commit 83c15f9b).
- **Target:** the owner's rule — byte-identical outputs; a large gain in time or memory is kept; a
  small one only if the code stays about as simple; a simplification is kept at equal performance.
- **Input range covered:**
  - one sample deep: HG002 at 30× over all of chromosome 20 (64.4 Mb), psp 658 MB, its own
    one-sample fit;
  - one sample shallow, and cohorts of 4, 16 and 63: the oracle's 63 tomato accessions (2.4 to 30
    reads a position, mean 10.5) over all 80 benchmark regions (8 Mb), psps 3.3 GB, a fit over all
    63 for the 63-sample runs and `--defaults` for the series by cohort size;
  - 315 samples at about 3×: the oracle's tomato315 (30 kb), `--defaults`, as the oracle runs it.

  Not covered: thousands of samples, long reads, many read groups in one sample, a cohort over a
  whole genome.
- **Hardware:** the owner's laptop (Apple M5 Pro: 6 fast cores, 12 slower ones), shared as noted
  above; no other agent measured during the runs.
- **Out of scope:** `estimate-parameters`. For the record, the fit over the 63 accessions took
  938 s on this laptop against 48 s for calling them.

## 2. Verdict

**Apply the listed wins** — applied, two commits. What remains large is either a structural
change (the single reading thread of a one-sample run) or a cost spread over many functions; both
are in section 5.

## 3. Measurement plan

The scripts are in the worktree's `tmp/perf/`.

1. **Oracle** (`scripts/code_quality_oracle.sh`): `--record` on the base (five passes), `--identity`
   after each commit, the full timing check (three passes) on the final commit.
2. **Inputs** (`make_inputs.sh`), built once with the base binary: chromosome 20's psp and fit, the
   63 accessions' psps and fit, tomato315's psps.
3. **Runs** (`cfp.sh <label> <binary> <threads> <input>`): `call-from-psps` under
   `/usr/bin/time -l`, with an MD5 of the VCF without its `##` header lines. Base and candidate
   alternate; `final_tables.sh` makes the tables in section 5.
4. **Profiles** (`profile.sh`): `sample` attached to a running `call-from-psps`; parsed with
   `py/prof.py` (busy samples per thread, self and inclusive per function, the functions under a
   frame) and `py/callsite.py` (a leaf function's samples by the source line that called it).
5. **Counters**: a throwaway build counting the live-read-set rebuilds (section 5, I2).

## 4. Build / toolchain configuration

No change.

## 5. Code-level findings

### Where the time goes

**One deep sample — HG002 chromosome 20, 4 threads, base binary.** The run was 11.6 s: about 4 s of
startup before the first locus, then about 7.5 s of calling, 0.2 s of the filter's scoring and
0.3 s of writing. In the profile the startup was one thread hashing the reference (3,268 of 9,078 busy
samples, `md5::compress` alone 2,665); in the calling pass one thread, the reader, held 2,904 busy
samples of the 3,076 it was sampled, while the four genotyping threads held about 650 each.

The reader thread after both commits (3,226 busy samples):

| what | share of the reader |
|---|---|
| zstd decompression of the psp blocks | 26% |
| the window-coverage measurement (the duplication filter's depth model) | 21% |
| the live-read sets: decoding and applying each record's arrivals and departures | 12% |
| reading the record heads' fields | 10% |
| vectors growing, mostly the arena a round's records are kept in | 8% |
| copying record bodies into the arena, and the rest of `draw_to` | 17% |

**A cohort — 63 accessions over 8 Mb, fitted, 4 threads.** All four threads busy (about 14,150 busy
samples each of 58,721):

| stage | share of all CPU | largest parts |
|---|---|---|
| reading the psps (`cover_in_parallel`) | 34% | zstd 7%, record heads, window coverage 8% |
| building each locus from the kept records (`resolved_into`) | 24% | applying live-set changes 14.5%, decoding bodies 6% |
| genotyping (`call_and_assemble`) | 25% | the prior 6.5%, each sample's posterior 2.8%, `ln` |
| preparing records for the filter's spill | 6.5% | zstd and text formatting |
| allocator, page returns and the rest | about 10% | |

The calling pass is 88% of the run at 4 threads; the filter's scoring and the VCF writing are 6%
each (2.8 s each).

### Hot-path findings, applied

#### H1: src/reference_info.rs — the reference check hashed every contig on one thread (applied in 5301a08d)

- **Confidence:** High
- **Hot-path evidence:** `md5::compress` 2,665 of 9,078 busy samples on chromosome 20, all on the
  check's thread, which `call-from-psps` joins before it builds the caller; 617 of 3,052 on
  tomato315 at one thread.
- **Mechanism:** with a `.fai` beside the FASTA, the check reads the FASTA from byte zero, rebuilds
  the index and compares it with the `.fai`, hashing every base as it goes. The pass still reads
  and checks every byte, but no longer hashes; while it runs, up to eight threads each take a
  contig, longest first, seek to the offset the `.fai` gives and hash its first `length` bases with
  the pass's own definition of a base. The digests are used only once the pass has found the `.fai`
  right, so they were read where the pass itself found each contig; a reference the pass refuses
  is refused as before, and the threads are told to stop. This is not the circular check the spec
  forbids (`reference_info.md` §3.3): the `.fai` says where to hash only after the pass has proved
  it. Without a `.fai` the pass hashes as before. The whole-reference digest is still the MD5 of
  the contig digests in order.
- **Measured:** chromosome 20 at 4 threads 11.64 → 8.56 s; tomato315 2.06 → 1.17 s; instructions
  +2.6% (the second read). The oracle's `call-from-psps` steps: see the oracle table below.
- **Complexity cost:** about 110 lines with their documentation: one function that hands out
  contigs to threads, one that hashes a contig, a mode flag on the pass. A test reads one FASTA
  (lower case, CR-LF, descriptions, a short last line, 20 contigs) both ways and requires the same
  `ReferenceInfo`. The spec's §4 says what changed and why the check is still not circular.
- **Note:** the threads are not counted against `--threads`; even at `--threads 1` the check uses
  up to eight for about half a second (I5).

#### H2: src/calling/genotype_prior/dirichlet_multinomial.rs — the inbreeding mixture recomputed `ln(α)` (applied in 72414ebb)

- **Confidence:** High
- **Hot-path evidence:** `fill_genotype_log_priors` 1,737 self samples on tomato63, plus 1,326 of
  `ln` and 780 of `log_sum_exp_2` inlined into it: 6.5% of all CPU, a quarter of the genotyping.
- **Mechanism:** the prior is computed for every sample at every pass of the frequency loop. Its
  identical-by-descent branch took `ln(α_a)` again for each homozygous genotype, though the
  random-mating part had just written that value, from the same call on the same number, into the
  row's scratch; it now reads the scratch. At `F = 0` the mixture writes `ln(1) + slot` into every
  entry, which is `slot`, so the row is now left as the random-mating part wrote it.
- **Measured:** tomato63 (fitted, `F` about 0.9) 2,876.7 → 2,852.7 G (−0.8%); tomato315
  (`--defaults`, `F = 0`) 64.6 → 62.9 G (−2.7%); the 63 accessions with `--defaults` 2,815 →
  2,743 G (−2.6%, which includes H1's +2.6 G). Wall within noise.
- **Complexity cost:** none; three lines and a comment saying why each is the same row.

### Tried and rejected

- **Live-set restart points closer together or further apart** (`LEAST_REBUILD_STEPS_BETWEEN_RESTARTS`
  8 and 32 instead of 16): tomato63 2,874 G and 2,908 G against 2,877 G, wall 48.9 and 48.0 s
  against 49.0 s. The cost of a rebuild is not the number of steps (I2).
- **A round's arenas keep their size for the next round** (the kept bodies, their heads and the
  live-set lists start the next round with the last one's capacity instead of empty; patch
  `tmp/patches/rejected_arena_capacity.patch`): chromosome 20 −0.7% instructions and wall
  8.30, 8.46 → 8.00, 8.08 s (−4%); tomato63 −0.4% instructions, wall the same, peak footprint
  351–358 → 375–385 MB (+7%). Rejected for the memory at the cohort end. **The kept bodies alone**
  gave nothing: 351.7 → 351.4 G on chromosome 20, 2,852.5 → 2,852.0 G on tomato63.

### Ideas left for the owner

- **I1: one deep sample is bound by one thread.** On chromosome 20 the reader is 95% busy through
  the 7.3 s calling pass and the four genotyping threads about a fifth busy; 1, 4 and 8 threads
  give 9.4, 8.6 and 9.1 s. A quarter of the reader is zstd decompressing psp blocks. Decompressing
  the next block on another thread while the reader parses the current one — only when the
  cohort has fewer samples than threads, since a cohort's readers already run in parallel — could
  take the calling pass from about 7.3 s to about 5.5 s. The cost is a thread inside the block
  stream and keeping its errors in order. The window-coverage measurement (21% of the reader) is
  the other candidate for a second thread.
- **I2: rebuilding each kept record's live reads at cohort scale.** A counting build on tomato63:
  84.8 million rebuilds, one per sample every six bases (each locus the merge builds rebuilds all
  63 samples' records there), each copying about 12 read identifiers from the nearest restart
  point and stepping through about 8 records' changes. Applying those changes is 14.5% of all CPU,
  nearly all of it the 48-byte copy from the restart point. The profile's samples work out at about
  150 ns a copy, far more than 48 bytes cost from cache, so most likely the copy is where the
  thread first touches an arena a reader on another core wrote. Spacing the restart points differently changes nothing
  (above). A per-thread, per-sample copy of the last rebuilt set would remove most copies, but
  holds a set per sample per thread — at 2,000 samples and a deep pile-up, gigabytes — and the
  2026-11-05 review declined it for the same reason.
- **I3: the site quality's fold is quadratic in cohort size.** At 315 samples it was 10% of
  genotyping (50 of 481 samples, one thread); its share grows in step with the cohort, so at
  thousands of samples it will dominate genotyping. Bounding the fold's count axis would change
  the QUAL of some records; a modelling decision.
- **I4: the reference check still runs on every run.** After H1 it costs about 0.5 s of wall and 9 G
  instructions on the human reference. A digest cache beside the FASTA, keyed on its size and
  modification time, would remove it, but trusts a file's metadata where the spec (§3.2) chose to
  always check.
- **I5: the check's threads ignore `--threads`.** Up to eight, for about half a second at the start
  of every run, even at `--threads 1`. The memory note "`--threads` is the minimum, not a cap"
  suggests this is acceptable; bounding it by `--threads` is one line if the owner prefers.
- **I6: preparing records for the filter's spill** is 6.5% of a cohort run's CPU: a zstd frame per
  batch (with its table building) and text formatting of the record. A binary spill or larger
  frames would cut it; the spill format is shared with `resume-calling`.
- **I7: the window coverage's depth binning** takes two logarithms per window, one of which is a
  constant (`depth_grid.rs`, `log_step()`). Whether the compiler folds it was not checked; at most
  1% of a one-sample reader.

### How cost grows with cohort size

The 63 accessions' psps over 8 Mb, `--defaults`, 4 threads, the first n files:

| samples | instructions | wall | peak footprint | instructions a sample |
|---|---|---|---|---|
| 1 | 44.9 G → 48.2 G | 2.48 → 1.63 s | 159 → 153 MB | 44.9 G |
| 4 | 108.4 G → 111.2 G | 3.28 → 2.43 s | 200 → 191 MB | 27.1 G |
| 16 | 469.5 G → 467.0 G | 8.85 → 8.04 s | 227 → 243 MB | 29.3 G |
| 63 | 2,815 G → 2,743 G | 46.86 → 45.66 s | 337 → 336 MB | 44.7 G |

Before → after on each row; the last column is the base's. One sample pays the fixed startup.
From 16 to 63 samples the cost a sample rises by half: each locus any sample varies at is built
for every sample, and more samples vary somewhere. Memory grows by about 2.3 MB a sample here.

### Thread scaling

| input | threads | instructions | wall | user CPU | peak footprint |
|---|---|---|---|---|---|
| chromosome 20 | 1 | 332.1 G → 341.1 G | 12.55 → 9.36 s | 17.1 → 17.6 s | 140 → 140 MB |
| | 4 | 343.0 G → 352.0 G | 11.64 → 8.56 s | 18.3 → 18.9 s | 140 → 141 MB |
| | 8 | 373.9 G → 382.5 G | 12.18 → 9.05 s | 20.9 → 21.7 s | 169 → 177 MB |
| tomato315 | 1 | 60.9 G → 62.6 G | 3.66 → 2.76 s | 3.5 → 3.6 s | 223 → 222 MB |
| | 4 | 61.2 G → 62.9 G | 2.06 → 1.17 s | 3.9 → 4.0 s | 311 → 312 MB |
| | 8 | 61.6 G → 63.2 G | 1.77 → 0.90 s | 4.2 → 4.3 s | 408 → 409 MB |
| tomato63, fitted | 1 | 2,857.8 G → 2,836.8 G | 154.7 → 153.2 s | 157 → 157 s | 218 → 216 MB |
| | 4 | 2,873.5 G → 2,852.2 G | 49.7 → 47.9 s | 186 → 182 s | 342 → 354 MB |
| | 8 | 2,894.0 G → 2,872.8 G | 31.0 → 30.4 s | 206 → 207 s | 455 → 464 MB |

The cohort scales 3.1 times at 4 threads and 5.0 times at 8, against the 6.6 cores the 8-thread
run kept busy: past six threads this laptop's slower cores take part, and two cores were taken by
the processes noted above. One sample does not scale (I1); its instructions grow with the thread
count, most likely idle pool workers spinning before they sleep. Even at `--threads 1` a run keeps
more than one core busy (17 s of CPU in 12.5 s on chromosome 20): the psp reader, the filter's
spill and, before H1, the reference check run on threads of their own.

### Oracle

The full check on 72414ebb (three passes, fastest against the base's fastest of five, 4 threads):
**all 66 checksums match**, and the whole run took 121.4 s against 150.8 s (−19.5%). Its verdict
is exit 3, "slower", and the reason is H1's trade: every step that checks a reference now retires
more instructions (the second read of each contig), and on the smallest steps that is a large
share of the step. Wall fell on every step. The steps that call, and two the change also reaches:

| step | samples, depth | wall | instructions | max resident |
|---|---|---|---|---|
| hg002 call-from-psps | 1 at about 290×, 317 kb | 4.37 → 1.04 s (−76%) | +17.4% | 94.9 → 97.0 MB |
| tomato3x call-from-psps | 1 at about 3×, 400 kb | 1.16 → 0.33 s (−72%) | +22.9% | 51.8 → 53.1 MB |
| tomato16 call-from-psps | 16, 100 kb | 1.25 → 0.39 s (−69%) | +16.3% | 92.6 → 95.4 MB |
| tomato315 call-from-psps | 315 at about 3×, 30 kb | 2.04 → 1.19 s (−42%) | +2.7% | 355.7 → 353.4 MB |
| tomato315 call-refined | 315, refinement on | 7.61 → 6.91 s (−9%) | +0.3% | 324.1 → 331.4 MB |
| hg002 call-from-alignments | 1 at about 290× | 11.33 → 8.00 s (−29%) | +4.2% | 254.5 → 255.7 MB |
| hg002 generate-psps | 1 at about 290× | 13.52 → 10.14 s (−25%) | +2.9% | 276.0 → 253.2 MB |
| tomato63 call-from-alignments | 63, 200 kb | 5.49 → 4.63 s (−16%) | +0.7% | 3,991 → 3,990 MB |

`generate-psps`, `call-from-alignments` and `estimate-parameters` check the reference the same way,
so they gain too; part of their wall gain here is the quieter machine during this check than during
the baseline's recording (the catalog steps, which H1 does not touch, came out 4.7% and 7.4% faster).
Three steps were flagged larger by 1 to 3 MB of resident memory (hg002 and tomato3x
`estimate-parameters`, tomato3x `call-from-psps`), within what identical runs vary by; the
2026-12-05 psp-generation review saw the same on hg002 `estimate-parameters` with equal
instruction counts.

**The baseline's instruction figures for every step that checks a reference are now stale by
design** (up to +23% on the smallest), so after this branch is merged the baseline should be
recorded again, or every later check will exit 3 on them.

## 6. Out-of-scope observations

- `estimate-parameters` over the 63 accessions took 938 s, twenty times their calling.
- The filter's scoring and the VCF writing are each 6% of a cohort run (2.8 s at 4 threads on
  tomato63) and were not examined further.

## 7. What's already good

- The deferred build: the reader keeps record bodies as bytes and decodes one only where a locus is
  built, which is what keeps the reading third of a cohort run at a third.
- The prior is computed into per-thread scratch with no allocation, which is what let H2 reuse a
  value already there.
- The run reports its own stage times (calling, scoring, writing), which split every measurement
  here without instrumentation.

## Commits

| commit | change |
|---|---|
| 83c15f9b | oracle baseline recorded on d14ebdcc |
| 5301a08d | H1, contig digests taken beside the reference check |
| 72414ebb | H2, the inbreeding mixture reuses `ln(α)` and is skipped at `F = 0` |

Each passed `cargo test --lib --tests`, `cargo clippy --lib --tests` (no new warnings) and the
oracle's identity check; the full timing check ran on 72414ebb.
