# Refinement's per-thread walk memory at 32 templates, measured on tomato25 (2026-12-02)

Refinement now copies from 32 templates a sample and runs nine rounds (main 567c69b4); before, 16
templates and five rounds. Each thread that walks a sample holds working arrays for every record the
window walks, and `src/neighbour_evidence/peak.rs` estimates them at `WALK_BYTES_A_RECORD_A_THREAD`
bytes a walked record a thread. That constant was 1,050, measured with 16 templates on a drawn
cohort. This report measures it again on the 2,176-sample tomato25 spill at 48 threads, at main
126eaf48 and at its 16-template parent 202e22ef, and sets it to **1,350**.

Branch `walk-mem-32`, from main 126eaf48. Measured on kimura, 2026-12-02.

## 1. Results

- **The walks' arrays are 1.32 to 1.39 kB a walked record a thread with 32 templates**, against
  0.86 kB with 16: 1.56 times as much. On the drawn cohort of the memory probe the ratio was 1.55
  (`doc/devel/ng/research/neighbour_evidence/interaction/imputation_gap.md` §6), so the growth
  carries over; the absolute figure is lower on tomato25 than on the drawn cohort (0.86 against
  1.05 kB at 16 templates), probably because tomato25's records carry fewer alleles.
- **The highest window's peak rose from 77.4 GB to 81.6 GB** at a 65-GB budget, 48 threads (§3).
- **The estimate with the new constant lies 4 to 7% above every window's measured peak at 32
  templates** (85.1 against 81.6 GB at the highest window). With the old constant it lay 2 to 4%
  above. The old constant came out closer only because two errors cancelled: it undercounted the
  arrays by about 1.9 GB at the highest window, and the 16% allocator slack overcounts by about
  4 GB (next point).
- **The allocator slack is 8 to 13% on mimalloc**, as `pvc` runs it (freed memory returned at
  once), against the 16% `ALLOCATOR_SLACK` assumes. 16% still holds as an upper side: no window
  peaked above its estimate. Not changed here (§5).
- **Wall time: 12,381 s at 16 templates, 15,512 s at 32** (1.25 times) for the 7-Mb stretch.

## 2. Setup

**Data**: the kept spill slices of the 2,176-sample tomato25 run (written 2026-11-22), chromosome
1: the 40–47 Mb slice (825,782 entries) and the 44.0–45.5 Mb slice (130,402), with the run's
header and `parameters.toml`, all under `/media/tomato25_vcfs/pvc_work/refine_scale/` on kimura.

**Builds**: `examples/refine_replay.rs` at 126eaf48 (32 templates, nine rounds) and at 202e22ef
(16 templates, five rounds), release, built on kimura in a clone of their own
(`~/pop_var_caller-walkmem`). Two changes for this measurement only, not committed, the same patch
on both (`walkmem_32/measure.patch`):

- **The spill reader reads format 1.** The slices predate spill format 2 (23b61db6, 2026-12-01),
  which adds one byte an entry for flank-change records; neither build reads format 1 as it is.
  The patch skips that byte's read. It changes nothing that refinement sees: the slices hold no
  flank-change records, and the reader's own memory is a 16-MB buffer.
- **The stage's per-window debug line goes to stderr**, for the number of records each window
  walks.

**Allocator**: the replay runs on mimalloc, `pvc`'s, wrapped to count the bytes asked for
(`examples/common/window_memory.rs`; the glibc caveat of `refine_replay_tomato25_2026-11-25.md` no
longer applies). `MIMALLOC_PURGE_DELAY=0` in the environment, the setting `pvc` makes at start-up.

**Runs**: each a systemd user unit capped at `MemoryMax=118G`, one after the other, margins thinned
at 5 records a kb. Scripts and logs: `refine_scale/walkmem_32/` (`queue.sh`, `queue2.sh`,
`run_one.sh`; one directory a run).

**Per window, three figures** (as `refine_memory_overhead_2026-11-25.md` §2): *counted*, what the
window budget counts; *requested peak*, the most bytes the program held at once; *peak*, the
kernel's resident peak for the process (`VmHWM`, reset each window). Requested minus counted is
what the budget does not count; peak over requested is the allocator's slack.

## 3. The stretch at a 65-GB budget, 48 threads

Chromosome 1 at 40–47 Mb, windows planned by the budget as `pvc` plans them. GB are 10⁹ bytes.

| Window core (Mb) | Walked records | Counted | 16 templates: requested / peak | 32 templates: requested / peak |
|---|---|---|---|---|
| 40.00–41.10 | 144,361 | 63.04 | 67.74 / 73.39 | 70.98 / 78.61 |
| 41.10–42.10 | 136,056 / 136,600 | 64.32 / 64.50 | 70.18 / 77.10 | 73.49 / 80.83 |
| 42.10–42.70 | 124,378 / 124,317 | 63.08 / 63.07 | 68.54 / 75.08 | 71.66 / 77.63 |
| 42.70–43.35 | 126,702 / 126,916 | 62.99 / 63.05 | 69.03 / 75.41 | 72.12 / 78.41 |
| 43.35–44.05 | 132,306 / 132,198 | 64.78 / 64.77 | 70.66 / 76.32 | 73.77 / **81.59** |
| 44.05–45.75 | 162,032 / 162,005 | 64.10 / 64.09 | 68.60 / **77.43** | 72.35 / 81.05 |
| 45.75–47.00, with the last | 134,500 / 134,177 | 49.06 / 49.00 | 52.83 / 58.00 | 56.26 / 61.34 |
| **Whole run** | | | **77.43 GB, 12,381 s** | **81.59 GB, 15,512 s** |

Where the two builds differ in walked records or count (16 templates first), it is because the
phasing differs and with it the records joined to the last window. The windows are the same.

The systemd unit's own "memory peak" (110.8 and 118 GB) counts the page cache of the 43-GB slice
being read, which the kernel reclaims; neither run was short of memory.

On 2026-11-25 the same stretch ran in 5,087 s at 16 templates (f11e6897, glibc, no counting).
The 2.4 times longer run here was not looked into; the counting wrapper's shared counters,
updated on every allocation by 48 threads, are a likely part.

## 4. The walks' arrays, a walked record a thread

**Method** (`refine_memory_overhead_2026-11-25.md` §3): what the budget does not count is the
walks' arrays, which grow with the threads, plus a remainder that does not. Running the same
windows at two thread counts separates them: the difference, over the difference in threads and
the window's walked records, is the arrays' cost a walked record a thread.

The 44.0–45.5 Mb slice, every window fixed at a 500-kb core and 500-kb margins (so the windows are
the same whatever the build or threads), at 48 and at 24 threads. Requested minus counted, GB:

| Window | Walked records | 16 templates, 48 / 24 threads | Per record a thread | 32 templates, 48 / 24 | Per record a thread |
|---|---|---|---|---|---|
| 44.0–44.5 Mb | 57,638 | 1.82 / 0.62 | 867 bytes | 3.04 / 1.22 | 1,316 bytes |
| 44.5–45.0 Mb | 57,981 / 58,263 | 2.25 / 1.06 | 855 bytes | 3.69 / 1.75 | 1,387 bytes |

The second window's figures are the peak of the run's last two windows together (the replay
reports them as one); the third window counts 13.7 GB against the second's 20.7, so the peak is the
second's. The remainder, what the budget does not count less the arrays, is −0.6 to −0.1 GB in all
four: the budget counts slightly more than the window holds at its peak, as on the drawn cohort.

Each build wrote the same bytes at 48 and at 24 threads (16 templates `7c391e39…`, 32 templates
`b834ce35…`).

**The constant is set to 1,350 bytes**, the middle of 1,316 and 1,387. It is measured on
tomato25's allele mix; the drawn cohort, at 2.8 alleles a record, gave about 1.63 kB with 32
templates, so a cohort with more alleles a record holds more than the estimate says (about 264
bytes an allele: the shares of 32 templates and the background, 8 bytes each).

## 5. The estimate against what was measured

`peak = (counted + constant × 48 × walked records) × 1.16`, at each window of §3 with 32
templates:

| Window core (Mb) | Measured peak | Estimate, 1,050 | Estimate, 1,350 | 1,350 over measured |
|---|---|---|---|---|
| 40.00–41.10 | 78.61 | 81.6 | 84.0 | +7% |
| 41.10–42.10 | 80.83 | 82.8 | 85.1 | +5% |
| 42.10–42.70 | 77.63 | 80.4 | 82.5 | +6% |
| 42.70–43.35 | 78.41 | 80.6 | 82.7 | +5% |
| 43.35–44.05 | 81.59 | 82.9 | 85.1 | +4% |
| 44.05–45.75 | 81.05 | 83.8 | 86.5 | +7% |

Before calling, a 65-GB budget is estimated at 88.6 GB with the new constant (85.7 with the old),
9% above the highest window measured; it is an upper bound, since it takes the window to walk 65 GB
over 170 bytes a sample, 175,713 records, more than any window walked here.

**The allocator's slack**, peak over requested: 8.0 to 12.9% at 16 templates and 8.3 to 12.0% at
32, across the 12 windows of §3; 11 to 14% on the 500-kb windows of §4. `ALLOCATOR_SLACK` is 16%.
With the slack at 12% and the new constant, the estimates would lie 1 to 3% above the measured
peaks at 32 templates, and none below. That change is not made here: it moves every estimate down
by 3.4%, and the 8 to 13% is measured on one cohort at one thread count.

## 6. What changed on the branch

- `src/neighbour_evidence/peak.rs`: `WALK_BYTES_A_RECORD_A_THREAD` 1,050 → 1,350, its doc comment
  (this measurement, the 16-template figure, the drawn cohort's, 264 bytes an allele), the formula
  in the module comment, and a sentence on the slack measured here in `ALLOCATOR_SLACK`'s comment.
- `src/neighbour_evidence/peak/tests.rs`: the pinned numbers follow the constant. At tomato25's
  70-GB budget the estimate before calling is now 95.4 GB (was 92.3); at 80 GB, 109.1 GB, and the
  largest budget within 85% of 118 GB is 68 GiB (was 70); at 100 GB, 136.3 GB. The test against
  measured peaks, which pinned the glibc peaks at 16 templates (103.0 and 88.7 GB), now checks the
  32-template peaks of §3: the window estimates 0 to 8% above, the before-calling estimate 0 to 10%.
- `src/cli/calling_run/tests.rs`: the budget the warning suggests at 100 GB, 68 GiB.
- `doc/devel/ng/spec/neighbour_evidence_pass.md` §6: 1.05 → 1.35 kB.

Tests: `cargo test --lib neighbour_evidence::peak` (9 passed), `cargo test --lib cli::calling_run`
(20), `cargo test --lib neighbour_evidence::stage` (26), debug profile, in the container.
