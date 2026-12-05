# Code review: the read-misplacement term (branch `dvgap-misplace`), 2026-12-05

*Area `fix1_misplace` of the 2026-12-05 review round. Scope: `git diff ef721367 05942285` — `src/read/misplacement.rs`
(new), its wiring in `src/locus_generation/pileup/generator.rs`, the `PVC_MIN_MAPQ` switch in `src/read/filtering.rs`,
and the re-recorded checksums in `src/cli/cross_platform_digests.rs`. Read against the branch report
`doc/devel/reports/reviews/dv_gap_dvgap-misplace_2026-12-04.md`. Line numbers are at 05942285. Tests that confirm
findings are in the review worktree `/Users/jose/devel/pop_var_caller-review-fix1_misplace`, module
`read::misplacement::review_tests` (appended after line 703; not committed).*

## Summary

**The maths is right as written and every constant except one has its source stated; the term is deterministic
across thread counts and, as far as can be checked on one machine, across platforms. Two defects change answers:
a read straddling the start of a generic segment is charged from columns that are missing most of their reads,
and a read with several hundred unexplained differences is charged nothing at all.** Neither is large on the
30x short-read data the branch was measured on; both are confirmed by failing tests. The look-ahead itself has no
unit tests. The +230 MB seen on the whole genome is not explained by this code: at its 20,000-read cap one
look-ahead holds about 17 MB beyond the reads, and a run has one per sample (two in psp mode).

| severity | finding | where | confirmed |
|---|---|---|---|
| Major | A read straddling a generic segment's first base is charged from truncated columns | `generator.rs:716`, `:745` | failing test |
| Major | More than ~210 unexplained differences overflow `exp`; the NaN is dropped by `max`, so the read is not charged | `misplacement.rs:150`, `:136`, `:472` | failing test |
| Major | The look-ahead (hold, release, forget, the hold cap) has no unit test | `misplacement.rs:280–536` | — |
| Major | Before adoption: two env switches, five unused rules, a second form, checksums recorded on macOS only | see §Adoption | — |
| Minor | MAPQ is multiplied by the mismatch likelihood ratio, though MAPQ already conditions on the mismatches | `misplacement.rs:142–150` | question |
| Minor | The column test is diploid and uses a fixed θ = 1e-3, not the run's ploidy or heterozygosity | `misplacement.rs:71`, `:542–551` | — |
| Minor | Spare buffers and the queue's capacity are never shrunk; at a deep pileup they stay until the chromosome ends | `misplacement.rs:290`, `:308–313`, `:475` | measured |
| Minor | `PVC_MIN_MAPQ` silently ignores a value it cannot parse; `PVC_MISPLACE` panics | `filtering.rs:100–108` | — |
| Minor | `PLACED_ERROR` must equal `DEFAULT_ERROR_RATE` and nothing checks it | `misplacement.rs:66` | — |
| Nit | duplicate binomial-tail code; broken doc link; `BALANCED_SHARE` written out untied | `:570–639`, `:68`, `:555` | — |

## Answers to the five questions

### 1. Is the maths right, and are its numbers' sources stated?

**The formula matches the module doc and the report.** `odds` (`misplacement.rs:139–151`) computes
`(10^(−MAPQ/10) + π) · exp(k·ln((X+e)/e) + (L−k)·ln((1−X−e)/(1−e)))`, and `ln_misplaced` returns `ln(odds/(1+odds))`.
Checked by hand: a 150-base read with no difference has `LR = 0.96997^150 ≈ 0.0104`, so at MAPQ 60 its odds are
1.05 in a million, just above the aligner's 1 in a million; it is charged at most that, far below any base error.
Because `release` keeps `max(mq_log_err, ln m)` (`:472`), a clean read is never charged *less* than its MAPQ says —
the "evidence against misplacement" can only fail to raise the charge, never lower it. That is the safe direction.

**Sources:** `X = 0.03` (segdup identity, stated, with the 1% and 5% runs cited), `π = 1e-4` (the toy's value, bounded
by GIAB's 19 Mb of collapsed duplications), `e = 0.001` (`DEFAULT_ERROR_RATE`), `θ = 1e-3` (the species fallback), the
quality floor 20 (the analysis's own) — all stated in doc comments. **`MAX_HELD_READS = 20_000` (`:75`) has no source
or measurement**: nothing says why 20,000 and not the walker's own ceiling of 32,768 (`DEFAULT_MAX_ACTIVE_READS`).

Two things in the maths are open; see the Major finding on overflow and the Minor on MAPQ.

**The weighting by "chance a column could have confirmed a heterozygote" is not monotone in depth.** From
`column_calls_variant`: at 1 read the read's own difference is a call (het −7.60 against hom-ref −8.01 in natural
log), so the chance is 1 in 2; at 2 reads one alternative read is not a call and two are, so 1 in 4; at 3 reads 1 in 2;
at 4 reads 11 in 16. Two consequences, both acceptable but worth one sentence in the doc: a column covered once
explains every difference in it (the read explains itself), so at about 1x the term is inert — the right degradation;
and a column of 2 counts half as much as a column of 1.

### 2. Deterministic across thread counts and platforms?

**Across thread counts: yes.** One look-ahead per sample's generic generator (`run/callers.rs:460–470` builds one
generator set per walker), fed that sample's reads in stream order; its sums run in a fixed order over `Vec`s and a
`BTreeMap`. The segments it resets at are the run's typed segments, which "never cut" and do not depend on
`--threads` (`run/segments.rs:164`); the thread-dependent width in `cli/calling_run.rs:748` is the merge's building
region, which does not reach `move_to_region`. Run in the review worktree, all three pass:
`the_record_path_is_byte_identical_at_every_thread_count`, `a_cohort_of_one_sample_is_byte_identical_at_every_thread_count`,
`the_tract_path_is_byte_identical_at_every_thread_count`. Their fixtures are 100-base contigs, so they exercise the
code path but not a straddling read with differences.

**Across platforms: every transcendental call goes through `crate::float`** (`ln`, `exp`, `powf`, and the
`confirmation_chance` tables built with them); `round`, `max` and the comparisons are exact. The checksums were
re-recorded on macOS arm64 only (`cross_platform_digests.rs:772`, `:1190`); the five `cross_platform_digests` tests
pass on macOS in the review worktree. **Linux has not been checked** — that is the one outstanding piece of
evidence, and the branch report says so.

### 3. What could explain +230 MB on the whole genome?

**Nothing in this code grows with threads or region length, and what grows with depth is capped at about 17 MB per
look-ahead beyond the reads it holds.** Measured in `review_bytes_held_per_read_at_the_cap` (20,001 reads of 100
bases, three differences each):

- the look-ahead's own vectors (`covered`, one `u32` per compared base, and `differences`): 10.9 MB, 544 bytes a read;
- the queue's slots: 5.8 MB (`HeldRead` is 176 bytes, `PreparedRead` 128);
- the reads' own bases and qualities: 4.2 MB, reads the walker would otherwise hold at a different moment.

For 148-base reads `covered` grows to a 256-entry capacity, so about 1.1 KB a read: roughly 30 MB at the cap. The
window otherwise spans one read (`oldest_is_ready`, `:323–333`; `forget_before`, `:487–503`), so a long region costs
nothing extra. Instances: one per sample in direct mode; in psp mode a second for the census's flank walk
(`run/gatherer.rs:543`). **So one sample cannot reach +230 MB through the look-ahead.** The look-ahead does hold up to
20,001 reads *on top of* the walker's 32,768 in a pileup deep enough to fill both, so a collapsed satellite under
`--call-satellites` costs one look-ahead's worth more — tens of MB, not hundreds.

*Needs verification*, in order: rerun the genome with `PVC_MISPLACE=off` and on from the same build, logging peak per
chromosome, to find where the peak is reached and whether the difference survives a second run (the 1.5 Mb test went
the other way by 40 MB, which sizes the noise); then the repo's `tools/counting_allocator` on that chromosome.

**At many samples the cap matters more:** each sample's look-ahead keeps its high-water buffers until its chromosome
ends (Minor finding below), so in a region deep in every sample the extra is the per-sample figure times the cohort.

### 4. One sample, 3x, many samples

- **One sample:** works as designed; needs no cohort.
- **About 1x:** inert, because a lone read explains its own differences (above). That is the honest answer for the
  thinnest case.
- **3x:** each unexplained difference counts one half. Worked example of the risk the report names: a correctly
  placed read from a heterozygous haplotype 3% divergent from the reference has about 4.5 real differences; about a
  quarter of its columns show it alone among 3 reads and are not called, so `k ≈ 0.6`, `L ≈ 67`, `LR ≈ 1.5`. At MAPQ 60
  that is a charge of 1.5 in 10,000 (below a Q30 base); at MAPQ 30 about 1.6 in 1,000 (about Q28). So the bias against
  divergent heterozygous haplotypes at 3x is small. The tomato figures (heterozygous calls −3 in 100) agree.
- **Many samples: "the sample's own column" generalises only as itself.** Each sample's psp is built alone, so a
  variant 60 of 63 accessions carry does not explain it in the 63rd. That is a limitation the branch states, not a
  defect, and it cannot change without a pass that sees the cohort.

### 5. The env switches

**Both are read once** (`OnceLock` in `model_from_env`, `misplacement.rs:165`, and `min_mapq_in_force`,
`filtering.rs:101`). `model_from_env` is consulted at each chromosome change per sample (`generator.rs:1415`), which
costs an atomic load. What must go before adoption is listed below.

## Findings

### Major

- `src/locus_generation/pileup/generator.rs:716` (with `:745`) — **[Major] A read straddling the start of a generic
  segment is charged from columns missing most of their reads**
- **Confidence:** High (confirmed by a failing test).
- **Problem:** `query` widens a segment only on the right (`start: segment.start`, `:745`), and `move_to_region`
  resets the look-ahead (`:716`). So in a segment starting at position *p*, a read covering *p* from the left has its
  columns before *p* filled only by the other reads that also reach *p*; every read that ends before *p* is missing.
  Its differences there are judged by a column of a few reads, and its compared bases are weighted by the wrong depth.
  Test `review_a_straddling_read_is_charged_the_same_whichever_segment_streams_it`: four reads at 1–100 (two carry a
  variant at 60), read `s` at 51–150 carrying it, MAPQ 30, base quality 30. In one stream `s` is charged its MAPQ error,
  ln = −6.908 (1 in 1,000); when its segment starts at 101 it is charged −6.710 (1.22 in 1,000), above its Q30 base
  error, so the minted error changes:
  ```
  s's ln error: -6.907755278982139 in one stream, -6.7097995771819905 when its segment starts at 101
  ```
- **Why it matters:** every generic segment that follows an STR segment starts this way, which in a human catalog
  is every few kilobases, and so does a `--regions` start. The answer at a position then depends on where the
  segmentation fell, which is the property `two_adjacent_regions_concatenate_into_the_single_region_walk` pins (its
  fixture has no differences, so it still passes). Deterministic, but wrong evidence at every boundary.
- **Suggested fix:** feed the look-ahead the reads to the left too. Either (a) widen the cursor's query left by
  `max_record_span` for the look-ahead only, and have the look-ahead *drop* — not release — reads ending before
  `segment.start` once their columns are counted; or (b) do not reset the look-ahead when the next segment starts at
  or after the previous one's start (the cursor's own forget rule, `read/input/cursor.rs:543–560`), keeping its columns
  across the join. (b) is smaller but helps only adjacent generic segments in one walk; (a) covers every start. Add the
  review test to the module.

- `src/read/misplacement.rs:150` (with `:136`, `:472`) — **[Major] Several hundred unexplained differences overflow,
  and the read is then charged nothing**
- **Confidence:** High (confirmed by a failing test).
- **Problem:** `odds` returns `prior * float::exp(ln_lr)`; `exp` overflows above 709, `inf / (1 + inf)` is NaN, and
  `read.mq_log_err.max(NaN)` returns `mq_log_err`. With the binomial form, `ln_lr ≈ 0.073·L` for a 3%-divergent copy,
  so overflow starts at reads of about 9,700 bases; at the 10% mismatch ceiling (`DEFAULT_MAX_READ_MISMATCH_FRACTION`)
  at about 2,200 bases. Test `review_a_long_misplaced_read_is_charged_not_forgiven`:
  ```
  20 differences: -397.26334398307347; 450 differences: NaN
  ```
  Under `weighted` the NaN weight also poisons the window's weighted tallies (`:417`, `:422`).
- **Why it matters:** the reads most certainly misplaced get no charge. Not reachable with 148-base reads; reachable
  with long reads, which a general caller should not mishandle silently.
- **Suggested fix:** stay in log space.
  ```rust
  pub fn ln_misplaced(&self, mapq: u8, k: f64, counted: f64) -> f64 {
      let ln_odds = self.ln_odds(mapq, k, counted); // ln(prior) + ln_lr, no exp
      // ln(o / (1 + o)) = −ln(1 + e^(−ln o))
      if ln_odds > 0.0 { -float::ln_1p(float::exp(-ln_odds)) } else { ln_odds - float::ln_1p(float::exp(ln_odds)) }
  }
  ```

- `src/read/misplacement.rs:280–536` — **[Major] The look-ahead has no unit test**
- **Confidence:** High.
- **Problem:** the five tests (`:655–702`) cover the odds, the column test, the confirmation chance and the parser.
  Nothing tests that reads come out in the order they went in, that a read is released only once no later read can
  cover its columns, that `forget_before` keeps the columns the next held read needs, what the hold cap releases, or
  that `explained` counts a read's own difference.
- **Why it matters:** each of those, broken, changes charges without a panic; the digests would move, but a digest
  move is what this branch re-records.
- **Suggested fix:** tests over a hand-built stream (the review module's `read` and `charges` helpers are a start):
  order preserved; a read held until a read starts past its end; columns intact for the next read after a release;
  at `MAX_HELD_READS + 1` the oldest goes and its charge uses what was there; a difference shown by 3 of 30 reads is
  explained and by 1 of 30 is not.

- **[Major] What must go or be settled before adoption**
- **Confidence:** High.
- **Problem / fix**, one item each:
  1. `PVC_MISPLACE` (`misplacement.rs:164–183`): replace by the constant `DEFAULT_MODEL`, and delete `parse_model`,
     `Form::PerMismatch`, the rules `SecondRead`, `ColumnCall`, `WeightedColumnCall`, `BalancedColumnCall`,
     `Nothing`, `count_indels`, `balanced_confirmation_chance` and `BALANCED_SHARE` — reachable only through the switch.
     The `Depth::weighted` tally and the per-read weight computed in `hold` (`:397–402`, an `exp` per read) serve only
     `weighted` and go with it.
  2. `PVC_MIN_MAPQ` (`filtering.rs:96–108`): the report recommends against fix 4; delete it. While it exists,
     `ReadFilterConfig::default()` depends on the environment, and `filtering.rs:450` fails under `PVC_MIN_MAPQ=1`.
  3. The test at `generator.rs:3791` that allows 2 or 3 pulls by the environment: with the switch gone, assert 3.
  4. The checksums at `cross_platform_digests.rs:775`, `:1001`, `:1192`, `:1436`: confirm on Linux.
  5. Provenance: while the switch exists, a psp written with it off and one written with it on carry different
     errors and nothing records which. Gone with item 1.

### Minor

- `src/read/misplacement.rs:142–150` — **[Minor] MAPQ is multiplied by the mismatch ratio, though MAPQ already
  accounts for the mismatches** — **Confidence:** Medium. **Problem:** an aligner's MAPQ is a posterior given the
  read's sequence; the read's mismatches are what made the alternative placement score lower. Multiplying
  `10^(−MAPQ/10)` by `LR(k)` counts them again; only the `π` part is a prior that `LR(k)` should update. Measured
  outcomes are good, so this is a question of stating the assumption. **Suggested fix:** either write in the module doc
  that MAPQ is treated as a prior because it is too confident in segdups (the median-32 figure from REPORT.md §4.1 is
  the evidence), or test `odds = 10^(−MAPQ/10) + π·LR(k)` on chromosome 20 at 30x and 10x.

- `src/read/misplacement.rs:71`, `:542–551` — **[Minor] The column test is diploid with θ = 1e-3, whatever the run
  says** — **Confidence:** High. **Problem:** `column_calls_variant` scores a heterozygote as `0.5^depth` and uses
  `COLUMN_HETEROZYGOSITY`, not the run's ploidy or its expected heterozygosity. In a tetraploid, a simplex variant at
  3x shows in one read of three far more often than the chance table assumes; in a species with θ = 1e-2 a column calls
  fewer variants than it should. **Suggested fix:** pass ploidy and heterozygosity into `MisplacementModel` from the
  generator's config, or state the limit in the doc and the report's risks.

- `src/read/misplacement.rs:290`, `:308–313`, `:475` — **[Minor] Buffers kept at their high-water mark** —
  **Confidence:** High (measured). **Problem:** `release` pushes each read's emptied buffers onto `spare`, and `reset`
  clears neither `spare` nor the queue's capacity. After one 20,001-read pileup, 10.9 MB of spare buffers and 5.8 MB
  of queue slots stay until the chromosome's walk ends (`review_bytes_held_per_read_at_the_cap`: "after release and
  reset: 20001 spare buffer pairs, 10880544 B; held slots kept 5767168 B"). Per sample, so it scales with the cohort
  in a region deep in every sample. **Suggested fix:** in `reset`, `spare.truncate(64)` and `held.shrink_to(64)`;
  or keep `spare` no longer than `held.len()` plus a small constant.

- `src/read/filtering.rs:100–108` — **[Minor] `PVC_MIN_MAPQ=abc` runs at MAPQ 20 without a word**, where
  `PVC_MISPLACE` panics on a typo by design (`misplacement.rs:160–162`). Moot if the switch is deleted.

- `src/read/misplacement.rs:66` — **[Minor] `PLACED_ERROR` is a copy of `DEFAULT_ERROR_RATE` with nothing tying
  them.** The cycle argument holds for non-test code; a test in `parameter_estimation` can assert
  `read::misplacement::PLACED_ERROR == DEFAULT_ERROR_RATE`.

### Nits

- `confirmation_chance` (`:608–639`) repeats `chance_from`'s body (`:570–602`); call `chance_from(&TABLE, depth,
  column_calls_variant)` with a 64-entry table, or delete the balanced variant with the switch.
- `[Diversity::SPECIES_FALLBACK](crate::types::Diversity::SPECIES_FALLBACK)` (`:68–69`) names a type that does not
  exist; it is `ExpectedHeterozygosity::SPECIES_FALLBACK` (`types.rs:913`). `MAX_CHARGED_ERROR` (`:36`) links to
  `calling::likelihood`, not `calling::likelihood::generic::MAX_CHARGED_ERROR`.
- `BALANCED_SHARE` (`:555`) is `ln(4/3)/ln 2` written out with no test tying it to `float::ln`; goes with the switch.
- On a stream error, `next` still releases the held reads before returning `None` (`generator.rs:605–612`: `None` from `next_prepared` sets `prepared_ended`, and the held reads drain first), so the
  walk emits loci after the error was latched. The error is still reported and is terminal, so no answer changes.

## Out of scope

None found.

## Overall view

The design is sound and the code is tidy: a one-read-length look-ahead that touches only the field the generic mint
already reads, with portable maths and no format change. It is an experiment's code, not yet an adoption's: the switch
and five unused variants are in, the look-ahead is untested, and the Linux checksums are unconfirmed. The two
answer-changing defects are small on 30x short reads, but one sits at every segment boundary. Fix those two, add the
look-ahead's tests, strip the switches, and it is ready for its genome run. The +230 MB needs a measurement, not a code
change from this module.
