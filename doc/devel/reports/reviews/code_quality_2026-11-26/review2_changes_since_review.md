# Correctness review of the code changed since the per-area review (2026-11-30)

## What was reviewed

The per-area reports in this directory read the tree at `f84129cf`. This review covers what
changed in `src/` from there to `ab1ccee6` (`main` and `code-quality` on 2026-11-30): 399
commits, 295 files.

Most of that range is the code-quality program's own packages (moves, splits, deletions and
the B-numbered fixes). Each was checked when it was made by its own tests and by the
output-identity gate, so this review did not re-read them line by line. It read in full the
changes that added behaviour:

| Change | Merge | Files |
|---|---|---|
| Issue 1: a length change beside a tract written on the tract (rules 1 and 2) | `3a2ad0db` | `locus_generation/tract_edge.rs`, `pileup/genome_walk.rs`, `locus_generation/mod.rs`, `ssr.rs` |
| A lone read whose split leaves a misread-looking base becomes a lower bound | `fe6ad227` | `tract_edge.rs`, `ssr.rs` |
| Duplication-filter fix; STR-edge fixes 2 and 3 | `6df0b732` | `run/cohort_merge/observation_cache.rs`, `window_coverage/accumulator.rs`, `run/psp_caller.rs`, `run/edge_deletion_gathering.rs`, `run/records.rs` |
| `--max-locus-span` at most 5,000 bases | `91137fb6`, `a00fad97` | `cli/parsers.rs`, `run/edge_deletion_gathering.rs`, `run/report.rs` |
| `call-from-psps --regions` takes whole psp regions | `caf5367e`, `671dbc2a` | `cli/call_from_psps.rs`, `cli/run_ground.rs`, `regions.rs`, `region_typing/mod.rs` |
| HipSTR region starts 1-based; merge regions cut by width | `59768285`, `5f3c4a02` | as named in the merges |
| Contamination's ancestry axes by a block Krylov method above 64 samples; similarity matrix built in parallel | `d589b239`, `2fae46a1` | `joint/linear_algebra.rs`, `joint/contamination.rs` |
| Beta-shape step halving; SQUAREM jump kept only if it does not lower the log-likelihood | `e8634420`, `33706860` | `joint/fit*.rs` |

Three helper agents read the second, fourth-to-sixth and seventh-to-eighth rows; their
findings are included below after I checked their citations.

## Summary

No change was found that gives a wrong call on the gate's data, and none that panics on valid
input. Two findings can change calls on valid input outside the gate's data, both in the
issue 1 rewrite; both have a proposed fix that moves none of the gate's 66 outputs, left for the
owner on branch `cq-review2-proposed`. One more is a design concern at one sample and three
reads a position, not shown end to end.

1. **Issue 1's rewrite is inactive on reads whose CIGAR uses `=` and `X`** (medium). Such
   reads — `pbmm2`'s default, `minimap2 --eqx` — keep the double count or the miss issue 1
   fixed.
2. **Two tracts exactly 15 bases apart can lose an insertion between them** (low). The
   SNP/indel path and the second tract's STR path rewrite one read differently, so neither
   counts the bases left between them.
3. **STR-edge fix 2 trusts a read-count ratio at any depth** (medium, unverified end to end). At
   three reads, one read of a deletion cut short inside the run is kept as SNP evidence.
4. Low: a Krylov shape that the solver's guard let through and then panicked on (fixed); stale
   or misplaced documentation (fixed); two user-doc gaps (proposed text, owner's voice).

## Findings

### 1. Medium — issue 1's rewrite never acts on `=`/`X` CIGARs

**Where.** `src/locus_generation/tract_edge.rs:180` (rule 1) and `:255` (rule 2) match only
`CigarOp::Match` blocks around the indel.

**Trace.** A read aligned with `=`/`X` operations writes case 1 of issue 1 as
`19= 2I 1= 1X 40=`: the mismatch the rule needs to move past is its own `X` operation, so the
block after the insertion is not one `M` and rule 1 returns at the pattern match. Rule 2 needs
`M` before the insertion and fails the same way. Left-alignment keeps `=`/`X` as they are
(`alignment/indel_norm.rs:83-84`), and no reader converts them. Both paths therefore skip the
read alike: no inconsistency between them, but the read keeps the alignment issue 1 was about,
with the extra units in the flank, called by the SNP/indel path or by both paths.

**Test.** `a_read_with_eq_and_x_operations_is_rewritten_as_its_m_spelling_is` fails on
`cq-review2` (committed `#[ignore]`d with the reason, `a2f382b2`).

**Consequence.** On `=`/`X` input — PacBio HiFi through `pbmm2`, or any `minimap2 --eqx`
run — issue 1 is not fixed. The gate holds no such input, so it cannot see this.

**Fix, owner decision** (`3c066255` on `cq-review2-proposed`). Judge a CIGAR holding `=`/`X`
by its `M` spelling (adjacent `M`, `=`, `X` merged), and keep the merged CIGAR only when a rule
changed it. Every downstream reader treats `M`, `=` and `X` alike (`cigar_cursor.rs`,
`decompose.rs`, `ssr/classify.rs`, `ssr/read_region.rs`). Gate: all 66 checksums match.
**Recommendation: take it.** It changes output only for `=`/`X` input, and there it makes the
output what the `M` spelling of the same alignment already gives.

### 2. Low — an insertion between two tracts 15 bases apart can be counted by neither path

**Where.** `src/locus_generation/tract_edge.rs:187-193`, and the claim at `:54-56` that the
reach is flank "which region typing keeps free of other repeat ground".

**The geometry.** Two STR segments are bundled when fewer than 15 bases separate them
(`segment_criteria.rs:1464`, strict `<`), so two separate tracts can stand exactly 15 bases
apart. An insertion anchored on the first tract's last base then crosses exactly
`EDGE_REACH_BP` = 15 bases to the second tract, and rule 1 of the second accepts it
(`crossed > EDGE_REACH_BP` is false). Its anchor is not one of the 15 flank bases but the base
before them — the first tract's.

**Trace.** The SNP/indel walk over the gap rewrites each read for both tracts, the first then
the second (`genome_walk.rs:1116-1125`); each tract's STR path rewrites it for its own tract
alone (`ssr.rs:887`). Take a read carrying `AC` plus 16 bases inserted on the first tract's
last base, with a SNP on the gap's last base:

- the walk: rule 2 of the first tract moves the `AC` inside it, and rule 1 of the second then
  moves the remaining 16 bases onto the second tract's first base:
  `20M 2I 17M 16I 24M`;
- the second tract's STR path: rule 1 judges the whole 18-base insertion, which it does not
  move: `22M 18I 39M`.

The walk drops an insertion anchored on its region's last base (`tract_edge.rs:204-207`), the
second tract's STR path sees the 16 bases outside its tract, and the first tract's STR path
gives them to the flank by the junction rule (their last base differs from the tract's). So
nobody counts them.

**Test.** `two_tracts_fifteen_bases_apart_leave_one_alignment_beside_the_second` fails on
`cq-review2` with exactly those two CIGARs (`#[ignore]`d, `a2f382b2`). The loss itself is
traced, not run end to end.

**How often.** Rarely: it needs two tracts exactly 15 bases apart and an insertion on the
first tract's edge that starts with its units and whose rest, shifted 15 bases, matches the
gap as well as the read does.

**Fix, owner decision** (`7ade34c8` on `cq-review2-proposed`). An insertion moves only when its
anchor is one of the 15 flank bases (at most 14 crossed); deletions are unchanged, because no
rule of the neighbouring tract touches a deletion. The reach test now pins 14 and 15 crossed
for an insertion. Gate: all 66 checksums match. **Recommendation: take it**; it also makes the
module doc's "the anchor must lie in the flank" (`:185`) true.

### 3. Medium, unverified end to end — STR-edge fix 2 decides on a read ratio at any depth

**Where.** `src/run/records.rs:332-341`, the closure `haplotype_of_its_own`, where fix 2
(`6df0b732`) added `allele.len() < bases.len() ||`.

**What changed.** When the longer allele is a deletion, a spelling's reads are now kept as a
haplotype of their own on read counts alone: `complete_reads[spelling] * 2 >=
complete_reads[longer]`, pooled over the cohort. The comment's case is HG002 chr10:28,797,709,
7 reads against 9.

**At the low end of the range.** One sample, homozygous for a deletion that slides along a
one-base run, three reads, one of which stopped inside the run and so spells the SNP that joins
the flank to the run. The counts are 1 against 2, and 1 × 2 ≥ 2, so that read is kept as SNP
evidence; before fix 2 it was re-read as the deletion. The code's own figure for reads cut
short is about a third of a deletion's carriers (34 of 107 at HG003 chr15:96,140,584), so three
reads hold at least one such read about 2 times in 3. With many samples the pooled counts
behave as the comment assumes.

**Status.** Traced by a helper agent and re-read by me; not run end to end, so whether the one
read produces a SNP call at 3× is not shown. **Recommendation:** ask for a floor on the
deletion's pooled complete reads (for example 6) before the ratio is trusted, with a test of
counts 1 and 2. Owner decision; nothing committed.

### 4. Low — the Krylov solver's guard admitted a shape it panicked on (fixed)

**Where.** `src/parameter_estimation/joint/linear_algebra.rs`, the assert at the top of
`leading_eigenpairs`.

**Trace.** The guard checked `wanted ≤ block ≤ kept`, `depth ≥ 1` and
`kept + depth × block < n`, but not `depth × block ≥ kept`. The first restart has no kept
vectors, so its basis is `depth × block` wide, and taking `kept` of them slices past the end:
block 8, depth 1, kept 16, n 30 passes the guard and panics on the slice. The shape the caller
uses, (8, 6, 16), and every shape derived from it satisfy the bound, so nothing reaches this
today.

**Fixed** in `1d16001e`: the guard and its doc include the bound, and a `should_panic` test
pins the named refusal.

### 5. Low — documentation that said something the code does not (fixed)

- `src/regions.rs`: `RegionSet`'s doc comment had been left above `BedLine` when `BedLine` was
  inserted, so rustdoc showed it on the wrong type and none on `RegionSet`. Moved back
  (`c5e893d8`).
- `doc/devel/ng/spec/cohort_merge.md`: after the default building-region width went from 20 to
  500 bases, the next sentence still said the regions in flight cover "a few hundred bases"; at
  16 regions of 500 they cover 8,000. Corrected (`c5e893d8`).
- `src/parameter_estimation/joint/contamination.rs`, the doc of `fitted_lines`: said a sample's
  coordinates are "one of the things maximised over"; the module doc says they are taken as
  read, which is what `fit_alpha` does since 2026-11-28. Corrected (this branch).

### 6. Low — user documentation, proposed text only (`doc/user` is in the owner's voice)

- `doc/user/calling.md`, "Splitting can change some calls", names two steps that look beyond
  the locus. A third case is recorded in `doc/devel/ng/impl_plan/call_from_psps_regions.md`:
  when the psps were written over several regions of one chromosome, a phase set, or an STR
  record widened over its flank, can link two regions, and jobs that each call one region split
  that link. Proposed bullet: "when the psps were written over several regions of one
  chromosome, a phase set, or a repeat call stretched over its flank, that links two
  neighbouring regions is split between the commands that call them."
- `call-from-psps --regions` refuses the very BED given to `generate-psps --regions` when two of
  its lines overlap or touch, because the psp header stores them merged
  (`cli/run_ground.rs`, test
  `a_line_that_is_part_of_a_psp_region_is_refused_with_the_line_to_write`). The refusal names
  the line to write instead, but only `--help` says lines are merged; `calling.md` and
  `options.md` could say it too.

## Tests added (no output change)

- `observation_cache.rs`, `a_record_in_a_narrow_gap_of_the_measured_ground_closes_no_window`
  (`93e3fd10`): the duplication-filter fix closes windows only when no measured ground is left on
  the contig, and only the closing branch had a test. Forcing it to close always makes the new
  test fail.
- `linear_algebra.rs` / `contamination.rs` (`1d16001e`): at 64 samples the axes are the dense
  solve's bit for bit; at 65, the first cohort on the Krylov path, the leverage matches the dense
  solve's to 1e-9; at 80 samples a zero and a rank-one similarity matrix give four orthonormal,
  finite axes.

## Checked and found correct

- **Rule 1 and rule 2 arithmetic** (`tract_edge.rs`): the crossed-base count, the read and
  reference slices compared, the junction check on the moved insertion's last base, the
  deletion fitting inside the tract, rule 2's cap on moved units (one inserted base left, units
  strictly inside the tract, an aligned base before them), and the reference span kept. Both
  grounds cover the 15 bases before the tract and the whole tract (`ssr.rs:189`,
  `genome_walk.rs:1085`), and both paths pass the same segment bounds and period.
- **The walk's tracts are reset per region** (`genome_walk.rs:1025-1028`), resolved at the one
  admission path (`:437-439`), and a tract this run does not call is left out on both sides
  (`locus_generation/mod.rs:1561-1566`); psp generation and direct calling both set the called
  ground (`gatherer.rs:501`, `walker.rs:193`).
- **The lone-misread rule** (`ssr.rs`): the read index refers to the same capped read list the
  classification walks; two or more such reads change nothing, as documented; a partial read or
  one with a flank deletion is left alone.
- **Duplication-filter fix**: the binary search over measured ground, closing at the stream's
  end, and both psp calling paths passing the measured ground; results do not depend on thread
  count or round size.
- **STR-edge fix 3**: the new tie-break keeps the old ranks and is deterministic.
- **`--max-locus-span`**: a 5,000-base record is built at bound 5,000; the parser refuses
  values above it, including `u64::MAX`; the compile-time assert ties the constant to the
  default.
- **`call-from-psps --regions`**: lines outside the psps, bridging two psp regions, on contigs
  absent from them, or past a contig's end are each refused or clipped as documented; line order
  and duplicates do not matter; a subset run cuts the same building regions the full run cuts.
- **HipSTR regions**: start + 1 with the end unchanged gives HipSTR's 1-based inclusive form.
- **Krylov axes**: a sign or rotation of the axes cannot change output (leverage and the fitted
  lines are invariant under an orthonormal change of basis within the span); no off-by-one at
  64/65 samples; results do not depend on thread count; 3,000 and 5,000 unstructured samples
  converge in 18 and 24 restarts against a limit of 500.
- **Parallel similarity matrix**: each entry is summed in the serial loop's order, so it is
  bit-identical at any thread count.
- **Shape step halving and SQUAREM**: both loops terminate; over 7,040 start/target pairs from
  real Beta distributions no halving froze the shapes.
