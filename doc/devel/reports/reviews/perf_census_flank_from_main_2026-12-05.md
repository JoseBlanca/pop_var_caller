# Performance: the census's flank bases walked by the main walk
**Date:** 2026-12-05
**Branch:** `flank-from-main`, from `perf-psp` at f87cf6cd
**Scope:** `pvc generate-psps` — the census's walk over the bases beside each repeat
**Output:** byte-identical (the oracle's 66 checksums; the chromosome 20 psp bodies, BAM and CRAM)
**Recommendation:** merge. The gain is smaller than the profile promised — about 2 instructions in
100 for generate-psps on chromosome 20 BAM, 30 MB less memory dirtied there, and an eighth of the
tomato16 walk's memory — but it changes no output, and it puts the flank bases on the read stream
where a cache of prepared reads will reach them. The cost is about 1 instruction in 750 more in
call-from-alignments, which runs none of the new code (section 4).

---

## Summary

**What the census needs from the bases beside a repeat.** Calling reads each repeat through a
window that reaches up to six bases into the sequence on either side, so those bases belong to the
repeat's region and the generic walk never writes them to the psp. The census still counts them as
ordinary sequence, because they anchor the SNP/indel fit's class of mismapped reads
(`fit_pass_count_regression_2026-12-03.md`). Until now `generate-psps` walked them a second time:
a separate walk over about 90,000 regions of at most six bases on HG002 chromosome 20, with its own
cursor, its own read preparation and its own misplacement look-ahead, over the same files.

**What changed.** The main walk's generic generator now walks those regions too, in a mode whose
loci go to the census and nowhere else. The second walk, and its cursor, are gone.

Whole chromosome 20, HG002 at 30 reads a position, `perf-psp` (base) against this branch, two runs
each of base and the first build, interleaved, and one of the final build (BAM only; it differs
from the first only in code direct mode runs):

| run | input | instructions | wall | peak footprint | max resident |
|---|---|---|---|---|---|
| generate-psps | BAM | 3,336 G → 3,274–3,276 G (−1.9%) | see below | 296–302 → 272–285 MB | 450–486 → 417–440 MB |
| generate-psps | CRAM | 3,820 G → 3,779 G (−1.1%) | 129.0 → 115.1–116.4 s (−10%) | 374–399 → 358–369 MB | 518–524 → 501 MB |
| call-from-alignments, 4 threads | BAM | 2,370.7 G → 2,373.9 G (+0.13%) | within noise | 138 MB, unchanged | 185 MB, unchanged |

**Wall time on BAM could not be measured**: other sessions were compiling and measuring on the
laptop throughout, and two runs of the *same* base binary took 127 s and 207 s (this branch: 146,
152 and 120 s). Instructions are the measure here; two runs of one binary agree to about 1 in 1,000
(3,334.4 G and 3,338.1 G). The CRAM rows ran in a quieter stretch and their wall times repeat to a
second.

*Peak footprint* is the memory the process dirtied, as macOS counts it; *max resident* adds pages
merely touched. The 30 MB less dirtied memory on BAM is the second cursor's held reads.

The oracle's psp steps, against `perf-psp`'s own final check (fastest of three passes each, 4
threads):

| step | samples, depth | instructions | memory |
|---|---|---|---|
| tomato16 generate-psps | 16 at about 11× | 79.50 → 79.08 G (−0.5%) | 289.5 → 255.1 MB (−12%) |
| tomato315 generate-psps | 315 at about 3× | 142.05 → 140.17 G (−1.3%) | 59.8 → 57.1 MB |
| hg002 generate-psps | 1 at about 290× | 322.20 → 321.03 G (−0.4%) | 279.4 → 278.9 MB |
| tomato3x generate-psps, CRAM | 1 at about 3× | 38.51 → 38.48 G | 244.7 → 239.5 MB |
| tomato3x generate-psps, BAM | 1 at about 3× | 35.37 → 35.31 G | 71.7 → 68.3 MB |

Every other oracle step does not walk a census and kept its instruction count to within 1 in
1,000.

## 1. Why the gain is smaller than the profile suggested

The performance review (`perf_psp_2026-12-05.md`, idea L2) measured the flank walk at 23% of the
walking thread's samples while covering 1.7% of the bases. Sharing the main walk's cursor removes
only part of that, because most of the cost is per *region*, not per *cursor*. A sampling profile
of this branch on chromosome 20 BAM (60 s, 20 s in) puts everything under the census-only regions
at **6,142 of 39,136 walking-thread samples, 15.7%**. Of those:

| what | samples | share of the census-only regions |
|---|---|---|
| read preparation (`prepare`), almost all the repeat-shift check | 1,902 | 31% |
| preparing the reads left of the region for the look-ahead (`add_context`) | 676 | 11% |
| the walker's columns (`try_ordinary_column`, CIGAR events, record work) | about 1,500 | about 25% |
| the misplacement comparison (`compare`, `add_columns`) | 675 | 11% |
| the cursor serving reads and finding the first one (`next_read`, `first_position_before`) | 317 | 5% |

What went is the second cursor's decoding of each record and the copies it made: in the base
profile `next_filtered_read` alone was a fifth of the flank walk. What stays is that each flank
region still re-prepares and re-judges the 30 to 60 reads around it, which the main walk prepared
moments before for the generic region beside it. Those rows are 42% of the census-only cost, about
6.6% of the walking thread.

**That remainder is what a cache of prepared reads removes**, and the census-only regions are now
on the same read stream, so such a cache would reach them with no further change here. The cache is
being built on a separate branch (`pop_var_caller-read-cache`). Before this branch it could not
have helped the flank walk: the flank walk had a stream of its own.

## 2. How it works, and why the output is unchanged

Three properties together make the output identical. Each is in the code and the last two are
tested.

**The census sees the loci in the same order.** The gatherer used to hand the census each flank
locus just before the first main-walk locus starting after it. It still does, by the same rule;
what changed is where the flank loci come from.
`SampleLocusObservationsIterator::with_census_only_regions` walks every flank starting at or
before a region's last base *before* that region begins, and keeps their loci aside. So a flank
locus is always waiting by the time a main locus that should follow it is yielded. Order matters
because the census adds floating-point error totals per read group as loci arrive.

**The flank loci are the ones the second walk produced.** A generic region's loci depend only on
the region and the reads the cursor serves for it: every region resets the walker, the look-ahead
and the reads left of the segment, and the cursor's forget rule serves a region the same reads
whatever was asked before (`AlignmentCursor::move_to_region`). Flanks are queried in start order
among the generic regions, so the cursor reuses what it holds rather than seeking back. The flank
regions are begun without the junction claim, as they were in the second walk, where no region ever
followed repeat ground.

**The main walk's records are the ones it produced before.** One thing carries from a generic
region to the next: the chain-id allocator, whose next id becomes each record's `chain_id_base` and
whose ids appear in the observations. `PileupGenerator::begin_census_only_segment` records what the
allocator keeps between regions (next id, counters, the high-water warning) when the region opens
and puts it back when it ends (`ChainIdAllocator::kept_across_regions`). It also folds nothing of
the region into the generator's counts or the run's `LocusCounts`. The new test
`a_census_only_region_leaves_no_trace_in_the_regions_after_it` walks two regions with and without a
census-only region between them and compares the second region's loci, chain ids and counts, and
compares the census-only loci with a separate generator's.

**The one trace left** is in the read-filter tallies of the shared cursor: a read that only a
flank's query reaches — beyond the last generic region of an analysed stretch — is now decoded and
counted by that cursor. `generate-psps` reports no read-filter tallies (only direct mode does, and
direct mode walks no census), so nothing written changes; the stderr reports of the two binaries
are identical.

## 3. Verification

- `scripts/code_quality_oracle.sh --identity`: all 66 checksums match the baseline, for the first
  build and again for the final one.
- The full oracle (three passes): outputs identical. It flagged tomato16 call-from-psps (+7.2% wall)
  and call-refined (+5.0%) as slower; both are steps this branch does not touch, their instruction
  counts are unchanged (20.84 G against 20.82 G, 34.97 G against 34.97 G), and the laptop was shared
  with other sessions' builds during the run.
- Chromosome 20 psp bodies (everything after the header) are identical between the two binaries:
  BAM `360c7293…`, CRAM `9d56216f…`, in all four runs each.
- `cargo test --lib --tests`: 5,445 passed, the new test among them, on both commits.
- `cargo clippy --lib --tests`: no new warnings.

## 4. call-from-alignments

Direct mode builds no census, so this branch changes nothing it runs, and its VCFs are identical
(`a37d8e07…`, BAM and CRAM, both binaries). Its instruction count is not quite unchanged.
Chromosome 20 at 4 threads:

| input | base | this branch | wall | peak footprint |
|---|---|---|---|---|
| BAM | 2,370.7 G (two runs, equal to 0.1 G) | 2,373.9 G (+0.13%) | 100.7–109.2 → 102.1–108.9 s | 138–139 MB, unchanged |
| CRAM | 2,874.0 G | 2,878.5 G (+0.16%, first build) | 104.5 → 106.3 s | 201 MB, unchanged |

**About 3 G more instructions, 1 in 750, in code this branch does not run.** Instruction counts
of one binary repeat to a tenth of a gigainstruction here, so the difference is real, but it is not
the new logic: direct mode never begins a census-only region, and the one per-locus test the first
build added was 1.3 G of the 4.5 G that build showed; moving it onto the rare branch (a record
anchored outside its region) took it back. Marking the new walk-the-flanks step `#[inline(never)]`
changed nothing (2,375.2 G both ways). What is left is how the whole-program optimiser lays out the
generic walk with one more field and one more branch in it. The oracle's direct-mode steps show the
same order: tomato1 call-from-alignments 126.65 → 127.13 G (+0.4%), tomato63 259.21 → 260.00 G
(+0.3%), tomato315 94.78 → 95.28 G (+0.5%), hg002 222.52 → 222.70 G (+0.1%) — measured on the
first build, against `perf-psp`'s final check. Wall time on those steps is within the oracle's
noise bands.

## 5. What was considered and not done

**Extending the neighbouring generic walk over the flank** instead of walking each flank as a region
of its own. The left flank of a repeat starts on the base after the generic region before it, so
that walk could simply carry on for six more columns, and the flank would cost little more than its
1.7% of the bases — the profile's ceiling is the 15.7% above, less that. It would change output in
two ways: a generic record anchored on the region's last base could now extend into the flank,
where today it stops at the region's end; and the flank's reads would be judged as part of the
longer walk rather than as a region of their own, so their misplacement charges and which reads are
context would move. Both touch the psp and the census, so it needs the owner's ruling and an
accuracy measurement. Not attempted, because the identical change was possible and the read cache
reaches most of the same cost without an output change.

## Commits

| commit | change |
|---|---|
| 6f239f64 | census flanks walked by the main walk; `SampleReads::another_walk` removed |
| 9b09a373 | the census-only test moved off the per-locus path; one lock in `end_walk`; this report |

The figures in the summary's tables and in section 3 are from the first commit unless they say
otherwise; the second changes nothing generate-psps does per locus.

The measurement scripts are the performance review's, copied to `tmp/perf/` in this worktree
(`chr20.sh`, `cfa.sh`, `profile.sh`, `py/sub.py`); the profile is `tmp/perf/sample_prof_flnk_bam.txt`.
