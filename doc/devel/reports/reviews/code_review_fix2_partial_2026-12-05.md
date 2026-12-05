# Code review: soft-clipped bases of partial reads at medium indels (`dvgap-partial`), 2026-12-05

*Scope: `git diff ef721367 68f7fed0 -- src` on branch `dvgap-partial` (commits 3cfda890, 68f7fed0).
The change is behind the environment variable `PVC_EXP_PARTIAL`; the variant under review is 5. Line
numbers are at 68f7fed0. Review worktree: `/Users/jose/devel/pop_var_caller-review-fix2_partial`
(detached at 68f7fed0, plus one review test). Intent was taken from the branch report
`doc/devel/reports/reviews/dv_gap_partial_2026-12-04.md` and `tmp/dv_gap/genome/REPORT.md` §4.2 and §6.*

## What the change does

At a generic locus (a SNP/indel record the pileup walk builds) where one allele is at least 10 bases
longer or shorter than the reference, and at least one read crossed the whole locus showing that
allele, the walk holds the locus until it is one read length past it. It then looks at two kinds of
read again:

- a read that stops inside the locus (a *partial* read), anchored at one border, with a soft clip on
  the side where it stopped;
- a read whose alignment ends before the locus, or starts after it, with a soft clip reaching into it.

Each read's bases from the border it holds are taken, soft clip included. They are kept only if they
match exactly the reference, or one of the long alleles, followed or preceded by the reference beside
the locus. The read stays partial. Calling then scores it with the existing partial-read rule
(`read_likelihoods.md` §5.3). With the variable unset, the walk is main's.

## Verification run

- `cargo test --lib locus_generation::pileup` in the review worktree (native, `CARGO_BUILD_JOBS=3`):
  `287 passed; 1 failed` — the one failure is the review test added for finding 3 below.
- Not run: clippy, the whole suite, any walk with `PVC_EXP_PARTIAL=5`. Clippy would flag
  `partial_rescore.rs:583` (see Nits).

## Answers to the five questions

**(1) Is the likelihood of a partial or soft-clipped read correct?** Mostly, with two defects.

- *Anchored part counted twice:* no, not within one read. A folded partial read is removed and
  re-inserted (`open_record.rs:1590-1600`), and a clip-only read is skipped when it, or its mate, is
  already in the locus (`open_record.rs:1473-1480`). **But the two mates of one fragment can both be
  extended**, so one molecule's clipped bases count twice (finding 1).
- *Reads that end inside an insertion:* handled. `read_segment` gives an inserted base the position
  before it and lays a trailing clip from `alignment_end + 1` (`partial_rescore.rs:216-247`), so
  `100M15I5S` comes out in read order.
- *Adapter and low-quality junk in the clip:* adapter bases past the mate's start are dropped through
  `adaptor_boundary` (`partial_rescore.rs:203-207`), and the exact-match test drops long junk clips.
  **A short junk clip (1 to 3 bases) passes the exact match often, and for an already-folded read its
  base qualities are then ignored** (finding 2).
- *Both strands:* the bases are in reference orientation, the adapter cut uses the strand, and
  nothing else is strand-specific. Correct. Partial reads do not enter the strand test.
- *Reads with a hard clip:* a leading soft clip behind a hard clip (`3H4S8M`) is misplaced (finding 3,
  confirmed by a test).

**(2) Where the 10 comes from, and what the 5 means.** The 10 is the size class the genome report
chose for "medium" indels (REPORT §4.2: "10–49 bases that few reads cross"). It was not swept. The
branch's own chromosome 20 table shows the 2–9-base class improving too (errors 56/69 to 54/68), so a
lower threshold may be worth measuring. `PVC_EXP_PARTIAL=5` is a *variant selector* — which of six
experiments runs — not a threshold. The threshold is a second variable, `PVC_EXP_PARTIAL_MIN_LEN`.
Both are read once per process through a `OnceLock` (`partial_rescore.rs:58-66`, `120-128`). To make
the change the default:

1. Delete both variables. Make the minimum length a named constant (or a `WalkerConfig` field) and the
   switch a `WalkerConfig` field, so a unit test can turn it on. A `OnceLock` set from the environment
   cannot be varied inside one test process, which is why mode 5 has no test today (finding 4).
2. Delete variants 1, 2, 3, 4 and 6: the pair-HMM (`forward_ln`, `viterbi_bases_over`, `HmmScratch`,
   `decisive_ln_ratio`, `replace_partials_by_pair_hmm`, about 450 lines) and the conversion branch in
   `extend_partials_with_clips` (`open_record.rs:1495-1578`).
3. Remove the `RescoreHold` `Drop` log line, or move its counts into `RunSummary`.
4. Psp format 1.2 can stay, but psps written before and after differ in what their partial rows carry
   with no mark in the file. Record the pvc version in the psp header if it is not already there, or
   bump the minor version.

**(3) Determinism.** Variant 5 has no floating-point arithmetic of its own (only `max` of two minted
errors in variant 6). Read order is the active set's (ascending read id) followed by expired reads in
expiry order, which is fixed for a given region. So thread count does not change output, provided the
region partition does not depend on it. Two dependencies on the walk's history remain, both small:
the hold length uses the longest read the walker has admitted so far on this chromosome
(`genome_walk.rs:1217-1219`), and loci near a region's end are scored with fewer reads (finding 5).
Variant 1 uses `crate::float` throughout and breaks score ties by index (`open_record.rs` in
`replace_partials_by_pair_hmm`), so it would also be portable.

**(4) The range, and mode equivalence.**

- *One sample:* works; HG002 is one sample.
- *About 3 reads a position:* the change rarely fires, because a locus qualifies only if a read in
  **this sample** crossed it whole showing the long allele (`open_record.rs:1066-1087`). At 3× that
  read is usually missing (the report: one extra medium indel in 8 Mb).
- *Many samples:* each sample is walked alone, so a shallow carrier in a deep cohort does not get the
  clip evidence even when the allele is a candidate cohort-wide (finding 6). Cost is linear in samples.
- *Mode equivalence:* locus generation is the same code in `generate-psps` and `call-from-alignments`,
  so they agree as long as `PVC_EXP_PARTIAL` is set when the psps are generated; `call-from-psps` does
  not read it. The report checked one tomato sample over 80 regions, byte-identical records. Nothing
  in a psp records that the variable was set, so psps generated with and without it can be mixed in
  one cohort without a warning.

**(5) Cost that grows with depth.** Per held locus, `release_held` builds a fresh
`Vec<&ActiveRead>` of every active and expired read (`genome_walk.rs:1673-1677`), about twice the
depth. Each read whose clip reaches the locus and is not folded is checked against three lists with
linear `contains` (`open_record.rs:1473-1479`), so the worst case per locus is depth × depth; at 30×
it is negligible (the report measures +2.4% instructions on chromosome 20). Expired reads are kept
while *any* record is open, not only a qualifying one (`genome_walk.rs:1698-1712`), and the queue is
pruned only from its front; memory then grows with depth × the open record's span. At 1,000 reads a
position the bypass of the column cap is also a bias, not only a cost (finding 7).

## Findings

### Major

- `src/locus_generation/pileup/open_record.rs:1450` — **[Major]** Both mates of one fragment can be
  extended, so one molecule's clipped bases count twice
- **Confidence:** Medium
- **Assumptions:** the two mates fold into the record without sharing a position (so neither is a
  mate-overlap loser), which happens when the fragment is shorter than two reads and the indel sits in
  the mates' overlap.
- **Problem:** for a fragment with a 20-base insertion in the overlap of its mates, read 1 aligns up to
  the insertion and clips the rest (partial, left-anchored, right clip), and read 2 aligns from after
  it and clips its start (partial, right-anchored, left clip). Both are in `folded_reads`. The folded
  branch (`open_record.rs:1450-1471`) checks only that the read is partial with a clip on the right
  side; it never asks whether the read's mate is also being extended. Both get the insertion's bases,
  and `finalise` adds each to the observation's `num_obs` (`open_record.rs:1036-1043`), so the
  fragment is two reads of evidence. The walk's mate-overlap rule exists to stop exactly this, but it
  acts only where both mates are *aligned* at the same position. The clip-only path does guard against
  it (`folded_chains`, `open_record.rs:1477`).
- **Why it matters:** libraries with short inserts (common in plant data such as tomato) get the
  insertion's support doubled at heterozygous sites, pushing genotypes towards homozygous; the tomato
  table shows homozygous medium-indel calls up by 791.
- **Suggested fix:** in the folded branch, extend at most one read per `chain_id`: collect the chains
  of folded partial reads that qualify, and for a chain with two, extend the one with the higher
  minimum base quality over the clip (ties by read id). Add a unit test with an overlapping pair.

- `src/locus_generation/pileup/open_record.rs:1590` — **[Major]** An extended folded read keeps the
  error minted over its aligned bases; the clip's base qualities are ignored
- **Confidence:** High
- **Problem:** in variant 5, a folded partial read gets new bases (clip included) but keeps
  `state.contribution` unchanged (`open_record.rs:1587-1600`), so its `q_sum` is the error of the
  bases the walk aligned. A clip-only read, by contrast, is minted from `min` over all its kept bases
  (`open_record.rs:1602-1607`), and variant 6 takes the worse of the two (`open_record.rs:1552-1557`).
  Soft clips are often low quality (Illumina's Q2 tail). A 2-base junk clip matches a given 2-base
  stretch about 1 time in 16; when that stretch differs between the reference and the long allele, the
  read becomes evidence for one of them at the aligned bases' quality — Q30, an error of 1 in 1,000
  — instead of Q2, an error of about 6 in 10.
- **Why it matters:** junk clips become confident evidence. The exact-match test is the only guard,
  and it is weak exactly for short clips.
- **Suggested fix:** as variant 6 does:
  ```rust
  let min_q = scratch.quals.iter().copied().min().unwrap_or(0);
  let clip_q = minted_ln_read_error(min_q, read.mq_log_err);
  state.contribution.q_sum = state.contribution.q_sum.max(clip_q);
  state.contribution.low_quality = state.contribution.low_quality
      .max(u32::from(crate::locus_generation::is_low_base_quality(min_q)));
  ```
  applied before re-adding the contribution at `open_record.rs:1597-1598`. Consider also requiring a
  minimum number of clipped bases that tell the reference and the long allele apart.

- `src/locus_generation/pileup/open_record.rs:1354` — **[Major]** Variant 5's rule has no test; the
  four new tests cover helpers, three of them the pair-HMM that is not recommended
- **Confidence:** High
- **Problem:** nothing tests `extend_partials_with_clips`, `wants_partial_rescore`, the hold in
  `route_closed_record` / `release_held` (output order, release point, chromosome flush, region
  change), or the expired-read pruning. The only variant-5 test is `bases_from_border`
  (`partial_rescore.rs:516`). The switch is a `OnceLock` read from the environment, so a test cannot
  turn it on without affecting every other test in the process.
- **Why it matters:** under the project's rubric this is a Blocker for making it the default: a wrong
  fit test or a lost held locus produces wrong output without panicking.
- **Suggested fix:** move the switch into `WalkerConfig`; add walker-level tests for (a) a right-anchored
  partial read whose clip shows the insertion becoming a partial row for it, (b) a clip that fits
  neither allele left as minted, (c) a clip-only read whose mate is folded not added, (d) loci closed
  after a held locus coming out in coordinate order, (e) a chromosome change and a region end with a
  locus still held.

- `src/locus_generation/pileup/genome_walk.rs:352` — **[Major]** Loci within one read length of a
  region's end are scored without the reads that start after the region
- **Confidence:** High (from the code; size not measured)
- **Problem:** `reached_stop` ends the walk once it is past the region's end with nothing anchored
  inside still open; it does not look at held loci. `flush_chromosome_into` then releases every held
  locus with `force` (`genome_walk.rs:1803`). Reads starting after the region's end were never
  admitted, so a right-anchored clip-only read is missing for any qualifying locus whose footprint ends
  in the last ~150 bases of a region. Symmetrically, `begin_region` clears the expired reads
  (`genome_walk.rs:1067-1070`), so a left-anchored clip-only read that ended before the region's start
  is missing for loci at its start. The report notes the first half ("A region's last loci are
  re-scored with the reads the region holds"). Generic regions are the stretches between STR
  segments, so many are short and this edge is a sizeable fraction of them. The calls also change with
  the region partition, e.g. a user `--regions` cut.
- **Why it matters:** recall at region edges, and output that depends on how the genome was cut.
- **Suggested fix:** make `reached_stop` treat a `HeldLocus::Waiting` as outstanding until
  `walker_pos >= release_at` (the cursor's halo already supplies reads past the region's end), and
  keep left-anchored candidates from the halo before the region's start. If the halo is shorter than a
  read length, say so and size it.

- `src/locus_generation/pileup/open_record.rs:1066` — **[Major]** The rule fires only in a sample that
  has its own complete read of the long allele, so a shallow carrier in a cohort gets nothing
- **Confidence:** High
- **Problem:** `wants_partial_rescore` requires a read *in this sample* that crossed the whole locus
  showing the long allele. At 3× that read is usually absent, and in a cohort the allele may be a
  candidate from other samples while this sample's clipped reads are left as minted. The report
  measures +1 medium indel at one tomato accession at 3×, which is consistent with this.
- **Why it matters:** the gain is concentrated at high depth; at the hard end of the range (one
  shallow sample, or shallow carriers in a deep cohort) it is close to nothing. That is acceptable if
  stated, but it is a design limit, not a property of the reads.
- **Suggested fix:** state it in the module notes and the eventual method documentation. A cohort-wide
  version would need the locus generator to know the candidate alleles of other samples, which the
  per-sample walk does not; record it as future work rather than patch it here.

### Minor

- `src/locus_generation/pileup/partial_rescore.rs:159` — **[Minor]** A leading soft clip behind a hard
  clip is ignored by `soft_clips` and laid after the alignment by `read_segment` — **confirmed by a
  failing test**
- **Confidence:** High
- **Problem:** `soft_clips` looks only at the first and last CIGAR operation, so `3H4S8M` has a left
  clip of 0; `read_segment` marks any soft clip after the first operation as trailing
  (`partial_rescore.rs:216-218`), so it lays the 4 clipped bases after `alignment_end` and the aligned
  bases after them. Test `review_fix2_partial::a_leading_soft_clip_behind_a_hard_clip_is_laid_before_the_alignment`
  in `/Users/jose/devel/pop_var_caller-review-fix2_partial/src/locus_generation/pileup/partial_rescore.rs`:
  ```
  assertion `left == right` failed: bases from the border
    left: []
   right: [87, 88, 89, 90, 97, 98, 99, 100]
  ```
  and, with the order of the asserts swapped, `clipped reach left: (103, 110) right: (99, 110)`.
  Supplementary alignments are filtered out (`read/filtering.rs:267`), so this needs a primary read
  with a hard clip (some trimming tools and long-read aligners write them). Usually the read is simply
  ignored; for a left-anchored read the misplaced bases go to the exact-match test and almost always
  fail it.
- **Suggested fix:** skip `HardClip` when finding the clips in `soft_clips`, and in `read_segment` treat
  a soft clip as leading while no reference- or read-consuming operation other than clips has been seen.

- `src/locus_generation/pileup/open_record.rs:1482` — **[Minor]** A clip-only read's clipped bases
  between its alignment end and the locus are dropped unchecked
- **Confidence:** Medium
- **Problem:** for a read whose alignment ends at `pos - 5` with a 30-base right clip,
  `bases_from_border` keeps only the clip bases laid at `pos` and beyond (`partial_rescore.rs:110`); the
  4 clipped bases before the locus, which a carrier would show as reference, are never compared. If the
  mapper clipped because of a small indel in that gap, every kept base is shifted, and in a repeat a
  shifted read can fit a long allele exactly.
- **Suggested fix:** require the clipped bases before the locus to match the reference (or drop reads
  whose clip starts more than a few bases before the locus).

- `src/locus_generation/pileup/genome_walk.rs:1698` — **[Minor]** Expired reads are kept for every open
  record and pruned only from the queue's front
- **Confidence:** High
- **Problem:** `needed_from` includes `first_open_anchor()` whether or not that record will qualify, and
  the loop stops at the first read still needed, so reads behind it stay even when not needed. A
  generic record open over several kilobases at 300× keeps every read that expired over that span.
- **Suggested fix:** compute `needed_from` from held `Waiting` loci and open records with a long allele
  only, and prune by a `retain` (or keep the queue sorted by clipped reach).

- `src/locus_generation/pileup/open_record.rs:1473` — **[Minor]** Clip-only reads bypass the per-position
  depth cap
- **Confidence:** Medium
- **Problem:** the column cap (1,000 reads a position per read group, `pileup/mod.rs:311`) samples reads
  at the locus's positions; a clip-only read never had a position in the locus, so it is never capped.
  Reads carrying a medium indel are the ones that get clipped, so above the cap the indel's share of
  evidence grows.
- **Suggested fix:** apply the read-sampling key to clip-only reads and drop those the cap would have
  dropped, or add them only when the locus had no capped position.

- `src/locus_generation/pileup/genome_walk.rs:1673` — **[Minor]** A new `Vec<&ActiveRead>` per held locus
- **Problem:** allocated once per re-scored locus (3,163 on chromosome 20 at 30×). The project prefers
  scratch buffers.
- **Suggested fix:** pass the two iterators (`active_reads.iter().chain(expired.iter())`) into
  `rescore_partial_reads` instead of collecting.

## Nits

- `partial_rescore.rs:583`: the test computes its expected value with std's `f64::ln`, which
  `clippy.toml` refuses; use `crate::float::ln`.
- `partial_rescore.rs:68-75`: the doc comment on `Anchor` says "mode 2" though it serves 2, 4, 5 and 6.
- `genome_walk.rs:1795-1799`: the comment says the flushed records' storage is "dropped rather than
  handed back", but `route_closed_record` now recycles it.
- `witnessed_ref.rs:69` and `open_record.rs:208`: removing `#[cfg(test)]` leaves the doc comment
  above `from_half_open_runs` describing a test-only function.
- `partial_rescore.rs:152`: `GAP_OPEN` written as a decimal for 10^-4.5; give the Phred value it stands
  for in the name or a test.

## Out of scope

- Two mates that fold into one record as partials without sharing a position already both count on
  main (`open_record.rs:1036-1043`); finding 1 makes it matter more, but the rule itself predates the
  branch.

## Overall view

The idea is sound and the implementation is careful about ordering: held loci keep coordinate order,
the hold is empty and skipped when the variable is unset, and main's 287 pileup tests pass. As an
experiment for the whole-genome run it is fine. It is not ready to be the default: the recommended
variant has no test of its own, it can count one fragment twice, it ignores the clip's base
qualities on reads it extends, and loci at region edges see fewer reads. The two-thirds of the new
code that serves variants 1, 2, 3, 4 and 6 should be deleted before merge.
