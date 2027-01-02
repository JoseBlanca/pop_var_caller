# Code review: read ends re-read against an indel, and soft clips in the misplacement weight, 2026-12-20

*Scope: two of the changes in `git diff 99630060 ad0be32c`, read line by line. Line numbers are at ad0be32c.*

- **A. The read-level indel rule** (`PVC_INDEL_READ_END=reads`): `src/read/indel_read_end.rs` (new), its wiring
  in `src/read/misplacement.rs` (`with_read_ends`, `release_to_read_ends`, `pop_read_end`, the `observe` and
  `note_depth` calls) and in `src/locus_generation/pileup/generator.rs:823–840` and `:1912–1914`.
- **B. Soft clips in the misplacement weight** (`PVC_CLIP_MISMATCH=on` or `confirmed`): `clip_mismatch_setting`,
  `compare_clips`, `gap_confirms`, `gaps_of` and the clip terms of `release` in `src/read/misplacement.rs`.

*Background read, not re-measured: `doc/devel/reports/day_2026-12-19_indels.md` §10 (in the dv-gap worktree),
`day_2026-12-19_hg06807cases.md` §7, `day_2026-12-19_together.md`, `day_2026-12-19_merge.md`. Nothing was built or
run for this review: every finding is reasoned from the code, and the tests below are written to be compiled
and run by the reader. Where a test is given, the review states what it is expected to print at ad0be32c.*

## Summary

**Neither change alters the default path.** With both variables unset, the read-level rule is never constructed
and the clip terms are zero; the one cost paid is 72 bytes more per read held by the misplacement look-ahead.
**The output does not depend on the thread count or on the order of reads that start at one position.** The
defects are all behind the switches. The largest is in B: under `confirmed`, a clip is spared only when a gap sits
within the gap's length plus 5 bases of it, but the walk's reads carry their gaps left-aligned, so in a tandem
repeat (where most indels are) the gap is written at the repeat's start and the clip sits at its end, tens of
bases away. In A, an end whose soft clip matches the reference is rewritten to carry an indel it gives no
evidence for; a right end is not slid through a repeat as a left end is; and the queue that restores start order
has no cap.

| severity | finding | where | shown by |
|---|---|---|---|
| Major (switch on) | `confirmed` does not spare a clip at a repeat's far end: the gap it should match is left-aligned to the repeat's start | `misplacement.rs:629–637` | test B1 (expected to fail) |
| Minor (switch on) | A soft clip that matches the reference lets an end be rewritten to an indel it is equally consistent without | `indel_read_end.rs:397–399`, `:410`, `:530`, `:568` | test A1 (expected to fail) |
| Minor (switch on) | A right end is looked for only 60 bases back and is not slid; a left end slides 100. A deletion at the start of a long run is missed at right ends only | `indel_read_end.rs:400`, `:404–407` against `:547–564` | test A2 (expected to fail on the right end, pass on the left) |
| Minor (switch on) | The queue of judged reads has no cap: about 400 × depth / read length reads, 27,000 in the test | `indel_read_end.rs:299–306` | test A3 (expected to fail) |
| Minor (switch on) | The read's misplacement weight is set before the rewrite, so the mismatches the rewrite explains still count against it | `misplacement.rs:816–893` then `indel_read_end.rs:265` | reasoned |
| Minor (switch on) | Clipped bases weigh 1 each, aligned bases weigh the chance their column could confirm a variant (about ½ at 2–3 reads) | `misplacement.rs:825–833` against `:842–850` | reasoned |
| Minor (switch on) | A reference window of about 1,350 bases is copied for every read with any indel within ~660 bases, whether or not its ends could change | `indel_read_end.rs:308–336` | reasoned; the authors measured a seventh more read time |
| Minor | A mistyped value of either variable is silently the default; one variable (`PVC_INDEL_READ_END`) carries three meanings across two modules | `indel_read_end.rs:90–93`, `records.rs:276–282`, `misplacement.rs:325–332` | reasoned |
| Minor | A psp records neither switch, and `=reads` also changes what calling does with the psp | `records.rs:276–282`, `psp/header.rs` | reasoned |
| Minor (switch on) | A few rare geometries make a read's rewrite depend on where a segment boundary falls | `generator.rs:887–931`, `indel_read_end.rs:533` | reasoned |
| Nit | nine small items | see §Nits | — |

## Answers to the questions asked

### Is anything reached, or any cost paid, with the switches off?

**Nothing of A runs, and B's terms add exactly zero.**

- A: `in_force_from_environment` (`indel_read_end.rs:90–93`) is false, so `with_read_ends(false)` stores `None`
  (`misplacement.rs:461–464`). `hold`, `add_context` and `release` test `self.read_ends` and skip
  (`misplacement.rs:563–565`, `:598–600`, `:886–893`); `PreparedSampleReads::next` calls `pop_read_end(false)`,
  which returns at the `?` on the `None` (`misplacement.rs:485–487`), then `rereads_ends()` and returns
  `release()` as before (`generator.rs:827–833`). No `IndelReadEnds` is allocated and its `Drop` never runs.
- B: `clip_mismatch_setting()` is `(false, false)`, so `hold` stores `[ClipCharge::default(); 2]` and an empty
  `Vec` (no allocation) (`misplacement.rs:553–562`). `release` filters out both clips because `compared` is 0
  (`:844`), and adds `0.0` to `unexplained` and `counted` (`:849–850`). Both are sums of non-negative terms, and
  `x + 0.0 == x` for every such `x`, so the charges are bit-identical. `self.gaps` stays empty; `forget_before`'s
  loop over it (`:968–972`) and `reset`'s `clear` (`:506`) cost one emptiness check.
- **The one cost:** `HeldRead` (`misplacement.rs:356–369`) gains `clips` (two 24-byte `ClipCharge`) and `gaps`
  (a 24-byte `Vec`): 72 bytes a held read. At 30 reads a position the look-ahead holds about 30 reads (2 KB); at
  its cap of 20,000 held reads, 1.4 MB per sample. Moving both into an `Option<Box<…>>` would remove it; not
  worth doing while the switch is research.

### Does the output depend on thread count or read order?

**No, for both.** Checked:

- One look-ahead, and so one `IndelReadEnds`, per sample per chromosome (`generator.rs:1896–1918`), fed that
  sample's reads in the cursor's order. Every map is a `BTreeMap` (`indel_read_end.rs:143`, `:146`;
  `misplacement.rs:389`, `:400`); there is no hash-map iteration anywhere in either change.
- The segments the stream is reset at are the run's typed segments, which do not depend on `--threads`
  (`run/segments.rs:164`; established in `code_review_fix1_misplace_2026-12-05.md` §2).
- **Order of reads with one start.** The rule's queue inserts a read after every read with the same start
  (`indel_read_end.rs:290–294`, strict `>`), so its order is the file's. That order does not reach the output:
  the walk sorts each batch of reads it admits at one position by its own key (`genome_walk.rs:493–498`).
  A read's decision uses the set of reads overlapping it, not their order.
- **The start-order guarantee holds.** A read is handed on once its start plus `MAX_START_SHIFT` (400) is at most
  the original start of the last read judged (`indel_read_end.rs:301`). Reads are judged in stream order, so a
  read still to come has an original start at least that large; it can move left by at most its leading clip
  plus the deletion's length (`apply_left`: start = first − lead − len for a deletion, first − lead + len for an
  insertion, the clip point for a clip, `:651–703`), and both are capped (`MAX_LEAD_CLIP` 300 at `:518`,
  `MAX_EVENT_LEN` 100 at `:222`, `:235`). So it cannot start before a read already handed on. The tests'
  `judged` helper asserts the order (`:875–878`).
- **The set of indels a read is compared against is complete when it is judged.** The look-ahead releases a read
  only once a read starts past its end (`misplacement.rs:528–534`), so every read overlapping it has gone through
  `observe`. Indels from reads further right are never in range: their anchor is at or after their own start,
  past the judged read's end (`indel_read_end.rs:406`, `:544`). The one exception is the look-ahead's cap of
  20,000 held reads, where a read is released early on part of its columns; deterministic, and the same as for
  its misplacement weight.

### Chromosome ends, segment and region boundaries

- **Position 1 and the contig end.** A left rewrite that would start before 1 is dropped (`:655`, `:676`, the
  `filter(|&s| s >= 1)`). At the contig end the reference window is retried narrower (`:324–333`), and a base
  outside the window reads as 0, which equals no base (`:356–361`), so no fit can reach past the contig end.
- **A read crossing a segment boundary is judged once in each segment**, from its original preparation each time:
  the cache of prepared reads stores the read before the look-ahead holds it (`generator.rs:1010–1011`, inside
  `prepare`). The authors report this.
- **Where a boundary can change an answer** (Minor below): the reads that end before the first read straddling
  the segment's start are never observed, and the context reads are observed but never judged.

### The environment variables

See the Minor finding. `PVC_INDEL_READ_END` is read twice, by two `OnceLock`s, with different parsers; both are
read once a process, so the cost is one atomic load per chromosome per sample.

### 2–3 reads a site, several hundred, thousands of samples

- **2–3 reads.** One read writing the indel is enough, and the protection for a real SNP — the column test on
  reads showing it 20 bases or more from both ends — needs, at 3 reads, two such reads, or one in a column of one.
  `column_calls_variant(1, 2)` and `(1, 3)` are both false (`misplacement.rs:1051–1061`: at 1 of 3, the
  reference scores −8.01 and the heterozygote −8.99 in natural log). So at 3× a real SNP beside an indel, seen by
  one read in its middle and one read ending on it, does not protect the second read. The authors list this risk
  (§10, "One shallow sample"); it needs the end's last bases to equal the reference shifted by the indel exactly.
- **Several hundred reads.** Nothing counts reads against a fixed number. The queue grows with depth (Minor
  below): 400 × D / L reads for D reads a position and reads of L bases, so 80 at 30× and 150-base reads, 800 at
  300×.
- **Thousands of samples** in `call-from-alignments` each hold one stream: at 30× about 80 queued reads, a
  reference window of about 1.4 KB and up to 64 spare insertion buffers per sample. About 40 MB at a thousand
  samples, taking half a kilobyte a read (bases and qualities at 150 bases, plus the struct; not measured).

## Findings

### Major (switch on)

- `src/read/misplacement.rs:629–637` — **[Major, `PVC_CLIP_MISMATCH=confirmed` only] A clip at the far end of a
  tandem repeat is not spared by the indel inside the repeat**
- **Confidence:** High in the mechanism; test B1 below should fail.
- **Problem:** `gap_confirms` spares a clip when some other read has a gap whose position is within
  `min(length, 300) + 5` bases of the clip's boundary. The walk's reads reach the look-ahead left-aligned
  (`read/left_align.rs:146–190`), so a deletion in a run is recorded at the run's first base. An aligner clips a
  read that crosses the deletion near its end **where the bases stop matching, which is at the run's far end**:
  inside the run the read's bases equal the reference whether or not they are shifted. So for a 2-base deletion
  in a run of 40 A, the gap is recorded at the run's start and the clip begins 38 bases later; 38 > 2 + 5, and the
  clip is charged.
- **Input (test B1):** a run of 40 A at 141–180; one read writes the deletion of two A (`81M2D19M`, gap
  recorded at 141); a second read carrying the same deletion is laid without it on 85–178 and its last 6 bases
  soft-clipped (`94M6S`, clip boundary 179). All 6 clipped bases differ from the reference placed
  contiguously. Expected output at ad0be32c: `gap -8.6…`, the same charge as with no gap.
- **Why it matters:** the measured cost of `confirmed` is 3 and 37 more missed indels on HG002 and HG06807
  (`day_2026-12-19_hg06807cases.md` §7), and that report places the SNP gains in tandem repeats. Clipped reads at
  repeat indels lose their weight; whether they are what remains of the 37 is not checked here.
- **Suggested fix:** measure the distance from the clip to the gap's whole span of equivalent positions, not to
  its left-aligned position: slide the gap right through the repeat, as `indel_read_end.rs:547–564` does, and
  accept a clip within slack of any position in `[position, position + slide + length]`. That needs the reference
  at release, which `compare_clips` already fetches for the clip; or store each gap's slid end when it is
  recorded in `hold`, where the read's reference window is at hand. Cost: tens of lines; risk: sparing a few more
  clips in repeats, which is the intent.

### Minor (switch on)

- `src/read/indel_read_end.rs:397–399`, `:410` (right end); `:530`, `:568` (left end) — **[Minor] An end whose
  soft clip matches the reference is rewritten to carry an indel**
- **Confidence:** High; test A1 below should fail.
- **Problem:** the module doc says "An end that matches the reference is never touched" (`:22–23`). The code
  enforces that only for an end without a clip: with `trail > 0` it skips the mismatch check, and the fit test
  asks only whether the end matches the reference *with* the indel, not whether it matches *without* it. Inside a
  homopolymer both are true, and the read is rewritten to the indel. It is then counted for an indel it says
  nothing about.
- **Input (test A1):** a run of ten A at 150–159; one read writes the deletion of one A (anchor 149). A read laid
  `95M3S` on 60–154 whose three clipped bases are the reference's own A at 155–157. Expected at ad0be32c: its
  CIGAR becomes `90M1D8M`.
- **Where it occurs:** bwa-mem does not clip bases that match, so rarely there; tools that soft-clip by position
  do — primer trimming of amplicon reads, `fgbio ClipBam --clipping-mode Soft` on overlapping mates, quality
  trimming written as soft clips.
- **Suggested fix:** compute the clip's mismatches against the reference continued without a gap, and treat an
  end whose clip matches as an end without a clip; more generally, refuse a fit that the unshifted end also
  satisfies (count the read for neither). Two to three lines on each side.

- `src/read/indel_read_end.rs:400`, `:404–407` against `:533`, `:547–564` — **[Minor] A right end is not slid
  through a repeat; a left end is**
- **Confidence:** High; test A2 below should fail on the right end and pass on the left.
- **Problem:** a left end looks for indels from 201 bases before it and slides each right through the repeat, up
  to `MAX_SLIDE` (100). A right end looks only from 60 bases before its last base (`lowest`, `:400`) at the
  indel's recorded (left-aligned) anchor, with no slide. A deletion recorded at the start of a run longer than
  about 60 bases is therefore applied to reads starting just before the run's far end and never to reads ending
  just past it.
- **Input (test A2):** 70 A at 141–210, one read writing the deletion of one A at anchor 140. A read ending two
  bases past the run, laid `152M` on 60–211, is left as it is; the mirror read starting two bases before the run
  is rewritten to `2M1D159M` from 139.
- **Why it matters:** runs this long are mostly catalogued and walked on the tract path, so the effect on the
  generic path is small; but the rule's two ends should not differ, and nothing documents that they do.
- **Suggested fix:** make the right end's search window `[last − END_REACH − MAX_EVENT_LEN − MAX_SLIDE, last]`
  and accept an event when its right-slid position falls within `END_REACH` of the end; the fit test itself
  needs no slide, because the tail comparison is the same at every equivalent position.

- `src/read/indel_read_end.rs:299–306` — **[Minor] The queue of judged reads has no cap**
- **Confidence:** High; test A3 below should fail.
- **Problem:** a judged read waits until the stream has judged a read starting 400 bases later, whatever the
  depth. The look-ahead before it is capped (`MAX_HELD_READS`, 20,000) and so is the walk
  (`DEFAULT_MAX_ACTIVE_READS`); this queue is not. It holds about 400 × D / L reads — about 2.7 times the
  look-ahead's window for 150-base reads — and in a pileup of 10,000 reads a position about 27,000.
- **Input (test A3):** 100 reads of 30 bases at each of starts 1 to 300 (about 10,000 a position). Expected at
  ad0be32c: about 27,000 reads waiting at once, none handed on before the end.
- **Why it matters:** organelle contigs and collapsed satellites reach such depths in every sample, and
  `call-from-alignments` holds one queue per sample. Reasoned, not measured: a few tens of MB per sample there.
- **Suggested fix:** wait only as long as needed: track the largest left shift any read still to come can take
  — its leading clip plus the longest indel in `events` within reach — rather than the constant 400; with no
  indel in reach, release at once. Or, past `MAX_HELD_READS`, hand reads on unjudged (left ends unchanged). Shrink
  `judged` in `reset` either way (Nit below).

- `src/read/misplacement.rs:816–893`, then `src/read/indel_read_end.rs:265` — **[Minor] A rewritten read keeps
  the misplacement weight of its old alignment**
- **Confidence:** High (reasoned).
- **Problem:** `release` computes `ln_placed` and floors `mq_log_err` from the read's differences as aligned, and
  only then hands it to the rule. A read the rule moves to a deletion still carries, as unexplained differences,
  the one to three mismatches the deletion explains. Worked example at MAPQ 60, read-stray off: two unexplained
  differences in 150 counted bases give a likelihood ratio of about 10 (`ln LR = 2·3.43 − 148·0.0305 ≈ 2.35`),
  odds of about 1 in 1,000, and an error floored near the 1-in-1,000 cap (`LN_ERROR_FLOOR_CAP`), where it would
  have been 1 in a million. At 30× the column test often explains those mismatches (other cut reads show the
  same), so the effect is largest at low depth.
- **Suggested fix:** judge the read-end rule before the weight: call `take`'s re-read inside `release` before
  the sums, then drop the differences the rewrite removed. Order of the two steps is the only change; the
  rule's output is unchanged.

- `src/read/misplacement.rs:825–833` against `:842–850` — **[Minor, `PVC_CLIP_MISMATCH`] Clipped bases weigh 1;
  aligned bases weigh their column's confirmation chance**
- **Confidence:** High (reasoned).
- **Problem:** an aligned difference counts `confirmation_at(table, depth)` — the chance a column of that depth
  could have called a real variant, about ½ at 1–3 reads — and only if the column does not call it (`explained`).
  A clipped difference counts 1, and no column test is applied. At 30× the two agree; at 3× a clipped base
  counts about twice an aligned one, so a clipped read is charged more the shallower the sample.
- **Suggested fix:** weight each clipped base by the confirmation chance at its contiguous position, or state in
  the doc that clips are deliberately charged in full.

- `src/read/indel_read_end.rs:308–336` — **[Minor, performance] A reference window is copied for most reads**
- **Confidence:** Medium (reasoned; the authors measured reading the alignments at 2,701 s against 2,359 s on
  five HG002 chromosomes, `day_2026-12-19_indels.md` §10).
- **Problem:** whenever any indel lies within about 660 bases of a read, `reread` fetches the reference from 602
  bases before the read to 602 after (about 1,350 bases at 150-base reads) and scans both ends. At 30× human an
  indel event (real or a sequencing error) lies that close to most reads.
- **Suggested fix:** decide first, without the reference, whether either end can change: an end can only be
  rewritten if it has a soft clip or a difference within `END_REACH` of it. `read.differences` (set by the
  look-ahead) lists the differences at quality 20 or more; using it would also stop a base below quality 20
  from opening the test, which matches how the rest of the look-ahead treats such bases. Then fetch only for the
  reads that pass.

### Minor

- `src/read/indel_read_end.rs:90–93`, `src/run/records.rs:276–282`, `src/read/misplacement.rs:325–332` —
  **[Minor] A mistyped switch is silently the default**
- **Confidence:** High.
- **Problem:** `PVC_INDEL_READ_END` is parsed twice: `"reads"` turns the read-level rule on, and `"off" | "reads"`
  turns the calling-level one-base rule off. Any other value — `read`, `Reads`, `on` (the rule's name until
  e263456f) — runs the default without a word. `PVC_CLIP_MISMATCH` accepts `on`, `1`, `confirmed`; `ON`, `true`
  or `confirm` run with clips off. This breaks principle 3 of `design_principles.md` ("Errors must not pass
  silently"), and the misplacement switch reviewed on 2026-12-05 already panics on a typo by design.
- **Suggested fix:** one parser per variable that panics on an unknown value, as `PVC_MISPLACE` did; and two
  variables for the two rules, since `=reads` silently also turns the one-base rule off.

- `src/run/records.rs:276–282`, `src/psp/header.rs` — **[Minor] Provenance**
- **Problem:** both switches change what `generate-psps` writes (read alignments, read errors), and the psp header
  records neither (no match for either name in `psp/header.rs` or `src/cli/`). `PVC_INDEL_READ_END` is read
  again at calling, where `=reads` turns the one-base rule off. A psp written with `=reads` and called without it
  gets both rules; written without and called with it, neither. The authors measured only matched runs.
- **Suggested fix:** while the switches exist, write them into the header and refuse a mismatch; or document the
  pairing in the run scripts.

- `src/locus_generation/pileup/generator.rs:887–931` with `src/read/indel_read_end.rs:533` — **[Minor, switch
  on] A rewrite can depend on where a segment boundary falls**
- **Confidence:** Medium (reasoned; no test, since it needs the generator's segment fixtures).
- **Problem:** two sets of reads near a segment's start differ from a walk without the boundary. (1) Reads ending
  before the first straddling read's start are dropped unobserved (`role_of`, `:906–916`), so the indels
  they write are not in `events`. A left end searches 201 bases back and slides, so such an indel can reach it
  only through a run that spans from that read's end to the judged read's start. (2) Context reads are observed
  but never judged, so a context read ending a few bases before the segment is never rewritten; in a walk without
  the boundary, a deletion added at its right end would extend it into the segment.
- **Why it matters:** both need a repeat or a deletion at the boundary itself, and segments are fixed by the
  catalog, not by threads, so this is a dependence on the segmentation (and on `--regions`), not
  nondeterminism. Generic segments do begin right after catalogued repeats, which is where (1) is likeliest.
- **Suggested fix:** for (1), observe the dropped context reads that end within `MAX_EVENT_LEN + MAX_SLIDE` of
  the segment start (they are already in the cursor's buffer). For (2), accept it and say so in the module doc.

### Nits

- `indel_read_end.rs:185–193` — `reset` clears `judged` but does not shrink it (nor `depth`, `reference`); after a
  deep pileup the queue's capacity stays until the chromosome ends, unlike the look-ahead's `reset`
  (`misplacement.rs:499–512`), which shrinks.
- `indel_read_end.rs:556`, `:583` — `slide % inserted_len` divides by zero for an insertion or deletion of length 0
  (key `(…, 0, 0, …)`, taken as an insertion). Unreachable today: a read with any indel operation is
  left-aligned, and `indel_norm.rs:148–160` drops zero-length operations. A `n > 0` guard in `observe`
  (`:222`, `:235`) makes it local.
- `indel_read_end.rs:223` — an insertion at a read's start is excluded, an insertion as its last aligned
  operation (`…M5I` or `…M5I3S`) is not; a read ending in its insertion may show only part of it.
- `indel_read_end.rs:468`, `:636` — a `Clip` at the place the read already ends (right anchor at `last` with a
  trailing clip; left pivot at `first` with a leading clip) leaves the CIGAR unchanged but is counted in
  `counts.clipped` and logged.
- `indel_read_end.rs:372` — `is_interior(read, position)` for the read's own substitution is evaluated after the
  right end may have moved `alignment_end` (`judge_right` runs first, `:339–348`), while `observe` counted it on
  the original alignment; for a short read the witness count can be off by one.
- `indel_read_end.rs:324–336` — a reference fetch that fails for a reason other than the contig's end returns
  silently, leaving the read unjudged; elsewhere the stream sheds reference errors.
- `misplacement.rs:726–736`, `:742–752` — a clip that runs off either end of the contig is not compared at all
  (not partly); documented for the right end only.
- `indel_read_end.rs:396`, `:528` — `last_mismatch` and `first_mismatch` count bases of any quality, so a base at
  quality 2 opens the fit test; a one-base tail then fits a deletion one time in three by chance. Gone with the
  pre-filter suggested under performance.
- The read-level rule and `PVC_CLIP_MISMATCH` are described only in module docs and day reports; no spec under
  `doc/devel/ng/spec/` describes either (`read_likelihoods.md`'s new paragraph is the calling-level one-base rule).
  Needed before either is adopted (principle 2).

## Tests

All four are written against the helpers at ad0be32c. None was compiled.

### A1, A2, A3 — module `read::indel_read_end::tests`

Helpers used: `read(name, start, cigar, seq)` (`indel_read_end.rs:830`), `named` (`:885`), `bases` and `stretch`
(`:810`, `:826`), and the imports already in the module (`MisplacementLookahead`, `DEFAULT_MODEL`,
`InMemoryRefSeq`). Two new helpers follow, then the tests.

```rust
    /// [`judged`] over a reference of the caller's choosing, without its order assertions.
    fn judged_on(contig: Vec<u8>, mut reads: Vec<PreparedRead>) -> Vec<PreparedRead> {
        reads.sort_by_key(|r| r.alignment_start);
        let reference = InMemoryRefSeq::from_contigs(vec![contig]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_ends(true);
        let mut out = Vec::new();
        for r in reads {
            lookahead.hold(r, &reference).expect("in range");
            while lookahead.oldest_is_ready(false) {
                lookahead.release_to_read_ends(&reference);
            }
            while let Some(r) = lookahead.pop_read_end(false) {
                out.push(r);
            }
        }
        while lookahead.oldest_is_ready(true) {
            lookahead.release_to_read_ends(&reference);
        }
        while let Some(r) = lookahead.pop_read_end(true) {
            out.push(r);
        }
        out
    }

    /// 400 bases of `C`, `G` and `T` only, with the 1-based stretch `run` set to `A`.
    fn with_a_run(run: std::ops::RangeInclusive<u32>) -> Vec<u8> {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut bases: Vec<u8> = (0..400)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"CGT"[(state >> 33) as usize % 3]
            })
            .collect();
        bases[(*run.start() - 1) as usize..*run.end() as usize].fill(b'A');
        bases
    }

    /// Review 2026-12-20 (A1). A read whose soft-clipped bases equal the reference where they
    /// lie says nothing about a deletion in the run it ends in, and must not be moved to it.
    #[test]
    fn review_an_end_whose_clip_matches_the_reference_is_not_moved_to_an_indel() {
        let contig = with_a_run(150..=159);
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = at(100, 149);
        seq.extend(at(151, 200));
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(50), CigarOp::Deletion(1), CigarOp::Match(50)],
            seq,
        );
        // 60..=154 aligned, then 155..=157 clipped: every base equals the reference.
        let trimmed = read(
            "trimmed",
            60,
            vec![CigarOp::Match(95), CigarOp::SoftClip(3)],
            at(60, 157),
        );
        let out = judged_on(contig.clone(), vec![writer, trimmed]);
        let cigar = &named(&out, "trimmed").cigar;
        assert!(
            !cigar.contains(&CigarOp::Deletion(1)),
            "a read matching the reference was moved to the deletion: {cigar:?}"
        );
    }

    /// Review 2026-12-20 (A2). A deletion written at the start of a run of 70 `A` moves a read
    /// starting just before the run's end, but not a read ending just past it.
    #[test]
    fn review_both_ends_reach_a_deletion_at_the_start_of_a_long_run() {
        let contig = with_a_run(141..=210);
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = at(100, 140);
        seq.extend(at(142, 260));
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(41), CigarOp::Deletion(1), CigarOp::Match(119)],
            seq,
        );
        // The molecule lacks one A; laid without the gap, it differs from 210 on.
        let mut seq = at(60, 140);
        seq.extend(at(142, 212));
        let right = read("right", 60, vec![CigarOp::Match(152)], seq);
        // The mirror: lacks one A, laid without the gap, differs at 140 and 141.
        let mut seq = at(139, 140);
        seq.extend(at(142, 300));
        let left = read("left", 140, vec![CigarOp::Match(161)], seq);
        let out = judged_on(contig.clone(), vec![writer, right, left]);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (139, vec![CigarOp::Match(2), CigarOp::Deletion(1), CigarOp::Match(159)]),
            "the left end slides the deletion to the run's end"
        );
        let cigar = &named(&out, "right").cigar;
        assert!(
            cigar.contains(&CigarOp::Deletion(1)),
            "the right end, two bases past the same run, was not moved: {cigar:?}"
        );
    }

    /// Review 2026-12-20 (A3). In a pileup of about 10,000 reads a position, the reads waiting
    /// in the rule's queue should be bounded as the look-ahead's are.
    #[test]
    fn review_the_queue_of_judged_reads_is_bounded() {
        use crate::read::misplacement::MAX_HELD_READS;
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_ends(true);
        let (mut into_rule, mut handed_on, mut most_waiting) = (0usize, 0usize, 0usize);
        for i in 0..30_000u32 {
            let start = 1 + i / 100;
            let r = read(
                &format!("r{i}"),
                start,
                vec![CigarOp::Match(30)],
                stretch(start, start + 29),
            );
            lookahead.hold(r, &reference).expect("in range");
            while lookahead.oldest_is_ready(false) {
                lookahead.release_to_read_ends(&reference);
                into_rule += 1;
            }
            while lookahead.pop_read_end(false).is_some() {
                handed_on += 1;
            }
            most_waiting = most_waiting.max(into_rule - handed_on);
        }
        assert!(
            most_waiting <= MAX_HELD_READS,
            "{most_waiting} judged reads waited at once; {handed_on} handed on before the end"
        );
    }
```

Expected at ad0be32c: A1 fails with `[Match(90), Deletion(1), Match(8)]`; A2 passes its first assertion and
fails its second with `[Match(152)]`; A3 fails with about 27,000 waiting and 0 handed on.

### B1 — module `read::misplacement::tests`

Helpers used: `read_of(reference, name, start, len, changes, mapq)` (`misplacement.rs:1163`), `ReadStray`,
`DEFAULT_MODEL` and `InMemoryRefSeq` through the module's imports, and the builders `with_clip_mismatch`,
`with_clip_gap_confirmed`, as in `a_clip_another_read_s_gap_explains_is_not_charged` (`:1310`).

```rust
    /// Review 2026-12-20 (B1). A read crossing a 2-base deletion in a run of 40 `A`, laid
    /// without the gap, matches to the run's far end and is clipped there. Another read writes
    /// the deletion, left-aligned to the run's start, 38 bases from the clip. Under `confirmed`
    /// the clip should go uncharged, as it does when the gap sits at the clip.
    #[test]
    fn review_a_clip_at_the_far_end_of_a_repeat_is_spared_by_the_gap_inside_it() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut bases: Vec<u8> = (0..1_000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"CGT"[(state >> 33) as usize % 3]
            })
            .collect();
        // 141..=180 is the run; from 181 on, `CGT` repeated, so that the clip shifted by two
        // bases differs at every base.
        bases[140..180].fill(b'A');
        for (i, base) in bases[180..260].iter_mut().enumerate() {
            *base = b"CGT"[i % 3];
        }
        let at = |from: u32, to: u32| bases[(from - 1) as usize..to as usize].to_vec();
        let reference = InMemoryRefSeq::from_contigs(vec![bases.clone()]);
        let run = |with_gap: bool| {
            let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL)
                .with_read_stray(ReadStray::Off)
                .with_clip_mismatch(true)
                .with_clip_gap_confirmed(true);
            let mut other = read_of(&reference, "other", 60, 100, &[], 60);
            if with_gap {
                let mut seq = at(60, 140);
                seq.extend(at(143, 161));
                other.seq = seq;
                other.cigar = vec![CigarOp::Match(81), CigarOp::Deletion(2), CigarOp::Match(19)];
                other.alignment_end = 161;
            }
            // 85..=140, 38 A, then 181..=186: aligned on 85..=178, the last 6 bases clipped.
            let mut clipped = read_of(&reference, "clipped", 85, 100, &[], 60);
            let mut seq = at(85, 140);
            seq.extend(at(143, 180));
            seq.extend(at(181, 186));
            clipped.seq = seq;
            clipped.cigar = vec![CigarOp::Match(94), CigarOp::SoftClip(6)];
            clipped.alignment_end = 178;
            lookahead.hold(other, &reference).expect("in range");
            lookahead.hold(clipped, &reference).expect("in range");
            let _ = lookahead.release().expect("held");
            lookahead.release().expect("held").ln_placed
        };
        assert!(run(false) < -5.0, "no gap {}", run(false));
        assert!(run(true) > -1e-3, "gap {}", run(true));
    }
```

Expected at ad0be32c: the first assertion passes (about −8.6: six differences in 100 compared bases at MAPQ 60),
the second fails with the same value, because the gap is recorded at 141 and the clip begins at 179.

## Checked and found sound

- **Off path:** described above; bit-identical charges, one size increase.
- **Index safety in `judge_right` / `judge_left`:** a read with no bases (`SEQ *`) returns at the `checked_sub`
  (`:391`) or the length check (`:525`); hard clips and padding are skipped by `last_run`/`first_run`
  (`:764–787`); an insertion or deletion as the outermost aligned operation makes `aligned_len` return `None`; a
  second soft clip on one side does the same. `observe` reads inserted bases through `get` (`:220`).
- **CIGAR arithmetic.** Worked by hand for every branch of `apply_right` and `apply_left`: the rewritten CIGAR
  consumes the same read bases, and the stated end (right) or the unchanged end (left) is the true end. For a
  left deletion placed where other reads write it, `head − before` equals the slide, so the last operation still
  ends at the first run's end; when the read does not reach that anchor, `M1` then the gap is an equivalent
  placement because `start ≤ anchor + slide`.
- **The slide** (`:547–564`): a deletion moves right while `ref[a+1] = ref[a+1+len]`; an insertion while
  `ref[a+1]` equals the inserted base it rotates past, and `inserted_at` applies the same rotation. Every slid
  placement is the same haplotype.
- **A read is never judged against its own indel:** the right end's search starts at its last run's first base,
  after its own last indel's anchor; the left end skips any indel whose pivot is past its first run (`:544`).
- **Pruning** of `events` (`:273–282`) and `shown` (`:283–289`) keeps everything a later read in stream order
  can ask for: the left end asks from `start − 201`, kept from `start − 202`; substitutions from `start`.
- **`N` bases** in the read or reference never equal anything (`same_base`, `:107–110`), so no fit passes through
  them, and no substitution with `N` enters `shown` (the look-ahead skips them, `misplacement.rs:673`).
- **Strand** plays no part in A, which is correct for a geometric rule; in B the adaptor test is
  direction-aware (`misplacement.rs:719–723`), matching `prepared_read.rs:326–335`.
- **The depth used by the column test** is taken before the look-ahead forgets the columns
  (`misplacement.rs:886–895`, before `:896–903`), and covers exactly the judged read.
- **Error path:** a reference error while holding resets the look-ahead and the rule's queue together
  (`generator.rs:858–861`).
- **B's gaps** are counted for held and context reads alike (`misplacement.rs:602–606`, `:616–618`), the read's own
  gap is subtracted (`:634`), and they are forgotten only 305 bases behind the next read's start (`:968–972`), so
  every gap a held read's clip can match is still there at its release.
- **B's buffers:** the clip reference is taken and put back (`:724`, `:777`), also when a fetch fails.

## Test coverage

A has four tests (`indel_read_end.rs:909–1065`); B has two (`misplacement.rs:1289`, `:1310`). Not covered:

- A: any slide (all four tests use a deletion that "cannot slide", `:808–822`) — test A2's left half covers it;
  an insertion slid at a left end; two indels fitting one end (`fits > 1`, the rightmost-pivot clip); a leading
  clip over `MAX_LEAD_CLIP`; the start ≥ 1 guard; the contig-end fallback; `reset`; and the generator with the
  rule on — no pileup-level test sets it, because the switch is read only from the environment
  (`generator.rs:1914`). A constructor flag in the generator's config would let a pileup test run it.
- B: a left clip; a gap that is an insertion; the slack's edge (`len + 5` and `len + 6`); the read's own gap
  not sparing it; the adaptor on a reverse read.

## Overall view

Both changes are research code that keeps its promise to stay out of the default path, and A's ordering
argument, the part most likely to break determinism, holds. A's rule is careful about the cases it lists; its
gaps are the cases its own premise ("an end that matches the reference is never touched") and its own symmetry
(left slides, right does not) imply. B's `confirmed` form misses the configuration it exists for whenever the
indel lies in a repeat. Before adopting either: the repeat-aware gap distance in B, the matching-clip check and
the right-end slide in A, a bound on A's queue, one strict parser per switch, and a spec section for each.
