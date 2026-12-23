# Code review: the read-level indel rule as the default, 2026-12-23

*Scope: the rule that re-reads a read end against an indel other reads of the sample write, as it stands at
`principled` 9b47eaa5. Line numbers are at that commit.*

- `src/read/indel_read_end.rs`, the whole file;
- its wiring in `src/read/misplacement.rs` (`with_read_ends`, `release_to_read_ends`, `pop_read_end`, the
  `observe` and `note_depth` calls), in `src/locus_generation/pileup/generator.rs:823–840`, `:1086–1090` and
  `:1916–1918`, and in `src/run/records.rs` (`reread_spellings_cut_short*`, `OneBaseReread`, `LongerReread`, the
  `PVC_INDEL_READ_END` settings) with `src/run/records/tests.rs`.

*What the rule does, for the reader who has not met it.* An aligner writes a gap only when the bases beyond it
pay for it. A read that ends a few bases past an insertion or deletion is therefore laid straight on, and its last
bases show as substitutions or are soft-clipped. The rule looks, for each end of each read, for an indel that
another read of the same sample writes with a gap and that explains those last bases; it then rewrites the end to
carry the indel, or soft-clips it when the sample's reads do not say which reading is right. It runs while the reads
are collected (`generate-psps`, or the first half of `call-from-alignments`), before the pileup is made. It has
been the default since 2026-12-22.

*How this review was made.* Every finding below was first reproduced with a unit test on the code at 9b47eaa5,
run in the dev container (`cargo test --lib read::indel_read_end`). The output each test gave is quoted. Two
findings are reasoned only, and say so. The earlier review of this code
(`day_ports_indel_read_end_and_clips_2026-12-20.md`) was made when the rule was a switch that stayed off; each of
its findings about the rule is marked here as still true, fixed since, or changed.

## Summary

**The rule's decisions are sound in the cases its authors measured, and its output does not depend on the number of
threads or on the order of reads that start at one position** (checked with a test that feeds the same nine reads
in both orders and compares every field, weight included). **What is wrong is at the edges of the range and in what
happens to a read after the rule changes it.**

- **Memory at very high depth.** The rule holds every read it has judged until the stream has moved 400 bases
  further on, with no limit: 27,000 reads at 10,000 reads a position, per sample. The step before it and the step
  after it both have a limit.
- **A read the rule moves to an indel is still weighed as if it had the substitutions the move explained.** In the
  test, a read with six such bases keeps an error floor of 1 in 1,000, where the same molecule aligned with the gap
  by the mapper gets 1 in 28,000.
- **A psp does not say whether the rule ran when it was written, and calling takes the answer from the environment
  of the calling run.** Known (todo topic 14, item 14); it matters more now that the rule is the default, because
  every psp written before 2026-12-22 is called as if the rule had run.
- **Three inputs no measured run contained are handled wrongly:** a contig end (a right end within 602 bases of it
  is compared against at most 16 bases of reference past the read, so on a contig shorter than about 1,200 bases
  right ends are hardly ever re-read); a CIGAR with a zero-length insertion or deletion (the walk stops with a
  division by zero); and a read whose alignment ends in an insertion (that partial insertion is proposed to other
  reads).
- **Two findings of the earlier review are still true:** a right end whose soft clip matches the reference is
  rewritten to an indel, and a right end does not reach a deletion written more than 60 bases back at the start of
  a repeat, while a left end does.

| # | severity | finding | where | shown by | kind of fix |
|---|---|---|---|---|---|
| 1 | Major | The queue of judged reads has no cap: 27,000 reads at 10,000 reads a position, per sample | `indel_read_end.rs:304`, `:510–526` | test, fails | no change to output below about 7,500 reads a position |
| 2 | Major | A read the rule rewrites or clips keeps the misplacement weight and error floor of the alignment it no longer has | `misplacement.rs:842–925`, then `indel_read_end.rs:483–488` | test, fails | alters calls: measure |
| 3 | Major | A psp records nothing about the rule, and calling decides from the environment how to treat its reads | `records.rs:261`, `:301–307`; `psp/header.rs` | reasoned | design question |
| 4 | Minor | A right end whose soft clip matches the reference is rewritten to an indel; a left end is not | `indel_read_end.rs:749–751`, `:767` against `:986–990` | test, fails | alters calls in principle: measure |
| 5 | Minor | A right end does not reach a deletion written more than 60 bases back, at the start of a repeat; a left end does | `indel_read_end.rs:752` against `:932–965` | test, fails | alters calls: measure |
| 6 | Minor | Within 602 bases of a contig's end a right end is compared against 128, 16 or 0 bases of reference past the read | `indel_read_end.rs:542–556` | test, fails | changes output only near contig ends |
| 7 | Minor | A zero-length insertion or deletion in a CIGAR stops the walk with a division by zero | `indel_read_end.rs:400–434`, `:957`, `:982` | test, panics | never reached through the shipped read preparation |
| 8 | Minor | An insertion a read's alignment ends in is proposed to other reads as if it were whole | `indel_read_end.rs:400–405` | test, fails | never written by bwa-mem |
| 9 | Minor | A reference window of about 1,350 bases is copied for nearly every read | `indel_read_end.rs:528–557` | reasoned; measured by the authors | not built here |
| 10 | Minor | The default behaviour has no specification | `doc/devel/ng/spec/` | search | document |
| 11 | Minor | Doc comments that describe the state before the rule was the default | `records.rs:291–292`, `:440–441`; `records/tests.rs:1807`, `:1815`; `misplacement.rs:391–393` | read | doc |
| 12 | Minor | Cases with no test: contig ends, hard clips, a read with no aligned bases, a reset between segments, the order of reads that start together | `indel_read_end.rs` tests | list below | tests |
| — | Nit | four small items | see Nits | — | — |

## The range the caller must cover

**One read a position.** One read writing an indel is enough to propose it, and at this depth nothing a single
sample shows can outweigh it: an end that fits one indel is rewritten, one that fits two is clipped. That is what the
module's documentation says and what the authors measured at 3 reads a position
(`day_2026-12-23_readend4.md` §4.3, in the dv-gap worktree). Not changed here.

**300 and 10,000 reads a position.**

- *Memory.* Finding 1. With the cap added, the rule holds at most 20,000 reads beside the 20,000 the look-ahead
  before it may hold.
- *Time.* Nothing is quadratic in depth. For each read the rule visits the indels written within 60 bases of its
  right end and 261 bases around its left end; the number of distinct indels there grows with depth (sequencing
  errors) but is bounded by the positions. Queueing a judged read is constant time unless its start moved, when it
  costs a scan back over the reads that start within 400 bases.
- *The decision.* "The sample carries it" is one likelihood comparison on the column's own depth
  (`column_calls_variant`). The module's figures were checked by running the function: one read in a column of one
  is a call; two suffice up to a column of 13; four are needed at 30. For scale, 7 at 60, 10 at 100, 27 at 300.

**One sample and thousands.** The rule's state belongs to one sample's read stream on one chromosome
(`generator.rs:1900–1923`: one `PreparedSampleReads`, and so one look-ahead and one rule, per sample; a sample
sequenced in several files is merged into one stream first, `read/input/sample_cursor.rs`). "The sample" in the rule
is therefore the sample, never the cohort and never one file of a sample. In `call-from-alignments` every sample's
stream is open at once, so the cost is per sample: at 30 reads a position and 150-base reads about 80 reads waiting
in the queue, about 80 KB at 1 KB a read (reasoned, not measured), so about 80 MB at 1,000 samples. A shallow sample
in which no read writes an indel is left as the aligner wrote it even when other samples show the indel; the
module's documentation says so.

## Findings

### 1. The queue of judged reads has no cap (Major)

- **Where:** `src/read/indel_read_end.rs:304` (the queue), `:510–514` (`take` puts a read in), `:519–526` (`pop`
  takes one out).
- **Problem:** a rewritten read can start up to 400 bases left of where the aligner put it, so a judged read waits
  until the stream has judged a read that starts 400 bases later. Nothing limits how many wait. The look-ahead
  before the rule releases its oldest read once it holds 20,000 (`MAX_HELD_READS`), and the walk after it has its
  own ceiling of 32,768 reads (`DEFAULT_MAX_ACTIVE_READS`); this queue between them has none.
- **Input:** 100 reads of 30 bases starting at each of positions 1 to 300 (about 10,000 reads a position).
  At 9b47eaa5: `27000 waited; 0 handed on before the end`.
- **Why it matters:** organelle genomes, collapsed satellites and amplicon panels reach such depths, and
  `call-from-alignments` holds one queue per sample. At about 1 KB a read that is about 27 MB a sample on top of the
  look-ahead's 22 MB.
- **Fix:** past 20,000 waiting reads, hand the oldest on. A read judged later whose left end would be rewritten to
  start before a read already handed on keeps its left end as the aligner wrote it, so the order of starts still
  holds. Below about 7,500 reads a position (20,000 × 150 / 400) the cap never binds and nothing changes.
- **Also:** `reset` clears the queue without giving its memory back (`:346`), unlike the look-ahead's `reset`
  (`misplacement.rs:525–535`). Fixed with the cap.

### 2. A rewritten read keeps the weight of the alignment it no longer has (Major)

- **Where:** `src/read/misplacement.rs:842–925` (`release` sets the read's chance of belonging here and floors its
  error), then `:492–498` (`release_to_read_ends`) hands it to `src/read/indel_read_end.rs:483–488` (`take`), which
  changes its alignment.
- **Problem:** the misplacement model counts a read's substitutions that the other reads of its columns do not
  confirm. From that count it sets the read's weight (`ln_placed`) and a floor on its error, up to 1 in 1,000. It
  does so before the rule runs. A read the rule then moves to a deletion still carries, as unconfirmed
  substitutions, the bases the deletion explains.
- **Input:** one read writes a one-base deletion; a second read of the same molecule ends six bases past it and is
  laid without the gap, so its last six bases differ from the reference. The rule rewrites it to `90M1D6M`. At
  9b47eaa5 its error is floored at 1 in 1,000 (`mq_log_err` −6.91) and its `ln_placed` is −0.0027. The same molecule
  given to the caller already aligned `90M1D6M` gets an error of 1 in 28,000 (−10.25) and `ln_placed` −0.000035.
- **Why it matters:** the reads the rule moves are counted for the indel at a weaker error than their neighbours,
  and the difference is largest where it matters most: at low depth, where a column cannot confirm the cut end's
  bases (four reads must show a base at 30 reads a position, two at 10, and at 3 it is rarely confirmed).
- **Fix:** judge the read's ends before it is weighed, and count only the part of the read the rule left as the
  aligner wrote it. The bases laid anew are either explained by the indel or, for a clipped end, no longer aligned,
  which is how a clip made by the aligner is already treated.
- **This alters calls.** Measured before proposing; see the report to the owner.
- *Earlier review:* its fifth finding, reasoned there; reproduced here.

### 3. A psp does not record the rule, and calling decides from the environment (Major; design question)

- **Where:** `src/run/records.rs:261` reads `PVC_INDEL_READ_END` at calling; `:301–307` chooses from it how a
  spelling two bases or more apart from another allele is re-read. Nothing about the rule is in
  `src/psp/header.rs`.
- **Problem:** the rule changes the reads `generate-psps` writes. Calling then treats one kind of locus differently
  depending on whether the rule ran: with the rule, a substitution spelling that looks like an indel cut short is
  re-read only in the samples whose reads lie on the side a cut read lies on (`LongerReread`); without it, in every
  sample. Calling takes "whether the rule ran" from its own environment. So:
  - a psp written before 2026-12-22, or with `PVC_INDEL_READ_END=one-base`, and called today is called as if the
    rule had run on its reads;
  - a psp written today and called with `PVC_INDEL_READ_END=one-base` gets the every-sample re-read on reads the
    rule already moved, which is the configuration that turned a true `1|2` into `1/1` at HG06807 chr14:73,937,068
    (`records.rs:278–284`);
  - a cohort of old and new psps is called with one setting for all.
  None is refused and none is reported.
- **Not demonstrated with a run.** The mechanism is in the code as cited.
- **Recommendation, not built:** write the setting into the psp header's parameters, as the read filters already
  are (`src/run/read_filter_provenance.rs`), and have calling take the per-sample choice from each psp, as the
  read-cap thinning was made to do for the read-stray model (2a5d852d). A psp without the key predates the rule.
  This is a decision about the psp header and about old files, so it is left to the owner.

### 4. A right end whose soft clip matches the reference is rewritten (Minor)

- **Where:** `src/read/indel_read_end.rs:749–751` and `:767` (right end); the left end is protected at `:986–990`.
- **Problem:** the rule's own statement is "an end that matches the reference is never touched" (`:22–23`). For a
  right end with a soft clip the code does not ask whether the clipped bases, laid straight on, match the reference.
  Inside a run of one base they match with the indel and without it, and the read is moved to an indel it says
  nothing about. The left end has a different guard (the read must have a base before the place the indel is
  written) that happens to cover this case.
- **Input:** ten `A` at 150–159; one read writes the deletion of one `A`. A read laid `95M3S` on 60–154 whose three
  clipped bases are the reference's own `A` at 155–157. At 9b47eaa5: `[Match(90), Deletion(1), Match(8)]`. The
  mirror read at the left end (`3S100M` from 155) is left alone.
- **Where it occurs:** bwa-mem does not clip bases that match, so not in the measured runs. Tools that clip by
  position do: primer trimming of amplicon reads, `fgbio ClipBam --clipping-mode Soft` on overlapping mates.
- **Fix:** an end with no mismatch whose clip, laid straight on, equals the reference is an end that matches the
  reference, at both ends.
- *Earlier review:* finding A1, still true for the right end.

### 5. A right end does not reach a deletion at the start of a long repeat (Minor)

- **Where:** `src/read/indel_read_end.rs:752` (the right end looks 60 bases back from its last base, at the place
  the indel is written) against `:932–965` (the left end looks 201 bases back and slides each indel right through
  the repeat, up to 100 bases).
- **Problem:** reads reach the rule with their indels written at the leftmost equivalent place. In a repeat that
  place is the repeat's start. A read ending just past the repeat's far end is more than 60 bases from it when the
  repeat is longer than about 60 bases, so the indel is not tried, although the same indel written at the repeat's
  far end is a few bases from the read's end.
- **Input:** 70 `A` at 141–210, one read writing the deletion of one `A` (written after 140). A read ending two
  bases past the run, `152M` on 60–211, stays `[Match(152)]`. Its mirror, starting two bases before the run, is
  rewritten to `[Match(2), Deletion(1), Match(159)]` from 139.
- **Why it matters little in the measured runs:** repeats this long are in the repeat catalog and are called on the
  tandem-repeat path. The two ends of a read should still follow one rule.
- **Fix:** try an indel written up to 100 bases further back when, slid right through the repeat, it comes within
  60 bases of the read's end. The fit test itself needs no change.
- *Earlier review:* finding A2, still true.

### 6. Near a contig's end a right end sees little or no reference past the read (Minor)

- **Where:** `src/read/indel_read_end.rs:542–556`.
- **Problem:** the rule copies the reference from 602 bases before the read to 602 after. When that runs past the
  contig's end the fetch is refused, and the code tries 128, then 16, then 0 bases past the read. A read rewritten
  to a deletion ends later than it did, by the deletion's length, and its bases have to be compared with the
  reference there. With 0 bases past the read no deletion can fit; with 16, none longer than 16 bases less the
  clip.
- **Input:** a 400-base contig; one read writes the deletion of base 395 (`95M1D5M` from 300); a second read of the
  same molecule is laid `90M` on 310–399. It should become `85M1D5M` ending at 400. At 9b47eaa5 it stays
  `[Match(90)]`. The same pair 250 bases earlier is rewritten (`cut_ends_are_rewritten_to_the_deletion_one_read_writes`).
- **Why it matters:** on a human chromosome the last 602 bases are telomere. On a reference of short contigs
  (amplicons, plasmids, unplaced scaffolds, an organelle) it is every read near an end, and on a contig shorter
  than about 1,200 bases every read.
- **Fix:** when the fetch is refused for running past the end, fetch up to the contig's last base, which the
  refusal reports.

### 7. A zero-length insertion or deletion stops the walk (Minor)

- **Where:** `src/read/indel_read_end.rs:400–434` (`observe` records it), `:957` and `:982` (`slide % inserted_len`).
- **Input:** a read with CIGAR `50M0I51M`, and a read whose left end has a mismatch. At 9b47eaa5: `attempt to
  calculate the remainder with a divisor of zero` at `:957`.
- **Reach:** not through the shipped read preparation: a read with any insertion or deletion goes through
  left-alignment, which drops zero-length operations (`src/alignment/indel_norm.rs:148–161`). The rule is a public
  type fed through a trait (`ReadPreparer`), and several tests feed it reads prepared otherwise, so the guard
  belongs in the rule.
- **Fix:** `observe` ignores an insertion or deletion of length 0.
- *Earlier review:* a nit there; reproduced here.

### 8. An insertion a read ends in is proposed to other reads (Minor)

- **Where:** `src/read/indel_read_end.rs:400–405`. An insertion at a read's start is left out
  (`ref_pos > read.alignment_start`); one as its last aligned operation is not.
- **Problem:** a read whose alignment ends in inserted bases may show only the first bases of a longer insertion.
  Recorded as an indel of that length, it is then proposed to other read ends.
- **Input:** a read `50M2I` and a read of the same molecule laid `96M` past the same place. At 9b47eaa5 the second
  becomes `[Match(90), Insertion(2), Match(4)]`.
- **Reach:** bwa-mem and bwa-mem2 soft-clip instead of ending an alignment in an insertion; other aligners and
  clipping tools can write it.
- **Fix:** `observe` records an insertion only when an aligned base follows it.

### 9. A reference window is copied for nearly every read (Minor, performance; not rebuilt)

- **Where:** `src/read/indel_read_end.rs:528–557`.
- **Problem:** whenever any indel is written within about 660 bases of a read, the rule copies about 1,350 bases of
  reference for it, before it knows whether either end has anything to explain. At 30 reads a position an indel,
  real or a sequencing error, lies that close to most reads.
- **Size:** the authors measured reading the alignments at 2,701 s against 2,359 s on five HG002 chromosomes with
  the rule's first version (`day_2026-12-19_indels.md` §10, dv-gap worktree), a seventh more. Not measured again
  for this review.
- **Suggested fix:** the look-ahead has already compared the read with the reference when the read went in. It can
  note whether any aligned base differs; a read with no such base and no soft clip cannot be changed and needs no
  window. Output stays the same. Worth doing only with a timing before and after.
- *Earlier review:* its seventh finding, unchanged, and now paid by every run.

### 10. The default behaviour has no specification (Minor)

`doc/devel/ng/spec/read_likelihoods.md` describes the one-base re-read at calling (`:2170–2191`). No file under
`doc/devel/ng/spec/` describes the read-level rule; it is described in the module's documentation and in day
reports that live in another worktree. Design principle 2 asks for the specification before adoption. The module
documentation is accurate and complete enough to be moved into `read_preparation.md` or
`locus_generation_pileup.md` almost as it is.

### 11. Doc comments that describe the state before the default changed (Minor)

- `src/run/records.rs:291–292`: `LongerReread::EverySample` is "the rule as it is by default". By default the other
  variant is in force since 2026-12-22.
- `src/run/records.rs:440–441`: "the longer case as it is by default", same.
- `src/run/records/tests.rs:1807`, `:1815`: "By default the same rows are re-read", and a variable `by_default`,
  for what is now the behaviour without the rule.
- `src/read/misplacement.rs:391–393`: reads "come out in the same order … Nothing else about a read changes".
  With the rule on, a read's alignment can change and reads come out in the order of their new starts.

### 12. Cases with no test (Minor)

The module has 17 tests, and each asserts an alignment or a count that a wrong implementation would change; none
asserts the implementation back to itself. Not covered at 9b47eaa5:

- a contig's first bases and last bases (finding 6 was found by writing the second);
- hard clips at either end; a read with no aligned bases; a record without bases;
- a reset between segments (an indel seen in one segment must not be proposed in the next);
- the order of reads that start at one position;
- every finding above.

Tests for each are added with the fixes. No pileup-level test drives the generator with reads the rule changes;
the generator's tests now run with the rule on, since it is the default, but none of their reads has an end to
re-read. Left open.

### Nits

- `indel_read_end.rs:586–602`, `:618–633`: a read is judged at its right end first, and the left end's questions
  ("is this base at least 20 bases from both my ends?") then use the right end as rewritten. For a short read the
  count of witnesses can be off by one. (Earlier review, unchanged.)
- `indel_read_end.rs:544–556`: a reference fetch that fails for another reason than the contig's end leaves the
  read unjudged without a word. The look-ahead has fetched the read's own span from the same reference a moment
  earlier, so only an I/O failure can reach this.
- `indel_read_end.rs:746–748`, `:927–928`: a mismatch at any base quality opens the fit test, while every other
  count in the look-ahead uses bases at quality 20 or more. (Earlier review, unchanged.)
- `indel_read_end.rs:99`: `END_REACH`'s comment cites `tmp/day/indels/endfix.py`, a scratch file that is not in the
  repository.

## Earlier review: what became of its findings about the rule

| earlier finding | now |
|---|---|
| A soft clip that matches the reference lets an end be rewritten (A1) | still true at the right end: finding 4 |
| A right end is not slid through a repeat (A2) | still true: finding 5 |
| The queue of judged reads has no cap (A3) | still true: finding 1 |
| A rewritten read keeps its old misplacement weight | still true, now reproduced: finding 2 |
| A reference window is copied for most reads | still true: finding 9 |
| A mistyped switch is silently the default | fixed: `IndelReadEndSetting::parse` refuses an unknown value (`indel_read_end.rs:150–160`), with a test |
| A psp records neither switch | still true: finding 3 |
| A rewrite can depend on where a segment boundary falls | still true, and by design narrower: since 34ccf11c an end is not re-read against a deletion that leaves the segment (`walk_within`, `:365–374`). A read that ends just before a segment is still never judged in it. Not rebuilt |
| `reset` does not shrink the queue | still true: fixed with finding 1 |
| Zero-length indel divides by zero | still true: finding 7 |
| An insertion as a read's last operation | still true: finding 8 |
| A clip where the read already ends is counted | fixed (`:855`, `:1107`) |

The findings of that review about soft clips in the misplacement weight (`PVC_CLIP_MISMATCH`) are outside this
review's area; that switch is still off by default.

## Checked and found sound

- **Thread count and read order.** One rule per sample per chromosome; every map is a `BTreeMap`; the queue keeps
  reads with one start in arrival order, and the walk sorts each batch by its own key. A test feeds nine reads, four
  of them starting at 100, three at 60 and two at 148, in both orders: alignments, differences, weights and error
  floors are equal to the bit.
- **State across segments, contigs and samples.** `reset` runs at every segment (`generator.rs:1086`) and clears
  the indels, the substitutions, the depths and the queue; a test holds a read writing a deletion, resets, and
  checks that a cut end after the reset is left alone. A new rule is built for each chromosome of each sample
  (`generator.rs:1916–1918`).
- **Contig start.** A left end that would start before base 1 cannot fit, because the bases before base 1 do not
  exist (`fits_from` asks `position >= 1`); tested with a deletion of base 5.
- **Hard clips, reads with no aligned bases, records without bases.** Hard clips are skipped and kept in place; a
  read that is all soft clip, and a record with no bases, pass through unchanged; tested.
- **A rewritten CIGAR consumes the same read bases** (asserted for every read by the tests' helper, and by a debug
  assertion in the rule).
- **The numbers in the module's documentation** about the column test (1 of 1; 2 up to a column of 13; 4 at 30)
  were recomputed and are right.
- **`PVC_INDEL_READ_END`.** One parser, an unknown value refused, each value's two effects tested
  (`indel_read_end.rs:2261–2295`; `records/tests.rs:1857–1870`, `:2188–2215`).

## Tests

The tests that reproduce findings 1, 2, 4, 5, 6, 7 and 8 are added to `read::indel_read_end::tests` with the
commit that fixes each; each fails at 9b47eaa5 with the output quoted in its finding. The tests of the cases under
"Checked and found sound" are added in one commit of their own.
