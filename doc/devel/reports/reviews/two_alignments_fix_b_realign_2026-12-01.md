# One haplotype aligned two ways, fix B: re-align each multi-event read beside a tract by one fixed rule (2026-12-01)

**What this is.** Phase 2, approach B, of the two-alignments work
(`two_alignments_case_catalogue_2026-12-01.md`). Near a repeat, an aligner can write reads of one
haplotype with different CIGARs, and pvc, which builds its candidate alleles from the CIGARs, then
sees two alleles where there is one. Approach B re-aligns, by one deterministic rule, the bases of
every read that has two or more differences from the reference in a short window over each STR
tract, so that equal bases get an equal description before either calling path reads them.
Branch `cq-fix-b-realign` (from `cq-two-alignments-cases`, 7b66e92e = `main` c72e8e66 plus the
catalogue); commits 70d18ee1 (first version), 207458e0 (final rule), fa99c822 and 3518e826
(tests, formatting).

**Answer.**

- **B wins the case catalogue.** Invented haplotypes (alleles called that no sample carries) fall
  from 181 to 155 over all categories, and right + split cases rise from 26 to 29, 26 to 28 and
  27 to 30 in the three constructed sources. The gain is the `del_plus_unit` family (the
  stuttering benchmark's chr1:813,131 shape) and `three_alleles`: at 20 samples × 100× both go
  from wrong to right in every source. No constructed case got worse. HG002, the previous STR-edge
  sites, the stuttering cases, tomato and issue 1 move by at most one case each (§3).
- **B loses a little on HG002's tandem-repeat benchmark.** Scored over each tract and 10 bases
  either side, it gets 2 to 7 tracts fewer right than `main` per class and depth (out of about
  1,400 to 3,600; §4). The per-site scorer of the fix-2 report says the same more strongly
  (21 sites better, 43 worse at 30×), though part of that is the scorer's preference for the
  truth's own way of writing a change (§4.2).
- **The full stuttering benchmark** (50 samples × 15×, 150,000 sample-segments) is unchanged
  within noise: 8 more right, 7 fewer wrong (§5).
- **Code removed: issue 1's rule 1 only** (79 lines and its tests). Rule 2 and the lone-misread
  rule had to stay; fix 2's re-read is untouched. B adds about 500 lines (§7).
- **By the brief's own test, "a fix that wins the catalogue but loses here is rejected", B as
  built should not be merged.** What it found is worth keeping: a fixed-score re-alignment cannot
  tell the stuttering case from a real deletion across a tract's edge except by a tie, and
  re-aligning the right flank costs homopolymer tracts (§2.2, §8).

## 1. The design

**When.** Each read, after the left-alignment both paths already make, in both paths: the STR
path for its own tract (`realign_reads_in_the_window`, `src/locus_generation/ssr.rs:860`), the
SNP/indel walk for each STR segment touching the region it walks
(`place_length_changes_beside_tracts`, `src/locus_generation/pileup/genome_walk.rs:1123`). Both
call one function, `realign_in_the_tract_window` (`src/locus_generation/tract_edge.rs:246`).
psp mode gets it too, since the psp is written from the same paths; the catalogue scores psp mode
exactly as direct mode (§3).

**Which reads.** Those with two or more *events* inside the window: a run of inserted bases, a
run of deleted bases, or a mismatch. A read with one event has one description once
left-aligned.

**The window.** The tract and the 15 bases before it (issue 1's rule-1 reach, and the flank the
STR path holds by default), and nothing after it (§2.3). Its edges are held by the read: the
reference base just outside each edge must be an aligned base of the read, and keeps its read
base; a read whose alignment has a gap across an edge is left alone. A read that starts inside
the window keeps its first aligned base; a read that stops inside it may end on any window base
but never on a gap, and soft-clipped bases stay clipped, so no gap is invented at a read end.

**The scores.** minimap2's short-read scores (`-x sr`: match +2, mismatch −8, a gap of *k*
bases −(12 + 2*k*)), so that B never prefers an alignment a real aligner would reject for its
score, with one change: inside the tract, a gap that adds or removes whole copies of the repeat
unit (the deleted bases repeat their neighbours, or the inserted bases repeat the bases before
them) scores −(8 + 2 × units). Base qualities are not used: reads with equal bases must get equal
descriptions, and neither minimap2 nor bwa uses them.

**Ties**, in order: fewer mismatches; then gaps nearer the tract (inside it or on its edge counts
as on it); then gaps further left. They are folded into the score (every score × 4,096; a
mismatch 64 dearer; a gap one point dearer per base from the tract, at most 63), so they never
overturn a score difference.

**Both paths must see one alignment.** The result depends only on the read, the reference over
the window and its anchor bases, the tract and its period. The window of a tract reaches at most
*g* − 1 bases into a SNP/indel region of *g* bases before it (`flank_reach`,
`tract_edge.rs:140`), so two tracts' windows share at most one anchor base, which neither moves.
The dispatcher tells each STR segment, and each walk the segments it touches, that reach
(`room_before`, `src/locus_generation/mod.rs:859`).

**Cost.** A dynamic-programming alignment of the window's read bases against at most 15 + tract
bases, with a loop over whole-unit gap lengths (up to 60 bases) in the tract's rows; only reads
with two or more events in a window, and windows over 400,000 cells are skipped. Not timed here
(the manager times all three fixes).

## 2. How the rule was chosen (HG002 tandem-repeat benchmark, 30× and 50×)

Every variant below was built behind temporary switches, run on HG002's 50,000 tandem-repeat
regions, and scored with the suite's tract scorer. Numbers are tracts right **over the tract and
10 bases either side** (the comparison that does not depend on where a call writes a flank
change), homopolymer / period 2 or more, at 30×. `main`: **3,556 / 2,948**. The full table, both
depths and the tract-only score, is `two_alignments_fix_b_realign_2026-12-01/hg002_tract_scores_research_arms.tsv`.

| variant | 30×, homopolymer / period ≥ 2 |
|---|---|
| no rule at all (issue 1's rules removed, no re-alignment) | 3,547 / 2,936 |
| first version: unit gap −8, ties leftmost, window ±15 | 3,543 / 2,943 |
| minimap2 scores only (no cheap unit gap), ties leftmost | 3,475 / 2,924 |
| minimap2 scores only, ties nearest the tract | 3,546 / 2,943 |
| unit gap −8, ties nearest the tract | 3,545 / 2,938 |
| unit gap −10, ties fewer mismatches then nearest, window ±15 | 3,547 / 2,939 |
| the same, window right edge at tract end + 3 / + 1 | 3,546 / 2,944; 3,549 / 2,941 |
| the same, window right edge at the tract's end | **3,557 / 2,940** |
| the same with issue 1's rule 2 and the lone-misread rule kept | **3,557 / 2,942** |

### 2.1 Ties nearest the tract

With minimap2's own rule, leftmost of equal placements, the re-alignment moved gaps across a whole
homopolymer and its flank whenever one sequencing error made two placements score alike. At
HG002 chr11:44,023,042 (a `T21` tract, truth `TC>T` just after it), reads with the `C` deletion
and one error had it moved 35 bases left, into the flank before the tract. Ties nearest the tract
recovered 71 homopolymer tracts at 30× over ties leftmost (3,475 to 3,546).

### 2.2 The price of a unit gap, and why it is a tie

A re-alignment sees two shapes as mirror images:

- **The stuttering case** (`del_plus_unit`, chr1:813,131): the haplotype has `AA` deleted before
  `(ATTTTT)6` and one more unit. A read written as a mismatch and a 4-base flank insertion, or as
  the deletion plus one unit in the tract.
- **A real deletion across a tract's edge** (HG002 chr10:36,516,991): `ATAC` deleted from the end
  of `(AAAT)n` and the flank. A read written as that deletion, or as one unit deleted inside the
  tract plus a mismatch.

With a whole-unit gap priced −*c*, the first is rewritten as deletion-plus-unit when *c* < 10 and
the second as unit-plus-mismatch at the same *c* < 10: no price gets both right, because the
two trade a mismatch (−8, and the +2 of the match it replaces) against a unit gap the same way. At
*c* = 10 both are exact ties, and **fewer mismatches** settles each the right way: the stuttering
read loses its mismatch, the real deletion keeps having none. The first version (*c* = 8) rewrote
the chr10 deletion as a unit and a SNP; aligner scores alone (no cheap unit) left the stuttering
case as today. This is the one place B needs a judgement the reads cannot make, and the tie rule
is what carries it; a real `ATAC`-type deletion that also carries a sequencing error inside the
window could still be rewritten.

### 2.3 The window stops at the tract's last base

Reaching into the right flank cost homopolymer tracts: 15 bases lost 10 of them at 30×, 3 bases
11, 1 base 8, against no right reach. A real flank change after a homopolymer (a deletion just
after a `T` run, HG002 chr11:44,023,042; chr12:79,204,778) was rewritten as a change of the run
when a read also carried an error. The cost of leaving the right flank alone is small for a
left-most aligner, which already writes an ambiguous change on that side inside the tract; the
issue 1 report found right-flank indels a tenth as common as left-flank ones. It costs issue 1's
case 2 (§6).

### 2.4 What did not help

Re-aligning only reads that span the whole window (3,542 / 2,939), only reads with an indel (no
change), skipping homopolymer tracts (homopolymers as with no rule at all), a dearer homopolymer
unit (no change).

## 3. The case catalogue

`benchmarks/two_alignments/run_catalogue.sh` with
`WORK=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases/tmp/two_alignments`, `THREADS=2`,
results in `results/20261201_140823/` there; `main` is the catalogue report's baseline,
`results/20261201_114253/`. Cases right / split / wrong; samples right / split / wrong / no-call
/ ambiguous; invented and missed haplotypes. psp mode scores exactly as direct mode in every
category where both run.

| category | `main` cases | B cases | `main` samples | B samples | invented `main` → B | missed `main` → B |
|---|---|---|---|---|---|---|
| constructed (minimap2) | 19 / 7 / 34 | **24 / 5 / 31** | 456 / 76 / 94 / 4 / 0 | 512 / 48 / 66 / 4 / 0 | 27 → **18** | 16 → 15 |
| constructed, bwa mem | 19 / 7 / 34 | **23 / 5 / 32** | 456 / 78 / 92 / 4 / 0 | 504 / 48 / 74 / 4 / 0 | 28 → **21** | 17 → 15 |
| constructed, with stutter | 19 / 8 / 33 | **24 / 6 / 30** | 458 / 77 / 92 / 3 / 0 | 514 / 49 / 64 / 3 / 0 | 26 → **17** | 16 → 15 |
| HG002 two-alignment sites | 45 / 10 / 29 | 45 / 11 / 28 | 45 / 10 / 29 / 0 / 0 | 45 / 11 / 28 / 0 / 0 | 31 → 30 | 33 → 32 |
| HG002, previous STR-edge sites | 32 / 11 / 52 | 32 / 11 / 52 | 32 / 11 / 52 / 0 / 9 | same | 47 → 47 | 59 → 59 |
| stuttering benchmark | 5 / 1 / 9 | 5 / 1 / 9 | 723 / 7 / 20 / 0 / 0 | 725 / 5 / 20 / 0 / 0 | 6 → 7 | 1 → 2 |
| tomato | 4 / 0 / 11 | 4 / 0 / 11 | 271 / 52 / 72 / 0 / 14 | 270 / 51 / 74 / 0 / 14 | 16 → 15 | 1 → 4 |
| issue 1 | 0 / 3 / 0 | 0 / 3 / 0 | 2 / 4 / 0 / 0 / 0 | 2 / 4 / 0 / 0 / 0 | 0 → 0 | 0 → 0 |

**Every case whose verdict changed** (direct mode; samples right / split / wrong):

| case | `main` | B |
|---|---|---|
| `del_plus_unit`, 1 sample 100×, all three sources | split 0/1/0 | **right** 1/0/0 |
| `del_plus_unit`, 20 samples 100×, all three sources | wrong 8/8/4 | **right** 20/0/0 |
| `del_plus_unit`, 20 samples 3× (minimap2) | wrong 8/5/7, 4 invented | wrong 17/0/3, 1 invented |
| `three_alleles`, 1 sample 100×, all three sources | split | **right** |
| `three_alleles`, 20 samples 100×, all three sources | wrong 9/8/3 | **right** 20/0/0 |
| `three_alleles`, 20 samples 3× | wrong 7/4/9 | wrong 15/0/5 |
| `del_plus_unit_long_repeat`, 1 sample 100× (minimap2, stutter) | wrong 0/0/1 | **right** |
| `del_plus_unit_long_repeat`, 20 samples 100× | wrong 8/0/12 | wrong 14/0/6 (bwa: 9/0/11, one more invented) |
| HG002 chr4:73,191,312 at 30× | wrong | split |
| stuttering chr1:813,104 (the known chr1:813,131) | wrong 44/2/4, 1 invented | wrong 46/0/4, 2 invented |
| tomato SL4.0ch09:6,205,499 | wrong 39/0/2 | **right** 41/0/0 |
| tomato SL4.0ch10:57,528,935 | right 14/0/0 | wrong 13/0/1 |
| tomato SL4.0ch02:39,749,763 | wrong 12/1/2 | wrong 12/0/3 |
| tomato SL4.0ch01:3,412,469 (guard) | wrong 33/0/1 | wrong 31/0/3 |
| tomato SL4.0ch01:73,330,908 | 3 invented | 2 invented |

**By depth**, constructed (minimap2), cases right / split / wrong and invented: 1 sample 3×,
1/0/14 and 5 in both; 1 sample 100×, 9/5/1 and 1 → **12/3/0 and 0**; 20 samples 3×, 0/0/15 and
17 → 0/0/15 and **11**; 20 samples 100×, 9/2/4 and 4 → **11/2/2 and 2**. HG002 two-alignment
sites: 5× and 300× unchanged; 30×, 18/4/6 → 18/5/5.

**What B does not reach.** Tomato SL4.0ch06:14,511,632 is still wrong in all 39 accessions: its
`+A`, `−TT`, `+AC` lie in SNP/indel ground with no STR tract within reach, and B works only in
tract windows. The previous STR-edge sites did not move at all: most are reads cut short beside a
repeat or real SNPs beside deletions (fix 2's ground), which are one-event reads or ambiguous
rather than written two ways.

## 4. HG002 tandem-repeat benchmark, 5× to 50×

`call-from-alignments --defaults --call-satellites --refine-genotypes off --threads 2` on the
benchmark's BAMs over the 50,000 Tier-1 regions, the runner of the fix-2 report
(`run_hg002_arms.sh` in this report's folder). Both `main` and B were run here; `main` is the
binary the catalogue baseline was measured with.

### 4.1 The suite's tract scorer

`benchmarks/lib/tract_qual_experiment.py` with `--truth-errors`, over the 21,416 tracts of
`main`'s typing (`score_tr.sh`). Tracts right, tract only / tract ± 10 bases:

| depth | class | truth-variant tracts | `main` | B | change (tract ± 10) |
|---|---|---|---|---|---|
| 5× | homopolymer | 3,944 at 30× | 1,988 / 1,941 | 1,985 / 1,937 | −4 |
| 5× | period ≥ 2 | 3,397 at 30× | 1,429 / 1,404 | 1,426 / 1,404 | 0 |
| 10× | homopolymer | | 2,934 / 2,915 | 2,932 / 2,911 | −4 |
| 10× | period ≥ 2 | | 2,356 / 2,359 | 2,351 / 2,352 | −7 |
| 30× | homopolymer | | 3,545 / 3,556 | 3,543 / 3,554 | −2 |
| 30× | period ≥ 2 | | 2,922 / 2,948 | 2,917 / 2,941 | −7 |
| 50× | homopolymer | | 3,612 / 3,630 | 3,613 / 3,627 | −3 |
| 50× | period ≥ 2 | | 2,956 / 2,984 | 2,951 / 2,980 | −4 |

The research build with the same scores and window (§2's last row) got 3,557 / 2,942 at 30×. The
final build differs from it only in the left reach beside a short SNP/indel region (*g* − 1
bases rather than (*g* − 1) / 2); that is worth 1 to 3 tracts here, within what one changed read
moves.

### 4.2 The fix-2 report's per-site scorer

`sitecmp.py` via `score_hg002.sh` (`str_edge_fix2_early_stop_2026-11-30/`): sites where the two
call sets differ, B better / worse than `main` against the truth.

| depth | sites | better | worse | same |
|---|---|---|---|---|
| 5× | 74 | 14 | 26 | 34 |
| 10× | 96 | 15 | 37 | 44 |
| 30× | 141 | 21 | 43 | 77 |
| 50× | 149 | 21 | 37 | 91 |

**Read with care.** This scorer splits a change into sites at record boundaries, so it rewards a
call set that writes a flank change the way GIAB's truth writes it, in the flank. Calibrated on
the same data, it scores *no rule at all* against `main` as 116 better and 13 worse at 30×, the
opposite of the tract ± 10 score (−9 / −12). B moves changes into tracts, so part of its loss
here is that preference. Part is real: the worse sites at 30× include a 12- to 40-base insertion
in `(TTCT)7` called as a spurious heterozygote (chr12:101,235,190) and a missed `+AAA` after an
`A4` (chr14:103,144,995).

## 5. The full stuttering benchmark

The catalogue's cohort (50 samples × 15×, `design=pcr`, minimap2), called whole at 2 threads and
scored by the suite's scorer (`benchmarks/suite/lib/stutter_score_callers.py`;
`run_stutter_full.sh`). Sample-segment cells:

| | right | length right | wrong | called reference | false call | reference right |
|---|---|---|---|---|---|---|
| `main` | 57,173 | 36 | 2,372 | 1,705 | 2,960 | 85,754 |
| B | 57,181 | 37 | 2,365 | 1,703 | 2,962 | 85,752 |

Bundles: identical (10,550 right in both); B does not touch them.

## 6. Issue 1, the misread rule and fix 2

- **Rule 1** (move a flank indel pinned by a mismatch onto the tract) is removed: a read it acted
  on has the indel and the mismatch, two events, and B's tie toward the tract places the length
  change the same way. All five tracts at 30× that `main` gets right and *no rule at all* gets
  wrong (the tract-only verdicts) are right with B.
- **Rule 2** (split an insertion on the tract's last base after its leading units) stays, run
  after the re-alignment in both paths (`split_an_edge_insertion_at_the_units`,
  `tract_edge.rs:722`). A read whose only event is that insertion has one description, so B leaves
  it, and the whole-insertion junction rule then gives its units to the flank. Issue 1's case 2
  reads carry the insertion and a mismatch on the base after the tract, which is B's anchor, so
  they too have one event in the window; without rule 2 the end-to-end test
  `an_edge_insertion_starting_with_a_repeat_unit_is_split_between_tract_and_flank`
  (`src/run/tract_edge_length_changes.rs`) fails and the catalogue's issue-1 sample count drops
  from 2 right to 1. Keeping rule 2 also gains 2 period-≥ 2 tracts at 30× (§2).
- **The lone-misread rule** (`lone_misread_leftover_as_a_lower_bound`, `ssr.rs:1049`) stays with
  rule 2, whose misread leftovers it exists for.
- **Fix 2's re-read** (`reread_spellings_cut_short`, `src/run/records.rs:287`) is untouched. B
  does not change reads cut short beside a repeat: a read that stops inside the slide stretch
  shows the deletion as one event or none, and is ambiguous rather than mis-described; B never
  extends a read past where it stops.
- **Split calls** (an STR and its neighbouring SNP as two unphased records) are not addressed: B
  changes where a change is written, not how records are merged.

## 7. Code

`git diff --stat 7b66e92e -- src`: 1,173 lines added, 548 removed in five files, the bulk of it
the re-alignment (`tract_edge.rs`) and its tests (`tract_edge/tests.rs`, 19 tests: the
stuttering shape, issue 1's cases 1 and 2, the edge deletion of §2.2, a unit-completing SNP, a
read stopping in the window, equal-score alignments converging, `=`/`X` CIGARs, rule 2). Removed:
rule 1 (`move_a_left_flank_indel_onto_the_tract`, 79 lines) and its unit tests; rule 2's unit
tests are kept, ported to its new entry point. B adds code;
it does not make special cases unnecessary beyond rule 1.

**Tests**: `cargo test --lib --tests`, 5,338 passed, 0 failed, 9 ignored, and every integration
test file, `tests/module_architecture.rs` included. Apart from rule 1's unit tests, removed with
it, no existing test was changed; the end-to-end issue 1 tests in
`src/run/tract_edge_length_changes.rs` pass unchanged.

## 8. The gate

`./scripts/code_quality_oracle.sh --identity` in this worktree (commit 3518e826; log kept as
`gate_identity.log` in this report's folder): **42 of the 58 recorded outputs differ from the
baseline, 16 are identical.** Identical: both repeat catalogs, all twelve `tomato3x` outputs (one
accession at about 3 reads a position, from CRAM and from BAM: few reads there have two events in
one window) and 2 of the 15 `tomato16` psps. Different: every `hg002`, `tomato1`, `tomato63` and
`tomato315` output, and the rest of `tomato16`. That is expected of a change to how reads are
described, and the differing psps show it is this change: a psp is written before calling, so the
unrelated contamination change that leaves four `tomato16` outputs stale on the baseline cannot
reach them. The baseline was not re-recorded, and `main`'s own gate outputs were not available
here, so which of the four stale `tomato16` outputs also move because of B is not separated.

## 9. The range

- **Cohort size.** B decides per read, from the read and the reference; one sample and thousands
  get the same rewrite of each read, and the cost grows with the number of reads, not samples.
  In the catalogue it helps most where a cohort pools reads of one haplotype written two ways
  (20 samples × 100×), and at one sample × 100× it turns `del_plus_unit` and `three_alleles`
  from split to right.
- **Depth.** At 3 reads a position few reads carry two events in one window, so B changes little:
  1 sample × 3× is unchanged in the catalogue, 20 samples × 3× lose 6 of 17 invented haplotypes.
  At several hundred reads the cost is one small alignment per multi-event read; HG002 at 300×
  ran through the catalogue without trouble but was not timed. At depth, the HG002 loss of §4
  comes from reads whose sequencing errors make a different description tie or win.
- **Read length.** Measured only on 148- to 151-base short reads. The scores are minimap2's
  short-read scores; long reads (PacBio, ONT) carry far more indel errors, so nearly every read
  would have two events in every window and the fixed scores would not match their error
  profile. B should be off for long-read input, or its scores parameterised, before it meets one
  (open question 3).

## 10. Risks

- **The tie of §2.2 carries a judgement the reads cannot make.** A real deletion across a tract's
  edge whose read also has a sequencing error in the window can be rewritten as a unit change and
  a SNP, and the reverse.
- **The right flank is left as the aligner wrote it**, so a two-alignments shape on that side (an
  insertion pinned by a mismatch just after the tract) is not fixed, and issue 1's case 2 still
  depends on rule 2.
- **Bundles are not re-aligned** (neither path rewrites a read there today either).
- **B changes representation**: a flank change the truth writes in the flank can now be written
  in the tract, which no rebuilt-haplotype scorer minds but an allele-exact comparison does.

## 11. Open questions for the owner, with recommendations

1. **Merge B?** Recommendation: **no, not as is.** It wins the catalogue (26 fewer invented
   haplotypes, the stuttering shape right at 100×) but loses 2 to 7 tracts per class and depth on
   HG002, the brief's rejection criterion. Keep the branch's findings for whichever fix is chosen:
   the mirror-image tie of §2.2, and that re-aligning the right flank costs homopolymer tracts.
2. **If B is wanted for its catalogue gains**, the cheapest version to evaluate next is B limited
   to tracts of period 2 or more (homopolymers as `main`), since the HG002 homopolymer loss and
   the `del_plus_unit` gain are in different classes. Not measured here.
3. **Long reads.** If B is merged in any form, turn it off for reads longer than about 300 bases
   until it is measured on them.

## Files

In `doc/devel/reports/reviews/two_alignments_fix_b_realign_2026-12-01/`:

- `run_hg002_arms.sh` — one arm of the HG002 benchmark at 5× to 50× (2 threads), with the fix-2
  report's runner; `score_tr.sh`, `tr_summary.sh` — the suite's tract scorer on an arm, and the
  per-class summary;
- `run_stutter_full.sh`, `stutter_summary.sh` — the full stuttering benchmark and its outcome
  counts;
- `gate_identity.log` — the gate's identity pass on the final commit;
- `hg002_tract_scores_research_arms.tsv` — every research variant of §2, tract-only / tract ± 10,
  per class and depth. The variants were built with temporary environment switches in
  `tract_edge.rs` that are not in the final code; §2 names what each one changed.
