# STR edges: what is left, and where to start (handoff, 2026-11-30)

This document hands a research task to a new session. It says what has been done at the edges of
STR segments since GitHub issue 1, what is still open, and what the owner has already decided. Read
it, then the two reports it cites, before reading any code.

## The task

Find out whether the caller can tell **a real repeat-length change from stutter when the evidence
for it is spread across reads**, and propose a design if it can. Two concrete cases motivate it.
Both are measured but unbuilt:

1. **A flank SNP that completes a repeat unit.** A SNP next to a repeat turns the flank's last
   base into one more copy of the unit. A read showing the SNP plus one more unit is then exactly
   as well explained by "a real allele, SNP plus one more unit" as by "the SNP alone, plus stutter
   of the longer run the SNP creates". The read's bases are the same in both cases. What tells
   them apart is the share of SNP-carrying reads that also carry the extra unit:
   - the reporter's case 1 (issue 1): 5 of 5 reads, a real allele;
   - HG002 chr7:100,179,264 at 300×: 7 of 58 reads (12%), against 2.4% stutter on the other
     copy's 13-base run. That is the stutter of the 18-base run the SNP creates, and the truth
     has the SNP alone.

   Today the issue 1 fix moves the insertion into the tract in both cases. That is right in case 1
   and wrong at chr7. On HG002 at 30×, 88 tracts have the SNP plus a real length change, and the
   fix calls 15 more of them right. 196 tracts have the SNP alone, and the fix lost one of them
   (chr7, at 30× only).
2. **A misread last base counted as repeat units.** Rule 2 of the issue 1 fix splits an insertion
   on the tract's last base where the repeat's units stop. When a read misreads its last tract
   base, rule 2 counts the bases before the misread as extra units. Examples:
   - HG002 chr17:7,312,110: 19 of 30 reads show 26 `T` then an `A`; the truth is `T27`;
   - chr6:10,870,621 and chr10:38,115,067.

   A guard that refuses the split was measured and does more harm than good (see Measured, below).
   The untested alternative is to treat such a read as **partial**: drop it from the tract's length
   count, as reads that do not span the tract already are, instead of letting it fall back to the
   reference length.

The deliverable is a research report (see Deliverable, below), not code. The owner decides what is
built.

## What the owner has already decided

- **Only fixes 2 and 3 of the STR-edge fixes were merged**; fix 1 is held. Fix 1 set aside reads
  that start inside the repeat, as evidence for an insertion claimed at the junction. Its net
  effect was +1 to +2 HG002 tracts, −5 cells on the stuttering benchmark, and 215 tomato genotype
  changes with no truth to judge them. It lives on branch `cq-str-edge-fixes` (commit 953e2f70)
  if it is ever revisited.
- **A right-flank mirror of rule 1 is not wanted.** At 2 of the 10 tracts where it would act, the
  truth has a real flank deletion that the mirror would pull into the tract.
- **The homopolymer guard for the SNP shape stays reverted.** It turned 7 right calls wrong for
  each one it fixed.
- **BAQ-processed input is unsupported.** The benchmark's tomato CRAMs were switched to non-BAQ
  files on 2026-11-30. `benchmarks/tomato1/crams/` holds the new files; the old BAQ'd ones are in
  `crams_baq_old/`. Two tomato63 sites that looked like calling defects (3505539, 3412469) were
  caused by BAQ input.
- **Whether a duplication-filter fit on small panel regions is good enough** is a trade-off left
  to the user. Do not design a fit shared across psps.

## What is merged (on `main` or `code-quality`)

| What | Where |
|---|---|
| The issue 1 fix. Rule 1: a flank indel within 15 bases, pinned by a mismatch, moves onto the tract's edge. Rule 2: an edge insertion splits where the units stop. | `src/locus_generation/tract_edge.rs`; tests in `src/run/tract_edge_length_changes.rs`; merge 3a2ad0db |
| A requested region that starts inside a tract keeps the insertion whole | commit e2d7218c |
| Fix 2: a SNP seen in at least half as many complete reads as a deletion is kept as its own haplotype, not re-read as the deletion cut short (HG002 chr10:28,797,708) | merge 8e512229 |
| Fix 3: in the edge-deletion merge, ties go to the nearest whole haplotype | merge 8e512229 |
| The HG002 tandem-repeat scorer placed tracts one base early; now `TRACTS_VERSION = 2` | `benchmarks/suite/bench/hg002_tr.py`, b27569a9 |
| Two GIAB truth errors scored in their own class: chr9:114,630,279 and chr2:199,167,450 | `benchmarks/suite/data/hg002_tr/truth_errors.tsv` |
| HipSTR's region file was one base early; now 1-based (`HIPSTR_REGIONS_VERSION = 2`) | merge 59768285 |

## Measured, and not worth fixing now

From `str_edge_after_issue1_2026-11-30.md` §7, on the stuttering benchmark (pcr design):

| Shape | How often | Cost today | Proposed fix |
|---|---|---|---|
| Misread last base counted as units | 33 loci per 1,000 STR segments (50 samples × 15×) | 13 wrong genotypes in 150,000 | "Refuse a one-base remainder" guard: 0 right, 1 wrong. "Refuse a remainder one base off a unit": 1 right, 11 wrong |
| Reads that stop before the pinning mismatch | 0 here; 1 HG002 tract in 21,416 | — | not built |
| SNP completes a unit | 0.3 per 1,000 segments | 0 wrong | the simulator cannot test it (see below) |

The guards fail because a refused read falls back to the reference length. At segment 380, truth
`(CA)34` on both copies, one read showing 33 units then `CT` turned a right `(CA)34` call at GQ 16
into `(CA)28/(CA)34` at GQ 4. That is why "treat it as partial" is the idea worth testing.

## Why the benchmark cannot settle the SNP shape yet

The stuttering simulator stutters each allele at the rate for its own repeat count, not for the
longer run a flank SNP creates (`examples/ng_str_stutter_benchmark.rs`, lines 3367–3373). A
simulated SNP haplotype therefore behaves exactly as the caller assumes, and the shape costs
nothing there. Flank SNPs that complete a unit are also about ten times rarer in the simulation
than on HG002: 1.2 per 1,000 segments against 13. Measuring the shape properly needs the simulator
to stutter the run as a sequencer would see it.

## Questions the research should answer

1. **The pooled signal.** For the SNP shape, what statistic separates a real allele from stutter?
   For example, the share of SNP-carrying reads with the extra unit, compared with the stutter rate
   expected for the longer run. Two decisions follow:
   - **Where it would live:** candidate selection, the likelihood (scoring the SNP haplotype's
     stutter at the length of the run it creates), or a joint haplotype model in the style of
     HipSTR.
   - **What each option costs:** for example, a new psp field.
2. **The range.** How does each option behave at one sample and at thousands, and at 3 reads a
   position and at several hundred (`CLAUDE.md`, "the range, not the example")? At 3× a single
   sample has one or two SNP-carrying reads, so the share is noise. Say what the design does there.
   "Fall back to today's behaviour" is an acceptable answer; a confident wrong call is not.
3. **Pooling across samples.** A cohort can pool SNP carriers. Does the existing per-locus
   allele-frequency machinery (`calling/inference/`) already give this, or would it need new
   evidence?
4. **The partial-read idea for misread last bases.** If a read whose split leaves a one-base, or
   off-by-one, remainder is dropped from the length count instead of refused, what does that change
   at HG002 chr17, chr6 and chr10, and on the stuttering benchmark? Measure it with a scratch
   build, as the earlier guard measurement did; do not merge it.
5. **The simulator change.** What would it take for the stuttering simulator to stutter the run a
   flank SNP creates? Is it a contained change, and what would it do to the benchmark's existing
   figures?

## Where things are

- **Reports:**
  - `doc/devel/reports/reviews/issue1_str_neighbour_split_2026-11-28.md`, the analysis behind the
    issue 1 fix;
  - `doc/devel/reports/reviews/str_edge_after_issue1_2026-11-30.md`, what remained after it. §3
    covers the SNP shape, §4 the HG002 losses, §7 the stuttering measurements.
- **Code:**
  - `src/locus_generation/tract_edge.rs` (rules 1 and 2);
  - `src/locus_generation/ssr/` (the STR path's per-read measurement);
  - `src/calling/allele_candidates/ssr.rs` (STR candidate selection);
  - `src/calling/likelihood/ssr_emission.rs` (the STR emission, where stutter is scored);
  - `src/run/edge_deletion_gathering.rs` (merging STR and generic records).
- **Benchmarks:**
  - HG002 tandem repeats: `benchmarks/suite/bench/hg002_tr.py`. Use `--truth-errors`, and use
    both comparisons: tract-only, and the tract plus 10 bases either side.
  - The stuttering benchmark: `examples/ng_str_stutter_benchmark.rs`, and its runs under
    `benchmarks/`.
- **The issue 1 reporter's three cases:** `/Users/jose/devel/pop_var_caller/tmp/issue1/download/`.
  The reporter is trusted, and running our own `pvc` on their data files is allowed. Do not
  execute their scripts.
- **Per-read inspection:** `pvc dev inspect-psp`.

## How to work here

- **Read first:** the repo `CLAUDE.md`, and both writing skills: `ai/skills/clear-technical-writing/`
  for the report, and `ai/skills/reporting-in-chat/` for replies to the owner.
- **Worktrees:** create your own, from `code-quality` (or `main` once it has caught up), as `../pop_var_caller-<name>`. Scratch goes in its
  `tmp/`. **Never a bare `git stash`**: the stash is shared with every worktree and session, so use
  a WIP commit instead.
- **Tests run without `--release`:** `cargo test --lib <module>`. Native cargo on the laptop is
  fine, with at most 4 threads for anything you time.
- **rick** (`joxi@rick.comav.upv.es`) has podman, and `./scripts/dev.sh` works there. Ask the
  owner before launching anything on it, and check `uptime` and the top processes first: other
  sessions run jobs there. Run nothing on kimura.
- **Output changes are the owner's decision.** The code-quality gate
  (`scripts/code_quality_oracle.sh --identity`) shows which outputs move. Never re-record its
  baseline.
- **Quote every measurement with what it covers:** HG002 is one sample at 30× and 50×; the tomato
  cohort is 63 samples at about 11 reads a position; the stuttering benchmark is simulated.

## Deliverable

A report, `doc/devel/reports/reviews/str_edge_pooled_evidence_<date>.md`, on a branch of your own.
It should:
- answer the five questions above;
- end with a ranked list of options, each with what it would fix, what it would risk, what it would
  cost, and how it behaves across the input range;
- include any scratch measurements, with how they were made.

Commit only the report; verify every citation in it. Bring the owner a short summary and a
recommendation, not the whole report.
