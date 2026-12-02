# Two-alignments fix A: low-quality flank bases written as unknown (2026-12-01)

**What this is.** The step after `two_alignments_fix_a_final_2026-12-01.md` (the *final report*),
which found the last weak spot of fix A. Fix A calls every STR repeat as one record over the repeat
and up to 6 flank bases a side (the *window*). It wrote a window-flank base read below Phred 20
into the psp as the reference's letter, so that a misread there would not make a read a sequence
of its own. In a homozygous carrier of a flank SNP, that turned the carrier's low-quality
alternative bases into reference reads. Two harms followed:

- the hidden-duplication filter lost its strongest evidence against a duplication: a sample with
  no reference reads. At SL4.0ch01:15,078,668 on tomato its ratio was 8.6 under A against −72.6
  in `main`;
- genotypes were biased towards the reference.

The owner approved writing such a base as unknown instead. This step builds that (§1), measures
it against A before this step and against `main` (§2), adds three sentences to `doc/user` (§3),
and checks the cross-platform digests on Linux (§4).

The builds compared:

| name here | commit | what it is |
|---|---|---|
| `main` | c72e8e66 | as in the final report |
| A-before | 689e6972 (binary built at 23b61db6) | fix A as the final report measured it |
| **unknown bases** | **cda14209** | this step |

Scripts are in `two_alignments_fix_a_final2_2026-12-01/` beside this report; they write under the
worktree's `tmp/`. `run_all.sh` runs every measurement below.

**Answer.**

- **Kept: it wins on balance.** On tomato, 7 of the final report's 11 windows keep the flank change
  `main` keeps, against 3. Every homozygous carrier at SL4.0ch01:15,078,668 now shows 0 reference
  reads; A-before showed 1 or 2 in four of the first seven. On HG002 every tract scorer is at
  or above A-before at every depth. The case catalogue gains 1 HG002 case and 2 earlier STR-edge
  cases; on its tomato cases 11 more samples come right. The stuttering benchmark is unchanged.
- **Two costs.** First, HG002 at 30× calls 27 more false flank variants than A-before (77 against
  50), most beside a homopolymer: reads that showed the right base at low quality used to count
  for the reference there, and now count for nothing (§2.4). Second, the psps hold more rows and
  calling retires 0.3% to 3.7% more instructions than A-before (§2.7).
- **The distinct-sequence count is back at the masked level where it matters.** Candidate
  selection sees 2.17 distinct sequences per STR locus and sample on HG002 at 30× (masked: 2.15;
  unmasked: 3.12), and 1.25 on tomato (masked: 1.27). The psp itself holds more distinct byte
  strings (6.14 on HG002), because a read's unknown bases fall at different places; they cost rows,
  not candidates.
- **A first build lost 699 HG002 homopolymer tracts at 30×** and was fixed before measuring (§1.3).
- **Tests and gate.** 5,368 library tests and the integration tests pass; clippy is clean. The
  gate's three passes agreed with each other; outputs differ from the baseline by design (56
  files, as for A-before).
- **Linux digests: not run.** rick was busy with another session's runs for the whole three
  hours allowed (§4); they remain the one check before merging.

## 1. The change

### 1.1 What an unknown base is

`SsrLocus::mask_window_flanks` now writes `N` (`locus_generation::UNKNOWN_BASE`) over a window-flank
base read below Phred 20. The psp field holding observed bases is raw bytes, so no field changes,
and the format stays 1.2: `main` never wrote 1.2, and no 1.2 file was released.
`psp_file_format.md` ("Format 1.2") describes the change.

An `N` says the read could not read that base. **Every comparison of a read with a sequence treats
it as agreeing with any letter** (`agrees_where_known`, and its two partial-read forms). Only the
read's `N` is a wildcard, never a candidate's or the reference's.

| where | what an `N` does there |
|---|---|
| STR emission (`ssr_emission.rs` `letter_score`) and the misread-after-a-run comparison (`misread_context.rs`) | scores nothing — a factor of one, the same against every candidate — so it moves no genotype and does not push a read towards the outlier term |
| psp record head, non-reference read count (`non_reference_and_compared_reads`) | agrees with the reference, as the masked letter did |
| stutter census (`census/writer.rs`) | a window flank whose only differences are `N`s is the reference's, so the read stays in the stutter fit |
| candidate selection (`deciding_partial_reads.rs`) | see §1.2 |
| flank tallies of the flank-and-repeat candidates and of the hidden-duplication filter's flank records (`flank_and_repeat_candidates.rs`) | an `N` flank counts for the one flank it agrees with (the reference's included), for none where it agrees with two; it is never offered as a flank of its own |
| `AD` (`run/records.rs`) | a dropped spelling with an `N` counts for the one written allele it agrees with; where it agrees with two, its reads stay in `DP` only |

### 1.2 Candidate selection

A spelling holding an `N` is never a candidate (`SelectionGround::can_score`). Its complete reads
move, in the copy selection reads, to the sequence it stands for:

1. the one sequence of the table without unknown bases that it agrees with, where exactly one does;
2. where none does, **the spelling with its window's unknown bases read as the reference's**,
   added to the copy's table if absent. This is the sequence the old masking would have written,
   so reads whose low-quality bases fall at different places still pool into one sequence;
3. where two agree, nowhere: its reads count only in the sample's total.

Partial reads are fitted with `N` as a wildcard, and spellings with an `N` are not fitted. The read
likelihood still scores every read's own bases, unknown ones included, so a moved read's `N` stays
neutral in the genotype.

### 1.3 A first build without step 2, and why step 2 exists

The first build moved reads to an agreeing known sequence only. On HG002 at 30× it lost 699
homopolymer tracts (right over tract ±10: 2,884 of 3,944 against A-before's 3,583). Of the tracts
it lost, 594 were not written at all. At chr10:101,188,529, the reference had no read without an
unknown base and neither had the true insertion. Their reads were spread over seven spellings with
`N`s at different places (`results/explain_chr10_101188529_first_build.tsv`). No spelling could
move, none could be a candidate, and the insertion was not called. Of the HG002 30× psp's STR
observation rows, 32% hold an `N` (167,285 of 517,012); on tomato, 50% (989,045 of 1,967,684).
Step 2 restores the call (QUAL 77.2, `AD` 6,3; A-before: 72.6, 6,3) and every tract count (§2.2).

### 1.4 Tests

New unit tests:

- the generator writes `N` for low-quality window bases, a complete read from both ends and a
  partial read from the end it held;
- the comparison helpers;
- the head count does not call a read non-reference for an `N`;
- an `N` scores the same against every candidate, in the flat comparison (bit for bit with the
  matched-prefix form) and after a long run;
- candidate selection:
  - a spelling moves to the one sequence it agrees with;
  - one agreeing with two stays where it is;
  - a spelling with an `N` is never admitted;
  - a partial read with an `N` still fits;
  - two reads with `N`s at different places count for their reference-filled spelling;
- the flank tallies;
- the census keeps a read with an `N` in its flank;
- `AD`.

One existing test used `N` as its example of a base that differs from the reference
(`psp/walk.rs`); it now uses a letter.

## 2. Measurements

### 2.1 One table

| measure | `main` | A-before | **unknown bases** |
|---|---|---|---|
| **Tomato's 11 windows** (final report §1.3): windows whose flank change is written | 11 | 3 | **7** |
| … flagged window records with a flank change (tag mode) / their flank records written in drop mode | — | 49 / 4 | 47 / 4 |
| … records dropped / written by the hidden-duplication filter | 19,432 / 187,534 | 19,376 / 185,993 | 19,372 / 185,999 |
| **Flank changes on tomato**, `main` calls and A does not, locus-samples (loci) | — | 1,998 (700) | **1,810 (662)** |
| … A calls and `main` does not | — | 1,569 (520) | 1,669 (427) |
| **Distinct sequences per STR locus and sample**, as selection resolves them, mean (99th percentile): HG002 30× | 2.04 (6) | 2.15 (7) | 2.17 (7) |
| … tomato | 1.21 (3) | 1.27 (4) | 1.25 (4) |
| … distinct byte strings in the psp, HG002 30× / tomato | 2.04 / 1.21 | 2.15 / 1.27 | 6.14 / 3.73 |
| … observation rows per STR locus and sample, HG002 30× / tomato | 12.2 / 3.1 | 17.0 / 4.7 | 21.2 / 7.1 |
| **Case catalogue**, cases right / split / wrong, invented haplotypes (direct mode) | | | |
| constructed (minimap2; bwa alike) | 19 / 7 / 34, 27 | 33 / 0 / 27, 6 | 33 / 0 / 27, 6 |
| constructed, with stutter | 19 / 8 / 33, 26 | 33 / 0 / 27, 8 | 33 / 0 / 27, 8 |
| HG002 two-alignment sites | 45 / 10 / 29, 31 | 62 / 2 / 20, 20 | **63 / 2 / 19, 18** |
| previous STR-edge sites | 32 / 11 / 52, 47 | 52 / 4 / 39, 30 | **54 / 4 / 37, 29** |
| stuttering benchmark cases | 5 / 1 / 9, 6 | 7 / 0 / 8, 3 | 7 / 0 / 8, 3 |
| tomato cases (samples right / wrong) | 4 / 0 / 11, 16 | 9 / 0 / 6, 10 (378 / 17) | 9 / 0 / 6, **3 (389 / 6)** |
| issue 1 | 0 / 3 / 0, 0 | 2 / 1 / 0, 0 | 2 / 1 / 0, 0 |
| **HG002 tandem repeats**, tracts right over tract ±10, homopolymer / longer (of 3,944 / 3,397) | | | |
| 5× | 1,941 / 1,404 | 2,049 / 1,477 | 2,056 / 1,480 |
| 10× | 2,915 / 2,359 | 2,970 / 2,402 | 2,970 / 2,411 |
| 30× | 3,556 / 2,948 | 3,583 / 2,984 | 3,587 / 2,990 |
| 50× | 3,630 / 2,984 | 3,647 / 3,027 | 3,650 / 3,029 |
| **Haplotypes over tract ±15**, right or split / invented / missed (of 15,169) | | | |
| 5× | 11,999 / 1,424 / 3,384 | 12,123 / 1,284 / 3,194 | 12,128 / 1,278 / 3,197 |
| 10× | 13,533 / 922 / 1,510 | 13,593 / 859 / 1,425 | 13,596 / 862 / 1,428 |
| 30× | 14,536 / 605 / 452 | 14,584 / 563 / 425 | 14,579 / 569 / 422 |
| 50× | 14,640 / 551 / 361 | 14,696 / 489 / 345 | 14,691 / 495 / 351 |
| **Atomised score**, tracts with every change within 10 bases right, homopolymer / longer | | | |
| 5× | 1,950 / 1,421 | 2,058 / 1,498 | 2,065 / 1,501 |
| 10× | 2,927 / 2,399 | 2,986 / 2,442 | 2,989 / 2,451 |
| 30× | 3,582 / 2,999 | 3,614 / 3,037 | 3,617 / 3,042 |
| 50× | 3,654 / 3,041 | 3,675 / 3,087 | 3,679 / 3,090 |
| **Real tract gains minus real losses** against `main`, 5× / 10× / 30× / 50× | — | +165 / +86 / +55 / +47 | +166 / +76 / +50 / +39 |
| **Flank variants on HG002**, true ones `main` calls and A does not, 5× / 10× / 30× | — | 39 / 29 / 12 | 39 / 28 / **6** |
| … true ones A calls and `main` does not | — | 41 / 35 / 10 | 41 / 36 / 11 |
| … false ones A calls and `main` does not | — | 40 / 68 / 50 | 44 / 80 / **77** |
| **Stuttering benchmark** (50 samples × 15×), segment cells: variant right / wrong / called reference; reference false calls | 57,173 / 2,372 / 1,705; 2,960 | 57,339 / 2,172 / 1,742; 2,694 | 57,338 / 2,172 / 1,742; 2,693 |
| … bundle cells, same counts | 10,550 / 170 / 177; 267 | 10,504 / 173 / 214; 242 | 10,504 / 173 / 214; 242 |
| **psp size**, HG002 30× (one psp), bytes | 83,413,693 | 81,818,394 | 83,096,953 |
| … tomato, 63 psps, bytes | 3,382,917,466 | 3,372,809,552 | 3,381,985,973 |
| **Gate**, total wall time of one pass, fastest of 3 (baseline 133.9–137.7 s) | 133.9 | 128.7 | 129.0 |

### 2.2 HG002, the common scoring

The common-scoring report's three scorers and its loss classification, unchanged, through the
flank-candidate report's `hg002_calls.sh` and `common_scoring.sh`
(`results/common_tables_final7.txt`, `results/real_gains.tsv`). The tract scorer (±10) and the
atomised score are at or above A-before at every depth, by 0 to 9 tracts. The haplotype scorer
moves by 3 to 6 cases either way.

The loss classification nets 1 more real gain than A-before at 5×, and 10, 5 and 8 fewer at 10×,
30× and 50×. The classifier compares each build with `main` tract by tract. Its counts move in
both directions, by more than the scorers' totals: at 10×, 1 fewer real gain and 9 more real
losses.

### 2.3 Tomato: the 11 windows and the filter

Called from this build's own psps (`psp_measure.sh`, `tomato_calls.sh`), drop and tag mode.

| window | A-before | **unknown bases** |
|---|---|---|
| SL4.0ch01:15,059,553 `C>A` | flank record written | flank record written |
| SL4.0ch01:15,078,653 `T>C` (13 carriers in `main`) | flank record flagged, ratio 8.6 | **window record kept**, ratio −28.7, 12 carriers |
| SL4.0ch01:33,011,782 | widened record, dropped | dropped (ratio 29.9) |
| SL4.0ch04:47,168,478 (five SNPs) | flank records written | flank records written |
| SL4.0ch04:47,169,660 `T>A,G` (25) | flank record flagged, 11.4 | **window record kept**, −7.4, 25 carriers |
| SL4.0ch05:10,783,428 `A>G` (13) | flank record flagged, 63.2 | **window record kept**, −0.2 |
| SL4.0ch06:22,935,213 `ATG>TTG` (4) | flank record flagged, 18.8 | **window record kept**, −3.8, 4 carriers |
| SL4.0ch06:28,470,539 | flagged, 11.1 | flank record flagged, 4.2 |
| SL4.0ch06:28,495,568 | flagged, 184.8 | flank record flagged, 174.8 |
| SL4.0ch08:30,958,970 `T>A` | flank record written | flank record written |
| SL4.0ch12:18,035,334 | flagged, 3.7 | flank record flagged, 1.9 |

At SL4.0ch01:15,078,653 every homozygous carrier now shows 0 reference reads (`AD` 0,23 · 0,5 ·
0,9 · 0,22 · 0,21 · 0,4; `results/site_ad_carriers.txt`). The final report's §1.4 showed 1 or 2
in four of the first seven carriers. The four windows saved are saved upstream of the flank
records: the window record carries no false reference reads, so it is not flagged. The flank-record
mechanism still writes the same 4 records.

The flank changes `main` calls on tomato and A does not fall by 188 locus-samples (1,998 to
1,810), and those A calls and `main` does not rise by 100 (1,569 to 1,669). Neither side can be
scored against a truth on tomato.

### 2.4 Flank variants on HG002, and the cost

The flank-SNP report's scripts, unchanged (`flank_hg002.sh`; `results/flank_hg002_main_vs_final7.txt`).
True flank variants that `main` calls and A does not halve at 30× (12 to 6).

False ones that only A calls rise at every depth: 40 / 68 / 50 to 44 / 80 / 77 at 5× / 10× /
30×. At 30× most of the rise is in the class the script calls *junction* (a change in the flank
base beside the repeat): 16 to 36. The first such site, chr1:1,284,138, is the `C` after a `GGGG`
run, called `G`. A base after a run is often misread, and often read at low quality:

- before, the reads that showed the right `C` below Phred 20 counted for the reference;
- now they count for nothing, so the misread reads that cleared Phred 20 weigh more.

This is the price of discarding a low-quality base rather than weighing it.

**A refinement, not built:** write a low-quality base as unknown only where it differs from the
reference. A correctly read reference base would then still count, and a carrier's low-quality
alternative bases would still be neutral. It is not symmetric, though: a heterozygote's
low-quality alternative bases would count for nothing while its low-quality reference bases
counted, a pull towards the reference. It would also write far fewer `N`s (only misreads and
alternative bases), and so fewer rows. It needs this report's measurements repeated.

### 2.5 Distinct sequences

`count_obs_unknown.py` counts complete sequences per STR locus and sample from `pvc dev
inspect-psp`, three ways (`results/distinct_*`):

| count | HG002 30× | tomato |
|---|---|---|
| distinct byte strings (fix A's `count_obs.py`) | 6.14 (99th percentile 18) | 3.73 (13) |
| an `N` spelling not counted where it agrees with a known sequence of the same locus and sample | 2.55 (12) | 1.35 (5) |
| **as selection resolves them** (§1.2: moved to the known sequence, else read with the reference's letters in the window) | **2.17 (7)** | **1.25 (4)** |
| A-before (masked), any count | 2.15 (7) | 1.27 (4) |
| unmasked, 6-base window (fix A's report) | 3.12 (11) | — |

The third row is what the masking existed for, and it is back at the masked level. The first row
costs observation rows: 21.2 per locus and sample on HG002 against 17.0, 7.1 on tomato against 4.7.
It also costs about 1.6% of the HG002 psp and 0.27% of the tomato psps, which stay smaller than
`main`'s.

### 2.6 The stuttering benchmark and the catalogue

The stuttering benchmark (`stutter_run.sh`, `results/stutter.tsv`) differs from A-before by one
segment cell. Its reads are simulated at high quality, so few window bases fall below Phred 20.

The case catalogue (`run_catalogue.sh`, `results/catalogue_final7.txt`): psp mode scores as
direct mode in every category.

### 2.7 The gate

`scripts/code_quality_oracle.sh` in its checking mode, `CQ_BIN` this build, 3 passes
(`tmp/final2/gate.out`). The 1-minute load was 10.1 at the start, from other work on the machine,
so the instruction counts are the measure.

**Outputs.** 56 differ from the baseline, every file the caller writes, as for A-before. The three
passes agreed with each other.

**Steps outside tolerance**, instructions against the baseline, with A-before's figure from the
final report:

| step | A-before | unknown bases | this step's own change |
|---|---|---|---|
| tomato3x-estimate-parameters | +25.4% | +25.4% | none (the fit's stopping point; final report §2.7) |
| tomato63-call-from-alignments | +2.6% | +4.1% | +1.4% (226.2 → 229.4 billion) |
| tomato1-call-from-alignments | +2.3% | +2.6% | +0.3% |
| tomato315-call-from-alignments | +3.8% | +5.9% | +2.0% |
| tomato315-call-from-psps | +1.5% | +4.3% | +2.8% |
| tomato16-call-from-psps | +1.7% | +5.5% | +3.7% |
| tomato16-call-from-alignments | +1.9% | +3.6% | +1.6% |
| tomato16-call-refined | +0.9% | +3.4% | +2.5% |
| hg002-call-from-psps | +0.3% | +2.1% | +1.9% |
| hg002-call-from-alignments | −4.5% | −4.0% | +0.5% |
| hg002-generate-psps | −3.2% | −3.3% | none |

Every rise is a calling step. Calling scores every observation row against every candidate, and
the psps hold 25% (HG002) to 51% (tomato) more STR rows. Memory: `tomato16-call-from-psps` 94.4 MB
against A-before's 82.9 (+16.5% against the baseline, tolerance 6.4%), `tomato16-call-refined` 97.2
MB against 89.5. **Total: 129.0 s against the baseline's 133.9 s** (A-before: 128.7 s).

## 3. `doc/user`

Three additions, as the owner approved, in the pages' own voice:

- `vcf.md`, "STR records", second bullet: "A SNP or small indel within six bases of a repeat is part
  of the STR record's alleles, not a record of its own."
- `vcf.md`, "Hidden duplications", after the sentence on `--hidden-dup-fdr`: "When pvc removes an
  STR record, the SNPs beside the repeat that were part of its alleles are judged on their own
  reads, and written as records of their own if they pass." It says SNPs only, because a flank
  indel is mostly left out of the flank records (final report §1.2).
- `calling.md`, "psp mode", step 1, after the paragraph on partial files: "psps written by an
  earlier version of pvc are refused: write them again from their alignments." The section "Adding
  samples to a cohort" already says the same for a cohort that grows.

## 4. Cross-platform digests on Linux

**Not run.** rick (`joxi@rick.comav.upv.es`, 32 cores) was busy with another session's runs for
the whole of the three hours allowed: from 21:49 to 00:50, checked every 10 minutes, two or three
`pvc estimate-parameters` and `call-from-psps` processes of that session
(`~/pop_var_caller-interaction`) ran at about 8 threads each, one after another, with a 1-minute
load between 20 and 25 (`tmp/final2/rick_wait.log`). Following the brief, nothing was run beside
them, and nothing was copied to rick.

What is ready: a bundle of `cq-fix-a-window` at cda14209 (`tmp/final2/cq-fix-a-window.bundle`, 46
MB). The check is to clone it into a new directory on rick and run
`./scripts/dev.sh cargo test --lib cli::cross_platform_digests` with `CARGO_BUILD_JOBS=8`. On
macOS the five tests pass with this build against the digests A recorded, so this change did not
move them. The Linux question is the one the final report left open (§2.8): whether A's macOS re-recording of the digests holds on Linux.

## 5. Recommendation

**Merge after the cross-platform digests pass on Linux** (§4), which could not be run here. The change does what it was approved for: carriers of a flank SNP no
longer show reference reads they never had, which saves 4 more of the 11 tomato windows. It holds
or improves every HG002 tract scorer and the case catalogue. It pays with 27 more false flank
variants on HG002 at 30× (§2.4), observation rows (§2.5) and 0.3% to 3.7% more instructions in
calling. The refinement in §2.4, writing as unknown only a low-quality base that differs from the
reference, would address the first two and should be its own measured step.

**One sample to thousands, 3× to 300×.** An `N` costs a row where it splits a sequence. Rows grow
with depth, since more reads means more low-quality bases (HG002 at 30×: 32% of rows hold one).
They grow with the share of low-quality bases (tomato, about 3× and without BAQ: 50%), not with
the cohort. At 1 sample the resolution of §1.2 runs on that sample's reads alone, so a spelling
that agrees with no known sequence still pools on its reference-filled spelling, as masking did.
Measured on tomato (63 accessions at about 3×) and HG002 (one sample, 5× to 50×) only.

## Files

`two_alignments_fix_a_final2_2026-12-01/`:

- `run_all.sh` — every measurement above, calling the earlier reports' scripts unchanged;
- `psp_measure.sh`, `count_obs_unknown.py` — psps written and counted three ways (§2.5);
- `tomato_calls.sh` — tomato called from this build's psps in drop and tag mode, and the flank-SNP
  report's comparison;
- `windows11.tsv` — the final report's 11 windows;
- `results/` — the tables behind §2, including the first build's HG002 tables
  (`common_tables_final6_first_build.txt`) and its explanation at chr10:101,188,529.

Code: `src/locus_generation/ssr.rs` (`mask_window_flanks`), `src/locus_generation/mod.rs`
(`UNKNOWN_BASE`, `agrees_where_known`), `src/calling/likelihood/ssr_emission.rs`,
`src/misread_context.rs`, `src/calling/allele_candidates/deciding_partial_reads.rs`,
`ssr.rs`, `flank_and_repeat_candidates.rs`, `src/run/records.rs`,
`src/parameter_estimation/joint/census/writer.rs`. Specs: `psp_file_format.md` ("Format 1.2"),
`hidden_paralog_filter.md` §3.8.
