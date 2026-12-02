# Two-alignments fix A, merge-ready: main merged in, flank SNPs kept from a dropped STR window, and every measure against main (2026-12-01)

**What this is.** The last step before merging fix A, the approach to "one haplotype aligned two
ways at STR edges" that calls every STR repeat as one record over the repeat and up to 6 flank
bases a side (the *window*; `two_alignments_fix_a_window_2026-12-01.md`). Since that report the
branch gained the flank-and-repeat candidate rule
(`two_alignments_fix_a_flank_candidates_2026-12-01.md`). This step:

1. merged current `main` (c45e3dc2: the CRAM prefetcher's stop flag, the gate baseline
   re-recorded) into `cq-fix-a-window`, with no conflict;
2. changed the hidden-duplication filter so that a window record it drops no longer takes a
   well-supported flank SNP with it (§1);
3. measured the final build (23b61db6) on every benchmark the earlier reports used, against `main`
   (§2).

The builds compared:

| name here | commit | what it is |
|---|---|---|
| `main` | c72e8e66 | the binary every earlier A measurement used; c45e3dc2 adds only the CRAM prefetcher fix, which changes no output |
| A, first report | c68be940 | the window, as `two_alignments_fix_a_window_2026-12-01.md` measured it |
| A, before this step | 0c11da21 | plus the flank-and-repeat candidate rule |
| **A, final** | **23b61db6** | plus `main` merged and the filter change of §1 |

Scripts are in `two_alignments_fix_a_final_2026-12-01/` beside this report; they write under the
worktree's `tmp/final/`.

**Answer.**

- **Merge-ready, with one weak spot named below.** Tests pass (5,355 library tests and the
  integration tests) and clippy is clean on the touched files. The final build keeps every result
  A had against `main` (§2.1): ahead on every HG002 scorer at every depth, on the case catalogue in
  every category and on the stuttering benchmark's segments; behind on its bundles, which call 46
  fewer variant cells right (10,504 against 10,550).
- **The filter change works as designed but recovers little on tomato.** On 63 tomato accessions
  the filter flagged 49 window records that carry a flank change; their flank changes were judged
  on their own reads, and 4 of the 49 passed. Of the 11 windows the flank-candidate report named,
  3 now keep the flank change `main` keeps; the 8 others, including SL4.0ch04:47,169,678 `T>G`
  (25 accessions), are still dropped. The cause is upstream of the filter: fix A reads a flank
  base below Phred 20 as the reference's when it writes the psp, so a homozygous carrier shows 1 to
  6 reference reads where `main` shows none, and that removes the homozygous-carrier evidence
  against a duplication (§1.4).
- **On HG002 the final build's calls are byte-identical to A-before-this-step at 5×, 10×, 30×, 50×
  and 300×**: no window record the filter flagged there had a flank change that passed on its own.
  So every HG002 score below is A-before's, and the filter change moves only tomato.
- **Gate**: one pass takes 128.7 s against the baseline's fastest 133.9 s (−3.8%). Outputs differ
  by design (56 files, every one the caller writes), and the three passes agreed with each other.
  Four steps retire more instructions than the baseline allows: the one-sample 3× parameter fit
  (+25.4%, explained by the fit-cost report as extra fit passes, not code cost) and three
  `call-from-alignments` steps (+2.3% to +3.8%) (§2.7).

## 1. The hidden-duplication filter on window records

### 1.1 The problem

A window record holds the repeat's lengths and any flank change in one set of alleles. The
hidden-duplication filter judges a record whole, from its depth and its read split. Where the
repeat's split looks like a collapsed duplication, the filter drops the window record and the flank
SNP goes with it. `main` writes the SNP as its own record, judged on its own reads, and keeps it.
The flank-candidate report found 11 such windows on tomato; at SL4.0ch04:47,169,678 a `T>G` in
24 accessions, 139 carrier reads, QUAL 2,257, went with a window record at a likelihood ratio of
3.9, while `main` dropped its repeat record (ratio 34.8) and kept the SNP (ratio −20.7).

### 1.2 The design: write the flank changes of a flagged window record as their own records

Two designs were on the table: score the flank part and the repeat part of a window record
separately and drop only the flagged part, or, when a window record is flagged, write its flank
changes as their own record. **The second was built**, because the first needs it anyway: a
flagged repeat beside an unflagged flank change must produce a record that holds the flank change
alone, whichever design decides it. Building only that record, and only when the window record is
flagged, keeps every window record the filter keeps exactly as it was, needs no rule for a
flagged flank part inside a kept record, and reproduces what `main` does in the one case that
differs.

How it runs (`src/run/paralog_filter/flank_changes.rs`; spec `hidden_paralog_filter.md` §3.8):

1. **Pass one** parks, beside each window record, its flank changes as one SNP/indel record a side
   (a *flank record*). An allele's flank is its first and last bases at the reference's flank
   lengths, as candidate selection cuts it. The flank record's reads are the reads that hold that
   flank whole, crossing the window or stopping inside the repeat — the reads candidate selection
   already tallies — so its read split is what a SNP record there would see. Its genotypes are the
   window genotypes with each allele replaced by its flank; `PL`, `GP`, `GQ` and `QUAL` come from
   the window genotype rows folded onto the flank genotypes.
2. **Pass two** scores flank records but leaves them out of the fit of how common duplications
   are, since they are another spelling of a record already counted. The fit's record counts are
   unchanged (tomato: 205,316 scored records with and without the change).
3. **Pass three** writes a flank record only where its window record is flagged, and then judges
   it on its own score against the run's cut.

Left out: alleles whose run parse does not place the runs exactly between the two cuts (an indel
in a flank), window records widened over generic records, and a right-flank change on the
window's last base, whose record could share a position with a deletion just past the window, which
the VCF writer refuses.

**The spill entry gained one byte** (spill format 2): the offset from a flank record to its window
record. A flank record at the window record's own position is parked before it, the only order in
which the writer lets a SNP record and a repeat record share a position.

**Determinism and thread count.** Flank records are a pure function of their window record, parked
beside it in the order above, and pass three looks a window record's verdict up by its spill index.
Nothing depends on the order threads finish. Checked on the tomato cohort: the calls at 1 thread
and at 4 are byte-identical, and the drop-mode file equals the tag-mode file's records without
`hiddenDup`.

**Tests.** 13 new unit tests: flank records' alleles, trimming, reads, genotypes, folded rows, `GQ`
and `QUAL`, the three things left out, the spill order; the spill byte round-tripping; pass two
leaving flank records out of the fit and giving them the window record's local rate; pass three
writing a flank record only under a flagged window record, in drop and in tag mode.

**A first version was dropped.** It took the flank record's reads from the window record's own
counts (reads crossing the whole window). Where every alternative allele carries the flank change,
the flank record's read split is then the window record's, and so is its ratio: at the 11 windows
of §1.3, 6 of its 13 flank records scored exactly their window record's ratio and were flagged
with it, and cohort-wide it wrote 2 flank records. Counting the reads that hold the flank, partial
ones included, wrote 4 and kept 3 of the 11 windows' changes against 2.

### 1.3 The 11 tomato windows

Records over each window in `main`, in A before this step and in the final build (drop mode,
`call-from-psps --defaults` on the same psps; *carriers*: accessions called with a non-reference
allele; LR the filter's likelihood ratio). The final build's flank records come from its tag-mode run,
which shows the flagged ones as well.

| window | `main`'s flank records, carriers, LR | A before | final: flank records written | final: flank records flagged, LR |
|---|---|---|---|---|
| SL4.0ch01:15,059,553 | `C>A` at 15,059,567, 1, −1.8 | none | **`C>A`, 1, −3.0** | — |
| SL4.0ch01:15,078,653 | `T>C` at 15,078,668, 13, −72.6 | none | — | `T>C`, 12, 8.6 |
| SL4.0ch01:33,011,782 | `G>T` at 33,011,798, 11, −9.3 | none | — | none made: the record is widened 4 bases past the window, and widened records are left out |
| SL4.0ch04:47,168,478 | five SNPs at 47,168,481–497, 1 to 6 | none | **`TCT>CCA` (1) and `CAGA>AAGA,CAAT` (4)**, covering all five | — |
| SL4.0ch04:47,169,660 | `T>A,G` at 47,169,678, 25, −20.7 | none | — | `TA>AT,GA`, 25, 11.4 |
| SL4.0ch05:10,783,428 | `A>G` at 10,783,444, 13, −60.2 | none | — | `A>G`, 13, 63.2 |
| SL4.0ch06:22,935,213 | `ATG>TTG` at 22,935,216, 4, −17.8 | none | — | `A>T`, 4, 18.8 |
| SL4.0ch06:28,470,539 | `TAA>TAG` at 28,470,542, 1, −10.7 | none | — | `A>G`, 1, 11.1 |
| SL4.0ch06:28,495,568 | an STR record over the window, 49, −117.5 | none | — | `C>T`, 22, 184.8 |
| SL4.0ch08:30,958,970 | `T>A` at 30,958,973, 1, −10.5 | none | **`T>A`, 1, −4.2** | — |
| SL4.0ch12:18,035,334 | `G>A` at 18,035,349, 1, −3.6 | none | — | `G>A`, 1, 3.7 |

(SL4.0ch06:22,935,233 `G>A`, 3 accessions, lies past that window and is written by every build.)

So 3 of the 11 windows keep `main`'s flank changes. Across the whole cohort, drop mode writes 4 flank
records and drops 45 (records dropped 19,331 → 19,376, written 185,989 → 185,993), and the flank
changes `main` calls that A does not fall from 2,001 locus-samples (703 loci) to 1,998 (700). The
flank-SNP report's per-locus count of the reverse, A calling what `main` does not, is unchanged at
1,569 (520).

### 1.4 Why the large ones stay flagged

Per accession, the flank record's reads match `main`'s SNP record's closely except in the
homozygous carriers, which show reference reads `main` does not have:

| site | accession (carrier) | `main`'s AD (ref, alt) | flank record's AD |
|---|---|---|---|
| SL4.0ch01:15,078,668 `T>C` | the first seven homozygous carriers in the file | 0,28 · 0,5 · 0,15 · 0,33 · 0,10 · 0,31 · 0,8 · … | 1,25 · 0,5 · 1,12 · 2,29 · 0,10 · 2,23 · 0,7 · … |
| SL4.0ch05:10,783,444 `A>G` | the first six carriers in the file | 0,3 · 0,6 · 0,41 · 0,23 · 0,49 · 0,26 | 0,3 · 0,2 · 3,30 · 2,18 · 6,33 · 0,22 |

In the alignments of four of the ch01 carriers with reference reads in the flank record there is no
`T` at that base at all: each shows 23 to 31 `C` at base quality 20 or more and 1 to 5 `C` below it
(`bases_at.py`). Fix A reads a flank
base below Phred 20 as the reference's when it writes the psp (`SsrLocus::mask_window_flanks`, fix
A's report §1.6), so those low-quality `C`s arrive as reference reads. The filter's strongest
evidence against a duplication is a sample with no reference reads, since a collapsed copy always
contributes some; 1 to 6 reference reads in each carrier take it away, and the ratio goes from
−72.6 to 8.6. The filter cannot undo this, because the psp no longer holds the bases.

**What would fix it, not built:** write a masked flank base as unknown rather than as the
reference's, so a flank tally can leave it out. That changes the psp's contents (a format change)
and the window's candidate sequences, and needs A's window measurements repeated; it is the first
item of §5.

### 1.5 The duplication-filter measurements

The three dup-filter reports measured on HG002 chromosome 20 with vcfeval, on the GIAB trio's
100-region panels and on the tomato cohort (`ng_dup_filter_allele_balance_2026-10-21.md`,
`ng_dup_filter_read_sampling_2026-11-01.md`, `ng_dup_filter_misses_2026-11-01.md`). The chromosome
20 inputs, the vcfeval tool and the scratch scripts those used are not on this machine; what could
be rerun was:

| data | `main` | A before | A final |
|---|---|---|---|
| GIAB 100-region panels, HG002/HG003/HG004 at 5× and 30×, `--hidden-dup-tag`: records flagged | 0 in all 6 runs | 0 in all 6 | 0 in all 6 |
| HG002 tandem-repeat regions, records dropped at 5× / 10× / 30× / 50× | 45 / 40 / 71 / 113 | 44 / 40 / 69 / 108 | 46 / 42 / 71 / 110 |
| HG002 300×, chr20 regions: records dropped | 5 | 5 | 5 |
| tomato, 63 accessions × 80 regions: records dropped / written | 19,432 / 187,534 | 19,331 / 185,989 | 19,376 / 185,993 |

The panels sit on clean ground where the fitted duplication rate is near zero, so nothing is
flagged by any build, as the misses report found. On HG002 the final build drops 2 records more
than A-before at each depth: flank records made for a flagged window record and flagged
themselves; the written records are the same. Tomato is §1.3.

## 2. The final build against `main`

### 2.1 One table

| measure | `main` | A, first report | **A, final** |
|---|---|---|---|
| **Case catalogue**, cases right / split / wrong, invented haplotypes (direct mode) | | | |
| constructed (minimap2; bwa alike) | 19 / 7 / 34, 27 | 33 / 0 / 27, 6 | 33 / 0 / 27, 6 |
| constructed, with stutter | 19 / 8 / 33, 26 | 33 / 0 / 27, 7 | 33 / 0 / 27, 8 |
| HG002 two-alignment sites | 45 / 10 / 29, 31 | 62 / 2 / 20, 20 | 62 / 2 / 20, 20 |
| previous STR-edge sites | 32 / 11 / 52, 47 | 52 / 4 / 39, 30 | 52 / 4 / 39, 30 |
| stuttering benchmark cases | 5 / 1 / 9, 6 | 7 / 0 / 8, 3 | 7 / 0 / 8, 3 |
| tomato cases | 4 / 0 / 11, 16 | 9 / 0 / 6, 10 | 9 / 0 / 6, 10 |
| issue 1 | 0 / 3 / 0, 0 | 2 / 1 / 0, 0 | 2 / 1 / 0, 0 |
| **HG002 tandem repeats**, tracts right over tract ±10, homopolymer / longer (of 3,944 / 3,397) | | | |
| 5× | 1,941 / 1,404 | 2,040 / 1,471 | 2,049 / 1,477 |
| 10× | 2,915 / 2,359 | 2,966 / 2,404 | 2,970 / 2,402 |
| 30× | 3,556 / 2,948 | 3,582 / 2,984 | 3,583 / 2,984 |
| 50× | 3,630 / 2,984 | 3,645 / 3,027 | 3,647 / 3,027 |
| 300×, chr20 regions (of 99 / 72) | 92 / 68 | — | 94 / 69 |
| **Haplotypes over tract ±15**, right or split / invented / missed (of 15,169) | | | |
| 5× | 11,999 / 1,424 / 3,384 | 12,110 / 1,275 / 3,219 | 12,123 / 1,284 / 3,194 |
| 10× | 13,533 / 922 / 1,510 | 13,595 / 831 / 1,435 | 13,593 / 859 / 1,425 |
| 30× | 14,536 / 605 / 452 | 14,581 / 559 / 429 | 14,584 / 563 / 425 |
| 50× | 14,640 / 551 / 361 | 14,696 / 488 / 345 | 14,696 / 489 / 345 |
| **Atomised score**, tracts with every change within 10 bases right, homopolymer / longer | | | |
| 5× | 1,950 / 1,421 | 2,049 / 1,491 | 2,058 / 1,498 |
| 10× | 2,927 / 2,399 | 2,983 / 2,444 | 2,986 / 2,442 |
| 30× | 3,582 / 2,999 | 3,613 / 3,038 | 3,614 / 3,037 |
| 50× | 3,654 / 3,041 | 3,673 / 3,087 | 3,675 / 3,087 |
| **Real tract gains minus real losses** against `main`, 5× / 10× / 30× / 50× | — | +144 / +81 / +54 / +50 | +165 / +86 / +55 / +47 |
| **Flank variants on HG002**, true ones `main` calls and A does not, 5× / 10× / 30× | — | 80 / 60 / 21 | 39 / 29 / 12 |
| … true ones A calls and `main` does not | — | 32 / 34 / 9 | 41 / 35 / 10 |
| **Flank changes on tomato**, `main` calls and A does not, locus-samples (loci) | — | 2,111 (728) | 1,998 (700) |
| … A calls and `main` does not | — | 1,495 (481) | 1,569 (520) |
| **Stuttering benchmark** (50 samples × 15×), segment cells: variant right / wrong / called reference; reference false calls | 57,173 / 2,372 / 1,705; 2,960 | 57,338 / 2,175 / 1,740; 2,695 | 57,339 / 2,172 / 1,742; 2,694 |
| … bundle cells, same counts | 10,550 / 170 / 177; 267 | 10,504 / 172 / 215; 242 | 10,504 / 173 / 214; 242 |
| **psp size**, HG002 30× (one psp), bytes | 83,413,693 | 81,818,343 | 81,818,394 |
| … tomato, 63 psps, bytes | 3,382,917,466 | 3,372,809,552 | 3,372,812,702 |
| **Gate**, total wall time of one pass, fastest of 3 (baseline 133.9–137.7 s) | 133.9 (baseline) | not run | 128.7 |

Where the 300× column of A's first report is blank, that report measured psps there, not calls.
The final build's HG002 calls equal A-before's at every depth (§1), so the HG002 rows for
A-before are the final ones.

### 2.2 The case catalogue

`run_catalogue.sh` with `WORK` the cases worktree's `tmp/two_alignments`; results
`results/20261201_194232/`. psp mode scored the same as direct mode in every category. The totals
are A-before's in every category, sample counts included.

### 2.3 HG002, the common scoring and 300×

The common-scoring report's three scorers and its loss classification, unchanged, through
`common_scoring.sh`; their outputs for the final build are byte-identical to A-before's. At 300×
over the 1,175 chr20 regions of A's psp measurement (`hg300.sh`), the final build gets 2 more
homopolymer tracts and 1 more longer one right over tract ±10 than `main`, and over the tract alone
92 / 67 against `main`'s 90 / 68.

### 2.4 Flank variants

The flank-SNP report's scripts, unchanged (`flank_hg002.sh`, `flank_tomato.sh` of the candidate
report). On HG002 the counts are A-before's.

### 2.5 The stuttering benchmark

The final build differs from A's first report by 1 to 3 cells per count, the candidate rule's
effect; no window record was flagged there.

### 2.6 psp size

The psp format is unchanged by this step. The HG002 30× psp's observations are identical to those
A's first build wrote (`pvc dev inspect-psp` dumps match); its header is 51 bytes longer. The 63
tomato psps grow by 3,150 bytes in all, 50 a psp.

### 2.7 The gate

`scripts/code_quality_oracle.sh` in its checking mode, `CQ_BIN` the final binary, 3 passes. The
1-minute load was 1.99 when it started (a macOS media-analysis process held one core; nothing of
this work ran) but rose to 6.1 and 5.0 at the starts of passes 2 and 3, from outside this work.
Wall times are each step's fastest pass; instruction counts hardly move with load. Output and
per-step result in `results/gate.out`.

**Outputs.** 56 differ from the baseline, every one the caller writes: every psp (format 1.2),
every parameters file, every VCF and coverage-window file; the repeat catalogs are identical. The
three passes agreed with each other, so the outputs are deterministic.

**Steps outside tolerance** (fastest of 3 against the baseline's fastest; the tolerance is 2% or
the baseline's own spread):

| step | wall | instructions | reading |
|---|---|---|---|
| tomato3x-estimate-parameters (1 sample, 3×) | +18.5% | +25.4% (631.7 → 792.8 billion) | the fit runs 50 passes over the data instead of 41; `two_alignments_fix_a_fit_cost_2026-12-01.md` traced it to the fit's stopping point on a flat ridge, which goes the other way on HG002 at 5× (−8.9%) and on 16 samples (−8.5%) |
| tomato63-call-from-alignments | +2.6% | +2.6% | not split between the window, the candidate rule (0.5% of the calling step on its own, by its report) and this step's flank-read tallies and flank records |
| tomato1-call-from-alignments | +2.8% | +2.3% | the same |
| tomato315-call-from-alignments | +0.7% | +3.8% | the same; 315 samples at 3× |
| tomato16-estimate-parameters | −11.9% | −8.5% | better: fewer fit passes |
| hg002-generate-psps | −5.4% | −3.2% | better: fewer generic records |
| hg002-call-from-alignments | −7.3% | −4.5% | better |

`tomato3x-estimate-parameters` also used 3.7% more memory (36.2 MB) and `tomato3x-call-from-psps`
3.0% more (51.8 MB), against tolerances of 2.0% and 2.6%. **Total: 128.7 s, against 133.9 s.**

### 2.8 Cross-platform digests

`cli::cross_platform_digests` passes on macOS with the final build. A's first commit re-recorded
those digests on macOS only; they must be compared on Linux before merging (not run here: rick is
not to be used without asking).

## 3. What changed since A's first report

- **The flank-and-repeat candidate rule** (0c11da21): window sequences built from a flank and a
  repeat seen apart, so a flank SNP whose reads stop inside the repeat, or cross it with different
  repeat lengths, becomes a candidate. It halves the true flank variants the window loses on HG002
  (80 → 39 at 5×).
- **`main` merged** (c45e3dc2): the CRAM prefetcher fix and the re-recorded gate baseline; no
  output changes.
- **The filter change of §1** (23b61db6), with spill format 2.
- **`doc/user/vcf.md`**: one sentence corrected ("An STR allele is written as the whole repeat
  sequence" now says "with up to six bases on each side of it").

## 4. What a user sees

1. **psp format 1.2.** psps written by `main` are refused by this build, and the reverse; they
   must be regenerated.
2. **STR records cover up to 6 flank bases each side**, and a flank SNP or 1–2 base indel there is
   part of the STR record's alleles, not a record of its own. A tool reading `REPCN` or the repeat
   alone sees one record where `main` wrote two. Widened repeats are written as STR-bundle records
   (`REPCNB`, per-run `RU` and `PERIOD`).
3. **Fewer SNP/indel records beside repeats**, since the window's flank bases are no longer the
   SNP/indel path's.
4. **Calls across requested-region edges.** A repeat that crosses a region's edge is called by
   every run whose regions overlap it, so two runs over neighbouring regions can both call it.
5. **With the hidden-duplication filter on, a flagged STR window record's flank changes can be
   written as separate SNP records** at positions inside the dropped record's span; in tag mode
   (`--hidden-dup-tag`) they sit beside the tagged STR record, overlapping it. The run's report
   gains a line counting them.
6. **A resume point** (`resume-calling`) written by an earlier build is refused (spill format 2).

## 5. Remaining risks

- **Masked flank bases count as reference reads** (§1.4): the filter change cannot rescue a flank
  SNP whose homozygous carriers have low-quality alternative bases, which at tomato depth is most
  of the well-supported ones. The same masking makes those reads count for the reference in
  genotyping too. Recommended next: write masked flank bases as unknown in the psp.
- **The tomato flank-change imbalance remains** (1,998 against 1,569 locus-samples). The
  candidate report's hand sample put A right about five times as often as `main` where either
  could be judged; this step does not change that reading.
- **Interacting stutter in one window** (SL4.0ch05:10,815,261) and **two runs calling one repeat
  across a region edge** stand as in A's first report.
- **Linux digests** not compared (§2.8).
- **HG002 chr20 dup-filter benchmarks** (vcfeval, the misses report's chromosome 20 tables) could
  not be rerun here; the panels flag nothing and so cannot show a filter difference.
- **One sample to thousands, 3× to 300×.** The flank records add at most two records per flagged
  window record, sized like any SNP record, and one byte per spill entry; the per-sample flank
  read tallies ride on bundle records only and hold the covering samples, so at thousands of
  samples they cost what the record's sample columns cost. At 1 sample the change acts as at 63:
  a flagged window record's flank records are judged on that sample's reads. Measured on tomato
  (63 accessions at about 3×) and HG002 (one sample, 5× to 300×) only.

## 6. Proposed `doc/user` additions (not made; the owner's voice)

- `vcf.md`, "STR records": "A SNP or small indel within six bases of a repeat is written inside the
  STR record's alleles, not as a record of its own: each allele is the whole sequence one copy
  carries over the repeat and those bases."
- `vcf.md`, "Hidden duplications": "When the filter removes an STR record that carries a SNP beside
  the repeat, the SNP is judged on its own reads and written as a record of its own if it passes."
- `calling.md`, "Splitting can change some calls": psps from earlier versions (format 1.1) must be
  regenerated.

## 7. Recommendation

**Merge**, after comparing the cross-platform digests on Linux. Fix A is ahead of `main` on every
HG002 scorer at every depth, on the case catalogue in every category, and on the stuttering
benchmark's segments, and the final build holds every one of those numbers. The filter change is
correct and cheap but recovers 3 of 11 windows on tomato; the rest needs the masked-base change of
§5, which should be its own branch.

## Files

`two_alignments_fix_a_final_2026-12-01/`:

- `run_all.sh` — every measurement above for the final build, calling the earlier reports'
  scripts unchanged;
- `panel_run.sh`, `panel_score.py` — the GIAB panels with `--hidden-dup-tag`, and the flag counts;
- `hg300.sh` — HG002 300× over the chr20 regions, called and scored;
- `windows11.py` — the records over the 11 tomato windows (§1.3); `site_ad.py` — per-accession
  `AD` at a site; `bases_at.py` — bases and base qualities at a site in the alignments (§1.4);
- `stutter_sum.py` — the stuttering benchmark's tables summed;
- `results/` — the tables behind §1 and §2.

Code: `src/run/paralog_filter/flank_changes.rs` (and its tests), `pass_one.rs` (`entries_for`),
`pass_two.rs`, `pass_three.rs`, `spill.rs` (format 2), `src/paralog/windowed_prior.rs`,
`src/vcf/mod.rs` (`WindowFlanks`, flank reads on `TractAnnotation`), `src/vcf/assemble.rs`,
`src/run/records.rs`, `src/calling/allele_candidates/flank_and_repeat_candidates.rs`
(`flank_reads_by_sample`). Spec: `doc/devel/ng/spec/hidden_paralog_filter.md` §3.4, §3.8.
