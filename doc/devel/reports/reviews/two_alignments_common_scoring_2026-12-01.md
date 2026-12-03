# Two-alignments fixes A, B and D scored the same way on HG002 (2026-12-01)

**What this is.** The three candidate fixes for "one haplotype aligned two ways at STR edges" were
each scored on HG002's tandem-repeat benchmark by their own author, with different scorers:

- A (`two_alignments_fix_a_window_2026-12-01.md`, a 6-base flank window read as a sequence) and B
  (`two_alignments_fix_b_realign_2026-12-01.md`, canonical re-alignment) used the suite's tract
  scorer;
- D (`two_alignments_fix_d_pairhmm_2026-12-01.md`, a pair-HMM over a 15-base window) used a
  haplotype score over each tract and 15 bases a side.

A and D both lose tracts when a tract is judged alone, and both reports put the loss down to
representation: a flank SNP and the repeat's length change written in one record, so a scorer that
reads the tract's bases out of that record cannot tell where the tract ends. Neither checked. This
report scores `main`, A, B and D with the same three scorers at 5×, 10×, 30× and 50×, then checks
the tract-alone losses one tract at a time.

**Answer.**

- **The tract-alone losses are mostly representation, but not only.** At 30×, of the 286 tracts A
  loses (right on `main`, not on A), 188 have exactly the truth's two haplotypes over the tract and
  10 bases a side; 98 are real errors. Of D's 474, 314 are representation and 155 are real (5 could
  not be judged). A random sample of 30 losses each, read by hand, agreed with that classification
  in all 59 that could be judged: A 22 representation and 8 real, D 21 and 8 (§3).
- **Net of the real errors, A gains and D loses.** A fixes more tracts for real than it breaks at
  every depth (30×: 152 against 98); D breaks more than it fixes from 10× up (30×: 155 against 92;
  by class, 81 homopolymer tracts net lost and 18 longer ones net gained) (§3.1).
- **On the atomised score** (each tract judged by its repeat-length change, with flank changes
  apart; §2.3) A gets more repeat lengths right than `main` in both classes at every depth: 30 to 89
  more homopolymer tracts and 32 to 62 more of period 2 or more. It has the most of the four arms
  everywhere but period 2 or more at 5×, where D has 3 more. B is within 5 of `main`
  everywhere. D gets 14 to 71 fewer homopolymers right and 20 to 65 more longer repeats.
- **A's calls across benchmark-region edges are right where a second truth can judge them.** Of the
  380 sites at 30× that the tandem-repeat truth cannot score, GIAB's small-variant benchmark v4.2.1
  covers 117; A has both haplotypes right at 115 of them, `main` at 1 (§4).

## 1. What was scored

**Call sets.** One per fix and depth, `call-from-alignments --defaults --call-satellites
--refine-genotypes off --threads 2`, over the 50,000 Tier 1 regions of GIAB HG002 tandem repeats
v1.0.1, with the same repeat catalog (identical file, md5 `eae84ae2…`). These are the call sets the
three reports produced; this report reused them:

| arm | build | call sets |
|---|---|---|
| `main` | 7b66e92e (= c72e8e66 plus the catalogue's scripts) | `cq-fix-a-window/tmp/hg002/main/<depth>`; the copies in B's and D's worktrees have identical records |
| A | `cq-fix-a-window` c68be940 (later commits: docs only) | `cq-fix-a-window/tmp/hg002/final4/<depth>` |
| B | `cq-fix-b-realign` 207458e0 (later commits: formatting, tests) | `cq-fix-b-realign/tmp/hg002/final/<depth>` |
| D | `cq-fix-d-pairhmm` ec3a4d87 (later commits: formatting) | `cq-fix-d-pairhmm/tmp/fix_d/hg002_tr_final/test/<depth>` |

To confirm the reuse, each worktree's release binary (`target-host/release/pvc`) was run again at 5×
and 30× (`check_reuse.sh`): the records are identical to the reused call sets for all three fixes at
both depths.

**Tracts.** The suite's tract list (`pvc dev type-regions` on the 50,000 regions, 21,416 tracts),
the same file in all three worktrees. Scorers (a) and (c) count the 3,944 homopolymer and 3,397
period-2-or-more tracts that have a truth variant within 10 bases; the 2 tracts overlapping a
flagged truth error (`benchmarks/suite/data/hg002_tr/truth_errors.tsv`) are left out of both.

## 2. The scores

### 2.1 (a) The suite's tract scorer

`benchmarks/lib/tract_qual_experiment.py --truth-errors`, as A and B ran it. Each side's records
are laid on the reference and the tract's bases read out; a tract is right when the two called
sequences equal the truth's. Two readouts: the **tract alone**, and the **tract and 10 bases either
side**. Tracts right, tract alone / tract ± 10 (homopolymers out of 3,944, period 2 or more out of
3,397):

| depth | class | `main` | A | B | D |
|---|---|---|---|---|---|
| 5× | homopolymer | 1,988 / 1,941 | 2,039 / **2,040** | 1,985 / 1,937 | 1,876 / 1,900 |
| | period ≥ 2 | 1,429 / 1,404 | 1,467 / **1,471** | 1,426 / 1,404 | 1,447 / **1,471** |
| 10× | homopolymer | 2,934 / 2,915 | 2,927 / **2,966** | 2,932 / 2,911 | 2,715 / 2,776 |
| | period ≥ 2 | 2,356 / 2,359 | 2,345 / **2,404** | 2,351 / 2,352 | 2,294 / 2,370 |
| 30× | homopolymer | 3,545 / 3,556 | 3,504 / **3,582** | 3,543 / 3,554 | 3,321 / 3,422 |
| | period ≥ 2 | 2,922 / 2,948 | 2,887 / **2,984** | 2,917 / 2,941 | 2,828 / 2,937 |
| 50× | homopolymer | 3,612 / 3,630 | 3,564 / **3,645** | 3,613 / 3,627 | 3,400 / 3,507 |
| | period ≥ 2 | 2,956 / 2,984 | 2,926 / **3,027** | 2,951 / 2,980 | 2,863 / 2,974 |

D's own report gave this scorer's tract-alone figures and only an accuracy for tract ± 10; over
tract ± 10, D is 134 homopolymer tracts below `main` at 30×.

### 2.2 (b) Haplotypes over each tract and 15 bases a side

D's scorer: `benchmarks/two_alignments/fix_d/hg002_window_cases.py` turns each tract into a case
(the tract and 15 bases a side, widened until no truth record lies within 10 bases outside it, nearby
tracts merged, kept only when it lies wholly inside a benchmark region; 15,169 cases), and the
catalogue's `score.py` compares each call set's two haplotypes over the case with the truth's. A case
is *right* when both haplotypes are the truth's, *split* when they are only under one of several
phase assignments the unphased records allow. *Invented*: called haplotypes the truth does not
carry; *missed*: true non-reference haplotypes not called. `main` and D reproduce D's report's
numbers exactly. Right + split, invented, missed:

| depth | class (cases) | `main` | A | B | D |
|---|---|---|---|---|---|
| 5× | homopolymer (7,282) | 6,023, 524, 1,241 | **6,084**, 470, 1,168 | 6,021, 523, 1,242 | 6,023, 511, 1,269 |
| | period ≥ 2 (7,887) | 5,976, 900, 2,143 | 6,026, 805, 2,051 | 5,976, 903, 2,145 | **6,061**, 781, 2,034 |
| | all (15,169) | 11,999, 1,424, 3,384 | **12,110**, 1,275, 3,219 | 11,997, 1,426, 3,387 | 12,084, 1,292, 3,303 |
| 10× | homopolymer | 6,603, 379, 559 | **6,642**, 334, 522 | 6,604, 380, 561 | 6,563, 373, 650 |
| | period ≥ 2 | 6,930, 543, 951 | 6,953, 497, 913 | 6,924, 548, 957 | **6,970**, 469, 921 |
| | all | 13,533, 922, 1,510 | **13,595**, 831, 1,435 | 13,528, 928, 1,518 | 13,533, 842, 1,571 |
| 30× | homopolymer | 7,039, 209, 153 | **7,051**, 192, 144 | 7,037, 212, 157 | 7,000, 199, 219 |
| | period ≥ 2 | 7,497, 396, 299 | 7,530, 367, 285 | 7,497, 396, 303 | **7,547**, 320, 280 |
| | all | 14,536, 605, 452 | **14,581**, 559, 429 | 14,534, 608, 460 | 14,547, 519, 499 |
| 50× | homopolymer | 7,087, 181, 109 | **7,109**, 158, 106 | 7,087, 184, 113 | 7,062, 179, 165 |
| | period ≥ 2 | 7,553, 370, 252 | 7,587, 330, 239 | 7,551, 370, 258 | **7,591**, 304, 241 |
| | all | 14,640, 551, 361 | **14,696**, 488, 345 | 14,638, 554, 371 | 14,653, 483, 406 |

(The class is the case's first tract's period. D's report split period 2 or more into tracts up to
60 bases and longer ones; the rows here add them.)

### 2.3 (c) The atomised per-tract score

**What it does.** Both sides' haplotypes are rebuilt over the tract and 15 bases a side (widened to
cover every record crossing that span), then each haplotype is cut into its single primitive
changes against the reference: one substitution per base, one insertion or deletion per gap. An
insertion or deletion belongs to the tract when any of the positions it can slide to without
changing the haplotype touches the tract; a substitution inside the tract belongs to it; every
other change within 10 bases is a flank change. Two haplotypes that are the same DNA give the same
changes, however their records were written. This is what `bcftools norm -a` plus left-alignment
would do record by record, done on the haplotypes instead (`atomised_tract_score.py`). It scores
all 16 call sets in 7 seconds, restricted to the suite scorer's tracts, so D's slow attempt was not
repeated.

Four verdicts per tract, each over any phase assignment the call's records allow:

- *length*: the two repeat-length changes are the truth's;
- *tract*: the tract's changes are the truth's (length, and any substitution inside it);
- *flank*: the flank changes within 10 bases are the truth's;
- *all*: tract and flank together, on one assignment.

Tracts right, length / tract / flank / all (homopolymers out of 3,944, period ≥ 2 out of 3,397;
6 homopolymer tracts and 1 longer one have a truth deletion longer than the 2,000-base cap and
count as wrong for every arm):

| depth | class | `main` | A | B | D |
|---|---|---|---|---|---|
| 5× | homopolymer | 2,210 / 2,115 / 3,621 / 1,950 | **2,299 / 2,232** / 3,606 / **2,049** | 2,208 / 2,113 / 3,618 / 1,946 | 2,196 / 2,107 / 3,611 / 1,943 |
| | period ≥ 2 | 1,657 / 1,545 / 3,082 / 1,421 | 1,719 / 1,620 / 3,063 / 1,491 | 1,662 / 1,548 / 3,082 / 1,421 | **1,722 / 1,620 / 3,091 / 1,508** |
| 10× | homopolymer | 3,062 / 3,005 / 3,758 / 2,927 | **3,111 / 3,079** / 3,731 / **2,983** | 3,063 / 3,005 / 3,755 / 2,924 | 2,991 / 2,929 / 3,721 / 2,841 |
| | period ≥ 2 | 2,533 / 2,471 / 3,198 / 2,399 | **2,569 / 2,517** / 3,182 / **2,444** | 2,532 / 2,468 / 3,199 / 2,394 | 2,558 / 2,505 / 3,207 / 2,442 |
| 30× | homopolymer | 3,648 / 3,612 / 3,851 / 3,582 | **3,678 / 3,670** / 3,824 / **3,613** | 3,647 / 3,611 / 3,846 / 3,581 | 3,595 / 3,556 / 3,800 / 3,505 |
| | period ≥ 2 | 3,079 / 3,051 / 3,247 / 2,999 | **3,111 / 3,086** / 3,245 / **3,038** | 3,076 / 3,049 / 3,250 / 2,996 | 3,100 / 3,075 / 3,251 / 3,031 |
| 50× | homopolymer | 3,710 / 3,679 / 3,856 / 3,654 | **3,740 / 3,732** / 3,834 / **3,673** | 3,710 / 3,679 / 3,851 / 3,653 | 3,677 / 3,643 / 3,815 / 3,596 |
| | period ≥ 2 | 3,112 / 3,085 / 3,255 / 3,041 | **3,148 / 3,130** / 3,256 / **3,087** | 3,112 / 3,085 / 3,256 / 3,040 | 3,132 / 3,109 / 3,256 / 3,069 |

Read across the length column: A is ahead of `main` in both classes at every depth (homopolymers
+89, +49, +30, +30 from 5× to 50×). D is behind on homopolymers at every depth (−14, −71, −53,
−33) and ahead on longer repeats (+65, +25, +21, +20). B moves by at most 5.

**Both window fixes get flank changes beside homopolymers wrong more often** (the flank column):
at 30×, 3,851 homopolymer tracts have their flank right on `main`, 3,824 on A and 3,800 on D.
§3.2 shows what those are.

## 3. Are the tract-alone losses real?

A tract is **lost** when the suite scorer calls it right over the tract alone on `main` and not on
the fix, and **gained** the other way round. Each is classified by the atomised score of the arm
that got it wrong (the fix for a loss, `main` for a gain):

- *representation only*: that arm's haplotypes over the tract and 10 bases a side are the
  truth's, so the tract-alone verdict came from where the tract's edge falls inside a record;
- *real*: the repeat length is wrong, or the length is right and some other change is wrong (a
  substitution in the tract, or a change within 10 bases of it).

### 3.1 Counts at every depth

| arm | depth | lost: all | representation | real | gained: all | representation | real | real, gained − lost |
|---|---|---|---|---|---|---|---|---|
| A | 5× | 257 | 76 | 180 | 346 | 22 | 324 | **+144** |
| A | 10× | 367 | 141 | 225 | 349 | 43 | 306 | **+81** |
| A | 30× | 286 | 188 | 98 | 210 | 58 | 152 | **+54** |
| A | 50× | 252 | 190 | 62 | 174 | 61 | 112 | **+50** |
| B | 5× | 12 | 2 | 10 | 6 | 0 | 6 | −4 |
| B | 10× | 12 | 3 | 9 | 5 | 0 | 5 | −4 |
| B | 30× | 15 | 4 | 10 | 8 | 0 | 8 | −2 |
| B | 50× | 11 | 4 | 6 | 7 | 0 | 7 | +1 |
| D | 5× | 389 | 139 | 248 | 295 | 21 | 274 | +26 |
| D | 10× | 547 | 247 | 296 | 266 | 43 | 223 | **−73** |
| D | 30× | 474 | 314 | 155 | 156 | 64 | 92 | **−63** |
| D | 50× | 444 | 326 | 113 | 139 | 68 | 71 | **−42** |

(The few lost tracts in neither column are a call whose records overlap on one haplotype, or a
truth deletion over the length cap: D 2 to 5 a depth, A at most 1.)

At 30× by class: A loses 97 homopolymer and 91 longer tracts to representation, and 66 homopolymer
(44 of them on length) and 32 longer ones (18 on length) for real. D loses 166 and 148 to representation, and 130
homopolymer (97 of them on length) and 25 longer ones (14 on length) for real.

So **the reports' explanation is right for about two thirds of the losses at 30× and 50×, and for
under half at 5× and 10×.** With representation taken out, A is still ahead of `main` at every
depth; D is behind from 10× up.

### 3.2 Thirty lost tracts each, at 30×, read by hand

A random sample (seed 20261201) of 30 lost tracts per fix, with the truth's records, `main`'s and
the fix's side by side (`results/losses_A_30x.sample.tsv`, `results/losses_D_30x.sample.tsv`).
Every one that could be judged was classified the same by hand as by the atomised score.

| fix | representation only | real: length wrong | real: length right, another change wrong | cannot judge |
|---|---|---|---|---|
| A | 22 | 7 | 1 | 0 |
| D | 21 | 5 | 3 | 1 (a 3,093-base truth deletion) |

**Representation only, examples.**

| locus | truth | `main` | fix |
|---|---|---|---|
| chr19:14,040,902 (A) | `AT>A` and `T>C` 22 bases on, both on one haplotype | the deletion and the SNP as two unphased records | one record over the `T17` and its flank carrying both |
| chr16:51,897,108 (A) | `G>A` 3 bases before an `(AT)12`, homozygous; +2 and +3 `AT` units | SNP record and a 1/2 tract record | one 1/2 record from the SNP to past the tract, each allele with the SNP |
| chr10:3,070,898 (D) | +2 `ATT` units and `T>A` just after the tract, one haplotype | two records | one record with both |
| chr4:34,073,036 (D) | three changes inside an `A17` and a `C>A` 13 bases after it, one haplotype | the tract record and the SNP | one record holding all of them |

**Real errors, examples.**

| locus | truth | `main` | fix |
|---|---|---|---|
| chr11:47,950,501 (A) | `A17` +1, heterozygous | right, `0/1` | `1/1` |
| chr12:64,257,004 (A) | `A20` +9 and −7, a two-allele heterozygote | right, `1/2` | `1/1` for −7 |
| chr3:7,474,440 (A) | `T>C` two bases after an `A16`, heterozygous; the tract unchanged | right, the SNP alone | one record with the SNP **and a one-base deletion of the `A16`** |
| chr9:119,303,278 (A) | +1 `AC` unit, heterozygous | right | the `AC` allele, and in place of the reference allele one with an invented `A>C` on the tract's second base |
| chr12:72,530,416 (D) | `T23` +1 and +3, a two-allele heterozygote | right, `1/2` | `0/1` for +1 only |
| chr7:25,104,624 (D) | `T21` +1 and +3 | right, `1/2` | `1/1` for +1 |
| chr12:1,057,527 (D) | `T>A` on the last base of a `T9`, heterozygous | right | no record |
| chr8:19,479,829 (D) | a 69-base deletion covering an `A19`, homozygous | `A19` −2 `1/1` (right over the tract) | no record |
| chr11:114,259,347 (D) | +`T` inside a `G11`, heterozygous | right | `1/2`: the `T` allele and an invented `A>G` after the tract |

Two shapes recur in the real errors. D drops one allele of a two-allele heterozygote in a long
repeat (3 of its 8: chr12:72,530,416, chr7:25,104,624 and chr21:40,517,404). A and D both put a
change the truth does not have into an allele beside a real one: A at chr3:7,474,440 (a deletion
beside a true SNP) and chr9:119,303,278 (a substitution), D at chr11:114,259,347 (a substitution
after the tract). The last kind is what the flank column of §2.3 counts.

## 4. A's calls across benchmark-region edges, against GIAB v4.2.1

A calls repeats that cross a benchmark region's edge, which `main` leaves uncalled (A's report,
§1.2). The tandem-repeat truth says nothing past a region's edge, so those calls cannot be scored
with it: at 30×, `sitecmp.py` (the per-site comparison of the fix-2 report) finds 380 sites where A
is worse than `main`, the truth has no record, and the site crosses an edge.

GIAB's small-variant benchmark v4.2.1 for HG002 is in the main checkout
(`benchmarks/giab/all_bench_regions/`, `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` and its
`_noinconsistent.bed`). `edge_sites_v421.py` takes all 380 sites, widens each over every
overlapping record of `main`, A and v4.2.1, and compares the haplotypes where v4.2.1's regions
cover the whole site:

| | sites |
|---|---|
| crossing an edge, worse by the tandem-repeat truth, no record there | 380 |
| not covered by v4.2.1's regions | 263 |
| covered (v4.2.1 has a record at 116 of them) | 117 |
| A: both haplotypes v4.2.1's / one / none | **115** / 2 / 0 |
| `main`: both / one / none | 1 / 61 / 55 |

Where v4.2.1 can judge, A's edge calls are right: chr1:27,293,429 is an `A18` +1 that v4.2.1 calls
homozygous, A calls `1/1` and `main` does not call. A's two partial answers are chr2:101,595,407
(A calls a heterozygous −1 in a `T18`, v4.2.1 has no variant) and chr7:47,264,971 (v4.2.1 `TTC>T`
homozygous, A heterozygous). The other 263 sites are outside v4.2.1's regions too, which exclude
many long repeats; nothing here says whether they are right.

## 5. Reading the numbers

- **A** is ahead of `main` on every count that does not read the tract alone, at every depth and
  in both classes: tract ± 10, haplotypes over tract ± 15, repeat length, and all changes together.
  The exception is the flank count of §2.3. Its tract-alone losses are two thirds representation at 30× and 50×, and its real losses are
  outnumbered by real gains at every depth (+144 at 5× to +50 at 50×). Its cost is flank changes
  next to homopolymers: 27 more tracts with a flank change wrong at 30×.
- **B** is within 7 tracts right of `main` on every scorer, class and depth; its net of real
  changes is −4 to +1.
- **D** gets more repeats of period 2 or more right than `main` on scorers (b) and (c) at every
  depth. On (a), over tract ± 10, it gets more of them at 5× and 10× and fewer from 30× up. It gets fewer homopolymers right on every scorer at every
  depth, except (b) at 5×, where it ties. Taking representation out shrinks its 30× tract-alone loss
  (224 homopolymer tracts) to a net real loss of 63 tracts: 81 homopolymer tracts lost and 18 longer
  ones gained. The sample shows it dropping one allele of a two-allele heterozygote and missing
  changes inside its window.

These figures are from one sample, HG002, on short reads at 5× to 50×, inside a benchmark built
around tandem repeats; they say nothing about a cohort or about 3× and below.

## Files

In `two_alignments_common_scoring_2026-12-01/`:

- `check_reuse.sh` — reruns each fix's release binary at one depth and compares the records with the
  reused call set;
- `run_all.sh` — the three scorers on the 16 call sets (outputs under this worktree's
  `tmp/common_scoring/`);
- `atomised_tract_score.py` — scorer (c);
- `summarise.py` — the three tables of §2;
- `classify_losses.py` — the lost and gained tracts of §3 and their random samples;
- `edge_sites_v421.py` — §4;
- `run_analysis.sh` — runs the last three;
- `results/` — `tables.txt` (§2), `atomised_summaries.tsv`, `losses_by_depth.txt` (§3.1),
  `losses_A_30x.sample.tsv` and `losses_D_30x.sample.tsv` (§3.2), `edge_sites_A_30x.tsv` and its
  summary (§4).
