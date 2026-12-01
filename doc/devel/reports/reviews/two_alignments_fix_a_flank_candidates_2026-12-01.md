# Two-alignments fix A: flank and repeat offered together as candidates, and the tomato loss after the candidate step (2026-12-01)

**What this is.** Two follow-ups to fix A (`two_alignments_fix_a_window_2026-12-01.md`), which
calls every STR repeat as one record over the repeat and up to 6 flank bases a side (the
*window*). A window sequence becomes a candidate allele only when two reads of one sample cross the
whole window showing it, and those two are at least a tenth of the sample's crossing reads. The
flank-SNP report (`two_alignments_fix_a_flank_snps_2026-12-01.md`) found that this loses true flank
variants `main` calls — on HG002, 80 at 5×, 60 at 10× and 21 at 30× — mostly because they never
become candidates: the reads carrying them stop inside the repeat (*partial reads*), or cross it
with different repeat lengths, so no one window sequence has two reads.

1. **The candidate rule** that report sketched is built here, measured against A, and committed
   (`0c11da21` on `cq-fix-a-window`; A is `083e97fb`).
2. **The tomato loss after the candidate step**: 515 loci where the flank change was a candidate
   in the cohort and A still did not call it. Where each is lost, and who is right.

The scripts are in `two_alignments_fix_a_flank_candidates_2026-12-01/` beside this report; the
small result files are in its `results/`.

**Answer.**

- **The rule as built.** Per sample, a flank's bases are *agreed* when at least two reads that
  hold that flank whole — crossing or partial — show them, and a tenth of those reads. Each agreed
  flank that is not the reference's is paired with a repeat part: the repeat lengths its crossing
  carriers show, where they are lengths the sample or the cohort already supports; otherwise the
  carriers' own lengths that are whole copies of the repeat; where no crossing read carries it,
  the lengths the sample supports. The window sequences this makes are offered to selection, only
  into the room the 32-allele cap leaves (§1). Three earlier versions lost on the benchmarks and
  were dropped (§2).
- **HG002 flank variants.** True flank variants `main` calls and the window does not: 80, 60, 21 at
  5×, 10×, 30× with A; **39, 29, 12** with the rule. Against A directly, the rule calls 52, 32, 10
  true flank variants A missed and loses 1 at each depth, for 6, 9, 2 false ones gained and 1, 3, 5
  lost (§3.1).
- **HG002 common scoring.** Real tract gains minus real losses against `main` go from +144, +81,
  +54, +50 (A) to **+165, +86, +55, +47** at 5×, 10×, 30×, 50×. Over the tract and 10 bases either
  side, 5× gains 9 homopolymer and 6 longer tracts; 10× to 50× move by 4 tracts or fewer. Invented
  haplotypes over tract ±15 rise by 9 and 28 at 5× and 10× while missed ones fall by 25 and 10
  (§3.2).
- **Case catalogue.** Cases right are unchanged in every category. One constructed case at 20
  samples and 3× with stutter loses one sample and gains one invented haplotype; one previous
  STR-edge site turns wrong at 50× and another right at 5× (§3.3).
- **Cost.** The calling step runs 0.5% more instructions on HG002 30× and on the tomato cohort;
  `generate-psps` is unchanged (the rule acts at calling). Alternatives kept per HG002 30× repeat
  locus go from 0.581 to 0.610 (§3.4). Calls are identical at 1 and 4 threads.
- **Tomato, after the candidate step.** Of the 515 loci, the rule's build now calls the change in
  at least one of `main`'s accessions at 38. In a random
  30 read by hand, **A is right at 14, `main` at 3, 12 cannot be told and 1 is the same change
  spelled differently**. Most of `main`'s calls there come from one read an accession: 913 of the
  1,620 locus-samples have at most one read carrying the change in the alignments. The 2,111
  against 1,495 imbalance is therefore not 600 true variants A loses (§4).
- **Two mechanisms where `main` is right, recommended for a fix, neither built.** (1) The hidden-
  paralog filter drops 11 window records (116 locus-samples) that carry well-supported flank SNPs;
  at 6 of them `main` flags its own repeat record too, and keeps the SNP only because it is a
  record of its own. (2) At 76 locus-samples the reads favour a genotype holding the change by
  more than one nat (natural-log unit of likelihood) and the genotype prior still picks one
  without it (§4.3, §5).

## 1. The rule as built

**Where it runs.** At calling, in candidate selection for STR bundles
(`src/calling/allele_candidates/flank_and_repeat_candidates.rs`, called from `select_ssr_bundle`).
Every widened repeat is a bundle under fix A, so it covers every window. It reads the merge's own
rows — each sample's crossing sequences and its partial reads — and changes no psp.

**The three parts of a window.** The window is cut at the bundle's reference runs: the *left
flank* is the window's bases before the first run, the *right flank* those after the last run, and
the *repeat part* everything between. A crossing sequence is cut at the same lengths from its two
ends, so a repeat-length change stays in the repeat part. A partial read that held the left flank
gives its first bases as a left flank; one that held the right, its last bases.

**Per sample:**

1. **A flank's bases are agreed** when at least two reads that hold that flank whole (crossing, or
   partial on that side) show them, and at least a tenth of those reads: the candidate bar, asked of
   the flank alone.
2. **A repeat part stands** when the sample's crossing reads show it at the same bar whatever
   their flanks, when it is the repeat part of a sequence that cleared the bar on its own reads in
   some sample, or when it is the reference's.
3. **Each combination of agreed flanks that holds a non-reference flank** (a side with no agreed
   flank takes the reference's) is paired with repeat parts:
   - the standing repeat parts among its *carriers* — the crossing reads showing that flank;
   - where none of the carriers' repeat parts stands, those of them that read as whole copies of
     the runs with no base changed inside (a homozygous flank SNP beside a heterozygous repeat at
     three reads shows each length once);
   - where no crossing read carries it, the sample's standing repeat parts, or the reference's.

**What selection does with them.** An offered sequence already in the merge's table is admitted
whatever its own reads; one that is not is appended to the table with no reads. Both go in after
the sequences that cleared the bar, and only while the cap (32 alleles at a repeat) has room, so
they never displace an earned candidate and never make a locus `tooManyAlleles`. The read model
then prices every read against them as against any candidate.

**Deterministic.** The offered sequences are sorted and deduplicated, nothing depends on the order
samples arrive in, and the HG002 30× calls are byte-identical at 1 and 4 threads.

**Tests.** 13 unit tests in that module: a flank agreed by partial reads; carriers each with
another length; a heterozygous flank paired with the length its carrier shows; both flanks read
from their own sides and combined; the bar refusing one read and refusing a flank under a tenth at
depth; samples read apart; no crossing read; stutter lengths left out; a carrier with a misread
inside the repeat left out; sample order; and three through `select_ssr_bundle` (an appended
sequence admitted and remapped, a table sequence admitted, the cap's room). `--explain-loci` lists
an appended candidate as a `kept` allele row with `offered=flank_and_repeat`.

## 2. Four versions, three dropped

Each was built and scored the same way. *Flank* is true flank variants `main` calls and the window
does not, at 5×, 10×, 30×; *net* is real tract gains minus real losses against `main` at 5×, 10×,
30×, 50× (§3.2); *catalogue* is cases right for constructed and previous STR-edge sites, and the
constructed cases' invented haplotypes (minimap2 / with stutter).

| version | repeat parts paired with a new flank | flank | net | catalogue |
|---|---|---|---|---|
| A | (none) | 80 / 60 / 21 | +144 / +81 / +54 / +50 | 33, 52; 6 / 7 |
| 1 | every repeat part shown by a tenth of the sample's crossing reads | 38 / 27 / 14 | +158 / +77 / +53 / +45 | not run |
| 2 | the standing repeat parts the sample shows | 41 / 35 / 14 | +160 / +87 / +52 / +46 | 32, 50; 7 / 10 |
| 3 | the carriers' standing ones, else all the carriers' | 38 / 28 / 12 | +165 / +85 / +54 / +47 | 33, 52; 9 / 11 |
| **4 (built)** | as 3, but only carriers' parts that are whole copies | **39 / 29 / 12** | **+165 / +86 / +55 / +47** | **33, 52; 6 / 8** |

- **Version 1** let stutter lengths in. At 10× it turned right homozygous calls into false
  heterozygotes: chr19:46,045,443, a homozygous `G>A` after an `A12`, became `1/2` with a second
  allele three bases shorter, a stutter length paired with the new flank.
- **Version 2** paired a flank with lengths the sample supports, not with the length its carriers
  showed. In the constructed case `snp_next_to_indel_str` (1 sample, 3×) the truth is a
  heterozygote with `A12` and a `G>T` after it; the `A12` did not stand in the sample, so the rule
  offered the flank with the reference's `A11`, and that allele was called in place of the truth's.
  Version 3 takes the carriers' lengths first, and the case is right again.
- **Version 3** paired the carriers' repeat parts with a new flank, misreads included. In
  `del_plus_unit_long_repeat` (20 samples, 3×; an 83-base `TTTTTA` repeat) each carrier's repeat
  part held its own misread, and three samples were called with such an allele; 19 → 16 samples
  right.

## 3. Scores against A

### 3.1 Flank variants (the flank-SNP report's scripts, unchanged)

HG002 over the 50,000 Tier 1 tandem-repeat regions, `call-from-alignments --defaults
--call-satellites --refine-genotypes off` (`hg002_calls.sh`), scored by `flank_hg002.sh`. Flank
variants one call set has and the other lacks, true / false / not judged:

| depth | `main` calls, A does not | `main` calls, the rule does not | A calls, `main` does not | the rule calls, `main` does not |
|---|---|---|---|---|
| 5× | 80 / 53 / 31 | **39** / 52 / 25 | 32 / 36 / 47 | 41 / 40 / 52 |
| 10× | 60 / 87 / 42 | **29** / 83 / 36 | 34 / 66 / 61 | 35 / 68 / 69 |
| 30× | 21 / 63 / 21 | **12** / 62 / 19 | 9 / 56 / 62 | 10 / 50 / 66 |

Against A directly (A as the first call set): the rule calls 52, 32, 10 true flank variants A does
not, and 6, 9, 2 false ones; A calls 1, 1, 1 true ones the rule does not, and 1, 3, 5 false ones.

Of the 39 still lost at 5×, 29 have fewer than two crossing reads carrying the change, 10 of those
with a partial carrier and 8 with the change below base quality 20 in the reads (fix A reads a
flank base below Phred 20 as the reference's); 7 are split over several repeat lengths and 3 were
candidates. 12 of the 39 meet the flank-SNP report's sketched bar (two reads, crossing or partial,
showing the change) and are still lost; why was not examined.

**Tomato, 63 accessions at about 3×, no truth** (`flank_tomato.sh`, from A's psps):

| | locus-samples | loci |
|---|---|---|
| `main` calls, A does not | 2,111 | 728 |
| `main` calls, the rule does not | 2,001 | 703 |
| A calls, `main` does not | 1,495 | 481 |
| the rule calls, `main` does not | 1,569 | 520 |
| the rule calls, A does not | 250 | 118 |
| A calls, the rule does not | 58 | 30 |

### 3.2 The common HG002 scoring (its scripts, unchanged)

`common_scoring.sh` runs the common-scoring report's three scorers and its classification of lost
and gained tracts on the rule's call sets, beside that report's own figures for `main` and A
(`two_alignments_common_scoring_2026-12-01.md` in `cq-two-alignments-cases`). Tracts are 3,944
homopolymer and 3,397 period-2-or-more tracts with a truth variant within 10 bases.

**Real gains minus real losses against `main`** (a tract is *lost* when the suite scorer calls it
right over the tract alone for `main` and not for the fix; *real* when the atomised scorer finds a
wrong repeat length or another wrong change within 10 bases, not only a different record layout):

| depth | A: lost real / gained real / net | the rule: lost real / gained real / net |
|---|---|---|
| 5× | 180 / 324 / +144 | 168 / 333 / **+165** |
| 10× | 225 / 306 / +81 | 221 / 307 / **+86** |
| 30× | 98 / 152 / +54 | 98 / 153 / **+55** |
| 50× | 62 / 112 / +50 | 63 / 110 / **+47** |

**(a) Suite tract scorer**, tracts right over the tract ±10, homopolymer / longer:

| depth | `main` | A | the rule |
|---|---|---|---|
| 5× | 1,941 / 1,404 | 2,040 / 1,471 | **2,049 / 1,477** |
| 10× | 2,915 / 2,359 | 2,966 / 2,404 | 2,970 / 2,402 |
| 30× | 3,556 / 2,948 | 3,582 / 2,984 | 3,583 / 2,984 |
| 50× | 3,630 / 2,984 | 3,645 / 3,027 | 3,647 / 3,027 |

**(b) Haplotypes over tract ±15**, all 15,169 cases: right or split, invented, missed:

| depth | `main` | A | the rule |
|---|---|---|---|
| 5× | 11,999, 1,424, 3,384 | 12,110, 1,275, 3,219 | 12,123, 1,284, 3,194 |
| 10× | 13,533, 922, 1,510 | 13,595, 831, 1,435 | 13,593, 859, 1,425 |
| 30× | 14,536, 605, 452 | 14,581, 559, 429 | 14,584, 563, 425 |
| 50× | 14,640, 551, 361 | 14,696, 488, 345 | 14,696, 489, 345 |

**(c) Atomised score**, tracts with every change within 10 bases right (*all*), and with the flank
changes right (*flank*), homopolymer / longer:

| depth | A: all | the rule: all | A: flank | the rule: flank |
|---|---|---|---|---|
| 5× | 2,049 / 1,491 | 2,058 / 1,498 | 3,606 / 3,063 | 3,610 / 3,069 |
| 10× | 2,983 / 2,444 | 2,986 / 2,442 | 3,731 / 3,182 | 3,733 / 3,181 |
| 30× | 3,613 / 3,038 | 3,614 / 3,037 | 3,824 / 3,245 | 3,823 / 3,244 |
| 50× | 3,673 / 3,087 | 3,675 / 3,087 | 3,834 / 3,256 | 3,835 / 3,255 |

So on the tract benchmarks the rule gains at 5× and moves by at most 4 tracts a class from 10× up.
The flank variants it recovers (§3.1) mostly lie in windows the tract benchmark does not count, or
next to tracts the truth calls reference. The one cost the scorers show is **invented haplotypes
at 10×, 831 → 859** (and 1,275 → 1,284 at 5×), against 10 and 25 fewer missed.

### 3.3 The case catalogue

`benchmarks/two_alignments/run_catalogue.sh` with `WORK` the cases worktree's
`tmp/two_alignments`; A's results are `results/20261201_144123/`, the rule's
`results/20261201_172855/`. Cases right / split / wrong, and invented haplotypes, direct mode (psp
mode scored the same in every category):

| category | cases | A | the rule |
|---|---|---|---|
| constructed (minimap2; bwa alike) | 60 | 33 / 0 / 27, 6 | 33 / 0 / 27, 6 |
| constructed, with stutter | 60 | 33 / 0 / 27, 7 | 33 / 0 / 27, 8 |
| HG002 two-alignment sites | 84 | 62 / 2 / 20, 20 | 62 / 2 / 20, 20 |
| previous STR-edge sites | 104 | 52 / 4 / 39, 30 (47 missed) | 52 / 4 / 39, 30 (45 missed) |
| stuttering benchmark | 15 | 7 / 0 / 8, 3 | 7 / 0 / 8, 3 |
| tomato | 15 | 9 / 0 / 6, 10 | 9 / 0 / 6, 10 |
| issue 1 | 3 | 2 / 1 / 0, 0 | 2 / 1 / 0, 0 |

The cases that moved: `snp_next_to_indel_str` with stutter at 20 samples, 3× (still wrong; 18 → 17
samples right, one invented haplotype more); `snp_beside_deletion_chr10` with stutter at 1 sample,
3× (still wrong; one missed haplotype fewer); previous STR-edge sites chr14:99,685,318 at 50×
(right → wrong) and chr1:64,356,009 at 5× (wrong → right).

### 3.4 Cost

`cost.sh`, each step at 4 threads, `/usr/bin/time -l`, two runs of each call:

| step | A: instructions, wall, peak memory | the rule |
|---|---|---|
| `generate-psps`, HG002 30× | 741.02 × 10⁹, 30.4 s, 230 MB | 741.01 × 10⁹, 31.9 s, 229 MB |
| `call-from-psps`, HG002 30× | 235.3 × 10⁹, 9.7–9.8 s, 374–419 MB | 236.4–236.5 × 10⁹, 9.6–9.9 s, 370–409 MB |
| `call-from-psps`, tomato 63 accessions | 2,740 × 10⁹, 40.7–41.0 s, 429–431 MB | 2,753 × 10⁹, 41.9–42.6 s, 431–448 MB |

**Candidates**, from `--explain-loci` over every HG002 30× region (`count_candidates.sh`): over
20,857 repeat loci (one sample, so one locus-sample each), alternatives kept go from 12,111 (0.581
a locus) to 12,731 (0.610). Of the 620 more, 260 are sequences no read showed whole, appended at
155 loci; the other 360 are table sequences admitted without two reads of their own.

## 4. Tomato: the flank changes lost after the candidate step

### 4.1 What was examined

The flank-SNP report's 515 tomato loci where `main` calls a flank change, A does not, and some
accession's reads put the change in a window sequence meeting the candidate bar (158 where A called
only the reference wherever `main` had the change, 357 where A called another allele) —
reproduced by `tomato_lost_loci.py`. They cover 1,620 locus-samples in 428 windows.
`tomato_explain.sh` reruns the cohort with the rule's build and `--explain-loci` over those
windows, which writes every candidate, each accession's reads by window sequence, every
genotype's likelihood, the genotype called, the site's quality, the hidden-paralog test and the
record's fate. `tomato_where_lost.py` classifies each locus-sample.

### 4.2 Where each locus-sample is lost

| stage | locus-samples | loci (by their commonest stage) |
|---|---|---|
| record dropped by the hidden-paralog filter | 116 | 15 |
| written; no kept candidate carries the change | 291 | 68 |
| written; whether a candidate carries it cannot be read (the compared stretch is wider than the window) | 301 | 92 |
| written; the accession called without it | 843 | 318 |
| written; the accession now called with it (the rule) | 69 | 22 (38 with at least one) |
| total | 1,620 | 515 |

- **Hidden-paralog filter.** 11 window records are dropped as hidden duplications. At 6 of them
  `main`'s own repeat record is dropped too, but `main`'s flank SNP is a record of its own and
  passes. The windows carry the most-supported changes of the 515 — 241 and 295 reads carrying
  the change in the alignments at SL4.0ch01:15,078,653 and SL4.0ch05:10,783,428. Example:
  SL4.0ch04:47,169,678 `T>G`, called by `main` in 24 accessions, 139 carrier reads. The window
  record genotypes them as `main` does (SRS3394663 `2/2` from 7 reads, SRS3394606 `1/2` with 5
  carriers of 13) and has a QUAL of 2,257, but its hidden-paralog test gives a likelihood ratio of
  3.9 and a posterior of 0.59, so it is dropped; `main`'s tract record there is dropped with a
  ratio of 34.8 and its SNP record kept with −20.7.
- **No kept candidate carries it** (291). The flank-SNP report counted a change as a candidate
  when a window sequence held the changed bases next to the repeat's first three bases, allowing a
  shifted repeat length; here the window's whole flank must match. These are mostly `main`
  spellings no read shows whole: SL4.0ch01:85,924,631, where all 7 crossing reads show A's
  homozygous `GAGTA`+`T8` and `main` calls a heterozygote with a second allele no read carries.
- **Called without it** (843). By the likelihood gap between the called genotype and the best one
  holding the change: at 376 the reads favour the call by more than one nat (2,290 crossing reads,
  106 carrying the change); at 391 they barely separate the two (151 have no crossing read); at
  **76 the reads favour a carrier by more than one nat and the genotype prior still picks a
  genotype without it**. Example of the last: SL4.0ch03:40,491,830, SRS3394701, reads `AG` ×6,
  `CG` ×2, reference ×1: `main` calls {`AG`, `CG`}; the likelihood of that genotype is −24.4 against
  −28.4 for the call, {reference, `AG`}.

Two other suspects were checked. Base-quality masking: 88 of the 1,620 locus-samples have two or
more crossing carriers in the alignments but fewer than two at Phred 20. Every window was built
(none lost at the merge), and no window record was lost to the site-quality floor.

**How much evidence `main` has.** 913 of the 1,620 locus-samples have at most one read carrying the
change in the alignments; `main` calls them from reads pooled across accessions. 943 are the base
next to the repeat (*junction*), which is also how a repeat-length change appears when an aligner
writes it as a mismatch.

### 4.3 Thirty loci read by hand

A random 30 of the 515 (seed 20261201), each read from the explain table and, where needed, from
the alignments (`tomato_dump_locus.py`, `tomato_read_bases.py`); verdicts and reasons per locus in
`results/tomato_sample30_verdicts.tsv`.

| verdict | loci |
|---|---|
| A right: the reads show A's sequences and not `main`'s change | 14 |
| `main` right | 3 |
| cannot tell: one or two reads an accession, or a long compound repeat | 12 |
| not a loss: A calls the same change inside a length-change allele | 1 |

Examples:

| locus | `main` | the window (A and the rule) | reads |
|---|---|---|---|
| SL4.0ch08:30,929,952, 9 accessions (A right) | an `A` deletion and `T>G`, as two records | the deletion, `T>G` and `G>C` in one allele | the carriers show all three on one haplotype (SRS3394714: 9 of 33 crossing reads); `main` misses the `G>C`, so its flank is no read's |
| SL4.0ch03:40,457,505, 7 accessions (A right) | `C>T` plus indels | `CT`-repeat length alleles | 0 of 61 crossing reads show `main`'s flank |
| SL4.0ch04:14,881,868, 27 accessions (A right) | a deletion in a 47-base `AT` repeat spelled with an `A>C` flank change | deletion alleles without it | no read carries the change in the alignments |
| SL4.0ch03:40,491,814, 3 accessions (`main` right, lean) | `C>A` het, `C>G` hom | {reference, `AG`} | `CG` in 3 of 19 crossing reads; the likelihood favours `main`'s genotype by 4.0 nats, the prior overrides it |
| SL4.0ch06:18,747,483, 1 accession (`main` right, lean) | `T>A` het | `0/0` (GQ 3) | 3 carriers at Q ≥ 20 in the alignments, none crossing the window; the candidate exists (8 cohort reads) |
| SL4.0ch10:5,469,147, 2 accessions (`main` right, lean) | `G>T` hom in SRS3394633 | `0/0` (GQ 2) | 3 carriers, none crossing; the change is common in the cohort (58 reads) |

**Reading the 2,111 / 1,495 balance.** The hand sample puts A right about five times as often as
`main` where one of them can be judged (14 against 3), and most of the 2,111 rest on one read an
accession. The imbalance measures how often `main` writes a flank change from pooled single reads
or as an aligner's spelling of a length change, more than how many true variants A loses. With
the rule the counts are 2,001 against 1,569.

## 5. Recommendations

1. **Keep the rule** (committed, `0c11da21`). It halves the true flank variants the window loses
   on HG002 (80 → 39 at 5×, 60 → 29 at 10×, 21 → 12 at 30×), raises the real tract net at 5× and
   10× and holds it from 30× up, leaves every catalogue category's cases right unchanged, and
   costs 0.5% of the calling step. Watch the invented haplotypes at 10× (831 → 859).
2. **Next fix, not built: the hidden-paralog test on window records.** A window record now holds a
   flank SNP and the repeat's lengths together, so a repeat whose length spectrum looks like a
   duplication takes a well-supported SNP down with it (11 windows, 116 locus-samples here; 6 of
   them windows where `main` also drops its repeat record). Two candidate fixes to measure: run the
   test on the flank genotypes and the repeat genotypes separately and drop only the part it
   flags; or, when a window record is flagged, write its flank changes as their own record. Either
   needs the paralog filter's own benchmark rerun.
3. **Not recommended as a fix yet: the prior's override** (76 locus-samples, about 5% of the 1,620).
   It is the genotype prior doing its job at 3× — the hand sample has one clear case of it being
   wrong (SL4.0ch03:40,491,830) — and a change would need the cohort's prior measured, not one
   locus.

## 6. The range

- **One sample to thousands.** The flank bar and the standing repeat parts are per sample; the
  cohort enters only through "a sequence that cleared the bar in some sample". At one sample the
  catalogue's 1-sample configurations are unchanged except one constructed stutter case's missed
  haplotype (one fewer). At thousands of samples each sample can offer sequences, but only into
  the cap's room, so a locus never holds more than 32 alleles; the offered sequences are a
  per-sample set, sorted, and do not depend on how many samples or threads.
- **Three reads to hundreds.** The rule matters most at 3× to 10×: on HG002 it recovers 41, 31 and
  9 true flank variants at 5×, 10×, 30×. At depth the tenth of the reads keeps a misread flank out;
  at 300× the flank-SNP report's estimate of the sketch's added candidates was 1.1 per 100
  locus-samples, against 3.5 at 30×. 300× was not rerun here.
- **Measured on** HG002 (one sample, 5× to 50×, short reads) and the tomato cohort (63 accessions
  at about 3×, no truth).

## Files

`two_alignments_fix_a_flank_candidates_2026-12-01/`:

- `hg002_calls.sh` — HG002 calls at 5×–50× and the suite's tract scorer (fix A's `hg002_run.sh`
  and `hg002_score.sh`);
- `flank_hg002.sh`, `flank_tomato.sh` — the flank-SNP report's counts, against `main` and A;
- `common_scoring.sh` — the common-scoring report's scorers and loss classification;
- `cost.sh`, `count_candidates.sh` — instruction counts, memory, wall time and candidates per locus;
- `tomato_explain.sh`, `tomato_lost_loci.py`, `tomato_where_lost.py`, `tomato_dump_locus.py`,
  `tomato_read_bases.py` — §4;
- `results/` — the tables behind §2–§4 for each version (`flankcand` to `flankcand4` are versions 1
  to 4), the catalogue totals, the timings, and the 30 hand verdicts.

Code: `src/calling/allele_candidates/flank_and_repeat_candidates.rs` (the rule and its tests),
`src/calling/allele_candidates/ssr.rs` (`select_ssr_bundle`, `table_with_offered`, admission into
the cap's room), `src/run/explain.rs` (appended candidates in `--explain-loci`);
`doc/devel/ng/spec/str_bundle_loci.md` §7.2 and `doc/devel/ng/spec/explain_loci.md`.
