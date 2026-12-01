# Two-alignments fix A: flank variants lost and gained beside STR repeats (2026-12-01)

**What this is.** A check on one risk of fix A (`two_alignments_fix_a_window_2026-12-01.md`). Fix A
widens every STR repeat by up to 6 flank bases a side, takes those bases away from the SNP/indel
path, and calls the whole stretch (the *window*) as one STR record. A window sequence becomes a
candidate allele only when two reads of one sample cross the whole window showing it, and those two
are at least a tenth of the sample's crossing reads (§1.4 of that report). A read that stops inside
the window counts only as a partial observation. The worry: a SNP in those 6 flank bases whose reads
mostly stop inside the repeat never becomes a candidate, so A cannot call it, while `main`'s SNP/indel
path calls it from every read covering the base.

Branch `cq-fix-a-window`; the builds and call sets are fix A's report's own (main c72e8e66 as
`tmp/runs/pvc_main`, A at c68be940 as `tmp/runs/pvc_final4`). Scripts are in
`two_alignments_fix_a_flank_snps_2026-12-01/` beside this report.

**Answer.**

- **A does lose true flank variants that main calls, and the loss shrinks with depth**: on HG002,
  80 at 5×, 60 at 10× and 21 at 30× (SNPs and 1–2 base indels within a window's flank bases, GIAB
  tandem-repeat truth v1.0.1). It gains fewer the other way: 32, 34 and 9 true flank variants A
  calls and main misses. Main also calls more false flank variants that A does not (53, 87, 63) than
  A calls false ones main does not (36, 66, 56).
- **Nearly every loss happens at the candidate step; the hypothesis is the largest single cause,
  not the only one.** Of the 80 true variants
  lost at 5×, 76 never became a candidate: in 52 fewer than two crossing reads carried the variant
  (in 33 of those a partial read did carry it, the case the hypothesis describes), and in 24 two or
  more crossing reads carried it but each with a different repeat length, so no single window
  sequence had two reads. Only 4 were candidates that A then did not call. At 10× the same split is
  41 (30 with a partial carrier), 10 and 9; at 30× it is 12 (10), 4 and 4.
- **A rule that lets partial reads propose flank bases would re-offer most of them cheaply**: 52 of
  the 80 lost at 5×, 38 of 60 at 10× and 12 of 21 at 30×, for about 1.5, 2.8 and 3.5 extra candidates
  per 100 locus-samples (against 79, 107 and 128 candidates now), and 1.1 per 100 at 300×. It also
  re-offers 11, 17 and 11 of main's false flank variants. **Recommendation: build it**, scored on the
  same HG002 depths and the tomato cohort (§5).
- **In the tomato cohort the loss is mostly not at the candidate step.** Of 728 flank changes main
  calls in some accession and A does not, 515 were candidates in the cohort (some accession's
  reads met the bar), 26 would be re-offered by the rule, and 155 had no accession with two reads
  showing them (§4). The 515 are lost at genotyping or at the record's filters, which this report
  does not measure.

## 1. How it was measured

**Data.** HG002 at 5×, 10× and 30× over the 50,000 Tier 1 tandem-repeat regions, called by fix A's
report with `call-from-alignments --defaults --call-satellites --refine-genotypes off`
(`tmp/hg002/{main,final4}/<depth>/calls.vcf.gz`); the truth is
`HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz`, the file the benchmark scripts score against. The
tomato cohort is 63 accessions over 80 regions of 100 kb at about 3 reads a position, from fix A's
report's psps, called here by `call-from-psps --defaults` (main's psps by main, A's by A's final
binary; A's tomato psps were written by the build one step before the final one, which differs only
in how a requested region's edge claims a repeat). A's psps for HG002 were written again with the
final binary at 5×, 10×, 30× and, for the chr20 regions, 300×.

**The windows** are A's STR loci as its psps store them (24,401 on HG002, 4,672 on tomato). The
repeat inside each is main's STR locus over the same bases (24,081 of 24,401 on HG002; the other 320
take the span of the reference runs A lists). Only the flank bases a window adds are examined; a side
that typing could not widen has none.

**Comparing calls as haplotypes, not records.** Per window and sample, every record of main, of A
and of the truth that overlaps the window is gathered, and the stretch is widened until no record
crosses its ends. Each set's haplotypes over the stretch are rebuilt (an unphased genotype offers
every phasing). A haplotype's *left flank* is its bases from the stretch's start up to where the
repeat starts, read from the outer edge; its *right flank* is the mirror. Two call sets that spell
the same change differently — a SNP record beside an STR record, or one STR record holding both —
give the same flank, and a repeat-length change that an aligner could slide into the flank leaves the
flank equal to the reference's. **A flank variant main calls and A does not** is a non-reference
flank on some main haplotype that no A haplotype has (and the reverse). It is *true* when a truth
haplotype has the same flank, *false* when none does; it is left unjudged when the stretch is not
inside one truth region, where the truth is incomplete.

Counted here: changes of one base (a SNP), and indels of one or two bases. Because the flank is read
at a fixed length, a change of the base right beside the repeat looks the same as a 1-base insertion
there; those are kept as their own class, *junction*. Zygosity is not compared: a variant counts as
called when any haplotype carries it.

**The reads behind each site** (`site_reads.py`), from A's psp — what A's candidate step saw. Read
counts are what the psp stored, after A reads a flank base below Phred 20 as the reference's:

- *crossing reads*: reads that cover the whole window; *crossing carriers*: those whose sequence
  shows the change. A carrier shows the changed bases from the change to the repeat followed by the
  repeat's first three reference bases, where the reference places them (give or take the sequence's
  length change over the window);
- *the most in one sequence*: the largest number of crossing carriers that share one whole window
  sequence. A candidate needs this to be at least 2 and at least a tenth of the crossing reads;
- *partial reads on that side*, and how many carry the change: reads that held the flank the change
  is in and stopped inside the window.

For SNPs the alignments were read as well (MAPQ ≥ 20, no duplicates, secondary or supplementary
records): reads with the alternative base, how many reach 5 bases past both window edges (the
anchor A's delimiter asks for), and how many have the base at quality 20 or more.

## 2. HG002: how many, and why A lost them

Flank variants (SNPs, junction changes and 1–2 base indels) one call set has and the other lacks:

| depth | main calls, A does not: true / false / unjudged | A calls, main does not: true / false / unjudged |
|---|---|---|
| 5× | **80** / 53 / 31 | 32 / 36 / 47 |
| 10× | **60** / 87 / 42 | 34 / 66 / 61 |
| 30× | **21** / 63 / 21 | 9 / 56 / 62 |

Of the true ones A loses, by kind: 30 SNPs, 46 junction changes and 4 indels at 5×; 18, 36 and 6 at
10×; 8, 8 and 5 at 30×.

**Why A did not call the true ones**, from A's psp:

| depth | lost, true | fewer than 2 crossing carriers | … of which a partial read carries it | … of which the base is below Q20 in the reads | 2+ crossing carriers, no sequence with 2 | a candidate, not called | psp unreadable |
|---|---|---|---|---|---|---|---|
| 5× | 80 | 52 | **33** | 8 | 24 | 4 | 0 |
| 10× | 60 | 41 | **30** | 4 | 10 | 9 | 0 |
| 30× | 21 | 12 | **10** | 2 | 4 | 4 | 1 |

(The Q20 column counts SNPs that two or more crossing reads show in the alignments but fewer than two
at base quality 20 or more; A reads those bases as the reference's.) So the case the task described —
the carriers are partial, and fewer than two cross — accounts for 33 of 80 at 5×, 30 of 60 at 10×
and 10 of 21 at 30×. A second case of the same root is nearly as common at 5×: the variant's reads
do cross, but a heterozygous repeat or stutter gives each a different repeat length, so the variant
is spread over several window sequences of one read each (24 of 80 at 5×, 10 of 60 at 10×).

**Five examples at each depth** (main's and the truth's records as `pos:REF>allele/allele`; A's
column is `-` where A wrote no record, that is, called the reference):

| depth | site | truth | main | A | A's psp | alignments, carriers of the SNP |
|---|---|---|---|---|---|---|
| 5× | chr12:25,527,635, left | `T>A/T` | `T>A/A` | – | 0 crossing; 2 partial, both carry | 2, both stop in the window |
| 5× | chr13:54,942,969, right | `A>G/G` | `A>G/G` | – | 0 crossing; 2 partial, both carry | 2, both stop |
| 5× | chr10:117,342,429, right | `T>C/C`, repeat +3 and +7 `AC` units | `T>C/C` | – | 3 crossing, all 3 carry, one per sequence | 3, all cross |
| 5× | chr11:125,059,005, left | `T>G/G` | `T>G/G` | – | 2 crossing carry, one per sequence; 3 partial carry | 5: 2 cross, 3 stop |
| 5× | chr13:41,273,321, left | `G>A/G` | `G>G/A` | – | 3 crossing, 1 carries | 2 cross, 1 of them at Q ≥ 20 |
| 10× | chr14:105,667,321, left | `A>T/T` | `A>T/T` | – | 0 crossing; 3 partial, 2 carry | 2, both stop |
| 10× | chr15:53,905,433, right | `A>G/A` | `AAT>AAT/AGT` | – | 1 crossing, not a carrier; 4 partial, 3 carry | 3, all stop |
| 10× | chr2:236,024,020, left | `T>G/T` | `T>T/G` | – | 3 crossing, none carry; 5 partial, 2 carry | 2, both stop |
| 10× | chr16:51,897,105, left | `G>A/A` | `G>A/A` | – | 2 crossing carry, one per sequence | 2: 1 crosses, 1 stops |
| 10× | chr11:13,039,963, right | `A>A/T` | `A>A/T` | a `GT`-repeat record without it | 5 crossing carry, 4 in one sequence (a candidate) | 3: 1 crosses, 2 stop |
| 30× | chr12:25,527,635, left | `T>A/T` | `T>T/A` | a repeat record without it | 4 crossing, none carry; 20 partial, 3 carry | 5, all stop |
| 30× | chr14:105,667,321, left | `A>T/T` | `A>T/T` | – | 1 crossing, not a carrier; 5 partial, 4 carry | 4, all stop |
| 30× | chr19:45,087,969, right | `A>A/G` | `A>A/G` | – | 5 crossing, 1 carries; 9 partial, 4 carry | 8: 3 cross, 5 stop |
| 30× | chr1:36,293,051, right | `T>C/C` | `T>C/C` | – | 2 crossing carry, one per sequence; 4 partial, 3 carry | 5, all stop |
| 30× | chr9:24,315,186, left | `T>A/T` | `T>T/A` | – | 16 crossing, 2 carry, one per sequence; 5 partial, none carry | 9: 8 cross, but 7 of the 9 at base quality 7–10 |

The full rows (window, records, all counts) are printed by `examples.py`. The alignment counts use
a fixed 5-base anchor, so they can differ from the psp's own split (chr1:36,293,051 at 30×: no read
reaches 5 bases past both edges in the alignments, yet the psp holds 2 crossing reads).

**The reverse direction.** A calls 32, 34 and 9 true flank variants main does not (5×, 10×, 30×),
and 36, 66 and 56 false ones. Netted against the table above, A has 48, 26 and 12 fewer true flank
variants than main, and 17, 21 and 7 fewer false ones.

## 3. Why the windows' reads stop early

A window is the repeat plus up to 12 bases, and a read only crosses it if it also reaches the
anchor bases beyond both edges. Fix A's report measured the share of an STR locus's reads that
cross whole at 66% for main's unwidened repeat and 54% for A's window at 30× (§1.5 there). At 5
reads a position a heterozygous flank SNP is on about 2–3 reads; losing a sixth of the crossing reads,
and splitting the rest by repeat length, leaves it under the bar of two in one sequence.

## 4. Tomato: 63 accessions at about 3×

Counted per accession (a *locus-sample*) and per distinct flank change (a *locus*); there is no truth.

| | locus-samples | loci |
|---|---|---|
| main calls, A does not | 2,111 | 728 |
| A calls, main does not | 1,495 | 481 |

**In a cohort a change is a candidate when any accession's reads meet the bar**, so the per-accession
reasons matter less. Of the 728 loci main calls and A does not, **515 were candidates in the
cohort**: some accession's reads put the change in a candidate sequence, and still A did not call it
in these accessions. 26 more had an accession with
two reads (crossing or partial) showing the change and would be re-offered by the rule of §5; 155 had
no accession with two such reads, so main called them from single reads pooled across accessions; 32
could not be read from the psp. Per locus-sample, 1,138 of the 2,111 were cases where another accession
brought the change as a candidate.

At those candidate loci the lost SNPs' reads are mostly present and crossing: the 543 lost SNP
locus-samples there have 1,682 carrying reads in the alignments, 1,232 of them crossing the window.
At 158 of the 515 loci A calls nothing but the reference in every accession where main has the
change; at the other 357 it calls some other allele there. An example of the first kind:
SL4.0ch04:47,169,678, a `T>G` main calls (38 copies in the cohort, with a strand and read-position
penalty of 960 on its QUAL) and A writes no record over the window at all, although in accession
SRS3394605 all 4 crossing reads carry it, 3 of them in one sequence. So in this cohort the loss is
after candidate generation — in genotyping or in the record's filters — and is a separate question
from this one, not measured here.

## 5. The candidate rule, sketched (not built)

**What it would do.** For each window and sample, read the flank bases on each side from every read
that holds that side and reaches the repeat — crossing reads and partial reads alike. A flank that is
not the reference's, shown by at least 2 such reads and a tenth of them, and that no current
candidate carries, becomes a new flank. Pair each new flank with the repeat of each current
candidate (the repeat lengths the sample's crossing reads support): that adds one candidate per pair,
or one with the reference repeat where the sample has no candidate. Calling then prices them as any
candidate, so a misread flank still has to beat the reference.

**What it would recover** (lost sites only; whether calling then gets them right is not measured):

| depth | lost true variants it re-offers | lost false variants it re-offers |
|---|---|---|
| 5× | 52 of 80 | 11 of 53 |
| 10× | 38 of 60 | 17 of 87 |
| 30× | 12 of 21 | 11 of 63 |

On tomato it re-offers 26 of the 728 lost loci, because most of them were candidates already (§4).

**What it would cost**, counted over every STR window and sample in A's psps
(`extra_candidates.py`):

| data | locus-samples | candidates now, per locus-sample | candidates added | added per 100 locus-samples |
|---|---|---|---|---|
| HG002 5× | 24,192 | 0.79 | 369 | 1.5 |
| HG002 10× | 24,351 | 1.07 | 677 | 2.8 |
| HG002 30× | 24,371 | 1.28 | 853 | 3.5 |
| HG002 300×, chr20 regions | 561 | 1.27 | 6 | 1.1 |
| HG002 30×, the same chr20 regions | 561 | 1.29 | 19 | 3.4 |
| tomato, 63 accessions | 276,516 | 0.89 | 5,500 | 2.0 |

At 300× a misread flank rarely reaches a tenth of the reads, so the rule adds fewer than at 30×.

**Recommendation: build it.** The loss it addresses is 48 true flank variants net at 5× and 26 at
10×, more than a handful, and the rule re-offers about two thirds of them for under 4 extra
candidates per 100 locus-samples at every depth measured. Score it as fix A was scored (HG002 5× to
50× over the tract and 10 bases either side, the case catalogue, the stuttering benchmark) and add
this report's count of lost flank variants as a check. Two things to watch: the 11–17 false flank
variants per depth it re-offers, and windows whose repeat is heterozygous, where the new flank has to
be paired with the right repeat length. It does nothing for the tomato losses of §4, which are a
genotyping question.

## 6. Limits of this measurement

- **One sample on HG002, and only the windows' flank bases.** Variants inside the repeat, and
  windows that typing could not widen on a side, are outside this count.
- **The truth judges flank sequences, not genotypes**: a variant main calls `1/1` and the truth has
  `0/1` counts as true for both.
- **Unphased heterozygous records** offer every phasing, so two unphased flank changes on one side
  can make a flank no haplotype holds; this inflates both directions alike.
- **The junction class** mixes SNPs of the base beside the repeat with 1-base insertions there; the
  alignment counts read them as SNPs, and give 0 carriers when they were insertions.
- **Tomato A psps** come from the build one step before A's final one (requested-region edge rule
  only); the calls are by the final binary.

## Files

`two_alignments_fix_a_flank_snps_2026-12-01/`:

- `run_hg002.sh` — A's HG002 psps at 5×, 10×, 30×, their STR rows, the windows, then the two scripts
  below at each depth and the summary.
- `run_tomato.sh` — the tomato calls from fix A's report's psps, the same steps over 63 accessions.
- `windows.py` — A's windows with the repeat inside each, from `pvc dev inspect-psp` dumps.
- `flank_sites.py` — flank variants one call set has and the other lacks, with the truth's verdict.
- `site_reads.py` — A's psp observations and the alignments' reads behind each site.
- `summarize.py` — the counts in §2 and §4; `examples.py` — the example rows.
- `extra_candidates.py` — the rule's added candidates (§5).

Outputs are under the worktree's `tmp/flank/` (`summary_hg002.txt`, `summary_tomato.txt`,
`reads_hg002_<depth>.tsv`, `tomato/site_reads.tsv`, `extra_<data>.txt`).
