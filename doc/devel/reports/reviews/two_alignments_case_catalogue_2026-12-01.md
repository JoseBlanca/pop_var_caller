# One haplotype aligned two ways: a catalogue of cases with their answers (2026-12-01)

**What this is.** Phase 1 of three. Near a repeat, an aligner can write the same read sequence in
more than one way: a 2-base deletion followed by a 6-base insertion, or a substitution followed by
a 4-base insertion. Which one it writes depends on where the read starts and stops. Reads of one
haplotype then reach pvc with different CIGARs, and pvc, which builds its candidate alleles from
those CIGARs, can see two alleles where there is one. Three fixes will be built in phase 2, and
this catalogue is what they will be judged on: cases, each with its correct answer, and a scorer
that runs a pvc binary on all of them.

**Answer.**

- **The problem is common.** On GIAB HG002's 50,000 tandem-repeat regions, 430 hold a truth
  haplotype of which two or more reads were written another way at 30 reads a position (696 at
  50×); on the stuttering benchmark's simulated cohort, 225 of 3,500 STR windows; on tomato, 407
  of 2,292 STR windows (§3).
- **The catalogue has 401 cases** in seven categories: 15 constructed shapes at 1 and 20 samples
  and 3× and 100×, aligned by minimap2, by bwa mem (the same reads), and with PCR stutter added
  (180); 28 HG002 sites at 5×, 30× and 300× (84); the 35 sites the earlier STR-edge reviews name,
  at 5×, 30× and 50× (104); 15 stuttering-benchmark sites; 15 tomato sites; the issue-1 reporter's
  3 cases. Each has its expected haplotypes, from the simulation, GIAB, the simulator, the
  reporter, or (tomato) the stutter-aware reading of the reads.
- **Today's `main` (c72e8e66)**: right in 19 of 60 constructed cases with each aligner and with
  stutter (7 or 8 more *split*: the true haplotype written as unphased pieces), 45 of 84 HG002
  cases (10 split), 32 of 104 previous STR-edge cases (11 split, 9 ambiguous), 5 of 15 stuttering
  cases, 4 of 15 tomato cases, none of the 3 issue-1 cases (all split). psp mode scores exactly as
  direct mode. The two known cases are still wrong: chr1:813,131 in 4 of 50 samples (2 more
  split), tomato SL4.0ch06:14,511,632 in all 39 scored accessions.
- **bwa mem writes the shapes almost as minimap2 does** (§4.4): no shape minimap2 writes two
  ways is written one way by bwa; bwa writes `interrupted_repeat` two ways where minimap2 does not.
  The tomato reads were aligned by minimap2, not bwa.
- **Stutter is now in the expected answers** (§2.1): a ±unit sequence is judged stutter, a
  haplotype or ambiguous from its count against the data's own stutter rate. On the stuttering
  benchmark's truth it is wrong in 2.4% of the sample-windows it scores, against 12.9% for the
  first version. No tomato answer changed; 14 accessions became ambiguous and 256 unscored.
- **Found on the way**: `generate-psps` hung once, on the 63 tomato CRAMs, in a lost wake-up in
  the CRAM prefetcher's shutdown (§9).

Branch `cq-two-alignments-cases`; everything is under `benchmarks/two_alignments/`. No caller code
changed.

## 1. Running it, and what the scorer says

```
benchmarks/two_alignments/run_catalogue.sh <pvc binary>
```

It runs every case in **direct mode** (`call-from-alignments --defaults`) and, except for HG002 at
5× and 300× and the previous STR-edge sites, in **psp mode** (`generate-psps`, then `call-from-psps --defaults`); prints every case
that is not right and the totals per category and mode; and writes the VCFs, `summary.txt` and
`coverage_table.tsv` under `tmp/two_alignments/results/<time>/`. HG002 is called with
`--call-satellites`, as the benchmark suite calls it; everything else with the defaults alone. On
the laptop at 4 threads it takes about 4 minutes once the inputs exist. The first run builds what is
missing: the constructed cases in seconds, the stuttering cohort in about 15 minutes.

**How a sample is scored at a case** (`score.py`). Every case has a *window*: a stretch of
reference holding the repeat and whatever the haplotypes change. The scorer takes every called
record that overlaps the window, widens the window to cover them, and rebuilds the sample's two
haplotype sequences from its genotypes. It compares them with the two expected sequences. Records
in one phase set keep their order; any other record may go on either haplotype, and the scorer
keeps the assignment that matches best. A sample is:

| verdict | meaning |
|---|---|
| right | both haplotypes are the expected ones, and no other assignment of the records gives a different pair |
| split | the expected pair is one reading of unphased records that also allow another: the true haplotype was written as pieces in several records |
| wrong | at least one haplotype is not an expected one |
| nocall | the sample's records in the window are all `./.` |

A case is right when every sample is right. Over the samples of a case, an **invented** haplotype
is one that some sample is called with and no sample carries; a **missed** one is a true
non-reference haplotype no sample is called with. Invented haplotypes are the direct symptom of
the problem: an allele no haplotype carries.

*Split* is kept apart from *right* because it is how the stuttering case fails today: sim027's
true haplotype, `AA` deleted plus one extra `ATTTTT`, comes back as a `CAA>CAT` record and an STR
record whose allele starts in the middle of a unit (`TTTTATTTTT…`), unphased. Read together on one
haplotype they spell the truth; read apart they are two alleles no haplotype carries. Single-
sample cases where pvc writes an STR length change and a neighbouring SNP as two unphased records
are also *split*, which is a fair description of what a user gets, but it is a weaker failure than
*wrong*.

**A check of the scorer.** A call set written from the expected haplotypes themselves (one
record a window, phased) scores every sample of every case right, unphased records included.

## 2. Finding reads of one haplotype written two ways

**The read-bases check** (`lib/readbases.py`, `find_sites.py`). For a window, a read that covers
it from end to end has *bases*: what it read between the reference bases just outside the window.
Two such reads with identical bases carry the same sequence, whatever their CIGARs say. In each
sample, every bases string carried by two or more of its spanning reads, and by at least a tenth
of them, is an *observed haplotype* (also when the same holds over all samples pooled, so a
shallow cohort's haplotypes are seen).

Each read's alignment is then described as a list of events (`1012+TTTT`, `1013A>T`, `1011-AA`),
after every indel is moved as far left as it goes past matching bases — GATK's left-alignment, the
one pvc's generic path applies — so that two placements of one indel in a run count as one
description. A haplotype's *usual description* is the one most of its spanning reads have. A read
of the haplotype was **written another way** when:

- it spans the window and its description is not the usual one; or
- it stops inside the window, its bases (soft-clipped ones included) fit that haplotype and no
  other observed one nor the reference, and its alignment has an event the usual description does
  not have — a gap where the usual one has a mismatch, a gap of another length — away from the
  stretch where it stops.

A read that only *lacks* a usual event it reaches past, or has a mismatch in its last bases
instead of a gap it could not reach, is counted apart as **cut short**: the early-stop effect of
the fix-2 reports, which splits a haplotype's support the same way but is not two alignments of
one sequence.

The stuttering case shows what this finds. At chr1:813,131 the haplotype with the `AA` deletion
and the extra unit is written `813132+TTTT 813133A>T` (substitution, 4-base insertion) by the 5
spanning reads that agree, and 15 reads that stop inside the 66-base `(ATTTTT)11` are written
`813132-AA` (`93M2D57M`). (Those counts are from a first version of the check that pooled the
cohort's reads to decide the observed haplotypes. The final version, which judges each sample
apart so that a misread recurring in a deep cohort does not pass as a haplotype, assigns only 4 of
these reads: the allele is carried by a few samples with one or two spanning reads each. In a
cohort its counts are a lower bound.)

**Where the check is not enough.**

- It sees only reads that hold one of the window's flanks. Reads that start and stop inside a
  repeat say nothing.
- At 3 reads a position, one sample rarely has two spanning reads of a haplotype, so for a single
  shallow sample it sees almost nothing; the 1-sample 3× configuration reuses the shapes whose
  minimap2 behaviour is measured at 100×.
- Identical bases mean an identical sequence inside the window, not the same haplotype outside it.
- A misread shared by many reads (a systematic error after a long homopolymer) or a PCR stutter
  product common enough to pass the one-in-ten share looks like a haplotype. In tomato, whose
  libraries stutter, that matters (§4.3).

### 2.1 Stutter-aware reading of the reads (added after the owner's review)

**Why.** A PCR library copies some molecules with a repeat unit gained or lost. Such a stutter
read spells a sequence one unit longer or shorter than its haplotype, which is often a real allele
elsewhere, so its bases alone cannot tell it from a second haplotype. The first version took any
sequence with two reads and a tenth of a sample's reads as a haplotype, and so counted stutter as
alleles in tomato. The check now weighs a ±unit sequence's read count against how much stutter
the library makes (`lib/stutter.py`).

**How a sample's sequences are judged** at one window, from its spanning reads:

1. The most-read sequence is a haplotype.
2. A weaker sequence that is a haplotype with one or two whole units of one of its repeats removed
   or added is a **stutter candidate**. With n = the two sequences' reads and r the stutter rate
   for that motif length, repeat length and step, two binomial tails decide: P(that many or more
   reads | stutter, each read stutter with probability r / (1 + r)) and P(that many or fewer |
   heterozygote, probability ½). **Stutter** when the first is at least 1 in 1,000 and the second
   below; **a haplotype** when the first is below 1 in 1,000; **ambiguous** when both are at least
   1 in 1,000.
3. Any other sequence is a haplotype with a tenth of the reads or more, a misread otherwise.
4. Genotype: an ambiguous sequence or three haplotypes make the sample **ambiguous** (scored
   apart, never right or wrong); two haplotypes with 3 reads or more each, heterozygous; one,
   homozygous **only if** the most-read other non-stutter sequence (one read counts) is too rare for
   a heterozygote (P below 1 in 20) — about five reads with no other read, where the first version
   took three; otherwise **unscored**.

**The stutter rate** comes from the data's own unit-change spectrum (the owner's second option):
over every window and sample whose top sequence has 8 or more reads, the ±1- and ±2-unit
sequences with at most 30% of its reads, summed and divided by the reads of every repeat that could
have stuttered, per motif length, step and repeat length (below 8, 8–11, 12–15, 16 or more units).
On the stuttering benchmark this recovers the simulator's shape: for mononucleotides of 16 or more
units, 6.5% of reads one unit short, 2.1% one long, 1.2% two short (the simulator's `pcr` level
there: about 8% to 12% of molecules stutter, 78% of them shorter). pvc's own fitted stutter
(`estimate-parameters`) was not used: reading its parameters file is a second parser of a format
that changes, and the data's spectrum is what the expected answer must be consistent with.

**Validation against the stuttering benchmark's truth** (50 samples × 15×, 3,500 windows; every
sample-window with 2 or more spanning reads; `validate_stutter.py`), against the first version:

| outcome, sample-windows | stutter-aware | first version |
|---|---|---|
| right | 40,247 | 87,104 |
| wrong | 1,007 (2.4% of scored) | 12,855 (12.9% of scored) |
| of which a stutter product taken for a second haplotype | 233 | 563 |
| of which a real ±unit haplotype taken for stutter | 418 | 7,219 |
| ambiguous | 5,504 | 590 |
| unscored (too few reads) | 106,717 | 52,926 |

The stutter-aware check is wrong five times less often, and gives up half the sample-windows to do
it: at 15× a window of 70 to 130 bases has a handful of spanning reads, too few to call a sample
homozygous with confidence. Of the sequences it judged, 160,705 true haplotypes were called
haplotypes and none was called stutter; 1,900 stutter sequences were still called haplotypes (a
library whose stutter multiplier is two or three times the median makes more stutter than the
pooled rate allows) and 3,415 were ambiguous.

**On HG002 at 30×** (PCR-free, GIAB truth, 50,000 windows): 460 wrong of 36,799 scored (1.3%),
against 866 of 39,107 (2.2%) for the first version; real ±unit haplotypes taken for stutter fall
from 240 to 51, stutter taken for a haplotype rises from 61 to 89; 193 ambiguous.

**What it cannot do.** A ±1-unit heterozygote whose minor allele has few reads beside a long
repeat is ambiguous by construction: the counts fit both. And a library much stutterier than the
cohort's pooled rate turns stutter into haplotypes; a per-library rate would need more reads per
library than one window gives.

## 3. How many such sites exist

| dataset | windows | with a true haplotype, 1 or more reads written another way | 2 or more | of which spanning reads disagree |
|---|---|---|---|---|
| HG002, 5× | 50,000 tandem-repeat regions | 74 | 15 | 4 |
| HG002, 30× | same | 756 | 430 | 41 |
| HG002, 50× | same | 1,017 | 696 | 64 |
| stuttering benchmark, 50 samples × 15× | 3,000 STR segments + 500 bundles (each ±30 bases) | 294 | 225 (98 segments, 127 bundles) | 3 |
| tomato, 63 accessions × about 10× | 2,292 STR windows in the 80 benchmark regions | 605 (no truth: any haplotype the reads spell) | 407 (all with a non-reference haplotype) | 41 |

*True haplotype*: for HG002 its bases equal one of HG002's two GIAB tandem-repeat truth haplotypes
over the window (`classify_hg002.py`); for the stuttering benchmark they equal an allele the
simulator drew there (`classify_stutter.py`). In HG002, 30 regions at 30× also had a haplotype
written two ways that is not a truth haplotype — a misread one, or a truth-set error — and these
are not cases. The count grows with depth because more reads give more chances to stop at the
wrong place; it is a count of where the problem *can* reach pvc, not of where pvc is wrong.

**The shapes, as the two descriptions differ** (HG002 30×, the 430 regions with 2 or more reads;
`select_sites.py` assigns them):

| shape | what differs | regions | example |
|---|---|---|---|
| gap against mismatches | a gap in one description, mismatches in its place in the other — almost always reads that stop a few bases past a long indel | 254 | chr14:82,986,546 `+A` written as `82986547T>A` |
| one indel of another length | one indel each, of different lengths, plus mismatches | 121 | chr9:12,871,330 `+AAAAG` written as `-AA` |
| indel pair | two or more indels in either description: the stuttering-case shape | 38 | chr16:57,864,181 `+TATTTA -AC` written as `+TAT 57864185C>T +T` |
| moved past a mismatch | the same events, an insertion on the other side of a mismatch: two alignments of equal score (issue 1's mechanism) | 17 | chr12:90,900,490 `+AT 90900492A>T` written as `90900492A>T +AT` |

The aligners differ: HG002's reads are novoalign's, the tomato and stuttering reads minimap2's.

## 4. The cases

### 4.1 Constructed shapes

Each shape is a short window with its alleles written out in `shapes.py`, placed in a contig of
its own between two 1,000-base flanks (random sequence from a seed, or the real genome's sequence
for the last two). Reads are simulated from each sample's two haplotypes with **wgsim** (2 × 150,
fragments 350 ± 50, substitution errors at 2 in 1,000 bases, no mutations of its own; seed
`1201000 + 2 × sample + copy`, recorded in `seeds.tsv`) and aligned with **minimap2 2.31**
`-ax sr`. No CIGAR is written by hand. Four configurations: 1 and 20 samples, 3 and 100 reads a
position. Sample 0 is the single-sample case's genotype (heterozygous, or `1/2` where there are
two ALT alleles); the 20-sample cohort cycles a pattern with 8 heterozygous, 4 homozygous-ALT and
8 homozygous-reference samples (all pairings for three alleles). The expected answer is the
simulated haplotypes.

| shape | what it is | why it is there | minimap2 wrote one haplotype two ways (1 sample, 100×) |
|---|---|---|---|
| `del_plus_unit` | `AA` deleted before `(ATTTTT)6`, plus one unit | the stuttering case's shape | 15 reads |
| `del_plus_unit_long_repeat` | the same beside `(ATTTTT)14`, 84 bases | reads ending inside the window: about 1 read in 3 spans it | 29 reads |
| `snp_next_to_indel_generic` | `A7` gains an `A`, the next base `G>T` (generic path) | two equal-score alignments: "insert A, G>T" or "G>A, insert T" | no (1 cut short) |
| `snp_next_to_indel_str` | the same beside `A11` (an STR) | the STR path's version | no |
| `indel_slides_edge` | `(AC)9` gains a unit; the flank ends in `C`, so the insertion can sit one base outside | an indel that can slide across the repeat's edge | no (1 cut short) |
| `two_repeats_5_apart` | `(TG)8`, 5 bases, `A12`; one haplotype `(TG)9` and `A11` | two repeats close together | no (4 cut short) |
| `two_repeats_15_apart` | the same 15 bases apart (pvc bundles gaps of 1 to 14) | two STR records across a 15-base generic stretch | no (1 cut short) |
| `interrupted_repeat` | `(CA)5 TA (CA)6`, a unit gained before the interruption | an interrupted repeat | no |
| `het_one_base_apart` | `(TCA)8` and `(TCA)4 TCG (TCA)3` | a heterozygote whose two alleles differ by one base: must stay two | 8 reads |
| `three_alleles` | reference, `del_plus_unit`'s allele, and a plain +1 unit | three alleles; the two ALTs differ only by the `AA` | 7 reads |
| `snp_plus_unit_issue1` | `G>C` on the flank base before `(AC)9`, plus one unit | a real SNP-plus-unit allele (issue 1 case 1): must not be merged into the plain +1 unit | no (11 cut short) |
| `homopolymer_plus_insertion_issue1` | `A14` gains an `A`, `CTC` inserted two bases on | issue 1 case 2: two gaps or one 4-base gap and a mismatch | 3 reads |
| `snp_completes_unit` | `T>C` before `(CA)8`, no length change | a SNP that makes the flank read as one more unit: must stay a SNP | no |
| `snp_beside_deletion_chr10` | HG002 chr10:28,797,709 in its GRCh38 context: `AA` insertion and `G>A` on one haplotype, `TAAAAAGA>T` on the other | fix 2's motivating case: a real SNP beside a real deletion, two haplotypes | no (4 cut short) |
| `tomato_ch06_shape` | tomato SL4.0ch06:14,511,600–14,511,660 in its context: `+A`, `−TT` and `+AC` within 35 bases on one haplotype | the tomato two-alignments site, as the SRR7279497 reads spell it | no (1 cut short) |

**Shapes that did not produce two alignments with minimap2** are kept: they guard against a fix
that merges what should stay apart (`snp_plus_unit_issue1`, `snp_completes_unit`,
`snp_beside_deletion_chr10`, `het_one_base_apart`) or that breaks a case that works today. Two of
them surprised. minimap2 wrote the tomato shape one way in the simulated reads (at 1 and 20 samples,
100×), although it wrote the real tomato reads two ways, one of them with eleven mismatches in place
of two gaps (§4.3). And the two shapes with two alignments of exactly equal score
(`snp_next_to_indel_*`: "insert A, then G>T" or "G>A, then insert T") came out one way in every
read: minimap2 breaks such ties the same way each time. The real data differs from the simulation
in its misreads, its read-length and fragment distributions, and, in tomato, an older minimap2
(2.28). **bwa-mem**: §4.4 aligns the same reads with it.

### 4.2 Real cases with truth

- **HG002**: 24 regions drawn from the 430 at 30× (`select_sites.py --per-shape 6 --truth-only
  --seed 1`: six per shape, those whose spanning reads disagree first), plus four of fix 2's sites
  as guards — chr10:28,797,709 (two real haplotypes, must stay two), chr20:34,899,471,
  chr1:239,974,936 and chr17:70,035,175 (`catalogue/hg002_sites.tsv` says why each). The window is
  the tandem-repeat region, widened until no truth record lies within 25 bases outside it. Each is
  run on the benchmark's 5×, 30× and 300× BAMs, so 84 cases; the expected haplotypes are GIAB's
  v1.0.1 tandem-repeat truth.
- **Stuttering benchmark**: 15 windows drawn the same way (five per shape) from the 225; the
  known chr1:813,131 (segment `seg00602`) is among them. All 50 samples are scored against the
  simulator's genotypes. The cohort is regenerated by `make_stutter_cohort.sh` (simulator defaults,
  `design=pcr samples=50 depth=15`, seed 20261009, minimap2 `-ax sr`), the cohort the fix-2 report
  used; sim027's truth at seg00602 is `AA` deleted plus 12 units against the reference, as that
  report says.
- **Issue 1**: the reporter's three cases, their BAMs and FASTA only (nothing of theirs is run),
  scored against their simulated `truth.vcf` over a 40-base window: case 1 `G907C` plus one `AC`
  unit; case 2 `A15` plus a `CTC` insertion; case 3 `A35845C` plus three `AT` units.

### 4.3 Tomato (no truth)

The 63 accessions of `benchmarks/tomato1/crams` (no BAQ, minimap2 2.28, about 10 reads a
position), over 2,292 windows: every repeat of the tomato catalogue inside the 80 benchmark regions
with at least the calling floor's copies (8, 6, 6, 6, 5, 4 for motif lengths 1 to 6), 100 bases
or shorter, ±10 bases, overlapping ones merged; plus SL4.0ch06:14,511,601–14,511,660. In 407 of
them a non-reference haplotype had two or more reads written another way. Twelve were drawn
(three per shape, `--seed 1`), the known site added, and, after the owner's review, the two
tomato63 sites of the issue-1 follow-up (§4.6): 15 cases.

**The known site, SL4.0ch06:14,511,632.** Every accession that has spanning reads there carries
one haplotype only, `+A`, `−TT` and `+AC` within 35 bases: of the cohort's 479 reads that span
the window, 418 spell it, 61 spell it with a misread, and none spells the reference. minimap2
wrote 223 of its spanning reads as one insertion plus eleven mismatches and 195 as `1I 2D 2I`,
and 222 partial reads another way still. This is the "360 against 395 reads" of the fix-2 report:
one haplotype, not two alleles. The expected answer is that haplotype on both copies of the 39
accessions whose reads settle it.

**The expected answers are the stutter-aware read-bases check (§2.1), per accession**, on its
spanning reads, with stutter rates from the data of all 2,292 windows
(`catalogue/tomato_stutter_rates.tsv`; for example, mononucleotides of 12 to 15 units lose a unit
in 3.4% of reads and gain one in 1.7%, dinucleotides of 12 to 15 units lose one in 6.1% — the same
order as the stuttering benchmark's `pcr` level). An accession whose reads fit stutter and a
second haplotype alike is written AMBIGUOUS and counted apart; one with too few reads to rule out a
second haplotype is not scored. Every sequence judged a haplotype (or ambiguous) in some accession
is known to the scorer, so a call of it elsewhere is not counted as invented.

**What changed against the first version's answers.** Over the 13 sites both versions have:

| | accessions |
|---|---|
| scored by the first version | 574 |
| scored now | 341 (plus 54 at the two new sites) |
| scored by both, same answer | 318 |
| scored by both, answer changed | 0 |
| now ambiguous | 14, at 5 of the 13 sites |
| now unscored (too few spanning reads to rule out a second haplotype) | 256 |

No expected genotype changed: no accession the first version scored was taking stutter for a
second haplotype at these sites. What changed is how many accessions are scored — the first
version called a homozygote from three reads, and counted partial reads; the new rule needs about
five spanning reads with no other — and 14 accessions became ambiguous.

**SL4.0ch01:73,330,908, the suspect of the first version, is pvc's error, not the check's.** 13
accessions are still wrong there. The four I looked at (SRS3394598, 606, 610 and 686) have only
the `A8` sequence after the `(AT)n` (SRS3394606: 17
spanning reads, none with `A7`), and pvc calls them `A7/A8`: it writes a one-unit-shorter allele,
the stutter of the `A8`, as a second haplotype.

### 4.4 The same reads aligned by bwa-mem (added after the owner's review)

`constructed_bwa` holds the constructed cases with the **same simulated reads** (the same wgsim
seeds; read names and bases checked identical) aligned by **bwa mem 0.7.19** with its defaults
instead of minimap2. The reference index is built beside the reference under
`tmp/two_alignments/constructed_bwa/`. A note on the premise: the tomato CRAMs were aligned by
**minimap2 2.28**, not bwa (their `@PG` header line: `minimap2 … -a -x sr`); HG002's by novoalign.

**The two aligners agree on almost every read.** Over the 20-sample, 100× reads, of 27,000 to
28,000 reads a shape, the reads whose CIGAR (soft clips aside) has a gap in either aligner's
alignment and differs between the two number 0 for nine shapes and at most 123 (0.4%) for any.
Reads of one haplotype written another way, per shape (1 sample 100× / 20 samples 100× / 20
samples 3×):

| shape | minimap2 | bwa mem | where they differ |
|---|---|---|---|
| `del_plus_unit` | 15 / 235 / 8 | 15 / 229 / 8 | 7 reads: minimap2 ends a read in a 2-base gap (`145M2D5M`), bwa clips it (`146M4S`) |
| `del_plus_unit_long_repeat` | 29 / 422 / 8 | 35 / 513 / 11 | 123 reads, e.g. minimap2 `84M14D66M`, bwa `84M2D66M` |
| `interrupted_repeat` | 0 / 0 / 0 | **4 / 44 / 0** | 45 reads: minimap2 opens a gap near the read's end (`133M2I15M`), bwa lays it straight (`150M`). **bwa writes this shape two ways, minimap2 does not.** |
| `three_alleles` | 7 / 178 / 5 | 7 / 174 / 5 | 4 reads, as for `del_plus_unit` |
| `homopolymer_plus_insertion_issue1` | 3 / 80 / 4 | 3 / 80 / 4 | 1 read (`8M1I16M3I122M` against `22M3I2M1I122M`) |
| `snp_beside_deletion_chr10` | 0 / 10 / 0 | 0 / 10 / 0 | 6 reads clipped by bwa where minimap2 writes the 7-base deletion |
| `two_repeats_5_apart` | 0 / 0 / 0 | 0 / 0 / 0 | 1 read |
| the other eight shapes | identical | identical | none |

No shape that minimap2 writes two ways is written one way by bwa. Where they differ, bwa prefers
to clip or lay a read straight at its end rather than open a gap near it — the opposite of what
the first version of this report guessed from the two tools' default scores. pvc's verdicts on the
bwa copies equal the minimap2 ones in every case but one (`del_plus_unit_long_repeat`, 20 samples
at 3×: 2 samples move from wrong to split); the totals are in §6.

### 4.5 Constructed cases with stutter (added after the owner's review)

`constructed_stutter` is `constructed` plus reads from stutter products: every repeat in a window
with at least the calling floor's copies (8, 6, 6, 6, 5, 4 for motif lengths 1 to 6) stutters at
the stuttering benchmark's **`pcr` rate** for its motif length and copies in that allele
(`stutter_rates_pcr.tsv`, copied from the simulator's `stutter_rates.tsv`; median library
multiplier 1), 78% of stutter shorter, 85% of it by one unit and 0.15 × 0.85 by two. Each stutter
product's read pairs are a Poisson draw (seeded) around the haplotype's pairs × those shares, and
are simulated by wgsim from the product's sequence, so both mates of a pair carry the same length;
`seeds.tsv` lists every product and its seed. At 100× that is, for example, 20 read pairs of
`A14` one unit short against about 340 from that copy of the haplotype in `homopolymer_plus_insertion_issue1`, and
almost none for the hexanucleotide shapes, whose `pcr` rate is below 1 in 500. The expected answer
is unchanged: stutter is not an allele. The no-stutter copies stay (`constructed`).

### 4.6 The sites named in the earlier STR-edge reviews (added after the owner's review)

Category `prev_str_edge`: every HG002 site named in the five earlier reviews
(`issue1_str_neighbour_split_2026-11-28.md`, `str_edge_after_issue1_2026-11-30.md`,
`str_edge_pooled_evidence_2026-11-30.md`, `str_edge_fix2_low_depth_2026-11-30.md`,
`str_edge_fix2_early_stop_2026-11-30.md`, found by searching them for coordinates): 35 sites
(names that differ by a base, such as chr10:28,797,702, 708 and 709, are one site), each at 5×, 30×
and 50×, with `--call-satellites`. `catalogue/prev_sites.tsv` says for each where it comes from and
what it showed. All but one are inside the 50,000 tandem-repeat regions, scored on the benchmark's
BAMs against the tandem-repeat truth. **chr7:125,386,722 is not**: its reads come from
`human_genome_bottle/crams/HG002_reads_selected_1000_rg.cram` (about 300×), subsampled to 30× and
50× as the held-out check did (seed 42), against GIAB v4.2.1; it has no 5× case. Three sites are
scored **ambiguous**: chr9:114,630,279 and chr2:199,167,450, where the review found the truth set
wrong, and chr17:7,312,110, where it is suspect. The stuttering benchmark's chr1:813,131 is in the
stuttering category, issue 1's three cases in theirs. Of the tomato63 sites, 3,505,539 and
3,412,469 (SL4.0ch01) are in the tomato category: on reads without BAQ the review found both
called right after issue 1's fix, so they stay as guards, and today they are right in 19 of 20
and 33 of 34 accessions.

Each site's window is the reported position or tract with 20 to 40 bases either side, widened to
every truth record within 25 bases. So a case can go wrong for a variant near the named one; the
table names what the review saw, and the scorer judges the whole window.

**Today's result, by site** (direct mode; *invented*: called haplotypes the truth does not have):

| site | what the reviews say | truth | 5× | 30× | 50× |
|---|---|---|---|---|---|
| chr10:28,797,709 | real SNP beside real deletion (fix2_early_stop §1) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr6:10,870,621 | misread last base split by rule 2 (after_issue1 §4.3; pooled_evidence) | TR v1.0.1 | wrong | right | right |
| chr10:38,115,067 | misread last base split by rule 2 (after_issue1 §4.3; pooled_evidence) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr7:100,179,264 | SNP completing a unit (after_issue1 §3; pooled_evidence) | TR v1.0.1 | wrong | wrong, 1 invented | right |
| chr17:7,312,110 | misread last base (T26 A) (after_issue1 §4.3) | suspect; TR v1.0.1 | ambiguous | ambiguous | ambiguous |
| chr1:239,974,936 | deletion cut short beside a repeat (fix2_low_depth §3; fix2_early_stop §3) | TR v1.0.1 | wrong, 2 invented | wrong, 2 invented | wrong, 2 invented |
| chr7:125,386,722 | deletion cut short beside a repeat (fix2_early_stop §11) | v4.2.1 | not run | right | right |
| chr6:145,683,269 | real SNP-plus-unit allele (pooled_evidence) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr13:47,712,572 | flank errors scored as a joined run (pooled_evidence) | TR v1.0.1 | wrong | wrong, 1 invented | split |
| chr11:96,149,417 | every long-allele read ends in one extra base (pooled_evidence) | TR v1.0.1 | wrong, 1 invented | split | split |
| chr12:51,201,535 | partial reads drop a length (pooled_evidence) | TR v1.0.1 | split | split | split |
| chr19:45,954,856 | lone-misread rule gain (pooled_evidence) | TR v1.0.1 | right | right | right |
| chr1:168,123,538 | remainder dropped for low quality (after_issue1 §4.4) | TR v1.0.1 | wrong, 1 invented | wrong, 1 invented | wrong, 1 invented |
| chr6:160,587,752 | remainder dropped for low quality (after_issue1 §4.4) | TR v1.0.1 | wrong | wrong | right |
| chr9:26,105,013 | remainder outside the benchmark region (after_issue1 §4.4) | TR v1.0.1 | wrong | split | wrong, 1 invented |
| chr8:17,009,368 | split of an insertion that is not a repeat (after_issue1 §4.4) | TR v1.0.1 | wrong, 2 invented | split | split |
| chr1:204,112,502 | read starting on the generic record's first base (after_issue1 §4.5) | TR v1.0.1 | wrong, 1 invented | wrong, 1 invented | wrong, 1 invented |
| chr14:99,685,318 | junk read's insertion moved (after_issue1 §4.7) | TR v1.0.1 | wrong, 1 invented | right | wrong, 1 invented |
| chr9:83,662,274 | one haplotype, two treatments (after_issue1 §4.6) | TR v1.0.1 | wrong, 1 invented | wrong, 1 invented | wrong, 1 invented |
| chr9:114,630,279 | SNP completing a unit (after_issue1 §3.3) | truth error; TR v1.0.1 | ambiguous | ambiguous | ambiguous |
| chr2:199,167,450 | insertion of units (after_issue1 §4.8) | truth error; TR v1.0.1 | ambiguous | ambiguous | ambiguous |
| chr3:192,538,257 | right-flank deletion beside real SNPs (after_issue1 §6.1) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr2:61,596,385 | right-flank deletion beside real SNPs (after_issue1 §6.1) | TR v1.0.1 | wrong | wrong, 1 invented | wrong, 1 invented |
| chr1:231,886,865 | deletion cut short (5x) (fix2_low_depth §3) | TR v1.0.1 | wrong | right | right |
| chr2:106,069,167 | deletion cut short (5x) (fix2_low_depth §3) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr20:34,899,471 | real SNP beside deletion (5x gain) (fix2_low_depth §3) | TR v1.0.1 | wrong, 1 invented | wrong, 1 invented | wrong, 1 invented |
| chr17:70,035,175 | other haplotype cut short (fix2_early_stop §3-4) | TR v1.0.1 | wrong, 1 invented | split | split |
| chr1:64,356,009 | deletion cut short beside a long repeat (fix2_early_stop §3) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr2:107,004,987 | long deletion cut short (fix2_early_stop §3) | TR v1.0.1 | right | right | right |
| chr9:130,111,686 | long deletion cut short (fix2_early_stop §3) | TR v1.0.1 | wrong, 1 invented | right | right |
| chr20:61,726,814 | long deletion cut short (fix2_early_stop §3) | TR v1.0.1 | right | right | right |
| chr6:72,910,557 | real SNP beside a long stretch (fix2_early_stop §3) | TR v1.0.1 | wrong | wrong, 2 invented | wrong, 2 invented |
| chr5:52,469,441 | real SNP beside a 9-base deletion (fix2_early_stop §3) | TR v1.0.1 | wrong, 1 invented | wrong | wrong |
| chr3:155,458,385 | real SNP beside a long stretch (fix2_early_stop §3) | TR v1.0.1 | wrong, 1 invented | wrong, 1 invented | wrong, 1 invented |
| chr9:7,195,127 | real SNP beside a long stretch (fix2_early_stop §3) | TR v1.0.1 | wrong, 1 invented | wrong, 1 invented | wrong, 1 invented |

## 5. The coverage table

**Constructed** (180 cases: 15 shapes × 4 configurations × 3 sources). *Two ways*: reads of a non-reference haplotype written with another description, in the 1-sample 100×, 20-sample 100× and 20-sample 3× reads (one sample at 3× has too few for the check). Verdicts in direct mode, then samples right/split/wrong (and no-call/ambiguous, when any); psp mode scored the same everywhere.

| shape | source | two ways (1×100 / 20×100 / 20×3) | 1 sample, 3× | 1 sample, 100× | 20 samples, 3× | 20 samples, 100× |
|---|---|---|---|---|---|---|
| `del_plus_unit` | minimap2 | 15 / 235 / 8 | wrong 0/0/1 | split 0/1/0 | wrong 8/5/7 | wrong 8/8/4 |
| `del_plus_unit` | bwa mem | 15 / 229 / 8 | wrong 0/0/1 | split 0/1/0 | wrong 8/5/7 | wrong 8/8/4 |
| `del_plus_unit` | minimap2 + stutter | 15 / 235 / 8 | wrong 0/0/1 | split 0/1/0 | wrong 8/5/7 | wrong 8/8/4 |
| `del_plus_unit_long_repeat` | minimap2 | 29 / 422 / 8 | wrong 0/0/1 | wrong 0/0/1 | wrong 8/1/11 | wrong 8/0/12 |
| `del_plus_unit_long_repeat` | bwa mem | 35 / 513 / 11 | wrong 0/0/1 | wrong 0/0/1 | wrong 8/3/9 | wrong 8/0/12 |
| `del_plus_unit_long_repeat` | minimap2 + stutter | 29 / 429 / 8 | wrong 0/0/1 | wrong 0/0/1 | wrong 8/1/11 | wrong 8/0/12 |
| `snp_next_to_indel_generic` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 18/0/1/1/0 | right 20/0/0 |
| `snp_next_to_indel_generic` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 18/0/1/1/0 | right 20/0/0 |
| `snp_next_to_indel_generic` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 18/0/1/1/0 | right 20/0/0 |
| `snp_next_to_indel_str` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 11/4/5 | split 12/8/0 |
| `snp_next_to_indel_str` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 11/4/5 | split 12/8/0 |
| `snp_next_to_indel_str` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 10/4/6 | split 12/8/0 |
| `indel_slides_edge` | minimap2 | 0 / 0 / 0 | right 1/0/0 | right 1/0/0 | wrong 18/0/2 | right 20/0/0 |
| `indel_slides_edge` | bwa mem | 0 / 0 / 0 | right 1/0/0 | right 1/0/0 | wrong 18/0/2 | right 20/0/0 |
| `indel_slides_edge` | minimap2 + stutter | 0 / 0 / 0 | right 1/0/0 | right 1/0/0 | wrong 18/0/2 | right 20/0/0 |
| `two_repeats_5_apart` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/0/1/0 | right 20/0/0 |
| `two_repeats_5_apart` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/0/1/0 | right 20/0/0 |
| `two_repeats_5_apart` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/0/1/0 | right 20/0/0 |
| `two_repeats_15_apart` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 17/0/2/1/0 | right 20/0/0 |
| `two_repeats_15_apart` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 17/0/2/1/0 | right 20/0/0 |
| `two_repeats_15_apart` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/3/1/0 | right 20/0/0 |
| `interrupted_repeat` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `interrupted_repeat` | bwa mem | 4 / 44 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `interrupted_repeat` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `het_one_base_apart` | minimap2 | 8 / 64 / 3 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `het_one_base_apart` | bwa mem | 8 / 64 / 3 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `het_one_base_apart` | minimap2 + stutter | 8 / 64 / 3 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `three_alleles` | minimap2 | 7 / 178 / 5 | wrong 0/0/1 | split 0/1/0 | wrong 7/4/9 | wrong 9/8/3 |
| `three_alleles` | bwa mem | 7 / 174 / 5 | wrong 0/0/1 | split 0/1/0 | wrong 7/4/9 | wrong 9/8/3 |
| `three_alleles` | minimap2 + stutter | 7 / 178 / 5 | wrong 0/0/1 | split 0/1/0 | wrong 7/4/9 | wrong 9/8/3 |
| `snp_plus_unit_issue1` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 12/5/2/1/0 | split 12/8/0 |
| `snp_plus_unit_issue1` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 12/5/2/1/0 | split 12/8/0 |
| `snp_plus_unit_issue1` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 12/5/3 | split 12/8/0 |
| `homopolymer_plus_insertion_issue1` | minimap2 | 3 / 80 / 4 | wrong 0/0/1 | split 0/1/0 | wrong 10/6/4 | wrong 11/8/1 |
| `homopolymer_plus_insertion_issue1` | bwa mem | 3 / 80 / 4 | wrong 0/0/1 | split 0/1/0 | wrong 10/6/4 | wrong 11/8/1 |
| `homopolymer_plus_insertion_issue1` | minimap2 + stutter | 5 / 76 / 4 | wrong 0/0/1 | split 0/1/0 | wrong 11/7/2 | split 12/8/0 |
| `snp_completes_unit` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/1 | right 20/0/0 |
| `snp_completes_unit` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/1 | right 20/0/0 |
| `snp_completes_unit` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/1 | right 20/0/0 |
| `snp_beside_deletion_chr10` | minimap2 | 0 / 10 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 15/0/5 | right 20/0/0 |
| `snp_beside_deletion_chr10` | bwa mem | 0 / 10 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 15/0/5 | right 20/0/0 |
| `snp_beside_deletion_chr10` | minimap2 + stutter | 0 / 10 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 17/0/3 | right 20/0/0 |
| `tomato_ch06_shape` | minimap2 | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 12/6/2 | right 20/0/0 |
| `tomato_ch06_shape` | bwa mem | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 12/6/2 | right 20/0/0 |
| `tomato_ch06_shape` | minimap2 + stutter | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 12/6/2 | right 20/0/0 |

**HG002** (84 cases: 28 sites × 3 depths, one sample, GIAB truth). *Two ways* at 5× / 30× / 300×.

| site | shape | two ways | 5× | 30× | 300× |
|---|---|---|---|---|---|
| chr7:74132457 | gap_vs_mismatches | 0 / 2 / 22 | wrong | right | right |
| chr9:87091835 | gap_vs_mismatches | 0 / 7 / 34 | right | right | right |
| chr14:82986522 | gap_vs_mismatches | 0 / 2 / 13 | right | right | right |
| chr4:28055882 | gap_vs_mismatches | 0 / 4 / 25 | wrong | right | right |
| chr11:130244644 | gap_vs_mismatches | 0 / 3 / 20 | wrong | right | right |
| chr6:155938045 | gap_vs_mismatches | 0 / 2 / 41 | wrong | right | right |
| chr9:12871295 | indel_other_length | 0 / 2 / 7 | right | right | right |
| chr5:96907870 | indel_other_length | 1 / 2 / 5 | right | right | right |
| chr3:137945354 | indel_other_length | 0 / 6 / 54 | wrong | right | right |
| chr2:192062945 | indel_other_length | 0 / 4 / 24 | right | right | right |
| chr13:88036350 | indel_other_length | 0 / 2 / 4 | wrong | right | right |
| chr7:64004401 | indel_other_length | 0 / 2 / 31 | wrong | wrong | right |
| chr16:57864155 | indel_pair | 0 / 8 / 48 | wrong | right | right |
| chr1:56235031 | indel_pair | 0 / 9 / 29 | right | wrong | split |
| chr4:76276332 | indel_pair | 0 / 7 / 56 | wrong | wrong | right |
| chr18:30478033 | indel_pair | 0 / 2 / 10 | right | right | right |
| chr20:3029098 | indel_pair | 0 / 6 / 65 | wrong | right | right |
| chr4:150443830 | indel_pair | 0 / 4 / 54 | split | split | split |
| chr7:37293691 | moved_past_mismatch | 0 / 4 / 25 | wrong | split | split |
| chr9:112767114 | moved_past_mismatch | 0 / 8 / 78 | wrong | split | split |
| chr4:73191312 | moved_past_mismatch | 0 / 2 / 3 | wrong | wrong | split |
| chr1:44500775 | moved_past_mismatch | 0 / 2 / 5 | wrong | right | right |
| chr10:85818290 | moved_past_mismatch | 0 / 5 / 39 | wrong | right | wrong |
| chr12:90900468 | moved_past_mismatch | 0 / 4 / 16 | right | right | right |
| chr10:28797699 | guard_real_snp_beside_deletion | 0 / 0 / 3 | wrong | right | right |
| chr20:34899358 | guard_real_snp_beside_deletion | 0 / 0 / 0 | wrong | wrong | wrong |
| chr1:239974901 | guard_deletion_cut_short | 0 / 0 / 50 | wrong | wrong | wrong |
| chr17:70035156 | guard_other_haplotype_cut_short | 0 / 0 / 2 | wrong | split | wrong |

**Stuttering benchmark** (50 samples × 15×, simulator truth), **tomato** (63 accessions, stutter-aware read-bases check), **issue 1** (2 samples each, reporter truth). Samples right/split/wrong, then no-call/ambiguous when any.

| case | shape | two ways | verdict |
|---|---|---|---|
| issue1_case1_split_AC | case1_split_AC | 0 | split 1/1/0 |
| issue1_case2_homopolymer | case2_homopolymer | 0 | split 1/1/0 |
| issue1_case3_written_twice | case3_written_twice | 2 | split 0/2/0 |
| stutter_chr3_158394 | gap_vs_mismatches | 4 | right 50/0/0 |
| stutter_chr2_734490 | gap_vs_mismatches | 7 | wrong 49/0/1 |
| stutter_chr3_613643 | gap_vs_mismatches | 0 | wrong 49/0/1 |
| stutter_chr3_298113 | gap_vs_mismatches | 5 | right 50/0/0 |
| stutter_chr1_533751 | gap_vs_mismatches | 12 | wrong 44/0/6 |
| stutter_chr2_949934 | indel_other_length | 1 | wrong 49/0/1 |
| stutter_chr1_227594 | indel_other_length | 30 | right 50/0/0 |
| stutter_chr1_813104 | indel_other_length | 4 | wrong 44/2/4 |
| stutter_chr1_412125 | indel_other_length | 6 | wrong 48/0/2 |
| stutter_chr2_114324 | indel_other_length | 41 | right 50/0/0 |
| stutter_chr1_743021 | indel_pair | 0 | wrong 48/0/2 |
| stutter_chr1_480190 | indel_pair | 7 | split 45/5/0 |
| stutter_chr3_944566 | indel_pair | 74 | right 50/0/0 |
| stutter_chr4_22309 | indel_pair | 91 | wrong 48/0/2 |
| stutter_chr1_873206 | indel_pair | 24 | wrong 49/0/1 |
| tomato_SL4.0ch08_49104062 | gap_vs_mismatches | 12 | wrong 31/0/7 |
| tomato_SL4.0ch09_6264753 | gap_vs_mismatches | 6 | wrong 22/0/1/0/1 |
| tomato_SL4.0ch01_73330908 | gap_vs_mismatches | 20 | wrong 16/0/13 |
| tomato_SL4.0ch12_45028079 | indel_other_length | 37 | right 3/0/0 |
| tomato_SL4.0ch10_57528935 | indel_other_length | 3 | right 14/0/0/0/2 |
| tomato_SL4.0ch05_10815261 | indel_other_length | 84 | wrong 17/6/4/0/4 |
| tomato_SL4.0ch02_2266388 | indel_pair | 151 | right 32/0/0 |
| tomato_SL4.0ch02_39749763 | indel_pair | 24 | wrong 12/1/2/0/4 |
| tomato_SL4.0ch09_6205499 | indel_pair | 5 | wrong 39/0/2 |
| tomato_SL4.0ch04_36646764 | moved_past_mismatch | 359 | wrong 0/44/1 |
| tomato_SL4.0ch05_58469579 | moved_past_mismatch | 20 | right 11/0/0/0/3 |
| tomato_SL4.0ch01_73284111 | moved_past_mismatch | 12 | wrong 22/1/1 |
| tomato_SL4.0ch06_14511601 | indel_pair | 417 | wrong 0/0/39 |
| tomato_SL4.0ch01_3505539 | previous_site | 0 | wrong 19/0/1 |
| tomato_SL4.0ch01_3412469 | previous_site | 5 | wrong 33/0/1 |

## 6. Today's baseline (`main`, c72e8e66)

Measured with `pvc` built from `main` (c72e8e66, release profile), results in
`tmp/two_alignments/results/20261201_114253/`; the run took 4 minutes 10 seconds. The scores of
the sources that existed in the first round are identical to that round's (two runs then gave
identical scores), except tomato, whose expected answers changed.

| category | mode | cases | right | split | wrong | samples right / split / wrong / no-call / ambiguous | invented | missed |
|---|---|---|---|---|---|---|---|---|
| constructed (minimap2) | direct | 60 | 19 | 7 | 34 | 456 / 76 / 94 / 4 / 0 | 27 | 16 |
| constructed, bwa mem | direct | 60 | 19 | 7 | 34 | 456 / 78 / 92 / 4 / 0 | 28 | 17 |
| constructed, with stutter | direct | 60 | 19 | 8 | 33 | 458 / 77 / 92 / 3 / 0 | 26 | 16 |
| HG002 two-alignment sites | direct | 84 | 45 | 10 | 29 | 45 / 10 / 29 / 0 / 0 | 31 | 33 |
| HG002, previous STR-edge sites | direct | 104 | 32 | 11 | 52 | 32 / 11 / 52 / 0 / 9 | 47 | 59 |
| stuttering benchmark | direct | 15 | 5 | 1 | 9 | 723 / 7 / 20 / 0 / 0 | 6 | 1 |
| tomato | direct | 15 | 4 | 0 | 11 | 271 / 52 / 72 / 0 / 14 | 16 | 1 |
| issue 1 | direct | 3 | 0 | 3 | 0 | 2 / 4 / 0 / 0 / 0 | 0 | 0 |

**psp mode scores exactly as direct mode** on every call set where both run (all three
constructed sources, HG002 at 30×, the stuttering benchmark, tomato, issue 1). A phase-2 fix that
needs read bases the psp does not keep will show up as a difference between the two modes.

**Judging phase 2** (owner, 2026-12-01): on right + split together and on invented haplotypes,
with split reported apart; ambiguous samples are reported, never right or wrong.

**By depth.** Constructed (minimap2), cases right / split / wrong and invented haplotypes: 1
sample at 3×, 1 / 0 / 14 and 5; 1 sample at 100×, 9 / 5 / 1 and 1; 20 samples at 3×, 0 / 0 / 15
and 17; 20 samples at 100×, 9 / 2 / 4 and 4. HG002 two-alignment sites at 5×, 30× and 300×:
8 / 1 / 19, 18 / 4 / 6 and 19 / 5 / 4 cases, with 19, 7 and 5 invented haplotypes. Previous
STR-edge sites at 5×, 30× and 50× (ambiguous apart): 3 / 1 / 27, 14 / 5 / 13 and 15 / 5 / 12.
Most of what is wrong at 3× and 5× is depth — a heterozygote with one read of each haplotype —
and is wrong for shapes the aligner wrote one way as much as for the others; the invented
haplotypes are the part a two-alignments fix can remove.

**bwa and stutter change little.** The bwa copies score as the minimap2 ones in every case but
one (20 samples at 3×, `del_plus_unit_long_repeat`: 2 samples from wrong to split). Adding `pcr`
stutter moves 7 cases' sample counts by one or two, all at 3× but one: today's pvc absorbs stutter
at that rate. Those cases are there to catch a fix that turns stutter into alleles.

**The failures that are this problem**, as the cases show them:

- **The `del_plus_unit` family writes an allele no haplotype carries.** The 20-sample, 100×
  cohort calls its four homozygous carriers `GCAA>GC` on one copy and `GCAA>GCAT` on the other,
  with an STR record whose allele `TTTT(ATTTTT)6` starts in the middle of a unit: one of the two
  rebuilt haplotypes is not real. With the long repeat even one sample at 100× is wrong
  (`CAA>C` plus that half-unit STR allele). The stuttering benchmark's chr1:813,131 is the same:
  4 of 50 samples wrong, 2 split (sim027 and sim032).
- **`three_alleles` and `homopolymer_plus_insertion_issue1`** go wrong in the 20-sample cohort
  for the same reason, though one sample at 100× is only split.
- **Tomato ch06** is wrong in all 39 scored accessions: pvc writes `GGTTTTT>GGTTTCC`, two `C`s
  that no read carries (`TTTCCCCAG` on the rebuilt haplotype), beside the true `GGTTT`, so each
  accession is called with one real and one invented haplotype.
- **HG002**: of the 24 drawn sites, 4 are wrong at 30× (chr7:64,004,401, chr1:56,235,031,
  chr4:76,276,332, chr4:73,191,312) and 3 split; at 300×, chr10:85,818,290, right at 30×, turns
  wrong. Fix 2's chr10:28,797,709 is right at 30× and 50×, wrong at 5×.
- **Not this problem, but in the catalogue**: tomato SL4.0ch01:73,330,908 (§4.3), where pvc
  writes the `A8`'s stutter as an `A7` allele.
- **Shapes pvc gets right today**, which a fix must not break: at 100× all of
  `snp_next_to_indel_generic`, `indel_slides_edge`, both `two_repeats_*`, `interrupted_repeat`,
  `het_one_base_apart`, `snp_completes_unit`, `snp_beside_deletion_chr10` and `tomato_ch06_shape`,
  in 1 and 20 samples, with both aligners and with stutter.

## 7. What separates the three phase-2 fixes

The fixes: (A) alleles from each read's bases in a bounded window, CIGAR ignored; (B) each
multi-event read re-aligned in the window by one fixed rule, downstream unchanged; (C) multi-event
reads aligned to the candidate haplotypes in the window. Cases that should tell them apart:

| case | what it tests | the fix most at risk |
|---|---|---|
| `del_plus_unit_long_repeat`, stuttering windows with many partial reads | most of a haplotype's reads stop inside the window | A (a read that does not cover the window has no allele); B (a partial read's best re-alignment is still not the spanning reads') |
| `het_one_base_apart`, `three_alleles` | two true alleles close together | C, if candidate haplotypes are merged; A, if misreads make extra alleles |
| `snp_plus_unit_issue1`, `snp_completes_unit`, `snp_beside_deletion_chr10`, HG002 chr10 guard | real alleles that look like a merge target | any fix that merges spellings |
| 3× configurations | almost no read spans a window | A most, since it needs spanning reads |
| psp mode, every dataset | the fix must work from a psp too | A and C, if they need per-read bases beyond what a psp row keeps (the fix-2 report §4 found the bases past a border are not kept) |
| HG002 at 300× | hundreds of reads a window | cost of B and C |
| `constructed_stutter`, tomato | stutter reads one unit off a real allele | A and C, if they make every read's sequence a candidate allele; any fix that merges a real ±1-unit allele into stutter |
| `constructed_bwa` | another aligner's choices | B, if its canonical rule is tuned to minimap2's |
| previous STR-edge sites | the old problems | every fix: which it solves and which it breaks |

## 8. What the catalogue does not cover, and what is settled

- **Insertion and deletion sequencing errors**: wgsim and the stuttering simulator make
  substitutions only. HG002's and tomato's reads have both.
- **Read lengths other than about 150**, long reads, and **cohorts of thousands**: not here.
- **Tomato's expected answers rest on the stutter-aware read-bases check**, not on a truth set
  (§2.1, §4.3). Measured on the stuttering benchmark, that check is wrong in 2.4% of the
  sample-windows it scores (§2.1); tomato's libraries may differ from the cohort's pooled rate.
- **The stutter cut-offs** (1 in 1,000 for stutter against a haplotype, 1 in 20 for a homozygote)
  were chosen on the stuttering benchmark, where they are also measured.
- **Two choices that set what counts as two alignments**: a read is "cut short", not "written
  another way", when its unmatched event lies within two bases of the slide range of an event it
  could not reach; and a haplotype needs a tenth of a sample's spanning reads. Both decide the
  counts of §3, not any expected answer.
- **The previous STR-edge sites' windows** are the named position with 20 to 40 bases either
  side; a case can go wrong for a neighbouring variant (§4.6).
- **Settled by the owner (2026-12-01)**: phase 2 is judged on right + split and on invented
  haplotypes, split reported apart; HG002 keeps `--call-satellites`; stutter is part of the
  expected answers (§2.1) and of the constructed cases (§4.5). The 3× configurations are wrong
  mostly for depth; read them by invented haplotypes.

## 9. Found on the way: `generate-psps` can hang when a CRAM is closed

In one catalogue run, `generate-psps` over the 63 tomato CRAMs wrote 62 of its 63 psp files and
then sat at no CPU for six minutes until killed. Every other run of the same command in this work
(six) finished normally. A stack sample
(`sample`, kept at `tmp/hang_sample_generate_psps_tomato63.txt` in this worktree) shows the main
thread in `ContainerPrefetcher::drop`, joining its worker thread
(`src/read/input/aligned_reads_reader/prefetch.rs:198–205`), and the worker
(`cram-container-prefetch`) waiting on the condition variable in `Wanted::next_wanted`
(`:175–193`).

The code explains it. The worker checks `stopping` while holding the mutex and then waits on the
condition variable, which releases the mutex. `drop` sets `stopping` and calls `notify_all`
**without taking the mutex**. If `drop` runs between the worker's check and its wait, the
notification reaches no waiter, the worker waits forever, and the join never returns: a lost
wake-up. Taking the mutex in `drop` before setting `stopping` and notifying would close the window.
It is not in this package's scope and nothing was changed; it belongs to whoever owns the CRAM
reader. It needs only a CRAM input closed while its prefetcher is idle, so any CRAM run can meet
it; how often is not measured (once in seven runs here). The scorer now records a failed pvc run in
`failed.txt` and the summary and scores the rest, so a hang shows as a missing call set rather than
stopping everything — but a hang still has to be killed by hand.

## Files

`benchmarks/two_alignments/` (README.md there says how to run it):

- `shapes.py`, `make_constructed.py` — the constructed cases;
- `make_stutter_cohort.sh` — the stuttering cohort;
- `lib/readbases.py`, `find_sites.py` — the read-bases check;
- `classify_hg002.py`, `classify_stutter.py`, `select_sites.py` — the counts of §3 and the draw;
- `lib/stutter.py`, `validate_stutter.py` — the stutter-aware check and its validation;
- `stutter_rates_pcr.tsv` — the stuttering benchmark's `pcr` rates, for `constructed_stutter`;
- `build_real_cases.py`, `catalogue/` — the real sites, windows and expected haplotypes
  (`prev_sites.tsv`: the previous STR-edge sites; `tomato_stutter_rates.tsv`: tomato's rates);
- `score.py`, `summarise.py`, `coverage_table.py`, `run_catalogue.sh` — the scorer.

Generated inputs and results live in `tmp/two_alignments/` (git-ignored) and are rebuilt by the
scripts; nothing large is stored.
