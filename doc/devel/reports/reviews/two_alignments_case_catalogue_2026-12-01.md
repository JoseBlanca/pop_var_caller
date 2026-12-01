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
- **The catalogue has 175 cases**: 15 constructed shapes, each at 1 and 20 samples and at 3 and
  100 reads a position; 28 HG002 sites at 5×, 30× and 300×; 15 stuttering-benchmark sites; 13
  tomato sites; the issue-1 reporter's 3 cases. Each has its expected haplotypes, from the
  simulation, the GIAB truth, the simulator's truth, the reporter's truth, or (tomato) the reads.
- **Today's `main` (c72e8e66)**: right in 19 of 60 constructed cases (7 more *split*: the true
  haplotype written as unphased pieces), 45 of 84 HG002 cases (10 split), 5 of 15 stuttering
  cases, none of the 13 tomato cases, none of the 3 issue-1 cases (all split). psp mode scores
  exactly as direct mode. The two known cases are still wrong: chr1:813,131 in 4 of 50 samples
  (2 more split), tomato SL4.0ch06:14,511,632 in 57 of 58 accessions.
- **Found on the way**: `generate-psps` hung once, on the 63 tomato CRAMs, in a lost wake-up in
  the CRAM prefetcher's shutdown (§9).

Branch `cq-two-alignments-cases`; everything is under `benchmarks/two_alignments/`. No caller code
changed.

## 1. Running it, and what the scorer says

```
benchmarks/two_alignments/run_catalogue.sh <pvc binary>
```

It runs every case in **direct mode** (`call-from-alignments --defaults`) and, except for HG002 at
5× and 300×, in **psp mode** (`generate-psps`, then `call-from-psps --defaults`); prints every case
that is not right and the totals per category and mode; and writes the VCFs, `summary.txt` and
`coverage_table.tsv` under `tmp/two_alignments/results/<time>/`. HG002 is called with
`--call-satellites`, as the benchmark suite calls it; everything else with the defaults alone. On
the laptop at 4 threads it takes about 3 minutes once the inputs exist. The first run builds what is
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
(2.28). **bwa-mem** (not installed, not measured) scores a gap more cheaply against a mismatch
(bwa's documented defaults are match 1, mismatch 4, gap open 6, extend 1 — from its manual, not
checked here since bwa is not installed — against minimap2 `sr`'s match 2, mismatch 8, gap
12 + 2 a base, as the issue-1 report §2.4 gives them), so it would likely write fewer read ends as mismatches and
place some ties elsewhere. Whether it writes fewer haplotypes two ways is not known.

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
(three per shape, `--seed 1`) and the known site added: 13 cases.

**The known site, SL4.0ch06:14,511,632.** Every accession that has spanning reads there carries
one haplotype only, `+A`, `−TT` and `+AC` within 35 bases: of the cohort's 479 reads that span
the window, 418 spell it, 61 spell it with a misread, and none spells the reference. minimap2 wrote 223 of its spanning reads as one insertion plus eleven mismatches and 195
as `1I 2D 2I`, and 222 partial reads another way still. This is the "360 against 395 reads" of the
fix-2 report: one haplotype, not two alleles. The expected answer is that haplotype on both copies
of all 58 accessions whose reads settle it.

**The expected answers are the read-bases check, per accession** (`build_real_cases.py`,
`tomato_genotype`): homozygous when one observed haplotype has three or more of the accession's
reads and no other observed haplotype has any; heterozygous when exactly two have reads, three or
more each, the smaller at least a third; otherwise the accession is not scored at that site (30
to 59 of 63 are scored, per site). The observed haplotypes of the cohort are all known to the
scorer, so a call of one of them in an unscored accession is not counted as invented.

**Where the check is not enough here.** Tomato's libraries stutter: a read one unit longer than
its molecule's allele has the bases of another real allele. In an accession with 10 reads, two
stutter reads pass "two reads" but not "three, and a third"; with 20 reads the rule can still take
stutter for a heterozygote. So a tomato sample scored *wrong* may be pvc right and the check wrong,
mostly at the long mono- and dinucleotide repeats (SL4.0ch01:73,330,908's `(AT)n`, 21 of 44 wrong,
is the clearest suspect). The ch06 site, where every accession has one haplotype and the read
counts are in the hundreds, does not have this problem. Phase 2 should read tomato by invented
haplotypes and by ch06, and treat its per-sample counts as a guide.

## 5. The coverage table

**Constructed** (60 cases). *Two ways*: reads of a non-reference haplotype written with another description, in the 1-sample 100×, 20-sample 100× and 20-sample 3× reads (the 1-sample 3× reads are too few for the check). The other columns: verdict, then samples right/split/wrong (and no-call, when any).

| shape | two ways (1×100 / 20×100 / 20×3) | 1 sample, 3× | 1 sample, 100× | 20 samples, 3× | 20 samples, 100× |
|---|---|---|---|---|---|
| `del_plus_unit` | 15 / 235 / 8 | wrong 0/0/1 | split 0/1/0 | wrong 8/5/7 | wrong 8/8/4 |
| `del_plus_unit_long_repeat` | 29 / 422 / 8 | wrong 0/0/1 | wrong 0/0/1 | wrong 8/1/11 | wrong 8/0/12 |
| `snp_next_to_indel_generic` | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 18/0/1/1 | right 20/0/0 |
| `snp_next_to_indel_str` | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 11/4/5 | split 12/8/0 |
| `indel_slides_edge` | 0 / 0 / 0 | right 1/0/0 | right 1/0/0 | wrong 18/0/2 | right 20/0/0 |
| `two_repeats_5_apart` | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/0/1 | right 20/0/0 |
| `two_repeats_15_apart` | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 17/0/2/1 | right 20/0/0 |
| `interrupted_repeat` | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `het_one_base_apart` | 8 / 64 / 3 | wrong 0/0/1 | right 1/0/0 | wrong 16/0/4 | right 20/0/0 |
| `three_alleles` | 7 / 178 / 5 | wrong 0/0/1 | split 0/1/0 | wrong 7/4/9 | wrong 9/8/3 |
| `snp_plus_unit_issue1` | 0 / 0 / 0 | wrong 0/0/1 | split 0/1/0 | wrong 12/5/2/1 | split 12/8/0 |
| `homopolymer_plus_insertion_issue1` | 3 / 80 / 4 | wrong 0/0/1 | split 0/1/0 | wrong 10/6/4 | wrong 11/8/1 |
| `snp_completes_unit` | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 19/0/1 | right 20/0/0 |
| `snp_beside_deletion_chr10` | 0 / 10 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 15/0/5 | right 20/0/0 |
| `tomato_ch06_shape` | 0 / 0 / 0 | wrong 0/0/1 | right 1/0/0 | wrong 12/6/2 | right 20/0/0 |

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

**Stuttering benchmark** (50 samples × 15×, simulator truth), **tomato** (63 accessions, read-bases check), **issue 1** (2 samples each, reporter truth).

| case | shape | two ways | verdict, samples right/split/wrong |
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
| tomato_SL4.0ch08_49104062 | gap_vs_mismatches | 12 | wrong 41/1/12 |
| tomato_SL4.0ch09_6264753 | gap_vs_mismatches | 6 | wrong 39/0/5 |
| tomato_SL4.0ch01_73330908 | gap_vs_mismatches | 20 | wrong 23/0/21 |
| tomato_SL4.0ch12_45028079 | indel_other_length | 37 | wrong 29/0/3 |
| tomato_SL4.0ch10_57528935 | indel_other_length | 3 | wrong 27/0/3 |
| tomato_SL4.0ch05_10815261 | indel_other_length | 84 | wrong 18/13/10 |
| tomato_SL4.0ch02_2266388 | indel_pair | 151 | wrong 38/0/1 |
| tomato_SL4.0ch02_39749763 | indel_pair | 24 | wrong 27/1/13 |
| tomato_SL4.0ch09_6205499 | indel_pair | 5 | wrong 54/0/4 |
| tomato_SL4.0ch04_36646764 | moved_past_mismatch | 359 | wrong 1/56/3 |
| tomato_SL4.0ch05_58469579 | moved_past_mismatch | 20 | wrong 33/0/5 |
| tomato_SL4.0ch01_73284111 | moved_past_mismatch | 12 | wrong 38/3/6 |
| tomato_SL4.0ch06_14511601 | indel_pair | 417 | wrong 2/0/57 |

## 6. Today's baseline (`main`, c72e8e66)

Measured with `pvc` built from `main` (c72e8e66, release profile), results in
`tmp/two_alignments/results/20261201_103210/`. Two full runs gave identical scores; each took
about 3 minutes.

| category | mode | cases | right | split | wrong | samples right / split / wrong / no-call | invented | missed |
|---|---|---|---|---|---|---|---|---|
| constructed | direct | 60 | 19 | 7 | 34 | 456 / 76 / 94 / 4 | 27 | 16 |
| constructed | psp | 60 | 19 | 7 | 34 | 456 / 76 / 94 / 4 | 27 | 16 |
| HG002 | direct | 84 | 45 | 10 | 29 | 45 / 10 / 29 / 0 | 31 | 33 |
| HG002 (30× only) | psp | 28 | 18 | 4 | 6 | 18 / 4 / 6 / 0 | 7 | 5 |
| stuttering benchmark | direct | 15 | 5 | 1 | 9 | 723 / 7 / 20 / 0 | 6 | 1 |
| stuttering benchmark | psp | 15 | 5 | 1 | 9 | 723 / 7 / 20 / 0 | 6 | 1 |
| tomato | direct | 13 | 0 | 0 | 13 | 370 / 74 / 143 / 0 | 25 | 13 |
| tomato | psp | 13 | 0 | 0 | 13 | 370 / 74 / 143 / 0 | 25 | 13 |
| issue 1 | direct | 3 | 0 | 3 | 0 | 2 / 4 / 0 / 0 | 0 | 0 |
| issue 1 | psp | 3 | 0 | 3 | 0 | 2 / 4 / 0 / 0 | 0 | 0 |

**psp mode scores exactly as direct mode** on every call set where both run, as the gate's
mode-equivalence check promises. A phase-2 fix that needs read bases the psp does not keep will
show up here as a difference between the two rows.

**By depth.** Constructed, cases right / split / wrong and invented haplotypes: 1 sample at 3×,
1 / 0 / 14 and 5; 1 sample at 100×, 9 / 5 / 1 and 1; 20 samples at 3×, 0 / 0 / 15 and 17; 20
samples at 100×, 9 / 2 / 4 and 4. HG002 at 5×, 30× and 300×: 8 / 1 / 19, 18 / 4 / 6 and 19 / 5 / 4
cases, with 19, 7 and 5 invented haplotypes. Most of what is wrong at 3× and 5× is depth — a
heterozygote with one read of each haplotype — and is wrong for shapes the aligner wrote one way as
much as for the others; the invented haplotypes are the part a two-alignments fix can remove.

**The failures that are this problem**, as the cases show them:

- **The `del_plus_unit` family writes an allele no haplotype carries.** The 20-sample, 100×
  cohort calls its four homozygous carriers `GCAA>GC` on one copy and `GCAA>GCAT` on the other,
  with an STR record whose allele `TTTT(ATTTTT)6` starts in the middle of a unit: one of the two
  rebuilt haplotypes is not real. With the long repeat even one sample at 100× is wrong
  (`CAA>C` plus that half-unit STR allele). The stuttering benchmark's chr1:813,131 is the same:
  4 of 50 samples wrong, 2 split (sim027 and sim032).
- **`three_alleles` and `homopolymer_plus_insertion_issue1`** go wrong in the 20-sample cohort
  for the same reason, though one sample at 100× is only split.
- **Tomato ch06** is wrong in 57 of 58 accessions: pvc writes `GGTTTTT>GGTTTCC`, two `C`s that
  no read carries (`TTTCCCCAG` on the rebuilt haplotype), beside the true `GGTTT`, so each
  accession is called with one real and one invented haplotype.
- **HG002**: of the 24 drawn sites, 4 are wrong at 30× (chr7:64,004,401, chr1:56,235,031,
  chr4:76,276,332, chr4:73,191,312) and 3 split; at 300×, chr10:85,818,290, right at 30×, turns
  wrong. The four guards: chr10:28,797,709 is right at 30× and 300× (fix 2 keeps it);
  chr20:34,899,471 and chr1:239,974,936 are wrong at every depth, chr17:70,035,175 is split at 30×
  and wrong at 300×.
- **Shapes pvc gets right today**, which a fix must not break: at 100× all of
  `snp_next_to_indel_generic`, `indel_slides_edge`, both `two_repeats_*`, `interrupted_repeat`,
  `het_one_base_apart`, `snp_completes_unit`, `snp_beside_deletion_chr10` and `tomato_ch06_shape`,
  in 1 and 20 samples.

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

## 8. What the catalogue does not cover, and what the owner should review

- **Insertion and deletion sequencing errors**: wgsim and the stuttering simulator make
  substitutions only. HG002's and tomato's reads have both.
- **Read lengths other than about 150**, long reads, and **cohorts of thousands**: not here.
- **bwa-mem alignments**: not built (§4.1).
- **The tomato expected answers rest on the read-bases check**, not on a truth set (§4.3).
- **Two choices that set what counts as two alignments**: a read is "cut short", not "written
  another way", when its unmatched event lies within two bases of the slide range of an event it
  could not reach; and a haplotype needs a tenth of a sample's spanning reads. Both decide the
  counts of §3, not any expected answer.
- **Owner decisions before phase 2**:
  1. Is *split* a pass? Today 10 of 84 HG002 cases and the issue-1 cases are split. If phase 2 is
     judged on right alone, a fix that writes an STR and its neighbouring SNP as one record gains
     on cases that are not about two alignments.
  2. Should the HG002 cases run with `--call-satellites` (as now, matching the benchmark suite) or
     the defaults? Without it pvc called nothing in chr1:239,974,936's window (a first run, made
     without the flag).
  3. The 3× single-sample configuration is wrong on 14 of 15 shapes today, mostly for depth, not
     alignment. It is there to catch a fix that makes shallow samples worse; judge it by invented
     haplotypes, not by right genotypes.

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
- `build_real_cases.py`, `catalogue/` — the real sites, windows and expected haplotypes;
- `score.py`, `summarise.py`, `coverage_table.py`, `run_catalogue.sh` — the scorer.

Generated inputs and results live in `tmp/two_alignments/` (git-ignored) and are rebuilt by the
scripts; nothing large is stored.
