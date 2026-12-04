# Approach D: each read scored against each candidate haplotype over the STR window, summed over all its alignments (2026-12-01)

**What this is.** Phase 2 of the two-alignments work, approach D of three
(`two_alignments_case_catalogue_2026-12-01.md` §7 names the other two). Near a repeat an aligner
can write reads of one haplotype with different CIGARs, and pvc, which reads alleles off CIGARs,
then sees two alleles where there is one. Approach D stops choosing an alignment: an STR segment is
measured over a **window** — the tract and 15 flank bases a side — each read is kept as the bases it
read there, and each read's probability under each candidate haplotype is a pair-HMM forward pass,
which sums over every way of aligning the two, mixed over stutter as HipSTR does.

**Answer.**

- **Step 1 (feasibility): workable.** Resetting low-quality flank bases alone brings a sample's
  distinct sequences per STR locus over the window back to about today's count over the tract (2.4
  against 2.3 at HG002 30×); adding the fold of one-read misreads makes them fewer (1.9 against 2.3
  at 30×, 5.0 against 8.1 at 300×, 1.2 against 1.3 in tomato; §2). The psp bytes and the pair-HMM
  work grow with the partial reads, not with the window: §2.3 and §2.4 give the numbers and the
  remedy the prototype does not yet apply (storing a partial read as a pointer into a window
  sequence). The prototype applies the low-quality reset only.
- **On the case catalogue** (§4.1) D is right or split in more cases than `main` in every category,
  with fewer invented haplotypes in all but one: constructed 30 + 0 of 60 against 19 + 7, HG002
  54 + 6 of 84 against 45 + 10, the previous STR-edge sites 50 + 6 of 104 against 32 + 11, tomato
  9 of 15 against 4, issue 1 3 of 3 right against 3 split. psp mode scores exactly as direct mode.
- **On HG002's tandem-repeat benchmark**, scored as the two haplotypes over each tract and its
  flanks (§4.2), D is level with `main` at 10× and slightly ahead at 5×, 30× and 50× (right + split
  12,084 / 13,533 / 14,547 / 14,653 against 11,999 / 13,533 / 14,536 / 14,640 of 15,169 windows),
  with 9 to 14 in 100 fewer invented haplotypes; it misses 2 in 100 fewer true haplotypes at 5× and
  4 to 12 in 100 more from 10× up. Homopolymers are where it loses: 40 fewer right or split at 10×,
  39 at 30×, 25 at 50×, none at 5×. **The suite's own
  per-tract scorer shows D lower** (§4.3), most of it because D writes a tract and a SNP in its
  flank as one haplotype and that scorer compares a tract alone.
- **On the stuttering benchmark** (50 samples at 15×, §4.4) D makes 397 fewer false calls in 88,714
  reference cells and gets 146 fewer variant cells right in 61,286, 251 more cells right overall;
  one sample alone, 20 more cells right in 3,000.
- **Code removed** (§5): GitHub issue 1's two edge rules, the misread-leftover rule after them, and
  the plumbing that told the SNP/indel walk about neighbouring tracts — 619 lines of rules, 664 of
  their end-to-end tests, about 250 elsewhere. Switched off on the catalogue they changed no HG002
  or previous-STR-edge case. Fix 2's SNP-against-deletion re-read cannot go: without it 10 cases
  turn from right or split to wrong (deletions cut short beside long stretches that are not
  windowed tracts).
- **Gate** (§6): every output that holds an STR locus moves, as it must; psp mode still writes
  exactly what direct mode writes. **Cost** (§7): the direct HG002 calls ran no slower (30×: 30 s
  user against 40 s), generate-psps at 300× 4% slower; the psp grows 20% over HG002's tandem-repeat
  regions at 30× and under 1% on a tomato accession.

Branch `cq-fix-d-pairhmm` (from `cq-two-alignments-cases`, 7b66e92e). Everything measured is
reproducible from `benchmarks/two_alignments/fix_d/`.

## 1. Words used here

- **Window**: an STR segment's tract and the reference bases the STR generator already fetches either
  side of it, 15 by default (`flank_bp`). A segment is **windowed** when its tract is at most
  `WINDOW_MAX_TRACT_BP` = 60 bases and both fetched flanks are at least 10 bases
  (`str_window_mode`, `src/locus_generation/mod.rs`). Longer tracts, tracts at a contig end, and STR
  bundles keep today's tract-only measurement.
- **Spanning read**: a read aligned on the window's first and last reference base. Its bases are
  everything between, insertions included. **Partial read**: one that holds one of those two bases
  and stops inside the window; its bases run from there to the read's end, soft-clipped bases
  included.
- **Haplotype** (candidate): a sequence over the whole window — a length of the repeat together with
  whatever the flanks carry.

## 2. Step 1: how many distinct sequences, and what they cost

`benchmarks/two_alignments/fix_d/run_step1.sh` (commit 57d6c3cf; the summary is
`results/step1_summary.txt`) reads, for each STR locus and sample, every read with MAPQ ≥ 20 that is
not a duplicate, secondary or supplementary, and counts the distinct sequences over the tract alone
and over the window, with and without two remedies. Loci: 2,000 repeats at pvc's calling floor (8,
6, 6, 6, 5, 4 copies for motif lengths 1 to 6, at most 100 bases) drawn at random inside HG002's
50,000 tandem-repeat regions, plus the 61 such repeats inside the catalogue's HG002 and previous-site
windows; 1,000 drawn inside tomato's 80 benchmark regions plus 18 at the catalogue's tomato windows;
1,000 drawn from the stuttering benchmark's genome plus 18 at its catalogue windows.

The two remedies: **low quality** — a flank base aligned with base quality below 20 is written as the
reference base (the prototype later writes the base the sample's other reads read well there, §3.1);
**fold** — a sequence read once that is one substituted base from a sequence read twice or more in
the sample is counted as that sequence.

### 2.1 Distinct sequences per locus and sample (samples with a spanning read)

| data | reads a locus | tract alone | window | window, low quality | window, fold | window, both |
|---|---|---|---|---|---|---|
| HG002 5× | 6.7 | 1.33 | 1.55 | 1.34 | 1.43 | 1.27 |
| HG002 30× | 40.7 | 2.27 | 3.82 | 2.37 | 2.80 | 1.88 |
| HG002 300× | 390.6 | 8.11 | 21.58 | 9.03 | 13.13 | 5.04 |
| stuttering, 50 × 15× | 21.3 | 2.03 | 2.19 | 2.18 | 1.64 | 1.64 |
| tomato, 63 × ~10× | 11.7 | 1.31 | 1.84 | 1.38 | 1.40 | 1.18 |

Read across the HG002 rows: the window raw has more sequences than the tract (3.8 against 2.3 at
30×), almost all of them flank misreads, and the low-quality remedy alone takes them back to the
tract's level. With both remedies the window has *fewer* sequences than today's tract: a misread
inside the tract is folded too. The stuttering benchmark's reads carry no quality-driven errors
(the simulator draws substitutions at a fixed rate), so there only the fold helps.

**Partial reads are as many as spanning ones** — 22.7 against 17.9 a locus at HG002 30×, since a
150-base read starting in the 2 × 45 bases before or inside a 45-base window stops in it — and
nearly every one is a distinct sequence (it stops at its own place). But 81% (5×) to 93% (300×) of
them are a prefix or a suffix of one of the sample's window sequences.

### 2.2 How the cohort's sequences grow (both remedies)

Union of distinct sequences per locus over random subsets of samples:

| samples | stuttering: window | stuttering: partials no window sequence holds | tomato: window | tomato: partials |
|---|---|---|---|---|
| 1 | 1.6 | 1.1 | 1.0 | 0.5 |
| 8 | 4.0 | 7.3 | 2.9 | 2.9 |
| 32 | 7.6 | 28.6 | 6.0 | 10.4 |
| 63 | — | — | 9.1 | 19.7 |

Spanning sequences grow as about n^0.5 to n^0.6 (72 a locus at 2,000 samples, extrapolated from
tomato); partial reads that no cohort window sequence holds grow linearly (about 500 to 1,600 a
locus at 2,000 samples).

### 2.3 Bytes

Each representation serialised per sample as a psp row would be (length, bases, count, forward
count, a 3-byte error term, a read-group byte) and compressed with zstd, per locus and sample:

| data | tract alone, as today | window, raw | window, remedies, partials as pointers |
|---|---|---|---|
| HG002 5× | 13 | 46 | 32 |
| HG002 30× | 48 | 162 | 102 |
| HG002 300× | 248 | 806 | 478 |
| stuttering 15× | 44 | 107 | 69 |
| tomato ~10× | 9 | 50 | 33 |

**What the prototype measured instead (§7.2) is larger**: a real psp row carries more than this
model's seven bytes (MAPQ sums, strand and position counts, the witness), so at HG002 30× the window
adds about 800 bytes a windowed locus rather than 114. The prototype stores every partial read as its
own sequence; storing the 92% that are a prefix or suffix of a window sequence as a pointer and a
length is what the right-hand column assumes, and is the first thing to build if D goes on (§10).

### 2.4 Pair-HMM work

A band of 21 cells a read base, five stutter sizes, against the cohort's candidate haplotypes (a
sequence some sample read twice or more and in a tenth of its reads, plus the reference; 1.2 to 3.9
a locus): about 11,000 cells a locus for one sample at 5×, 36,000 at 30×, 204,000 at 300×;
1.0 million a locus for the stuttering cohort's 50 samples and 0.7 million for tomato's 63, each
distinct sequence scored once for the cohort. At 2,000 samples, by §2.2's growth, about 10 million
cells a locus, so 2.4 × 10¹³ cells over the 2.4 million windowed loci of a human genome — hours of
CPU at a nanosecond a cell. The partial reads are most of it; a partial read that is a prefix of a
window sequence costs nothing extra, its probability being a row of that sequence's forward pass.

### 2.5 Verdict

**Feasible for psp mode, with one remedy still owed.** Distinct spanning sequences per sample are
no more than today's tract sequences once low-quality flank bases are reset, and they grow
sub-linearly across a cohort. Partial reads carry the cost: stored as pointers they keep a psp within
about twice today's STR bytes, and scored as rows of a window sequence's pass they keep the pair-HMM
in hours at 2,000 samples. The stop rule did not apply. The prototype stores partial reads whole and
scores them whole; §7 measures what that costs.

## 3. The design

**In five sentences.** A short STR segment is measured over its window: each read's bases there, as
read, whatever its CIGAR says, with low-quality flank bases written as the sample's well-read base.
The cohort's candidates are the window sequences some sample's reads earned (its two best-read
sequences, at least two reads and a tenth of its reads), plus sequences a partial read spells by
reaching five bases into the far flank. Each read's probability under each candidate is a pair-HMM
forward pass summed over every alignment and over the candidate stratum's stutter, and the existing
genotype loop is fed those probabilities in place of the tract model's. The record keeps the tract
and the flank bases some allele changes, and the SNP/indel records inside the window are dropped
when the calls are gathered. The psp format goes to 1.2: same layout, but a windowed segment's
observations hold window bases.

### 3.1 Measuring a read (`src/locus_generation/ssr/window.rs`)

- A spanning read's bases are its bases from the window's first reference base to its last.
- A partial read's bases run from the window base it holds to its own end, soft clip included, at
  most 20 bases past the window's length; its witness is the tract positions its alignment (and soft
  clip) reached, as at every STR segment, and a read reaching none of the tract is not an
  observation.
- **Low-quality flank bases.** A flank base aligned with base quality below 20 is written as the base
  most of the sample's reads aligned there with quality 20 or more show (`flank_consensus`), the
  reference's where none does. The first prototype wrote the reference's base, as step 1 measured;
  that turned low-quality reads of a homozygous SNP back into the reference and called HG002
  chr13:26,510,577 (`C>A`, 17 reads of `A` at 30×) heterozygous where GIAB and `main` say
  homozygous.
- No left-alignment, no edge rule and no misread rule runs on a windowed segment.

### 3.2 Candidates (`src/calling/allele_candidates/window.rs`)

- The candidate reference is the window's reference. The merge's table holds the bare reference tract
  at entry 0 (the locus's region stays the tract), which no read spells; the table entry whose bases
  are the window's reference is mapped onto the reference candidate.
- A sequence is a candidate when, in some sample, its reads reach the tract path's bar (at least 2,
  and 10% of the sample's compared reads) and it is one of that sample's two best-read sequences
  (ploidy many, ties kept) — the tract path's ladder nominates the same way. Without the second
  condition a long homopolymer's one-unit-shorter stutter product clears the bar on its own at 30
  reads (three reads is a tenth), and among the HG002 30× windows the first prototype got wrong
  where `main` did not were homopolymers called with such an extra allele.
- A sample's reads of a sequence are its spanning reads, the partial reads that **spell** it — a
  left-held read that crossed the tract and read 5 or more bases of the right flank, completed with
  the rest of that flank (or the mirror) — and the partial reads that fit no other sequence.
- A sequence one base from a better-read one, under a third of the two's reads in every sample that
  shows it, is that sequence misread and is dropped (the tract path's `MISREAD_SHARE_CEILING` rule).
- The cap is the tract path's (`DEFAULT_MAX_CANDIDATE_ALLELES_SSR`). Each candidate's repeat count,
  which keys its stutter stratum and the prior, is its length less the two flanks, in periods.

### 3.3 The read likelihood (`src/calling/likelihood/window_hmm.rs`)

> P(read | H) = Σ_d stutter(d) · P_HMM(read | H with d bases added to or taken from its repeat)

- **d** runs over 0, ±1 and ±2 periods, and ±1 base for periods above one; **stutter(d)** is the
  candidate stratum's fitted slippage (`StutterModel::probability`) or, under `--defaults`, the
  shipped HipSTR model — exactly what the tract model used. The slip lands at the end of the
  haplotype's longest periodic stretch between the flanks.
- **P_HMM** is a three-state (match, read insertion, haplotype deletion) forward pass in probability
  space, banded 14 cells either side of the diagonal (plus the length difference): a base matches
  with probability 1 − ε and mismatches with ε/3, ε the read group's fitted repeat-tract substitution
  rate; a gap opens with probability 3.2 × 10⁻⁵ and extends with 0.1 (GATK's defaults, Phred 45 and
  10). A spanning read is aligned from the window's first base to its last on both sequences; a
  partial read from the end it held to anywhere in the haplotype (a right-held read is scored
  reversed).
- The row (`fill_window_emissions` in `likelihood/ssr.rs`) writes these probabilities where the
  tract model's went; the outlier, contamination and prior terms of the genotype row are unchanged.
  A cache keyed by a 128-bit digest of everything a score depends on scores each distinct read and
  haplotype once for every sample and every pass of the loop.
- **Read qualities are not used**, as the tract model did not use them: a psp row keeps a summed
  error, not per-base qualities. The low-quality remedy is the only place quality enters.

### 3.4 The record and the SNP/indel records beside it

The record's alleles are window haplotypes. Assembly (`src/vcf/assemble.rs`) trims the flank bases
every allele shares with the reference, so a record whose alleles differ only inside the tract is
written over the tract as before, and one carrying a flank SNP is written widened over it. The
widening carries the window's whole span (`TractWidening::window`), and the gathering of the calls
(`src/run/edge_deletion_gathering.rs`) **drops every SNP/indel record lying inside it**, counted in the
run report. A SNP/indel record reaching past the window is kept, and merged into the STR record
where the two overlap, as before.

### 3.5 The keep rule and the census

- The merge builds a locus when some sample shows enough reads disagreeing with the reference
  (`non_reference_and_compared_reads`). A windowed segment's reads are compared with the window's
  reference, and its partial reads count too, each by whether its bases are the start (or end) of
  the reference window. Without that a tract whose only spanning read showed a length change was
  never built at 5×.
- The parameter census compares a windowed read's length with the window's and its tract bases
  (between the flanks) with the reference tract, so `estimate-parameters` fits stutter and the
  substitution rate from window observations as it did from tract ones.

### 3.6 psp mode

Nothing in the record layout changes; what a windowed segment's `bases` mean does. **Format 1.2**
(`FORMAT_VERSION`, `src/psp/header.rs`): a 1.1 psp is refused, as the 2026-11-03 rule refuses any
earlier minor. psp mode writes exactly what direct mode writes on every catalogue and gate call set.

## 4. Scores against `main`

`main`'s numbers are from the catalogue's baseline run (`results/20261201_114253`, built from
c72e8e66) and, for the benchmarks below, from a binary built from 7b66e92e (c72e8e66 plus the
catalogue's scripts; no caller code differs). All runs at 2 threads.

### 4.1 The case catalogue

`run_catalogue.sh` with `WORK=…cq-two-alignments-cases/tmp/two_alignments`; D's run is
`results/20261201_140913`. Cases right + split (split in brackets), invented haplotypes, missed ones;
direct mode (psp mode equal wherever both ran).

| category | cases | `main`: right + split (split) | D: right + split (split) | `main`: invented / missed | D: invented / missed |
|---|---|---|---|---|---|
| constructed (minimap2) | 60 | 26 (7) | 30 (0) | 27 / 16 | 9 / 15 |
| constructed, bwa mem | 60 | 26 (7) | 30 (0) | 28 / 17 | 10 / 15 |
| constructed, with stutter | 60 | 27 (8) | 30 (0) | 26 / 16 | 9 / 15 |
| HG002 two-alignment sites | 84 | 55 (10) | 60 (6) | 31 / 33 | 24 / 27 |
| HG002, previous STR-edge sites | 104 | 43 (11) | 56 (6) | 47 / 59 | 33 / 48 |
| stuttering benchmark | 15 | 6 (1) | 6 (0) | 6 / 1 | 6 / 1 |
| tomato | 15 | 4 (0) | 9 (0) | 16 / 1 | 12 / 4 |
| issue 1 | 3 | 3 (3) | 3 (0) | 0 / 0 | 0 / 0 |

Samples, D against `main`: constructed 557 right, 6 split, 63 wrong against 456, 76, 94; the
stuttering benchmark's 750 sample-windows 730, 0, 20 against 723, 7, 20; tomato 325, 0, 70 against
271, 52, 72 (14 ambiguous in both).

**What is still wrong**, by kind:

- **Depth.** Every constructed shape at one sample and 3× is wrong, as on `main`: one read of each
  haplotype. At 20 samples and 3× all 15 shapes are wrong in a few samples each.
- **The long repeat.** `del_plus_unit_long_repeat` (an 84-base tract) is wrong in every
  configuration: it is longer than the 60-base window limit and keeps the tract path.
- **Tomato SL4.0ch06:14,511,632** (§4.5) and the stuttering benchmark's nine cases each wrong in
  one to six samples of 50, unchanged in number.
- **The previous STR-edge sites** at 5× (26 of 31 scored still wrong: depth) and six or seven at 30×
  and 50×: chr1:239,974,936 and chr20:34,899,471 (deletions cut short beside a long stretch, fix 2's
  ground), chr2:61,596,385, chr5:52,469,441, chr3:155,458,385, chr9:7,195,127 (SNPs beside long
  stretches), and chr14:99,685,318 at 50×.

Case by case against `main`, 36 cases go from wrong to right or split and 2 from right to wrong:
the previous site chr19:45,954,856 at 5× and the stuttering benchmark's chr3:298,113 (one sample of
50, a heterozygote called homozygous).

### 4.2 HG002 tandem repeats, scored as haplotypes over the window

`run_hg002_tr.sh` calls both binaries as the suite does (`--defaults --call-satellites
--refine-genotypes off`) over the 50,000 regions. `hg002_window_cases.py` turns every tract the
suite scores into a case — the tract and 15 bases a side, widened until no truth record lies within
10 bases outside it, nearby tracts merged — keeping the 15,169 that lie wholly inside a benchmark
region (outside one GIAB says nothing, and a variant called there is scored as invented), and the
catalogue's `score.py` compares each call set's two haplotypes with the truth's.

| depth | arm | right | split | wrong | right + split | invented | missed |
|---|---|---|---|---|---|---|---|
| 5× | `main` | 11,890 | 109 | 3,170 | 11,999 | 1,424 | 3,384 |
| 5× | D | 12,032 | 52 | 3,085 | 12,084 | 1,292 | 3,303 |
| 10× | `main` | 13,289 | 244 | 1,636 | 13,533 | 922 | 1,510 |
| 10× | D | 13,440 | 93 | 1,636 | 13,533 | 842 | 1,571 |
| 30× | `main` | 14,172 | 364 | 633 | 14,536 | 605 | 452 |
| 30× | D | 14,405 | 142 | 622 | 14,547 | 519 | 499 |
| 50× | `main` | 14,260 | 380 | 529 | 14,640 | 551 | 361 |
| 50× | D | 14,505 | 148 | 516 | 14,653 | 483 | 406 |

By kind of tract (right + split, invented, missed):

| tract | cases | 5× `main` / D | 10× | 30× | 50× |
|---|---|---|---|---|---|
| homopolymer, ≤ 60 bases | 7,282 | 6,023, 524, 1,241 / 6,023, 511, 1,269 | 6,603, 379, 559 / 6,563, 373, 650 | 7,039, 209, 153 / 7,000, 199, 219 | 7,087, 181, 109 / 7,062, 179, 165 |
| period 2 or more, ≤ 60 bases | 7,775 | 5,935, 850, 2,044 / 6,020, 731, 1,935 | 6,874, 501, 887 / 6,914, 427, 857 | 7,411, 370, 277 / 7,462, 294, 257 | 7,463, 348, 234 / 7,501, 282, 223 |
| period 2 or more, longer | 112 | 41, 50, 99 / 41, 50, 99 | 56, 42, 64 / 56, 42, 64 | 86, 26, 22 / 85, 26, 23 | 90, 22, 18 / 90, 22, 18 |

Read the rows: repeats of period two or more gain at every depth and invent 14% to 21% fewer
haplotypes; homopolymers lose 25 to 40 cases from 10× up and miss more alleles. Long tracts, which
D does not touch, do not move but for one case at 30×. The homopolymer losses examined at 30× are mostly low-confidence calls: at
chr17:58,286,793 (`A22`, truth heterozygous `A22/A23`) one spanning read shows the longer allele, and
`main` calls it with GQ 4; D needs two reads for a candidate and calls the reference.

### 4.3 HG002 with the suite's tract scorer

`benchmarks/lib/tract_qual_experiment.py --truth-errors`, as `bench/hg002_tr.py` runs it: genotypes
right per tract, and right within the tract ± 10 bases (`right_in_neighbourhood`).

| depth | homopolymer: `main` / D right | neighbourhood accuracy | period 2+: `main` / D right | neighbourhood accuracy | truth allele never offered, homopolymer `main` / D |
|---|---|---|---|---|---|
| 5× | 1,988 / 1,876 | 0.786 / 0.781 | 1,429 / 1,447 | 0.672 / 0.673 | 322 / 364 |
| 10× | 2,934 / 2,715 | 0.853 / 0.838 | 2,356 / 2,294 | 0.792 / 0.790 | 389 / 409 |
| 30× | 3,545 / 3,321 | 0.926 / 0.903 | 2,922 / 2,828 | 0.889 / 0.889 | 140 / 345 |
| 50× | 3,612 / 3,400 | 0.938 / 0.917 | 2,956 / 2,863 | 0.895 / 0.894 | 319 / 323 |

(3,944 homopolymer and 3,397 period-2+ tracts the truth calls variant at 30×.)

**Why this disagrees with §4.2.** The scorer judges each tract alone. D writes a SNP in a tract's
flank and the tract's length change as one record, one haplotype; the scorer then finds the tract's
truth allele "never offered" — 345 homopolymer tracts at 30× against 140 for `main`. HG002
chr18:37,107,867 is one: GIAB has a `T>C` 11 bases before an `A11>A13`, both on one haplotype
(`1|0`, `1|0`); `main` writes them as two records, D as one phased haplotype
`TATTAAAAGGTTA11 > CATTAAAAGGTTA13`, which §4.2 scores right and this scorer scores wrong.
Splitting both call sets into single-event records with `bcftools norm -a` before scoring would
make the two comparable for this scorer; it did not finish on the atomised `main` call set in 34
minutes and was stopped.

### 4.4 The stuttering benchmark

`run_stutter.sh`: the catalogue's PCR cohort (50 samples at 15×, simulator truth) over its whole
confident ground, and its first sample alone, scored by `benchmarks/suite/lib/stutter_score_callers.py`.
STR segments (cells = sample × segment; a cell is right when both sequences over the segment and 30
bases either side are the truth's):

| cells | 50 samples: `main` | 50 samples: D | 1 sample: `main` | 1 sample: D |
|---|---|---|---|---|
| truth variant, right | 57,173 | 57,027 | 1,093 | 1,099 |
| truth variant, both lengths right, a base wrong | 36 | 39 | 1 | 0 |
| truth variant, wrong | 2,372 | 2,279 | 87 | 85 |
| truth variant, called reference | 1,705 | 1,941 | 47 | 44 |
| truth reference, right | 85,754 | 86,151 | 1,653 | 1,667 |
| truth reference, false call | 2,960 | 2,563 | 119 | 105 |
| right in all | 142,927 | 143,178 | 2,746 | 2,766 |

At 50 samples D makes 397 fewer false calls (13 in 100), 93 fewer wrong genotypes and 236 more
reference calls at a variant, net 251 more cells right of 150,000.

STR bundles, which D does not touch, score identically. Of the 433 cells `main` got right and D
called reference at 50 samples, `main`'s genotype quality was below 10 in 294 and below 20 in 387;
of the 644 false calls D removed, 591 had a quality below 10.

### 4.5 Tomato

No truth. On the catalogue's 15 tomato cases (stutter-aware read-bases check), D is right in 9 cases
against 4, with 12 invented haplotypes against 16 and 4 missed against 1 (§4.1).
SL4.0ch06:14,511,632 — one haplotype written two ways in all 39 scored accessions — is still wrong,
and D does not reach it: its runs (`A3`, `T5`) are below the calling floor, so it is SNP/indel
ground, and the generic path still writes `GGTTTTT>GGTTT,GGTTTCC` there. SL4.0ch01:3,505,539's 7
invented haplotypes are a scoring artefact: its case window starts 3
bases after an `(AT)n` window that D writes widened over an allele's extra flank `T`, and the scorer
then reads the widened record against expected haplotypes padded with the reference there. In the
gate's 63-accession run D writes 5,110 records against `main`'s 5,258: the SNP/indel records inside
windows are gone.

## 5. Code removed

Measured by switching each off in the D build (`PVC_D_NO_EDGE_RULES`, `PVC_D_NO_FIX2`, temporary)
and running the catalogue's HG002, previous-site, stuttering and tomato categories, then HG002 at
5×, 30× and 50× (§4.2's scorer):

| rule | what it did | switched off | removed |
|---|---|---|---|
| issue-1 rule 1 (`tract_edge.rs`) | moved a flank indel pinned by a mismatch onto the tract | no case changed; HG002 right + split moved by 0, −2, −1 at 5×, 30×, 50× | yes |
| issue-1 rule 2 (`tract_edge.rs`) | split an insertion on the tract's last base at the units | (with rule 1) | yes |
| misread leftover (`ssr.rs`) | a lone read whose rule-2 leftover looked misread became a lower bound | (with rule 1) | yes |
| the SNP/indel walk's rewrite beside tracts (`genome_walk.rs`, `AdjacentTracts`, the dispatcher's look-ahead) | applied rules 1 and 2 to the generic path's reads | (with rule 1) | yes |
| fix 2 (`records.rs`, `reread_spellings_cut_short`) | re-read a SNP spelling as a deletion cut short | 10 cases turn from right or split to wrong (chr2:107,004,987 and chr7:125,386,722 at 30× and 50×, chr17:70,035,175 at 30× and 50×, chr20:61,726,814 and chr9:130,111,686 at 50×, HG002 chr10:85,818,290 and chr17:70,035,156 at 30×), one turns from wrong to split, two wrong cases gain an invented haplotype | **no** |

Lines: `tract_edge.rs` (619), its end-to-end tests `run/tract_edge_length_changes.rs` (664), the walk's
rewrite and the dispatcher's tract plumbing and region look-ahead, the misread rule and its test.
The branch as a whole, against 7b66e92e: 1,814 lines added and 2,088 deleted in `src/` (net −274),
of which the three new modules are 1,165 lines with their tests. The junction-ownership tests
(`run/tract_junction_ownership.rs`) were rewritten for windows — every event on either junction is
now the window's, once — and gained issue 1's first case, written both ways.

Fix 2 stays because the cases it fixes are deletions cut short beside long stretches that are not
windowed STR segments (a tract longer than 60 bases, or a run below the calling floor). The slide-
reach demotion (`slide_reach.rs`) and the edge-deletion machinery (`classify.rs`) were not tested:
they act only on tracts measured over the tract, which D did not change.

## 6. Gate

`scripts/code_quality_oracle.sh --identity` with `CQ_BIN` set, once for `main`'s code (7b66e92e)
and once for D's final build (`tmp/cq_base`, `tmp/cq_final` in the worktree). `main` differs from the stale
baseline in its four known tomato16 outputs. D's identity pass flags 56 outputs (`main`'s, 4). Every
psp, parameters file, VCF and window file of every case that holds an STR segment moves, as it
must; the catalogs do not. **psp mode and direct mode write the same VCF** in every case for both
builds. Record counts, `main` against D: HG002 452 / 450, tomato63 5,258 / 5,110, tomato1 18,063 /
17,935, tomato3x 246 / 246, tomato16 1,791 / 1,731, tomato315 779 / 742. The identity pass took
182 s for D and 228 s for `main` (one pass each, at 4 threads, with other work running).

## 7. Cost

### 7.1 Time and memory (2 threads, laptop, other agents' builds running)

Measured with the D build before the edge rules were removed (`pvc_d5`), whose calls the final build
reproduces (§5).

| run | `main` user time | D user time | `main` peak memory | D peak memory |
|---|---|---|---|---|
| HG002 TR regions 5×, call-from-alignments | 13.7 s | 13.4 s | 343 MB | 329 MB |
| 10× | 17.2 s | 15.6 s | 343 MB | 329 MB |
| 30× | 39.8 s | 29.9 s | 344 MB | 367 MB |
| 50× | 45.8 s | 41.0 s | 349 MB | 335 MB |
| HG002 TR regions 30×, generate-psps | 45.2 s | 41.1 s | 223 MB | 224 MB |
| 300×, generate-psps | 304.9 s | 308.5 s | 258 MB | 255 MB |
| tomato, one accession, 8 Mb, generate-psps | 17.7 s | 19.0 s | 361 MB | 390 MB |

The pair-HMM costs less than the unit-slip aligner it replaces at a windowed tract: the direct
calls are no slower at any depth. These are single runs on a shared machine; the manager's serial
timing is the one to read.

### 7.2 psp size

| psp | `main` | D |
|---|---|---|
| HG002, 50,000 tandem-repeat regions, 30× | 82.3 MB | 98.9 MB (+20%) |
| same, 300× | 213.6 MB | 213.7 MB |
| tomato SRR7279482, 80 regions (8 Mb) | 82.5 MB | 82.7 MB (+0.3%) |

The HG002 regions are almost all repeat (21,416 typed STR loci in 6.1 Mb), so +20% there is about
800 bytes a windowed locus, most of it partial reads stored whole (§2.3). Why the 300× file does
not grow was not looked into.

## 8. The range

- **One sample to thousands.** Selection and the likelihood are per locus and per distinct sequence;
  nothing holds every sample's reads at once. §2.2 and §2.4 give the growth to 2,000 samples. At one
  sample the bar of two reads and the nomination of a sample's two best sequences are the tract
  path's.
- **Three reads a position to hundreds.** At 3× a window is spanned by about one read in four; the
  partial reads that reach the far flank spell candidates, and partial reads count in the keep rule.
  The constructed cases at one sample and 3× stay wrong (§4.1), as on `main`: one read of each
  haplotype. At 300× the distinct sequences per sample are 5 (§2.1), and HG002's catalogue cases at
  300× are right or split in 24 of 28, as on `main` (22 right against 19); at 5×, 11 of 28 against
  9.
- **Read length.** `WINDOW_MAX_TRACT_BP` is 60 whatever the reads: with 100-base reads a 90-base
  window is spanned by almost nothing and its partial reads carry it; with long reads the limit is
  needlessly low. Not measured (no data here); §10 asks for a read-length-dependent limit.
- **Long tracts** (over 60 bases) keep the tract-only path, so the catalogue's
  `del_plus_unit_long_repeat` (84 bases) is still wrong.

## 9. Risks

- **The SNP/indel path's artefact tests no longer see flank variants inside a window**: strand bias,
  read position, low base quality and the duplicated-region test act on generic records, and those
  records are dropped. A systematic flank misread with good base qualities on two reads and a tenth
  of a sample's reads becomes a candidate. The window's own guards are the low-quality remedy, the
  misread fold and the nomination rule.
- **The misread-after-runs table is not applied** inside windows (`str_context_error.md`): the
  pair-HMM's substitution rate is flat. The stuttering benchmark's false calls fell, but a library
  with strand-specific misreads after long runs is not modelled.
- **Representation.** D writes a tract and its flank SNPs as one haplotype record. Tools and scorers
  that compare a tract alone see a changed allele (§4.3).
- **Window edges.** An indel of a neighbouring repeat that the aligner places at the window's edge
  enters the window's sequences (tomato SL4.0ch01:3,505,539, §4.5).
- **psp size** grows with partial reads stored whole (§7.2).
- **The constants are judgements**: the 60-base tract limit, the 10-base minimum flank, quality 20,
  five far-flank bases to spell a candidate, the band of 14, the gap rates. None was swept. What was
  tried and measured is in §3: the remedy writing the reference's base, no nomination rule, and
  completing far-flank partial reads in the generator (which turned them into complete reads for
  the likelihood too, and at HG002 30× cost 57 windows right or split and raised invented haplotypes from 532 to
  599).

## 10. Open questions, with a recommendation

1. **Should a window record be written as one haplotype, or decomposed into a tract record and flank
   records sharing a phase set?** One record is what the reads say and what §4.2 scores right; the
   suite's per-tract scorer and per-record tools read it as a changed tract allele. *Recommendation:*
   keep one record in the caller and decompose, with a shared `PS`, only if the owner wants per-record
   comparability; either way the suite's scorer should compare haplotypes over the tract and its
   flanks.
2. **Partial reads in the psp**: store a partial read that is a prefix or suffix of one of the
   sample's window sequences as a pointer and a length (§2.3). *Recommendation:* build it before psp
   mode is used at scale; it is a format addition (1.3) and changes no call.
3. **The tract limit should depend on read length** (§8). *Recommendation:* the window's length at
   most the read length less 60, from the read-length histogram branch `cq-read-length` carries.
4. **The artefact tests for flank variants inside a window** (§9). *Recommendation:* carry a
   low-base-quality count per window observation (the field exists and is zero on the STR path) and
   apply the low-base-quality penalty to a candidate whose only difference from another is in a
   flank.
5. **Long tracts and bundles.** *Recommendation:* extend the window to bundles next — a bundle's
   hull is two or three short repeats a few bases apart, the shape where a SNP between them is now
   written beside the bundle's record; tracts over the read-length limit keep the tract path.

## Files

- `benchmarks/two_alignments/fix_d/`: `pick_loci.py`, `measure_window_sequences.py`,
  `summarise_step1.py`, `run_step1.sh` (step 1); `run_hg002_tr.sh`, `hg002_window_cases.py`,
  `summarise_windows.py` (§4.2–4.3); `run_stutter.sh` (§4.4); `results/step1_summary.txt`.
- Caller: `src/locus_generation/ssr/window.rs`, `src/calling/likelihood/window_hmm.rs`,
  `src/calling/allele_candidates/window.rs`, and the changes in `locus_generation/mod.rs`,
  `locus_generation/ssr.rs`, `likelihood/ssr.rs`, `likelihood/mod.rs`, `run/callers.rs`,
  `vcf/assemble.rs`, `run/edge_deletion_gathering.rs`, `parameter_estimation/joint/census/writer.rs`,
  `psp/header.rs`.
