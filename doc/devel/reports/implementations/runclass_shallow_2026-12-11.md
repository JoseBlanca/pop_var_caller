# The run-class correction below 15 reads a position: a fixed default, or the sample's own measurement (2026-12-11)

*Branch `runclass-shallow`, from `principled` at `a83f4491`. Data: GIAB HG002, HG003, HG004
(HiSeq 2500, about 30 reads a position, GRCh38), six 1000 Genomes IBS samples (NovaSeq, 73 lanes),
and 26 tomato libraries of project PRJNA454805 (3.9 to 29 reads a position over chromosome 1).
Calls: HG002 alone, scored by vcfeval (genotype match) inside GIAB v4.2.1's confident regions and
the 150 random 1-Mb windows of the `context-errors` regional re-call. Scripts and tables are in the
branch's `tmp/rc/` on rick (`~/pop_var_caller-runclass-shallow/tmp/rc/`); `tmp/` is not
committed.*

## 1. Answer

**A fixed default is not justified: the correction differs between instruments by 3 to 8 times at
the qualities where it matters.** A base of stated quality 30 to 34 that extends a run of 6 or more
is wrong 1.1 times as often as its read group's bases of the same quality on the GIAB HiSeq reads,
3.3 times on tomato's, and 8.0 times on the NovaSeq lanes. A default measured on one would charge
another the wrong errors.

**What a default was meant to supply, a shallow sample can measure itself.** The correction is a
ratio between two error rates of the same reads, so the sample's own heterozygous sites, which are
why the 15-read rule exists, inflate both and cancel. HG002 thinned to 3 reads a position measures
the same corrections as at 30, within about 10% wherever a class has 50 mismatches in a quality
band (§3).

**Built:** the run classes are corrected at every depth, on the sample's own reads; below 15 reads
the correction multiplies the stated qualities. A read group too sparsely counted takes the
correction of all the sample's read groups pooled. A deep sample with one read group is unchanged.

**What it does on HG002** (150 random 1-Mb windows):

| reads a position | false SNPs, every call: before → after | SNPs missed at the "after" count of false SNPs: before → after | indels missed, every call: before → after |
|---|---:|---:|---:|
| 10 | 3,687 → **2,694** | 8,440 → **8,152** | 3,153 → 3,167 |
| 3 | 10,856 → **10,241** | 83,860 → **83,679** | 15,563 → 15,570 |

At 10 reads it removes 27 in 100 false SNPs and misses 288 fewer true SNPs at equal false SNPs; at
3 reads, 6 in 100 and 181. The two fixed defaults measured (§5) came within 1 to 5% of it on
HG002, the instrument they suit best (at 10 reads, 2,739 and 2,831 false SNPs against 2,694).

**Decisions for you** (§8): whether to adopt the self-measured correction in place of a default
(recommended), and whether the pooled fallback for sparse read groups should stay.

## 2. The question and the data

The recalibration (`doc/devel/ng/spec/base_quality_recalibration.md`) measures each read group's
error at each stated quality from its own reads, but only when the sample averages 15 or more reads
a position over the first pass's 10 Mb of blocks. Below that a sample keeps its stated qualities,
because its own heterozygous sites, often seen in one read, are counted as misreads. The run class
(`context_errors_2026-12-11.md`) gives a base that repeats the base read just before it, in the
direction the read was sequenced, its own error, by the length of that run: 1, 2, 3, 4–5, 6 or
more. Below 15 reads it was not applied.

The owner's proposal: a fixed correction per run class, applied when a sample is below 15 reads.

**The correction**, as measured here: for a read group, a run class and a stated quality, the error
rate of the class's bases divided by the error rate of all the read group's bases at that quality.
It is what the prototype applies at 30x, expressed as a multiple, so it can multiply any table,
the identity included. To compare libraries whose qualities take different values (HG002: 2 to 41;
tomato: 14, 21, 27, 32, 36; NovaSeq: 2, 12, 23, 32), qualities are pooled in bands (10–14, 15–19,
20–24, 25–29, 30–34, 35 and above), the read group's rate weighted by the class's bases at each
quality. A cell is kept when the class has 50 or more mismatches in it.

Counts come from the first pass (`examples/bq_recal_first_pass.rs`, which now prints each class's
counts). The 1000 Genomes alignments' headers name 3,366 contigs against the reference's 2,580, so
their reads were cut to 100 random 100-kb windows of chromosomes 1 to 22 and re-headed
(`tmp/rc/rehead.sh`); the first pass then reads all 10 Mb.

## 3. A shallow sample measures its own correction

**HG002 thinned.** The same blocks (drawn in the regions of §5), the 30x CRAM, the 10x one and a 3x
one cut from the 30x with `samtools view -s`:

| band | class | 30 reads | 10 reads | 3 reads |
|---|---|---:|---:|---:|
| 15–19 | run of 3 | 3.45 | 3.21 | 3.30 |
| 15–19 | run of 4–5 | 4.43 | 4.00 | 4.31 |
| 20–24 | run of 2 | 2.03 | 1.85 | 1.73 |
| 20–24 | run of 3 | 3.24 | 3.07 | 2.91 |
| 20–24 | run of 4–5 | 5.12 | 4.88 | 4.71 |
| 20–24 | run of 6+ | 7.27 | 6.16 | 8.29 |
| 35+ | run of 2 | 0.69 | 0.66 | 0.64 |

Every cell with 50 or more mismatches at all three depths is within 15% of its 30-read value, most
within 10%. The 3-read values lean slightly toward 1 at the higher qualities, as the sample's own
heterozygous sites predict: they add the same extra mismatches to every class, which matters only
where misreads are rare.

**Tomato.** Libraries at 3.9 to 7.9 reads a position (7) give the same corrections as libraries at
14 to 29 (12), typically within 0.05: at quality 20–24, a run of 3 is 0.87 against 0.83, a run of
4–5 1.20 against 1.08; at 10–14, 0.94 and 0.94, 1.22 and 1.24.

**Enough counts.** At 3 to 8 reads, each tomato library had 274 to 28,000 mismatches in each class;
each NovaSeq lane, at about 2.5 reads, 500 to 7,000. The 100-mismatch rule of the recalibration is
met at 3 reads with room to spare.

## 4. A fixed default: how much the correction varies

Median correction over each platform's read groups, and its range:

| band | class | GIAB HG002 | GIAB HG003, HG004 | tomato (26 libraries) | NovaSeq (73 lanes) |
|---|---|---:|---:|---:|---:|
| 10–14 | run of 4–5 | 4.48 | 3.32 (2.76–3.88) | 1.25 (1.09–1.44) | 1.72 (1.30–2.03) |
| 10–14 | run of 6+ | 8.51 | 7.04 (5.98–8.10) | 1.36 (1.12–1.84) | 1.75 (0.94–2.21) |
| 20–24 | run of 3 | 3.24 | 2.38 (2.11–2.65) | 0.87 (0.73–1.06) | 2.32 (0.87–2.96) |
| 20–24 | run of 4–5 | 5.12 | 4.11 (3.41–4.80) | 1.17 (0.97–1.67) | 3.88 (2.68–5.52) |
| 20–24 | run of 6+ | 7.27 | 6.24 (5.48–7.00) | 1.40 (1.08–2.47) | 10.04 (8.63–14.17) |
| 30–34 | run of 4–5 | 1.08 | 0.84 (0.83–0.86) | 1.57 (1.24–2.20) | 2.16 (1.05–3.13) |
| 30–34 | run of 6+ | 1.06 | 1.01 (0.87–1.14) | 3.29 (2.42–6.25) | 7.97 (3.24–10.20) |
| 35+ | run of 6+ | 0.56 | 0.46 | 2.26 (1.70–3.40) | — |

- **Between instruments** the correction differs by up to 8 times (run of 6+ at quality 30–34: 1.06
  against 7.97). On HiSeq 2500 the run's effect disappears above quality 30; on tomato's and the
  NovaSeq reads it does not, so a default taken from HG002 would leave those reads' worst errors
  uncharged, and a default from NovaSeq would charge HG002's high-quality bases eight times their
  error.
- **Within one instrument and library preparation** the spread is smaller. Over the 73 NovaSeq
  lanes the standard deviation of the log correction is a factor of 1.03 to 1.35 per cell; over
  tomato's 26 libraries, 1.04 to 1.29. The three GIAB samples differ by up to 1.4 times
  (HG002's run of 3 at 20–24 is 3.24, HG003's 2.11).
- **Which instrument tomato's reads come from** was not checked here. Their qualities are binned to
  five values; one library with unbinned qualities looks like HG002 (a run of 3 at quality 15 to
  19, about 3 times), which suggests the bins themselves absorb part of the context.

So the correction is a property of the instrument and its quality binning, not of the run alone. A
default would have to be one per instrument, chosen by the caller from something the alignment file
does not reliably say. The sample's own reads say it directly.

## 5. Measured in pvc: the depth series

**The runs.** For each depth, `generate-psps` over the 149 Mb of `context-errors`' regional re-call
(150 random 1-Mb windows of the calling regions, plus 1 kb around each site of that report's two
sets), `estimate-parameters` on arm (a)'s psp, and `call-from-psps` of every arm with that one fit,
so the arms differ only in the base qualities the walk charged. Scored in the 150 windows. The 30x
reference is `context-errors`' prototype run, rescored here; at 30 reads all arms are the same
build behaviour.

**The arms** (measurement hooks on this branch, removed from the final code):

- **(a) principled as is**: stated qualities, no run class.
- **(b) oracle**: the sample's whole 30x first pass (read-group table and class tables) applied to
  the thinned reads. It also lowers HG002's errors overall, because HG002's stated qualities
  overstate its errors, which is why it removes fewer false SNPs than (d).
- **(c) fixed default**, two versions: *trio*, the correction pooled from HG003 and HG004 (the same
  instrument as HG002: the best case for a default); *all platforms*, per quality band the median of
  the GIAB, tomato and NovaSeq medians (a default "measured across many libraries").
- **(d) self-measured**: the correction measured on the shallow sample's own first pass, applied to
  its stated qualities. This is what was built.

**10 reads a position**

| | (a) | (b) oracle | (c) trio | (c) all platforms | (d) self |
|---|---:|---:|---:|---:|---:|
| false SNPs, every call | 3,687 | 3,065 | 2,739 | 2,831 | **2,694** |
| SNPs missed, every call | 8,159 | 8,093 | 8,150 | 8,150 | 8,152 |
| SNPs missed at 2,694 false SNPs | 8,440 | 8,198 | 8,188 | 8,231 | **8,152** |
| SNPs missed at 1,500 false SNPs | 13,069 | 11,880 | 11,541 | 11,549 | **11,301** |
| false indels, every call | 1,166 | 1,164 | 1,166 | 1,167 | 1,167 |
| indels missed, every call | 3,153 | 3,135 | 3,167 | 3,169 | 3,167 |

**3 reads a position**

| | (a) | (b) oracle | (c) trio | (c) all platforms | (d) self |
|---|---:|---:|---:|---:|---:|
| false SNPs, every call | 10,856 | 10,470 | 10,284 | 10,345 | **10,241** |
| SNPs missed, every call | 83,673 | 83,643 | 83,678 | 83,680 | 83,679 |
| SNPs missed at 10,241 false SNPs | 83,860 | 83,695 | 83,698 | 83,721 | **83,679** |
| false indels, every call | 2,142 | 2,143 | 2,141 | 2,143 | 2,141 |
| indels missed, every call | 15,563 | 15,540 | 15,568 | 15,569 | 15,570 |

**30 reads** (reference, every call): 629 false SNPs, 1,130 SNPs missed, 192 false indels, 347
indels missed.

- **At 10 reads** the self-measured correction removes 993 of 3,687 false SNPs (27 in 100) and
  misses 7 fewer true SNPs; at equal false SNPs it misses 288 fewer, and 1,768 fewer at 1,500.
- **At 3 reads** the gain is smaller: 615 fewer false SNPs (6 in 100), 181 fewer missed at equal
  false. At 3 reads most false SNPs are single misreads with no run behind them, and a true SNP is
  missed for lack of reads, which no error model changes.
- **The cost is in indels: 14 more missed at 10 reads** (3,153 to 3,167; 0.4%), 7 more at 3. Of
  the 15 indels missed at 10 reads with the correction and not without, 9 are one-base insertions
  or deletions in or beside a run of 4 or more identical bases (`tmp/rc/indel_fn_d_only.tsv`). The
  same cost was seen at 30x (6 more of 341, `context_errors_2026-12-11.md` §6).
- **The fixed defaults** come close to the sample's own correction on HG002 but do not beat it: at 10
  reads 45 and 137 more false SNPs, and 240 and 248 more SNPs missed at 1,500 false SNPs. The
  trio default was measured on HG002's own instrument. The all-platform default is, at quality
  20–24, within 30% of HG002's own correction, because NovaSeq and HiSeq happen to agree there
  (§4). On tomato's reads the same default would charge a base of quality 20–24 extending a run
  of 4–5 3.9 times its read group's error, against a measured 1.2. That was not run through pvc.

**The final build** (`4112d4fd`, no hooks) writes a VCF identical to arm (d)'s at 3 reads, all 133,225
records.

## 6. What was built

- **`recalibrate`** (`src/base_quality_recalibration/table.rs`): each run class's table is the read
  group's table times the class's correction, capped at ¾ as the table is. The correction comes from
  the read group's counts when its class has 100 or more mismatches, else from all the sample's
  read groups pooled, else there is none. When the read group's table is measured from the same
  counts, the class's table is its own measured table, exactly as before, so a deep sample with one
  read group gets the same qualities bit for bit.
- **`ReadGroupRecalibration::run_extension_measured_from`** says which counts each class used; the
  run log's line per class now names it.
- **Spec**: `base_quality_recalibration.md` gains §3.5 (the run class, which it did not describe),
  and §3.3 step 1, §4 and §5 say the correction applies below 15 reads.
- **Not changed**: the psp format. The class tables are still only in the log, as in the prototype.
- **Tests**: three new unit tests (a shallow sample charged the correction on its stated qualities,
  not the class's own measured error; a sparse read group taking the pooled correction; 960 sparse
  read groups sharing it). Full suite (`cargo test --lib --tests`, on rick): 5,666 passed, 0 failed.
  The cross-platform digests did not move: the two-sample fixture has no class with 100 mismatches.

## 7. Across the range of inputs

- **One sample**: everything comes from the sample's own first pass.
- **Thousands of samples**: each sample's correction is its own; nothing grows with the cohort.
- **3 reads a position**: measured, as above. **Below about 1 read**, or over a small panel, a class
  may have fewer than 100 mismatches over the first pass and is then not corrected; the sample keeps
  its stated qualities, as on `principled`.
- **300 reads**: the first pass caps a position at 30 reads; nothing changes from 30x.
- **Many read groups** (960 lanes of one sample): each lane too sparsely counted for its own table
  keeps its stated qualities and takes the run classes' correction from the sample's lanes pooled.
  If a sample mixes instruments, a sparse lane gets the pooled mixture; a lane with 100 mismatches
  in a class uses its own.
- **Other instruments**: each read group's correction is its own, which §4 shows is necessary.

## 8. For the owner

1. **Self-measured correction instead of a fixed default.** Recommended. A default would need one
   value per instrument and binning (§4), and the sample measures its own at 3 reads as well as at
   30 (§3). On HG002 the two do equally well at 3 reads; a default's failure would show only on
   another instrument.
2. **The pooled fallback for sparse read groups.** Recommended: within one instrument the
   correction varies by a factor of 1.03 to 1.35 between lanes. The alternative is no correction
   for a lane under 100 mismatches per class.
3. **The indel cost** (14 more missed at 10 reads, mostly one-base indels in homopolymers) is the
   same one `context-errors` found at 30x. Whether the class should leave out bases in a run whose
   length the read changes is open there and here.
4. **Write the class tables into the psp header** with the next format change, as
   `context-errors` recommended.
