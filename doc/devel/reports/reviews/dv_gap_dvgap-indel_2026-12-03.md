# Indels in tandem repeats: where pvc's extra errors against DeepVariant sit

*2026-12-03, agent `dvgap-indel`, branch `dvgap-indel` from main 576b51d1. One of three
independent agents working from `tmp/dv_gap/BRIEF.md`. Measured on the GIAB HG002 tandem-repeat
benchmark (`hg002_tr`, one sample, 148-base reads) at 10x and 30x, scored by RTG vcfeval with the
genotype required to match, as the benchmark suite scores it.*

## 1. Verdict

**No change closed any of the gap. Every idea measured here either moved errors from one column to
another or made them worse, and none is recommended for adoption.** What the work does settle is
*where* the gap is, and that changes where the next attempt should look:

- **Inside the tracts pvc's repeat model calls, pvc is already level with DeepVariant or ahead of
  it.** At 30x, on the 21,728 single-motif tracts, pvc makes 69 more false indels than DeepVariant
  but misses 174 fewer (§3.1).
- **At 30x, the gap is in long, impure repeats that pvc hands to its SNP/indel model**: satellites
  (repeats longer than 100 bases, called because the benchmark passes `--call-satellites`) and
  non-repeat-typed stretches longer than 100 bases. Those two places hold 319 more errors (false
  plus missed) than DeepVariant's 30x calls — more than the whole indel gap, which the tracts
  partly offset. DeepVariant reassembles reads locally there and pvc, by design, does not.
- **At 10x, the extra false indels inside the tracts are mostly heterozygotes called homozygous
  from two to four reads.** That is ordinary read sampling, not a model defect that could be
  isolated: the reads pvc counted at those sites really were nearly all of one allele, and
  DeepVariant, given the same reads, calls them heterozygous anyway (§3.3).

## 2. Reproduction

My own run of main reproduces the brief's numbers exactly (pvc built natively on the laptop,
4 threads, same command and catalog as the benchmark, vcfeval in the dev container, tract score
with the suite's `covering` readout):

| depth | SNP: F1; false / missed | indel: F1; false / missed | tracts right (of 7,584) |
|---|---|---|---|
| 30x | 0.6748; 961 / 10,821 | 0.8473; 1,312 / 2,133 | 6,798 |
| 10x | 0.5986; 1,104 / 12,883 | 0.7102; 1,742 / 4,426 | 5,574 |

The scripts are in `scripts/research/dv_gap_indel/` (`runscore.sh` runs and scores one setting;
`runfit.sh` the fitted arm). The tract list was remade with `pvc dev type-regions` from the
benchmark's own catalog, as `benchmarks/suite/bench/hg002_tr.py` makes it.

## 3. The error classes

### 3.1 By what kind of sequence the error sits in

Each indel error was placed in the region `pvc dev type-regions` gives it: a single-motif repeat
tract (`ssr_locus`), a cluster of nearby repeats called as one locus (`ssr_bundle`), a satellite,
or a stretch typed as ordinary sequence, split by its length. Counts are vcfeval's false calls and
missed truth variants, indels only (script `bycat.py`).

| region | 30x false: pvc / DV | 30x missed: pvc / DV | 10x false: pvc / DV | 10x missed: pvc / DV |
|---|---|---|---|---|
| single-motif tract | 480 / 411 | 644 / 818 | 925 / 645 | 2,215 / 2,440 |
| repeat cluster (bundle) | 167 / 172 | 303 / 314 | 261 / 213 | 718 / 651 |
| satellite | 223 / 145 | 258 / 212 | 183 / 129 | 331 / 293 |
| ordinary, ≤ 50 bases | 47 / 24 | 54 / 39 | 41 / 28 | 81 / 71 |
| ordinary, 51–100 bases | 44 / 32 | 66 / 51 | 52 / 47 | 147 / 123 |
| ordinary, > 100 bases | 356 / 246 | 797 / 712 | 282 / 193 | 923 / 841 |

**Where to look:** at 30x, the tract rows favour pvc (false plus missed: 1,124 against 1,229 on
single-motif tracts) and the satellite and long-ordinary rows hold almost all of what it loses
(+124 and +195). The long "ordinary" stretches are still tandem repeats — the benchmark's regions
are all repeats — but impure or compound ones the typing did not accept as a tract: AT-rich arrays
with interruptions, `TTTC`/`TTCC` mixtures, 150 to 1,100 bases long (examples in §5.3). In these,
pvc's satellite indel calls are right 162 times and wrong 223 times at 30x (DeepVariant 240 and 145).

### 3.2 By what was wrong with the call

Each false indel was compared with the truth over a window grown to cover every overlapping call
and truth record, as the net length each of the two haplotypes carries (script `haplen.py`).
"DV right" means DeepVariant has neither a false call nor a missed variant within five bases.

| what was wrong | 30x pvc (DV right) | 30x DV | 10x pvc (DV right) | 10x DV |
|---|---|---|---|---|
| truth has no length change there; call heterozygous | 308 (98) | 338 | 303 (101) | 342 |
| two-length mixtures the truth does not hold ("other") | 234 (52) | 131 | 217 (38) | 135 |
| heterozygote, one length right, the other wrong | 213 (54) | 155 | 155 (41) | 118 |
| truth ref, call carries a variant | 148 (50) | 127 | 124 (38) | 113 |
| truth two different ALT lengths, call homozygous for one | 105 (23) | 73 | 424 (49) | 182 |
| truth homozygous ALT, call adds a second ALT | 84 (31) | 47 | 62 (22) | 30 |
| truth heterozygous with REF, call homozygous ALT | 78 (35) | 58 | 301 (125) | 158 |
| lengths right, sequence or record split wrong | 75 (42) | 18 | 69 (33) | 18 |
| truth homozygous ALT, call heterozygous with REF | 72 (22) | 83 | 89 (31) | 159 |

**What to take from it:** at 30x no class holds more than about 100 of pvc's 290 extra false
indels, so there is no single defect behind them. At 10x one class stands out — heterozygotes
called homozygous, 725 of pvc's false indels against DeepVariant's 340 — and §3.3 is about it.
Many errors are shared: in about 7 of every 10 pvc false indels at 30x, DeepVariant is also wrong within
five bases.

Over the whole set, pvc's false indels where DeepVariant is right number 366 at 30x (173 at tracts,
193 elsewhere), and DeepVariant's where pvc is right number 240 (script `xcmp.py`). At 10x: 443
against 328.

### 3.3 At 10x: heterozygotes called homozygous

**The reads support the homozygous call.** At the 113 sites where the truth is heterozygous with
the reference, pvc called homozygous ALT and DeepVariant was right, the reads that crossed the
whole tract and matched a candidate exactly were 45 for the reference length and 365 for the ALT
— about 4 such reads a site, nearly all ALT (script `partial.py` over `--explain-loci`). DeepVariant's
own allele depths at the same sites are just as lopsided (`1,9`, `2,13`, `1,10`), and it calls
them heterozygous anyway. Over all 3,000 or so truth heterozygotes at tracts, pvc's exact-match
reads are 46% reference and 54% ALT, so there is no allele-specific read loss large enough to
explain these; the sites are the unlucky tail of sampling four reads from two haplotypes.

**The calls are over-confident, and it is not the prior.** pvc's homozygous-ALT tract calls at
10x with GQ below 10 are right 329 times in 770 (43%), where GQ 5–10 claims 70–90%; with GQ 10–19,
734 in 958 (77%) where 90–99% is claimed. Heterozygous calls are at or above their stated
confidence. But the genotype prior cannot move this: at a two-candidate tract the stated
concentration of 10 already gives a heterozygote 1.67 times a homozygote's prior, and no
concentration can raise that above 2, so even the limit flips only calls whose posterior is within
a few percent of even.

**Who loses what if it were tilted.** DeepVariant's 10x calls lean the other way: it calls
homozygous-ALT truth heterozygous 159 times to pvc's 89. Over the four zygosity classes of §3.2 together it
makes about 350 fewer errors than pvc at 10x (529 against 876), but tilting pvc toward heterozygotes at these GQs
would be fitting a threshold to this benchmark, and on an inbred cohort it is the wrong direction.

## 4. Ideas tried

All counts are indels unless stated; tracts are "right of 7,584". Baseline in §2.

| idea | 30x SNP F1; false / missed | 30x indel F1; false / missed | 30x tracts | 10x SNP F1; false / missed | 10x indel F1; false / missed | 10x tracts |
|---|---|---|---|---|---|---|
| baseline | 0.6748; 961 / 10,821 | 0.8473; 1,312 / 2,133 | 6,798 | 0.5986; 1,104 / 12,883 | 0.7102; 1,742 / 4,426 | 5,574 |
| A. tract candidates from one read | 0.6748; 968 / 10,807 | 0.8455; 1,370 / 2,119 | 6,806 | 0.5944; 1,314 / 12,866 | 0.7034; 2,211 / 4,238 | 5,628 |
| B. repeats to 150 bases in the repeat model | 0.6718; 938 / 10,923 | 0.8458; 1,253 / 2,209 | 6,798 | 0.5965; 1,073 / 12,954 | 0.7094; 1,691 / 4,466 | 5,574 |
| C. fitted arm (`estimate-parameters` on the sample) | 0.6735; 703 / 11,040 | 0.8441; 1,286 / 2,221 | 6,790 | 0.5891; 837 / 13,302 | 0.6942; 1,772 / 4,684 | 5,517 |
| D1. stated stutter 1% each way (shipped: 5%) | 0.6749; 966 / 10,812 | 0.8453; 1,371 / 2,123 | 6,792 | 0.5986; 1,109 / 12,879 | 0.7114; 1,772 / 4,386 | 5,612 |
| D2. stated stutter 8% each way | 0.6740; 962 / 10,844 | 0.8455; 1,316 / 2,165 | 6,776 | 0.5996; 1,103 / 12,858 | 0.7067; 1,749 / 4,481 | 5,526 |
| E. satellites left uncalled | 0.6602; 873 / 11,330 | 0.8482; 1,070 / 2,312 | 6,798 | 0.5888; 1,010 / 13,188 | 0.7114; 1,545 / 4,518 | 5,574 |

**A. Let one read put a length forward at a tract** (`PVC_EXP_SSR_FLOOR=1`; the tract path asks
for two reads today). Tested because 779 tract errors at 10x are a truth allele never offered as a
candidate. It offered some (54 more tracts right at 10x) but called single-read noise as
heterozygous: 469 more false indels at 10x for 188 fewer missed. **Rejected.**

**B. Send repeats up to 150 bases to the repeat model** (`--max-str-len 150
--max-str-bundle-len 150`, no code change). Tested because the gap sits in repeats over 100 bases.
59 fewer false indels at 30x but 76 more missed, and 102 more missed SNPs. With 148-base reads, a
repeat of over 100 bases is crossed by too few reads for the repeat model's length call.
**Rejected.**

**C. The fitted arm** (psps, `estimate-parameters` on the one sample, `call-from-psps`). Tested
because `--defaults` scores every tract under HipSTR's shipped stutter of 5% a whole repeat
shorter and 5% longer, while this sample's own fit gives 0.05% to 17% depending on period and
length (0.26% at an 8-base homopolymer, 4.6% at 16, 17% at 30; 0.05% for 6-base units). The fit
cut false SNPs by about a quarter at both depths, but missed more indels at both (88 at 30x, 258
at 10x). **Not a fix for this gap**; the false-SNP drop is for the SNP agent.

**D. Change only the stated stutter** (`PVC_EXP_DEFAULT_STUTTER`). Lower stutter calls more of the
minority lengths as a second allele (59 more false indels at 30x, 37 more tracts called
heterozygous when the truth is homozygous); higher stutter loses heterozygotes (32 more missed
indels at 30x, 55 more at 10x, and 48 fewer tracts right at 10x). The shipped 5% is close to the best flat value at 30x, and
neither direction is a net gain at both depths. A stutter that varies with period and length is
the principled version, but the fitted arm (C) already carries one and did not help indels.
**Rejected.**

**E. Leave satellites uncalled** (the shipped default; the benchmark turns them on). Indel F1
rises by 0.001 at both depths, SNP F1 falls by 0.015 and 0.010. The owner's 2026-10-30 choice for
GIAB stands. Listed only because it measures how little pvc's indel calls in satellites add.

**Also examined and dropped without a run:**

- *Spanning bias in the tract likelihood* (a long allele has fewer reads crossing it). pvc's
  censored term for partial reads already gives the per-read likelihood the right form, so there
  is no missing factor; the mild excess of "kept the shorter allele" among collapsed heterozygotes
  at 10x (340 against 287) is within what partial reads and sampling give.
- *Over-dispersed allele balance at heterozygotes.* Measured: 1.1–1.2 times binomial variance at
  30x. Too small to move calls made from four reads.
- *A QUAL or GQ cut*. Removing low-GQ homozygous tract calls at 10x removes as many right calls as
  wrong ones (329 right, 441 wrong below GQ 10), so F1 does not move.

## 5. What would close the gap, and what it costs

### 5.1 The 30x gap: long impure repeats

The 319 extra errors at 30x in satellites and long ordinary stretches are calls the SNP/indel model
makes over reads that cannot cross the repeat, where the mapper places length changes at different
offsets read by read. DeepVariant realigns reads to locally assembled haplotypes there; pvc's
design excludes reassembly on the generic path (settled earlier, `project_ng_no_reassembly_generic`).
**So this part of the gap is a design boundary, not a bug.** The options are the owner's: keep the
boundary and accept it, or open the reassembly question for long impure repeats only.

### 5.2 The 10x gap: heterozygotes from four reads

No model change measured here moves it. It would move with more informative reads per site, not a
different prior.

### 5.3 Examples of the long impure repeats

`chr6:67232714-67232881` (167 bases, `TATATAATATATATCTTTATATACAATATAT…`), `chr10:8268946-8270044`
(1,098 bases of interrupted `ATATATTATATATAATATATTTTG…`), `chr17:69645954-69646420` (satellite,
466 bases, `…GTATATATATATGTATATATATGTGT…`), `chr10:115527928-115528072` (satellite, `TCCTTCCTTCTCC…`).
Each carries five to seven pvc errors at 30x that DeepVariant does not make.

## 6. Cost and checks

Nothing is recommended, so there is nothing to check on rick. The experiment knobs (A and D) are
saved as `scripts/research/dv_gap_indel/experiment_knobs.patch` and are not in the branch's code.
The analysis scripts beside it read vcfeval's output directories and the benchmark data under
`tmp/dv_gap/data/`.
