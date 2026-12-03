# SNPs in and beside tandem repeats: pvc against DeepVariant (2026-12-03)

**What this is.** One of three independent attempts to close pvc's accuracy gap to DeepVariant on
GIAB's HG002 tandem-repeat benchmark (`tmp/dv_gap/BRIEF.md`). This one started from SNPs. It
classifies the SNP errors pvc makes and DeepVariant does not, finds the mechanism behind the
largest class it could explain, and fixes it in read preparation.

**Answer.**

- **The largest class pvc can be blamed for alone is reads placed one or more repeat units away
  from where they came from.** In a tandem array, a read from a haplotype with a copy of the unit
  more or fewer than the reference is often written by the aligner without the gap, its end lined
  up against the neighbouring copy. Where two copies differ, the read then shows the other copy's
  base as a mismatch. At pvc's false heterozygous SNPs with no truth variant, 31 in 100 of the
  reads showing the variant base fit the reference better with part of the read moved along by up
  to 60 bases; at true heterozygous SNPs, 4 in 100 do.
- **The fix caps the quality of the bases such a shift explains** — a base-alignment quality for
  this one kind of misalignment (`src/read/shift_check.rs`, called from read preparation). It does
  not move reads or invent indels.
- **Measured** (errors = false calls + missed, SNPs):

  | depth | pvc before | pvc after | DeepVariant | gap closed |
  |---|---|---|---|---|
  | 30x | 961 + 10,821 = 11,782 | 725 + 10,922 = 11,647 | 602 + 10,609 = 11,211 | 135 of 571 (24 in 100) |
  | 10x | 1,104 + 12,883 = 13,987 | 894 + 12,931 = 13,825 | 707 + 12,555 = 13,262 | 162 of 725 (22 in 100) |

  Indels improve too (30x: 1,312 + 2,133 → 1,275 + 2,128; 10x: 1,742 + 4,426 → 1,707 + 4,422).
  Tracts are unchanged but for one more period-2+ tract right at 30x (3,070 of 3,510). It costs
  about 7 in 100 more CPU time at 30x and no memory.
- **What it gives up**: 101 true SNPs at 30x and 48 at 10x are now missed, mostly in arrays where a
  real SNP makes one copy look like its neighbour and no read anchors outside the array.
  DeepVariant calls 67 of the 125 lost at 30x, at a median QUAL of 11.

Branch `dvgap-snp`, commit given in §8.

## 1. The benchmark and the reproduction

GIAB HG002 tandem-repeat benchmark v1.0.1: 50,000 regions, one sample, at 10x and 30x (the BAMs and
truth copied from rick to `tmp/dv_gap/data/`). Small variants are scored by RTG vcfeval inside the
regions with the genotype required to match; tracts by `benchmarks/lib/tract_qual_experiment.py`
with the covering readout, over tracts typed from the regions by `pvc dev type-regions`. pvc runs
`call-from-alignments --defaults --call-satellites --refine-genotypes off`, here with 4 threads.

The run from `main` (576b51d1, two documentation commits after 6e3ef365) reproduces the brief's
numbers exactly: SNPs 961 false / 10,821 missed at 30x and 1,104 / 12,883 at 10x; indels 1,312 /
2,133 and 1,742 / 4,426. The scripts are in the worktree's `tmp/` (`run_score.sh`, `summary.py`,
`an/*.py`) and are not committed.

**One thing about this benchmark shapes every number below.** At 30x, 9,792 of its 23,511 truth
SNPs are missed by both pvc and DeepVariant. Many sit in haplotypes so divergent from the reference
that no read is aligned there carrying them — for example the 60 truth SNPs in 200 bases from
chr16:54,680,899, where 1 read of 20 shows the truth's base at chr16:54,681,080. So F1 moves little: a change that removes 236
false calls at 30x moves SNP F1 from 0.6748 to 0.6770. The counts are the measure.

## 2. The SNP errors, by class

Each false SNP is classed by what the truth has at its position; each missed one by what pvc wrote
there. "Long indel near" is a truth indel of 10 bases or more within 10 bases of the site.

**False SNPs at 30x** (DeepVariant's own false SNPs beside them). Only single-base records are
counted, so the totals (956, 723, 598) sit a few below vcfeval's (961, 725, 602):

| class | pvc before | pvc after | DeepVariant |
|---|---|---|---|
| truth has nothing here, called heterozygous | 423 | 308 | 165 |
| truth homozygous, called heterozygous | 160 | 124 | 103 |
| a long indel beside it, called heterozygous | 142 | 81 | 65 |
| truth heterozygous, called homozygous | 84 | 80 | 105 |
| a long indel beside it, called homozygous | 60 | 53 | 61 |
| truth has nothing here, called homozygous | 33 | 32 | 59 |
| other | 54 | 45 | 40 |

At 10x the first row is 521 → 411 against DeepVariant's 181, and the second 144 → 119 against 115.

**Missed SNPs at 30x**: 8,621 of pvc's 10,821 have no pvc record at the position at all, and
DeepVariant misses 8,546 the same way. pvc misses 1,029 that DeepVariant finds and DeepVariant 813
that pvc finds. Of pvc's 1,029, 391 sit inside a pvc record that writes a longer allele, 87 under a
pvc SNP with the wrong genotype, and 551 under no pvc record; of those 551 only 141 are single SNPs
DeepVariant calls with the right genotype at the same position, the rest lying in clusters of
truth SNPs within the divergent haplotypes above. By region type, 247 of the 1,029 are in
satellites (DeepVariant's 813 have 143 there). **No missed-SNP class gave a mechanism to fix**: the
satellite misses are haplotypes with many SNPs that pvc writes as one longer allele and vcfeval
cannot match, which is the indel attempts' ground.

So the gap is mostly false calls: 359 more than DeepVariant at 30x before this change, 397 at 10x.

### 2.1 What the reads at the false SNPs look like

Over the false heterozygous SNPs with no truth variant, against true heterozygous SNPs (30x; up to
500 sites a class, every read at MAPQ 20 or more):

| | reads showing the variant at false SNPs | at true heterozygous SNPs |
|---|---|---|
| other mismatches in the read (median of the site means) | 6.4 edits | 2.0 edits |
| soft-clipped | 45 in 100 | 9 in 100 |
| variant base also found in a near-identical copy of its context within 120 bases | 42 in 100 sites | 5 in 100 sites |
| the read fits the reference better with part of it moved by up to 60 bases | 31 in 100 | 4 in 100 |

The third row says where the variant bases come from: in 42 of 100 false SNPs the variant base,
with 12 bases of context either side, is the reference base of a neighbouring repeat copy. In half
of those the truth has an indel within 300 bases whose length is a multiple of the distance to that
copy, so the false SNP is the footprint of a copy-number change in the array. The last row tests
the reads directly, and is what the fix uses.

The quality pvc gave these calls was low but not low enough: their median QUAL was 20 at 30x.
Raising the site-quality threshold alone removes about as many true SNPs as false ones below
QUAL 20 at 10x (388 false, 328 true), which is why the brief found it closes nothing.

## 3. The mechanism

An aligner charges a long gap far more than a few mismatches. In a tandem array, a read from a
haplotype carrying one copy of the unit fewer is therefore written without the deletion when the
read reaches only a few bases past it: the bases beyond the missing copy are lined up against the
next copy along. Wherever the two copies differ, the read shows the neighbouring copy's base. A
handful of such reads at a heterozygous deletion give a false heterozygous SNP at a variant fraction
of a fifth to a third. At a true homozygous SNP, reads shifted the other way show the reference
base and turn the call into a heterozygote. A read placed whole one unit off inside a long array
does the same, and its mapping quality cannot warn, because the alternative placement is in the
same locus.

pvc reads alleles off the CIGAR its input carries and charges each base the error its base quality
gives, so a misplaced base is charged as if it were a misread at Phred 35: the evidence for the
false SNP looks strong. DeepVariant and GATK both realign reads near suspected events, which is
where most of their advantage on this class comes from.

## 4. The change: a base-alignment quality for repeat-unit shifts

`src/read/shift_check.rs`, called for every read in read preparation after left-alignment
(`LeftAlignPreparer::prepare_read`, which `call-from-alignments`, `generate-psps` and contamination
estimation all use).

**In words.** For a read with at least one mismatch at base quality 10 or more, ask whether moving
one end of it — or the whole read — along the reference by 1 to 60 bases would explain its
mismatches better. "Better" is a likelihood ratio: each mismatch the move removes no longer needs a
misread, each it creates needs one. The moved alignment needs an indel at the split (or a different
placement), which has a prior. Together they give the probability that the base is misplaced, and
**each base the move turns from a mismatch into a match gets its quality capped at that
probability's Phred** — Li's base-alignment-quality idea (BAQ, 2011) applied to this one
misalignment. Nothing else about the read changes: no CIGAR is rewritten, no indel is invented, and
the read still counts for every other allele it shows.

**In symbols.** With `gain` the Phred sum over the moved bases of `(Q + 10 log10 3)` for each
mismatch removed minus the same for each created, maximised over the shift and the split,

    p(misplaced) = LR·π / (1 + LR·π),   LR = 10^(gain/10),   π = 10^(−60/10),

and each explained base's quality becomes `min(Q, −10 log10 p)`. A move explaining one Phred-35
mismatch (gain 40) caps the base at 20; one explaining two caps both near zero.

**The prior, Phred 60**, was chosen by measurement (§5); it is a named constant
(`SHIFT_PRIOR_PHRED`). The environment variable `PVC_SHIFT_PRIOR_PHRED` overrides it, `off`
switches the check off; that switch exists only to compare against the same build and should go
whichever way the check is decided.

**Cost.** A cheap pre-test skips every shift that cannot help: the base at a mismatch must match
the shifted reference and the read around it must fit there with at most 2 misfits in 8 bases each
side. Back to back on the 30x benchmark, 4 threads, a loaded laptop: 42.0 s user before, 44.8 s
after (about 7 in 100 more); peak memory 394 MB either way. The prototype without the pre-test cost
2.8 times as much; the two differ by 10 false and 10 missed SNPs at 30x.

## 5. Results

Every run at both depths, scored the same way. False / missed; tracts are right / truth-variant
tracts.

| prior (Phred) | 30x SNP | 30x indel | 10x SNP | 10x indel | tracts 30x (hp, p2+) | tracts 10x (hp, p2+) |
|---|---|---|---|---|---|---|
| off (main) | 961 / 10,821 | 1,312 / 2,133 | 1,104 / 12,883 | 1,742 / 4,426 | 3,729, 3,069 | 3,064, 2,510 |
| 20 | 596 / 11,024 | 1,259 / 2,137 | 762 / 13,051 | 1,692 / 4,427 | 3,729, 3,069 | 3,063, 2,509 |
| 40 | 624 / 11,016 | 1,262 / 2,138 | 795 / 13,018 | 1,695 / 4,427 | 3,729, 3,069 | 3,063, 2,509 |
| 50 | 671 / 10,983 | 1,274 / 2,137 | 847 / 12,979 | 1,701 / 4,424 | 3,729, 3,070 | 3,064, 2,510 |
| **60** | **725 / 10,922** | **1,275 / 2,128** | **894 / 12,931** | **1,707 / 4,422** | **3,729, 3,070** | **3,064, 2,510** |
| 80 | 801 / 10,889 | 1,288 / 2,129 | 953 / 12,929 | 1,724 / 4,423 | 3,729, 3,070 | 3,064, 2,510 |

(Rows 20, 40, 60 and 80 for SNPs were first measured without the pre-test; row 60 is shown with
it, the adopted form. Without it, 60 gave 715 / 10,932 and 882 / 12,937.)

Totals of SNP errors at prior 60 against main: −135 at 30x, −162 at 10x; at 20, −162 and −174, but
with twice the true SNPs lost (203 and 168). 60 keeps the most true calls of the priors that remove
most of the false ones. Indel errors fall by 34 to 49 at every prior from 20 to 60 (42 at 30x and
39 at 10x at 60): the false indels removed rest on the same misplaced reads.

**The true SNPs it loses** (125 at 30x go missing, 24 are newly found): 102 of the 125 have no pvc
record left; most are inside arrays where the real SNP makes one copy look like its neighbour and
the reads carrying it lie inside the array, so moving them along is as good a fit. DeepVariant
calls 67 of the 125, at a median QUAL of 11.

## 6. What else was tried

All of these were measured offline on the 30x and 10x calls (a toy genotyper over the allele counts
or the reads, weighted back to the full call set) before any code; none was worth building.

| idea | why it should help | measured | verdict |
|---|---|---|---|
| beta-binomial allele counts (errors correlated at a site) | 3 reference reads of 33 at a homozygote should not make a heterozygote | best setting (overdispersion 0.01): 38 more genotypes right at 30x, 184 fewer at 10x; larger settings worse at both | rejected: counts alone cannot tell an artifact from a skewed heterozygote |
| penalise the QUAL of SNPs whose variant base is a nearby copy's base | 42 in 100 false SNPs have it, 5 in 100 true | penalty 30: 105 false and 40 true calls removed at 30x, 146 and 54 at 10x | weaker than the read-level check, which it is a site-level shadow of |
| a mapping error rising with the read's mismatches and soft clips | variant reads at false SNPs carry 6.4 edits and are clipped 45 in 100 times | best form (2+ mismatches or a clip, error 0.05): 140 genotypes fixed for 51 broken at 30x, 266 for 197 at 10x | rejected: a learned-looking rule with no measure of misplacement behind it |
| fit "misplaced reads" as a two-Poisson mixture over each read's mismatch count | would make the previous rule self-calibrating | the second component is reads carrying real SNPs (5 in 100, 2 edits), not misplaced ones | not identifiable |
| extend a soft clip over the site when that explains its mismatches | variant reads near a clip are 10 to 18 times commoner at false SNPs | the extension pays for 2.6 in 100 variant reads at false SNPs | too rare to matter |
| forbid moving the whole read (an indel at a split only) | a misplacement and an indel deserve separate priors | forbidding whole-read moves changed no call at prior 60 | dropped |
| a higher site-quality threshold | false SNPs' median QUAL is 20 | below 20 removes 388 false and 328 true SNPs at 10x | the brief's finding; no change |

## 7. The range

The check is per read and per base. It needs no cohort and does not read depth: at one sample and
at thousands it does the same to each read. At low depth a capped read is a larger share of the
evidence, so a false SNP is removed and a real SNP lost with fewer reads; at 10x the trade measured
better than at 30x (210 false removed for 48 true lost, against 236 for 101). Below 10x it has not
been measured. Tomato's arrays and its 3x samples are the case to check: the error it models is a
property of the aligner and the array, not of the species.

Reads anywhere get the check, not only reads in repeats. Outside an array a moved read fits worse,
so the cap should never apply there; that is argued, not measured — this benchmark's reads all lie
in or beside repeats, and the whole-chr20 run listed in §8 is the measurement.

## 8. What to check before adopting, and where

- **Tests.** Four new unit tests in `read::shift_check`. The whole suite (`cargo test --lib
  --tests`) failed five tests before they were brought up to date, all for the expected reason; after the updates below, 5,394 pass and none fail:
  - two in `read::left_align` pin that a read with no indel fetches no reference and that
    qualities pass through unchanged; the check fetches a window for every read and may cap a
    quality, so those tests now build the preparer with `without_shift_check()`;
  - three in `cli::cross_platform_digests` pin the bytes of a synthetic cohort's fit and calls,
    and the cohort has a tract one sample shortens by a copy, so its misplaced read ends are
    capped. With the check off they pass unchanged; the six checksums are re-recorded on macOS
    only. **The module asks for `scripts/promote_ng_oracle.sh` on the real cohort before a
    re-record is accepted; that has not been run.**
- **On rick** (the owner decides when): the tomato oracle above; whole chr20 at 30x (SNPs outside
  repeats: the gap there is 806 errors against DeepVariant's 490, and this should not move them);
  the 100-region panel and the trio (no SNPs lost in easy regions); `stutter_sim` and the tract
  rows at every depth (the STR path reads the same capped qualities); `refine_sim` and tomato at
  about 3x (the low-depth end, and a cohort); and the full ladder 5x to 300x of this benchmark. At
  300x the check's CPU cost grows with the reads; it was 7 in 100 at 30x.
- **Branch** `dvgap-snp` in `../pop_var_caller-dvgap-snp`, from `main` 576b51d1. Not merged, not
  pushed.
