# Two reference reads in twenty: why a homozygous-alternative site is called heterozygous after recalibration, where those reads come from, and a fix (2026-12-11)

*Branch `het-balance` from `bq-into-principled` (`0ccfb2df`). Measured on HG002 at 30× from the
bq-recal run's psps (`d7f5125f`, fitted parameters re-labelled format 12, nothing else changed),
called with this branch's build on rick. The prototype arms were called over chromosomes 1 to 6
(1.69 million truth variants, about a third of the genome) and scored by vcfeval against GIAB
v4.2.1 inside its confident regions, genotype required to match. One sample, one depth: nothing
here was measured at 3× or 10×, or on a cohort.*

*The branch was not merged: its prototype was superseded by the per-read misplacement weight
(`read_weight_2026-12-11.md`). The prototype code is kept under the local tag `archive/het-balance`.*

## 1. Answer

**What decides the call.** The SNP/indel read likelihood
(`assemble_genotype_log_likelihood_row`, `src/calling/likelihood/generic.rs`) treats every read
as an independent draw from the sample's two copies, wrong only by a misread. Under `1/1`, each
good reference read must be a misread into that exact base, at about 1 in 5,000 to 1 in 10,000:
two of them cost 17 to 19 natural-log units. Under `0/1`, 20 reads cost 20 coin flips, 13.9 units.
So the likelihood favours the heterozygote by a few units, and the single-sample genotype prior
favours it by another 0.84. Before recalibration each read's error was multiplied by about 6, the
two misreads cost about 4 units less, and the two genotypes tied; the prior or the low-quality
reads then decided for `1/1`. **Nothing in the model can say "these two reads came from
somewhere else as a group".** The term meant for it (the mapping-quality contrast) fires only when
the minority reads map 13 or more units worse than the majority, and at these sites they map 5
worse (57 against 62).

**Where the reads come from: another copy of the sequence that the reference also holds, not
contamination and not an extra copy in HG002** (§3). The reference reads at the 694 sites carry
8 times as many other differences from the reference as the alternative reads beside them (0.65
against 0.08 a read), and at nearby positions where HG002 is homozygous for a non-reference allele
they show HG002's allele only 43 times in 100 (the alternative reads: 99 in 100). Half the sites lie
in low-mappability sequence (47 in 100, against 12 in 100 for correctly called homozygous sites with
a stray reference read). Depth is lower, not higher (21 reads against 28), and 2 of 694 sites overlap
GIAB's HG002 copy-number calls. A contaminant human genome would carry HG002-like alleles at most
common nearby variants and would not concentrate in low-mappability sequence.

**The fix that works on counts alone recovers most of the regression, but pays for it in true
heterozygotes** (§5). A site-level *stray copy* class — at about 1 position in 100, a share of the
reads comes from another copy, which shows the reference — fitted to HG002's own homozygous
sites, turns 39 of 100 hom-alt-called-het errors back (chromosomes 1–6, at least 10 reads: 753 →
599) and loses 97 true heterozygotes (64 → 161). SNPs missed at the base arm's false count: 11,026 →
10,981. The parameter fit's existing "mismapped positions" class, used as calling's second class,
is far worse: 14,300 true heterozygotes lost.

**The signal that separates the two is in each read, not in the counts** (§6). At the sites the
stray-copy class fixed, the minority reads carry 1.07 other differences each, share them at 48 in
100 sites, and have their mate elsewhere 21 times in 100; at the true heterozygotes it lost, the
minority reads carry 0.025 differences each, share none, and map as well as the majority. **The
recommended fix is per read: the read-misplacement probability pvc already computes at the walk
should enter the likelihood as the chance the read came from elsewhere (genotype-neutral), not as
a larger misread chance.** Today it raises the read's error, which a homozygote still pays for at a
third of the error per read, so a read pvc is sure is misplaced still argues for the heterozygote
(§2.3). That needs the psp to carry the misplacement mass separately from the base error; it is
not prototyped.

## 2. What decides the genotype at these sites

### 2.1 The formula

For one sample at an ordinary site, each genotype `g` gets

```text
log Lg(g) = Σ_o n_o · log[ own(o | g) ]        own(o | g) = Σ_b (k_b / 2) · e(o | b)
e(o | o) = 1 − ε,   e(o | b) = ε / 3  (b one substitution from o)
```

`ε` is the read's error: the larger of its base-quality error (after recalibration, the read
group's measured rate at that quality) and its mapping error `10^(−MAPQ/10)`, raised by the
read-misplacement term (`src/read/misplacement.rs`) where the read carries differences its sample
does not explain. Then the genotype prior is added (one sample: the fitted seed, which at these
sites gives `0/1` a log prior of −6.71 and `1/1` −7.55, so the heterozygote is 2.3 times as likely
before the reads), and the genotype with the larger sum is called.

Two terms could absorb the two reads and neither does here:

- **The mapping-quality contrast** (`mapping_contrast.rs`) treats a minority read as possibly
  placed from elsewhere when its mapping quality is far below the majority's. The minority reads
  map at 57 on average, the majority at 62 (§3); the contrast needs about 13 units.
- **Contamination** is not fitted at one sample (`[contamination]` absent from the parameters file).

### 2.2 Three real sites (`--explain-loci`, this branch, bq-recal's psps)

| site | reads ref / alt | ref reads: base quality, mapping quality | log L(0/1) | log L(1/1) | prior gap | call (GQ) | with the stray-copy class |
|---|---|---|---|---|---|---|---|
| chr1:814,476 | 2 / 20 | 34–35, 32 | −15.26 | −16.95 | 0.84 for 0/1 | 0/1 (11) | 1/1 (11): log L(1/1) −12.01 |
| chr1:3,605,568 | 2 / 26 | 35–36, 70 | −19.41 | −19.24 | 0.84 for 0/1 | 0/1 (5) | 1/1 (27): −12.34 |
| chr1:3,857,909 | 2 / 25 | 27–28, 70 | −20.13 | −24.00 | 0.84 for 0/1 | 0/1 (21) | 1/1 (7): −17.86 |

At the first site the two reference reads' error is set by their mapping quality, 32, so
`ε = 6.3 × 10⁻⁴` and each costs `ln(ε/3) = −8.47` under `1/1`: −16.95 in all. Under `0/1` each of
the 22 reads costs `ln ½`: −15.25. The heterozygote leads by 1.7 units in likelihood and 0.84 in
prior. Over all 254 of the 694 sites on chromosomes 1–6, the likelihood favours `0/1` by a median of
0.87 units (quartiles 3.11 for `0/1` and 0.32 for `1/1`): **most of these calls are near ties that
the reads cannot settle as the model stands**, and the prior's 0.84 tips them.

### 2.3 Why the misplacement term does not help

The misplacement term computes, per read, the chance it came from another copy, and adds it to the
read's error. But an error is charged as a misread: under `1/1` a reference read costs `ε/3`, under
`0/1` about `½`. Even at the cap of `ε = ½`, a reference read costs `ln(1/6) = −1.79` under `1/1`
and `ln(1/3) = −1.10` under `0/1`: **a read the model is sure is misplaced still favours the
heterozygote by 0.69 units.** A read from elsewhere should cost every genotype the same
(spec `read_likelihoods.md` §2.1, the third term; §10 defers exactly this, "a per-read mismapping
mixture ... not a larger error probability").

## 3. Where the reference reads come from

Reads re-read from the 30× CRAM at each site (`tmp/fp30/site_reads.py`): pvc's read filter
(mapping quality 20 or more, primary, not duplicate, mismatches at most 10 in 100); *other
differences* are mismatches at base quality 20 or more and indels, at positions that are not GIAB
truth variants. Compared groups: the 694 sites (670 biallelic SNPs, 581 with a minority read);
1,500 GIAB homozygous-alternative SNPs correctly called `1/1` that have at least one reference read
(from chromosomes 15 and 16 only — a sampling slip, kept because it changes no conclusion); the
1,444 true SNPs bq-recal gained; 1,500 true heterozygotes called correctly with the alternative on at
most 25 in 100 of at least 12 reads.

| | the 694 | hom-alt called right, with a ref read | 1,444 gained true SNPs | true hets, alt ≤ 25 in 100 |
|---|---:|---:|---:|---:|
| minority share (median) | 0.15 | 0.04 | 0.29 | 0.22 |
| depth, all mapping qualities (median) | 21 | 28 | 24 | 24 |
| other differences per minority read / majority read | 0.65 / 0.08 | 0.67 / 0.05 | 0.11 / 0.10 | 0.05 / 0.06 |
| minority reads with 3 or more other differences | 7.3 in 100 | 8.2 | 0.5 | 0.1 |
| sites whose minority reads share a difference (≥ 2 minority reads) | 29 in 100 | 23 | 5 | 1 |
| at nearby truth hom-alt positions, minority reads showing HG002's allele | 292 / 683 = 0.43 | 0.69 | 0.99 | 1.00 |
| minority reads soft-clipped / majority | 35 / 12 in 100 | 28 / 7 | 16 / 11 | 7 / 4 |
| minority reads whose mate maps elsewhere / majority | 6.8 / 2.0 in 100 | 6.7 / 1.6 | 3.0 / 2.7 | 2.4 / 1.5 |
| mapping quality, minority / majority | 57 / 62 | 64 / 69 | 68 / 68 | 68 / 68 |
| mean base quality, minority / majority | 21 / 32 | 16 / 34 | 27 / 32 | 35 / 35 |
| GIAB low mappability | 47 in 100 | 12 | 24 | 22 |
| GIAB segmental duplications | 18 in 100 | 8 | 10 | 9 |
| GIAB tandem repeats and homopolymers | 22 in 100 | 8 | 12 | 6 |
| GIAB all difficult regions | 71 in 100 | 26 | 43 | 34 |
| HG002 copy-number and SV regions (v4.2.1) | 2 of 694 | 0 | 24 | 25 |
| truth het / hom-alt variants within 2 kb (median) | 1 / 9 | 1 / 6 | 8 / 1 | 9 / 1 |
| sites with another false call of this run within 2 kb | 35 in 100 | 6 | 13 | 7 |

**Where to look:** the "nearby hom-alt positions" row and the "other differences" row. The
reference reads at the 694 sites are not HG002's own haplotypes: where HG002 carries a
non-reference allele on both copies nearby, they show the reference more often than not, and they
carry their own differences. At true heterozygotes the minority reads show HG002's allele every
time and carry no more differences than the majority.

Split by what the minority reads show at nearby hom-alt positions (202 sites have such a position
covered):

| minority reads at nearby hom-alt positions | sites | other differences a read | base quality | soft-clipped | sites sharing a difference |
|---|---:|---:|---:|---:|---:|
| never HG002's allele (a foreign haplotype) | 93 | 1.10 | 32 | 14 in 100 | 45 in 100 |
| always HG002's allele | 90 | 0.37 | 16 | 45 in 100 | 18 in 100 |
| some of each | 19 | 1.06 | 27 | 25 in 100 | 50 in 100 |

**The owner's hypotheses, judged:**

1. **Contamination — not supported.** HG002 has no contamination fit (one sample, no panel). A
   contaminant's reads would show HG002's common alleles at nearby hom-alt positions about as often
   as HG002's own reads do (they are mostly common variants: 9 within 2 kb), would carry about one
   population difference per 1,000 bases (0.15 a read, not 1.1), and would not concentrate in
   low-mappability sequence (47 in 100 against 12) or beside other false calls (35 in 100 against 6).
2. **A hidden duplication (an extra copy in HG002, absent from the reference) — weakly supported at
   most.** Depth at the sites is lower than at control sites (21 against 28 reads), 0.3 in 100 sites
   reach 1.6 times the expected depth, and 2 of 694 overlap GIAB's HG002 copy-number calls. The
   parameter fit's duplicated share is 7 in 10,000 positions.
3. **Found in the data: reads from a copy the reference also holds elsewhere, which align here
   because they resemble the reference.** This is the strongest explanation for the high-quality
   minority reads (the 93 foreign-haplotype sites and most of the 379 without a nearby check):
   low mappability, a third haplotype with its own differences, the reference allele at HG002's
   neighbouring homozygous variants, more mates placed elsewhere. HG002 is homozygous for a
   haplotype that differs from the reference here (9 hom-alt variants within 2 kb, against 6 at
   control sites), so reads from the other copy match the reference better than HG002's own reads
   do and are not mapped away.
4. **Found in the data: misaligned read ends.** At 90 of the 202 checked sites the minority reads
   carry HG002's alleles nearby and differ only here; their bases are poor (mean quality 16) and 45
   in 100 are soft-clipped. These are mostly misreads or alignment edges; they are the low-quality
   third of the reference reads (the 694 sites' reference reads hold quality 5 to 7 in 28 in 100 of
   cases) and do not decide calls by themselves.

## 4. What the counts alone can say

Truth genotype against bq-recal's call at every GIAB-confident biallelic SNP of the whole genome,
by the number of reference reads `k` among at least 10 (`tmp/fp30/confusion.py`):

| `k` | truth hom-alt: called het / called hom-alt | truth het: called het / called hom-alt |
|---:|---|---|
| 1 | 75 / 34,240 | 55 / 62 |
| 2 | 278 / 2,518 | 420 / 20 |
| 3 | 286 / 677 | 1,466 / 11 |
| 4 | 270 / 238 | 4,261 / 1 |
| 5 or more | 1,091 / 160 | 2,018,580 / 0 |

**At two reference reads among ten or more, 1 site in 7 is a true heterozygote (440 of 3,236); at
three, more than half are (1,477 of 2,440).** A rule on counts alone that called every `k = 2` site
`1/1` would make 440 errors where bq-recal makes 298. The errors that remain are not a missing
over-dispersion term alone: the model needs to know which minority reads look foreign.

The same truth set, fitted (`tmp/fp30/minority_counts.py`, expectation–maximisation over 1.28 million
GIAB hom-alt SNPs with 10 to 80 reads): reference reads at an ordinary hom-alt site 8.5 in 10,000;
**a stray copy at 9.3 in 1,000 sites**, supplying 3 in 100 of the reads (weight 0.42), 5 (0.34), 8
(0.10) or 25 (0.14). This beats one flat rate by 55,000 log-likelihood units. The SNP/indel
parameter fit already finds a class of the same size on its own: `mismapped_share` 0.0107 at a
read error of 0.056 (`[snp_indel_fit]` of the same run). The stray-reads branch measured HG002 the
same way on 2026-12-07 (3.5 in 1,000 sites, share 0.14; `stray_reads_2026-12-07.md` §3).

## 5. Prototypes measured

Two switches in `src/calling/likelihood/mismapped_positions.rs`, used by the row assembly; unset,
the row is unchanged to the bit (tested):

- **`PVC_STRAY_COPY=π;f:w,...`** — the stray copy:
  `L(g) = (1 − π)·Π_o B(o|g)^n + π·Σ_j w_j·Π_o [(1 − f_j)·B(o|g) + f_j·u(o)]^n`, with `B` the
  ordinary bracket and `u(o) = 1` for the reference allele, 0 otherwise. At one sample a stray copy
  shows the reference, as the stray-reads branch decided; in a cohort it should show the other
  samples' frequency (not built).
- **`PVC_MISMAPPED_POSITIONS=w,e`** — the parameter fit's own class: every read's error raised by
  `e` at a share `w` of positions, spread like a misread.

Chromosomes 1–6, SNPs (`tmp/fp30/compare_arms.py`; base = this branch, switches unset):

| arm | false SNPs (unthresholded) | SNPs missed | missed at the base arm's 6,274 false |
|---|---:|---:|---:|
| base | 6,274 | 11,026 | 11,026 |
| stray copy, shares to 0.25 (fitted: π 0.0093) | 6,252 | 10,981 | **10,981** |
| stray copy, shares to 0.12 (fitted: π 0.0089) | 6,252 | 10,990 | 10,990 |
| the fit's mismapped class (0.0107, 0.056) | 3,619 | 25,488 | 25,488 (never reaches 6,274) |

Genotypes at truth SNPs with at least 10 reads, truth hom-alt called het / truth het called hom-alt
(and main's calls, from its own psps, for reference):

| `k` ref reads | base | main | stray to 0.25 | stray to 0.12 |
|---:|---|---|---|---|
| 1 | 28 / 42 | 9 / 49 | 23 / 47 | 23 / 47 |
| 2 | 100 / 13 | 49 / 23 | 61 / 33 | 58 / 37 |
| 3 | 107 / 8 | 74 / 15 | 68 / 30 | 65 / 40 |
| 4 | 125 / 1 | 93 / 5 | 93 / 11 | 89 / 21 |
| 5 or more | 393 / 0 | 340 / 6 | 354 / 40 | 350 / 43 |
| **all** | **753 / 64** | **565 / 98** | **599 / 161** | **585 / 188** |

- **The stray copy fixes 154 hom-alt errors for 97 lost heterozygotes**, and closes 82 in 100 of the
  gap to main on these errors (753 → 599 against main's 565). Below 10 reads it changed nothing.
- **The 694 sites** (254 on chromosomes 1–6): 86 become `1/1`, 136 stay `0/1`; the likelihood gap
  moves from a median 0.87 for `0/1` to 0.62 for `1/1`.
- **True heterozygotes keep their calls but lose confidence**: at the 1,500 low-share hets the
  likelihood lead of `0/1` over `1/1` falls from a median 155 units to 17; at the 1,444 gained true
  SNPs from 121 to 15. The low-share set keeps every call (583 of 585 `0/1` in both arms); of the
  gained true SNPs, 555 of 592 stay `0/1` against 569 in the base arm. A stray copy supplying a
  quarter of the reads is the nearest the class comes to a heterozygote, and at 40 true
  heterozygotes with five or more reference reads it was nearer.
- **Capping the shares at 0.12 does not protect heterozygotes; it moves the loss to fewer reference
  reads**: 168 errors fixed for 124 heterozygotes lost, the losses now at 2 to 4 reference reads
  (37, 40 and 21) and still 43 at five or more. Refitted with the cap, the stray copy puts 38 in 100
  of its weight on 0.12, the largest share it was offered.
- **The parameter fit's class must not be used this way**: it explains a heterozygote's minority
  reads as errors as readily as stray reference reads, and 90 of the 585 low-share heterozygotes
  become `0/0`.
- **Cost**: calling chromosomes 1–6 took 6 min 47 s (base) and 6 min 58 s (stray copy, 4 shares).

## 6. The signal that separates fixed from lost

Read features at the sites the stray copy changed (chromosomes 1–6, at least 10 reads):

| | 145 truth hom-alt fixed | 87 true heterozygotes lost |
|---|---:|---:|
| minority share (median) | 0.12 | 0.14 |
| other differences per minority read | **1.07** | **0.025** |
| minority reads with 3 or more other differences | 15 in 100 | 0 |
| sites whose minority reads share a difference | 48 in 100 | 0 |
| sites whose minority reads carry no other difference at all | 32 in 100 | 90 in 100 |
| minority reads whose mate maps elsewhere | 21 in 100 | 2 in 100 |
| minority mapping quality / majority | 53 / 63 | 69 / 69 |
| at nearby truth hom-alt positions, minority reads showing HG002's allele | 70 / 241 | 10 / 10 |

**The counts cannot tell these two groups apart (shares 0.12 and 0.14); the reads can.** Each read
already carries what separates them: its other differences (which pvc's misplacement term counts),
its mate's placement and its mapping quality.

## 7. Proposed fix

**A read placed from elsewhere is genotype-neutral, with a per-read probability, and that
probability is the one pvc already computes.**

```text
log Lg(g) = Σ_reads log[ (1 − m_r) · own(r | g, ε_r) + m_r · u(r) ]
```

- `m_r` is the read's misplacement probability (`read::misplacement`: mapping quality as the prior,
  updated by the read's differences its sample does not explain), **removed from `ε_r`**, which goes
  back to the base error and the mapping error.
- `u(r)` is what a read from elsewhere shows: at one sample the reference (§3 shows these reads
  resemble it); in a cohort the other samples' frequency, which is the contamination term's own
  `q(o)` and what the stray-reads branch built.
- **Why it is principled**: it is spec `read_likelihoods.md` §2.1's third term with a per-read
  weight, which §10 names as the right treatment and defers; it charges a misplaced read nothing for
  any genotype, where today it is a misread that favours the heterozygote; and every number in it is
  already measured from the read, so nothing is tuned on HG002.
- **What it needs**: the psp must carry the misplacement mass beside `q_sum` — for example a summed
  `log(1 − m)` and a count of reads with `m` above a half per observation — because folding it into
  `q_sum` is what loses it. That is a psp format change, and the pooling contract (spec §2.3) must be
  re-stated for it: reads pooled into one observation would share one `m` (their mean), as
  mapping quality already does for the contrast.
- **What `m` should also count**: today it counts a read's mismatches against the reference that
  its sample's columns do not call. A read showing the *reference* where its sample's column calls a
  homozygous variant disagrees with the sample just as much, and is not counted; at the 694 sites
  that is the commoner signal (the minority reads show the reference at 391 of 683 such
  positions, §3). Counting both is the same column test read the other way.
- **The site-level stray copy (§5) as a complement**, if the owner wants the counts to carry some of
  it: fitted by `estimate-parameters` at the sample's non-reference positions (the joint fit already
  sums over those). Alone it fixes about 3 errors for every 2 heterozygotes it loses, capped or not.

**The range.**

- *One sample*: both terms work from the sample's own reads; `u` is the reference.
- *A thousand samples*: the per-read term is per read, linear in the cohort; `u` becomes the other
  samples' frequency. A site-level class should be mixed per position across the cohort (as
  em-next2's noisy class was, `95a1279f`), not per sample.
- *Three reads*: a read with an unexplained difference at 3× is rarely confirmed or refuted by its
  column, so `m` stays near the mapping prior and the term is almost inert; the prior decides, as
  today. Below 10 reads the stray copy changed no genotype on chromosomes 1–6.
- *Hundreds of reads*: per-read weights scale with the reads; a site-level class with a fixed share
  grid is the risk at high depth, because a heterozygote with a quarter of its reads on one allele
  looks like a stray copy at 0.25 (40 such losses at 30×).

## 8. For the owner to decide

1. **Build the per-read term (§7)?** Recommended. It is the change the measurements point to, it
   costs a psp format change and a re-statement of the pooling contract, and it should be measured
   at 3×, 10× and 30× on HG002 and on tomato's homozygous blocks before adoption.
2. **Keep the site-level stray copy as a switch only.** On HG002 30× it fixes 154 errors for 97 lost
   heterozygotes over a third of the genome, and it costs every true heterozygote most of its
   confidence (median lead 155 → 17 units). Not recommended as a default.
3. **Do not hand the parameter fit's mismapped class to calling** in its symmetric form (14,300
   heterozygotes lost on chromosomes 1–6).

## 9. Files

- Prototype: `src/calling/likelihood/mismapped_positions.rs`, `src/calling/likelihood/generic.rs`
  (`assemble_row_with_mismapped_positions` and two tests). Tests: `cargo test --lib --
  mismapped_positions stray_copy` (6 pass). The full suite was not run.
- Scripts (worktree `tmp/fp30/`): `site_reads.py` (read features from the CRAM), `summarise.py`,
  `classes.py`, `zero.py`, `depth.py`, `strata.py`, `minority_counts.py`, `confusion.py`,
  `compare_arms.py`, `explain_gaps.py`, `flipped.py`.
- Runs on rick, `~/het-balance-work/`: `s_base`, `s_stray`, `s_stray12`, `s_fitclass` (calls,
  `--explain-loci` output at 5,112 sites, vcfeval), `base_chr1`/`stray_chr1`, `fitted30.v12.toml`.
