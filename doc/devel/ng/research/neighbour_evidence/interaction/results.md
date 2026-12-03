# Contamination, inbreeding and refinement: results of the grid

The grid of [plan.md](plan.md) §3, run on rick 2026-12-01/02 with pvc at main c72e8e66 (branch
`refine-interaction`). Every cohort has 100 simulated samples on a 4 Mb genome; every number below
is a count over all 100 samples at the truth's biallelic SNPs, from `score.py` and
`aggregate.py`. Full tables: [results/agg_snp.tsv](results/agg_snp.tsv),
[results/agg_indel.tsv](results/agg_indel.tsv); the condensed view
[results/pivot_snp.txt](results/pivot_snp.txt) shows, per cohort and call set, *wrong genotypes
(with and without reads) / genotypes left uncalled in samples with no read over the site*.

Call sets: `default` is pvc as shipped (contamination off), `.off`/`.on` refinement off/on;
`batches` fits contamination with every sample in one batch; `truef` replaces each fitted F with
the sample's realised homozygote excess (floored at 0); `truecontam` replaces each fitted
contamination share with the truth; `beagle` is Beagle 4.1 from pvc's refinement-off PL; `stitch`
is STITCH 1.8.5 at pvc's SNP sites, which leaves a genotype uncalled below a 0.9 posterior.

**A defect found on the way:** the first contaminated cohorts were built with `samtools merge`
without `-c`, which renamed the foreign reads' read group, so pvc saw clean samples. Fixed in
`cohort.sh` (`merge -c -p`); the cohorts were rebuilt. The broken copies are on rick in
`~/pvc_interaction/broken_rg/`.

## 1. Contamination detection

10 samples contaminated at 5% and 10 at 2%, in outbred, inbred-line and lines-with-hybrids cohorts:

- **15×:** all 20 found, the 5% ones fitted at 3–6% and the 2% ones at 0.7–2.6%; no clean sample
  above 0.5%.
- **2×:** all 20 fitted at exactly 0.

## 2. Contamination not fitted (the default) costs genotypes

Wrong SNP genotypes after refinement:

| cohort | clean | contaminated, default | batches | true shares |
|---|---:|---:|---:|---:|
| lines 15× | 4 | 434 | 29 | 26 |
| lines + hybrids 15× | 6 | 437 | 28 | 25 |
| outbred 15× | 67 | 274 | 105 | 109 |
| lines 2× | 323 | 705 | 705 | 357 |
| lines + hybrids 2× | 384 | 855 | 855 | 476 |
| outbred 2× | 7,196 | 7,658 | 7,658 | 7,586 |

At 2× the fit finds nothing, so `batches` equals `default`; the true shares recover most of the loss,
so the loss is detection's, not calling's.

## 3. False contamination: only the F2

With batches declared, no sample of any clean cohort is fitted above 0.5% except in the F2, where
the most heterozygous plants are fitted as contaminated:

- 2×: 18 of 98 plants at 11–48%; wrong genotypes 568 → 830.
- 15×: 5 plants at the 0.5 bound, exactly the five with the lowest true F (−0.59 to −0.77);
  wrong genotypes 29 → 598.

The F1 hybrids of `lines_hyb` (true F about 0 against a cohort of lines) were never flagged.

## 4. A wrong F barely matters

`truef` makes no cohort clearly better: the largest gain is 10% (lines + hybrids 1×, 650 → 586
wrong genotypes), and it is as often worse, by up to a quarter (self90 2×, 458 → 532; lines +
hybrids 5×, 80 → 101). The fitted F may absorb other model errors that the true F does not. The F
fit's errors are not where the losses come from.

## 5. Refinement against Beagle and STITCH

Wrong SNP genotypes / uncalled without reads:

| cohort | pvc refined | Beagle | STITCH |
|---|---|---|---|
| lines 1× | 488 / 3,373 | 6,992 / 679 | 930 / 1,244 |
| lines 2× | 323 / 527 | 1,886 / 127 | 569 / 350 |
| lines 5× | 76 / 27 | 329 / 5 | 488 / 14 |
| self90 2× | 458 / 662 | 1,789 / 156 | 1,415 / 471 |
| self50 2× | 1,312 / 1,422 | 2,515 / 189 | 2,703 / 1,157 |
| self50 5× | 510 / 65 | 482 / 10 | 839 / 84 |
| hybrids among lines 2× (hybrids only) | 59 / 4 | 119 / 49 | 529 / 148 |
| F2 1× | 1,399 / 12,495 | 5,320 / 1,710 | 611 / 2,706 |
| F2 2× | 568 / 2,746 | 709 / 672 | 294 / 859 |
| F2 5× | 292 / 145 | 235 / 44 | 219 / 53 |
| outbred 1× | 10,923 / 20,685 | 24,374 / 2,225 | 12,129 / 13,009 |
| outbred 2× | 7,196 / 6,464 | 7,320 / 277 | 5,798 / 4,029 |
| outbred 5× | 1,471 / 256 | 840 / 7 | 1,420 / 195 |
| outbred 15× | 67 / 5 | 51 / 0 | 110 / 5 |

- At F ≥ 0.5 and 1–5×, pvc makes the fewest errors; Beagle's are mostly true homozygous-alternative
  genotypes called otherwise (1,418 of them in lines at 2×): it assumes Hardy–Weinberg proportions.
- A genotype left uncalled is not a loss: with too little information, no call is better than a
  wrong one. Where pvc leaves more uncalled and makes fewer or as many errors, it is a different
  trade-off, not a gap. At outbred 2×, Beagle fills about 6,200 more no-read genotypes than pvc,
  about 4,500 of them right and 1,700 wrong.
- The real gaps are where another tool is better on both counts, fewer wrong and no more uncalled:
  STITCH at outbred 2× (5,798 / 4,029 against 7,196 / 6,464), Beagle at outbred 5× (840 / 7
  against 1,471 / 256), and STITCH (K=2, the two parents) in the F2 at 1–2×.
- Indels ([results/pivot_indel.txt](results/pivot_indel.txt)): small differences everywhere;
  STITCH does not call indels.

## 6. Follow-up

- Prototype contamination fit that lets a sample's own heterozygosity rise above its F (branch
  `contam-free-het`): `hetfree.sh`, running on 9 cohorts (`grid_hetfree.txt` on rick).
- Why refinement trails Beagle and STITCH on outbred and F2 cohorts: separate investigation.
