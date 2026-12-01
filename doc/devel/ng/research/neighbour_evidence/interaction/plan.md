# Contamination, inbreeding and refinement: a systematic test

Started 2026-12-01, branch `refine-interaction`, from main c72e8e66.

## 1. What this is for

Three parts of pvc can pull on each other:

- **Inbreeding coefficient (F).** `estimate-parameters` fits one per sample: how much more
  homozygous the sample is than the cohort's allele frequencies predict. The calling prior uses
  it, and refinement uses it as the share of the sample's genome in autozygous runs. The fit
  cannot go below 0.
- **Contamination.** Off by default. With `--sequencing-batches FILE` it is fitted per read group,
  after F and conditional on it, as the share of a sample's reads that come from the rest of its
  batch. Calling then explains that share of each sample's reads as the batch's alleles.
- **Refinement** (`--refine-genotypes on`). It re-reads each genotype from its likelihoods (PL),
  its posterior under calling's prior (GP), and the haplotypes of other samples, with the sample's
  F as its autozygous share. It does not read contamination; that reaches it through PL and GP.

The suspected couplings, each to be confirmed or ruled out:

1. **Excess heterozygosity becomes contamination.** An F1 hybrid or an F2 plant is more
   heterozygous than the cohort's frequencies predict, which means an F below 0. The F fit floors
   it at 0, so if contamination is fitted, the extra heterozygotes are read as reads from another
   sample. The calls then lose heterozygotes. This was measured at 0.28–0.42 on F2 plants at 1×.
2. **High F makes heterozygote reads look like contamination.** The contamination fit's prior for
   the sample's own genotype uses its F. At F near 1 a heterozygote is improbable, so its minority
   reads can be taken as contamination.
3. **Contamination that is present but not fitted** (the default) makes false heterozygotes.
   Stray reads also lower the sample's fitted F, which raises the heterozygote prior further.
   Refinement then copies those false heterozygotes into the templates other samples are read
   from.
4. **A wrong F in refinement.** Refinement takes the fitted F as the share of genome in runs. A
   low-depth F error moves both the calling prior and the refinement walk.

## 2. What was learnt before building the grid

**Most of the "F is inflated in an outbred cohort" finding is real homozygosity, not a fitting
error.** The 400-sample outbred cohort of `refine_sim` (rick, results at eb5a9367) has fitted F up
to 0.37 at every depth, 30× included. But each sample's *true* homozygote excess, computed from its
true genotypes against the cohort's true allele frequencies, ranges from −0.25 to +0.29. The 4 Mb
genome at 1 cM/Mb holds few independent genealogies, so samples differ genuinely. Against that
truth:

| depth | fitted F off by more than 0.1 (of 100) | correlation, fitted vs true |
|---|---:|---:|
| 30× | 4 | 0.74 |
| 10× | 4 | 0.71 |
| 5× | 3 | 0.74 |
| 2× | 10 | 0.57 |

In the selfing cohort (F 0.9) the fit is off by more than 0.1 in at most 2 of 100 at every depth
(correlation 0.92–0.98). About half the outbred samples are truly below 0, which the fit cannot
represent.

**Consequence for this test:** the truth F of a sample is its realised homozygote excess
(computed by `truth_f.py`), never the simulation's nominal F.

## 3. The grid

Every cohort has 100 samples over the same simulated 4 Mb genome as `refine_sim` (4 contigs; SNPs,
indels, STR segments and bundles). Each population is simulated once at 30× and **downsampled** to
each depth, so the depths share genotypes and differ only in reads.

### 3.1 Populations

| name | how it is drawn | true F |
|---|---|---|
| `out` | msprime, outbred | around 0 (−0.25 to +0.3 by sample) |
| `self50` | msprime with selfing, F 0.5 | around 0.5 |
| `self90` | msprime with selfing, F 0.9 | around 0.9 |
| `lines` | msprime with selfing, F 0.98: inbred lines, tomato-like | around 0.98 |
| `lines_hyb` | `lines`, with the last 10 samples F1 hybrids of two lines (new simulator setting `hybrids`) | 0.98 for lines; far below 0 for hybrids |
| `f2` | two inbred parents and 98 F2 plants, one crossover a contig a meiosis | parents 1; F2 plants below 0 |

### 3.2 Depths

Every sample of a cohort at the same depth: **1×, 2×, 5×, 15×**. Mixed-depth cohorts are already
covered by `refine_sim` (400 samples, 100 each at 30/10/5/2×).

### 3.3 Contamination

Built for `out`, `lines` and `lines_hyb` at 2× and 15×: 10 samples get 5% of their reads from
another sample of the cohort, and 10 more get 2%. The reads are mixed before calling, so the
contaminant reads carry their own errors and read structure. The other cohorts are clean.

That is 24 clean cohorts and 6 contaminated ones.

### 3.4 Arms on each cohort

| arm | parameters | calls |
|---|---|---|
| default | `estimate-parameters` as shipped (contamination off) | refinement off and on |
| batches | with `--sequencing-batches`, every sample in one batch | off and on |
| true F | the default fit with each sample's F replaced by its truth (floored at 0, capped 0.99) | off and on |
| true contamination | the batches fit with each read group's share replaced by its truth | off and on |
| Beagle 4.1 | imputes and phases from the PL of pvc's default call with refinement off | — |
| STITCH | imputes from the reads at the SNP sites of pvc's default call | — |

The batches arm runs on every 2× and 15× cohort, clean ones included, so that false contamination
is measured where the truth is 0. The true-F arm runs wherever the fitted F is off by more than 0.1
in any sample. The true-contamination arm runs on the contaminated cohorts only.

Beagle gets pvc's likelihoods rather than GATK's so that it and pvc's refinement start from the
same evidence; then the comparison is between the two imputation methods alone.

## 4. What is measured

For each call set, counted over every sample at the truth's biallelic SNPs and indels, split by
whether the sample has any read over the site:

- **true heterozygotes**: called right, called homozygous, not called;
- **true homozygous alternative**: right, wrong, not called;
- **true homozygous reference called variant** (false variant genotypes);

and by sample group where the cohort has one (hybrids against lines; contaminated against clean).

For each fit: fitted F against true F per sample; fitted contamination against true per read group.

## 5. Phases

1. **Build and run the grid** with the default arm and the two competitors. Report where pvc falls
   behind Beagle or STITCH, and where refinement makes genotypes worse than calling alone.
2. **The other arms**: batches, true F, true contamination. These separate the four couplings of
   §1. A loss that disappears with true F is the F fit's; one that remains is the model's.
3. **Diagnose** each loss to a cause, with the smallest cohort that shows it.
4. **Fixes**, each measured across the whole grid. The project's rule: a fix must not make
   another cell worse by much. Candidate fixes already visible:
   - let F go below 0, so excess heterozygosity has somewhere to go other than contamination;
   - in the contamination fit, tell contamination from heterozygosity by allele balance as well as
     by frequency;
   - give refinement a per-sample autozygous share that does not inherit the fit's floor.

## 6. Where it runs

On rick (`joxi@rick.comav.upv.es`), under `~/pvc_interaction/`, with pvc built from this branch.
Scripts live in `doc/devel/ng/research/neighbour_evidence/interaction/`.
