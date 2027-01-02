# A sample's inbreeding coefficient along its genome: built and measured (2026-12-06)

*Branch `windowed-f` (from candidate-main `0550ddaf`), and `windowed-f-on-error-model` (the same
merged onto `error-model` at `04f682ab`). The design is in
`doc/devel/ng/spec/local_autozygosity.md`, dated, built and not adopted. Every figure names its
data, its depth and its sample count; a figure measured on one corner of the input range is a fact
about that corner.*

## 1. Answer

*Revised 2026-12-07, §12: the first pass is a dedicated walk; the not-inbred state is fixed at 0;
contamination comes from the fit; and each sample is judged in two steps — inbred anywhere, then
trustworthy — with no fallback, a single sample always judged not inbred. Where this section and §12
disagree, §12 is current.*

**Built, not adopted.** It is a per-sample hidden Markov model along each chromosome, over the
cohort's biallelic SNP sites, read from the psps between `estimate-parameters` and calling. It has
three states: autozygous (F = 0.99), non-autozygous (F fitted), and short heterozygous clusters
inside autozygous genome, called as autozygous. Calling gets each sample's coefficient at every
site, from every other site's genotype likelihoods. **That coefficient replaces the genome-wide one
and is never applied on top of it.**

A sample whose segments are not reliable falls back to today's coefficient: declared, else fitted,
else 0. It runs when `PVC_AUTOZYGOSITY` is set; unset, pvc is today's caller. Segments go to a
cohort-level file beside the parameters file, carrying fingerprints that calling checks. Each
sample's fitted values, reliability measures and prior go into a new `[autozygosity]` section. The
psp format does not change, so only the error-model branch's bump to 1.4 remains, and the merge
with that branch is clean.

**When the segments are good enough (§3.4).** Four measures come from each sample's own fit:
decided share, expected switches per megabase, likelihood gain per site over one value for the
whole sample, and sites per megabase. All 189 simulated sample fits were scored against the truth.

- **The decided share predicts how accurate the states are.** Under 0.85 decided, 83 sites in 100
  are right; over 0.99, 1,000 in 1,000.
- **The probability is calibrated only at its ends.** Of the sites put at 0.9 or more, 97 in 100
  are autozygous. Of those put at 0.5 to 0.9, only 5 to 13 in 100 are, and they are 2.5 % of sites.
- **No measure predicted harm to genotypes in the simulation**, because the segments never did
  harm there; even 80 %-right states gained genotypes against the fallback.
- **Expected switches separate the one real sample where they did harm.** HG002 sits at 12.4 to
  12.8 a megabase, against at most 3.1 in the simulation.
- **The rule: segments at 5 switches a megabase or fewer, otherwise the fallback.** It is
  provisional, since one failing sample set it.

| input | pass |
|---|---|
| simulated fits | 189 of 189 |
| tomato1, about 3x | 63 of 63 |
| tomato1, full depth | 62 of 63 |
| tomato2 | 57 of 59 |
| HG002 | 0 of 1 at each depth |

**What the segments do, by input** (every sample on its segments unless said):

- **Simulation** (12 Mb of tomato sequence; inbred lines with introgressed blocks, hybrids, outbred
  and mixed samples; 1, 10 and 50 samples; 3x, 10x and 30x).
  - **Genotypes at 3x, 50 samples.** Inside the inbred lines' blocks the model finds 37,311 true
    heterozygotes against 21,544 today; the true coefficient finds 37,424. False heterozygotes in
    autozygous genome fall from 546 to 38.
  - **Genotypes at 3x, 10 samples.** In the blocks it finds 7,354 against 5,163 (true coefficient
    7,382).
  - **Depth.** The gain shrinks at 10x and is gone at 30x, where reads decide.
  - **Where it is wrong.** Outbred samples lose 176 (10 samples) and 847 (50 samples) true
    heterozygotes at 3x, because other samples' introgressions read as autozygosity in them.
  - **One sample.** The segments are placed right, and genotypes barely change.
- **tomato1, 63 runs, about 3x, scored against full depth.** The model finds 3,311 more true
  heterozygotes (37,747 to 41,058 of 70,141), for 224 more false ones. The research's offline 100 kb
  windows found 4,348 more for 272 more false ones, by only ever lowering a coefficient.
- **tomato1 at full depth.** Heterozygous calls rise by 871 inside heterozygous blocks and by 177
  inside homozygous ones. The research's rule added 926 inside homozygous blocks.
- **tomato2, 59 samples, about 5x.** In the collapsed hybrids' homozygous blocks, 2,102
  heterozygous calls drop to 37, as the research's windows did (39). One hybrid, SRS1839250, loses
  1,204 of the 16,485 heterozygous calls inside its own heterozygous blocks, and the reliability rule
  does not catch it.
- **HG002 chr20, one sample.** The segments put 24 % of the chromosome autozygous; one sample has no
  per-site frequencies to tell autozygosity from low local diversity.
  - **Before the rule.** At 10x they cost genotypes on candidate-main: today's caller is right in 78
    of 127 changes, the model in 46.
  - **Under the rule.** HG002 falls back and is called exactly as today, so it is no worse.
- **On top of error-model**, at full depth, the model does not remove the 4,210 heterozygous calls
  that the corrected multiplier adds inside homozygous blocks. It adds 1,025 more. **§11
  (2026-12-07):** three in four of those calls sit where the model already gives the 0.99 prior and
  stand on reads; the rest came from skewed reads feeding the model, mostly in one sample. With
  stray reads allowed in the model's input it adds 165 instead of 1,321, and finds 716 more true
  heterozygotes at 3x.
- **Cost.**
  - **Today's cohorts.** The first pass costs about one calling pass and the fit 95 to 350 s on
    4 threads. A run takes 3 to 5 times as long as calling alone.
  - **5,000 samples on a tomato genome, extrapolated.** About 100 GB of temporary disk and
    47 CPU hours of fitting. 2.9 GB of segments are held during calling, not yet capped.

**Recommendation.**

- **Not as a default yet.** It earns its cost in cohorts at about 3 to 5x, and does little at 30x.
- **Before adopting it:**
  - test the switches rule on more real samples, since one sample set it;
  - fix heterozygous stretches that a hybrid's segments call autozygous (SRS1839250), which the
    rule does not catch;
  - cap the segments held at 5,000 samples.
- **The next steps**, in §9:
  - allele balance in the emissions;
  - a coarser segment cut;
  - simulating shorter and less divergent blocks.

## 2. What was built

### 2.1 The model

At every site of a chromosome, each sample is in one of three hidden states:

- **autozygous**: its two copies are one ancestral copy. The genotype prior uses `F = 0.99`, the
  fitted-coefficient cap;
- **non-autozygous**: the prior uses the sample's own coefficient `F_naz`, fitted here;
- **a heterozygous cluster inside autozygous genome**: a stretch of up to 5 kb, starting on average
  at least 500 kb from the last, whose sites look non-autozygous (a collapsed paralog, misplaced
  reads). Its emission is the non-autozygous one at `F = 0`. The prior treats it as autozygous.

A hidden Markov model along each chromosome reads each sample's genotype likelihoods at the
cohort's biallelic SNP sites. Its emissions mix each state's genotype prior with the likelihoods, at
the site's allele frequency with the sample left out. Each segment type has an expected length, and
the chance of a switch grows with the distance between sites. Per sample, Baum–Welch fits the
lengths, `F_naz`, and a false-heterozygote rate (at most 0.01) that every state shares. It starts
from six points and keeps the best.

**The prior at a site is `Σ_s P(s | every other site) · P(genotype | s)`.** That probability leaves
out the site's own reads, which enter through the likelihood. Because the prior is linear in `F`,
this is the per-site coefficient `P(autozygous or cluster) · 0.99 + P(non-autozygous) · F_naz`.
**It replaces the genome-wide coefficient; it is never applied on top of it.** The genome-wide value
from `fitted_inbreeding_of` is not read on this path. A test pins this:
`the_per_site_coefficient_replaces_the_genome_wide_one_and_is_never_combined_with_it`.

**One sample** has no cohort frequency. Below 5 samples, the non-autozygous state takes the sample's
own genotype frequencies at its candidate sites, and `F_naz` offered to calling is 0, which is what
one sample gets today.

**When a sample's segments are not reliable** it falls back to today's coefficient, the parameters
file's `[inbreeding]` value: declared if the user declared one, otherwise fitted, otherwise 0.
Reliability is judged from the sample's own fit: its expected switches between autozygous and
non-autozygous genome must be at most 5 a megabase (§3.4). Each sample's segments-file block and
`[autozygosity]` row say which prior it got, `segments` or `fallback`, beside its four reliability
measures. pvc does not try to estimate a coefficient for a single sample.

**About 3 reads a position.** The model reads genotype likelihoods, never calls. A site seen on one
read has nearly flat likelihoods and moves the state probabilities little. Where sites are thin the
probabilities stay near the sample's own mixture, and so does the coefficient.

### 2.2 Where it runs, and what it stores

`call-from-psps`, when `PVC_AUTOZYGOSITY` is set:

| value | what runs |
|---|---|
| unset | today's caller: the genome-wide coefficient (the old estimator, kept for measurement) |
| `estimate` | first pass, fit, segments file, `[autozygosity]` section; no calls |
| `use` | calls with the segments file; refuses a missing or mismatched one |
| `estimate-and-call` | both |

1. **The first pass** is calling's own walk over the psps with every coefficient at 0, so the allele
   frequencies are the cohort's under random mating and do not depend on the coefficient being
   estimated. Each biallelic SNP `PASS` record's genotype likelihoods go to an emission file beside
   the parameters file: 3 bytes a site a sample, in chunks of 4,096 sites, each sample's slice
   compressed on its own. No VCF is written.
2. **The fit** reads that file one batch of samples at a time (batches sized to 2 GB), fits each
   sample on its own thread, and writes:
   - the **segments file** beside the parameters file (`<parameters>.autozygosity_segments.tsv`),
     one text block a sample, carrying 64-bit digests of the parameters file (without its
     `[autozygosity]` section) and of the psp set (sample names and footers);
   - each sample's fitted values into the parameters file's new optional `[autozygosity]` section,
     which calling does not read.
3. **Calling** reads the psps as today and takes each sample's coefficient at a locus from its
   segments, by binary search. A new segment starts only where the coefficient moves by 0.05 or the
   heterozygote penalty `−ln(1 − F)` by 0.25.

Nothing goes into the psps. **The psp format is unchanged (1.3)**. The parameters file's format
version is unchanged too: an older build refuses a file with `[autozygosity]` as an unknown key.
The `error-model` branch's psp bump to 1.4 is the only one, so nothing has to be reconciled at a
merge. The merge was clean.

### 2.3 How it got to three states

The design went through four measured corrections before these measurements, all but the second
on real data:

- **A false-heterozygote floor**, capped at 0.01. Uncapped it reached 0.15 on a tomato2 hybrid and
  let the autozygous state explain partly heterozygous stretches.
- **A 50 kb floor on segment lengths.** An outbred simulated sample otherwise fitted 4.8 kb
  autozygous segments and called chance runs of homozygous sites autozygous.
- **The cluster state.** With two states, tomato1's inbred accessions came out 3 to 4 % non-autozygous
  at the 50 kb floor, which called those stretches at `F = 0`. At full depth (63 runs), heterozygous
  calls inside the owner's homozygous blocks then rose from 14,178 to 17,497. With the cluster state
  they rise only to 14,355 (§4.2).
- **The cluster's emission, length and spacing.** A cluster with its own frequency-blind
  heterozygote rate swallowed heterozygous introgressed blocks at 3x (rare alleles). Clusters of up
  to 20 kb, 50 kb apart, swallowed a tomato2 hybrid's heterozygous stretches. The shipped cluster
  uses the non-autozygous emission at `F = 0`, lasts at most 5 kb, and starts at least 500 kb from
  the last one.

## 3. Simulation

### 3.1 What was simulated

`scripts/windowed_f/autozygosity_sim.py`. Twelve megabases of real tomato sequence, three 4 Mb
stretches (SL4.0ch01:5–9 Mb, SL4.0ch03:58–62 Mb, SL4.0ch05:60–64 Mb). Each sample's genome is cut
into autozygous segments (both copies one haplotype) and non-autozygous ones (two independent
haplotypes). A population variant site falls every kilobase, at an allele frequency drawn uniformly
from 0.05 to 0.95, one site in seven an indel. Fifty samples, in four groups:

| group | samples | what their genome is | true F (share of genome autozygous) |
|---|---|---|---|
| inbred lines | 20 | autozygous except 1–3 heterozygous introgressed blocks (150–400 kb, from a pool of 8 shared block locations, a donor variant every 147 bases) | 0.93–0.99 |
| F1-like hybrids | 10 | autozygous where the parents share a haplotype, about 40 % of the genome in segments averaging 1.5 Mb | 0.12–0.65 |
| outbred | 10 | non-autozygous everywhere | 0 |
| mixed | 10 | alternating segments averaging 1 Mb, autozygous share drawn from 0.2–0.8 | 0.26–0.79 |

The reads come from the read model of the `dup_introg_sim` benchmark (150 bp pairs, base qualities
37/25/12, no indel errors, no duplicates). They are mapped with minimap2 at 30x and downsampled to
10x and 3x. Cohorts: all 50; 10 samples (4 inbred, 2 hybrid, 2 outbred, 2 mixed); and one sample at
a time (one inbred line, one hybrid, one outbred sample). pvc runs at 4 threads.

Three arms, each alone:

- **(a) genome-wide**: today's caller, each sample's coefficient from `estimate-parameters`;
- **(b) per-site**: `PVC_AUTOZYGOSITY=estimate-and-call`;
- **(c) true per-site**: the same calls with the segments file's coefficients replaced by the
  truth (0.99 where autozygous, 0 elsewhere), under the same fingerprints.

Genotypes are scored at every truth record of each sample, and at every heterozygous call with no
truth record (a false heterozygote by construction). Records are SNPs and indels, `PASS`, STR
records left out. *Block* is a sample's own introgressed blocks, *az* its autozygous genome, *naz*
the rest of its non-autozygous genome.

### 3.2 The coefficient against the truth

Every 10 kb, each sample's coefficient against the truth (0.99 autozygous, 0 elsewhere). *Right
side* is the share of positions where the coefficient and the truth fall on the same side of 0.5.
Under (a) the coefficient is the sample's genome-wide value everywhere.

**10 samples.** Mean absolute error, (b) per-site / (a) genome-wide; then the share on the right side of 0.5, (b) / (a).

| group | class | positions | 3x error | 3x right side | 10x error | 10x right side | 30x error | 30x right side |
|---|---|---|---|---|---|---|---|---|
| inbred | az | 4560 | 0.003 / 0.042 | 0.998 / 1.000 | 0.003 / 0.036 | 0.998 / 1.000 | 0.003 / 0.038 | 0.998 / 1.000 |
| inbred | block | 240 | 0.022 / 0.945 | 1.000 / 0.000 | 0.017 / 0.952 | 1.000 / 0.000 | 0.018 / 0.950 | 1.000 / 0.000 |
| hybrid | az | 587 | 0.006 / 0.646 | 0.998 / 0.000 | 0.004 / 0.666 | 1.000 / 0.000 | 0.005 / 0.665 | 0.998 / 0.000 |
| hybrid | naz | 1813 | 0.167 / 0.255 | 0.947 / 1.000 | 0.167 / 0.247 | 0.951 / 1.000 | 0.161 / 0.246 | 0.955 / 1.000 |
| mixed | az | 1112 | 0.009 / 0.469 | 0.995 / 0.608 | 0.004 / 0.479 | 0.997 / 0.608 | 0.004 / 0.472 | 0.997 / 0.608 |
| mixed | naz | 1288 | 0.119 / 0.486 | 0.975 / 0.593 | 0.137 / 0.480 | 0.974 / 0.593 | 0.135 / 0.484 | 0.974 / 0.593 |
| outbred | naz | 2400 | 0.164 / 0.063 | 0.978 / 1.000 | 0.178 / 0.030 | 0.947 / 1.000 | 0.174 / 0.024 | 0.947 / 1.000 |

**50 samples.** Mean absolute error, (b) per-site / (a) genome-wide; then the share on the right side of 0.5, (b) / (a).

| group | class | positions | 3x error | 3x right side | 10x error | 10x right side | 30x error | 30x right side |
|---|---|---|---|---|---|---|---|---|
| inbred | az | 22924 | 0.003 / 0.036 | 0.998 / 1.000 | 0.002 / 0.037 | 0.998 / 1.000 | 0.002 / 0.037 | 0.998 / 1.000 |
| inbred | block | 1076 | 0.016 / 0.947 | 1.000 / 0.000 | 0.013 / 0.947 | 1.000 / 0.000 | 0.013 / 0.946 | 1.000 / 0.000 |
| hybrid | az | 4526 | 0.006 / 0.524 | 0.999 / 0.460 | 0.004 / 0.536 | 1.000 / 0.343 | 0.004 / 0.536 | 1.000 / 0.343 |
| hybrid | naz | 7474 | 0.111 / 0.342 | 0.989 / 0.797 | 0.095 / 0.331 | 0.985 / 0.887 | 0.088 / 0.331 | 0.987 / 0.887 |
| mixed | az | 6012 | 0.007 / 0.425 | 0.995 / 0.539 | 0.005 / 0.426 | 0.998 / 0.539 | 0.005 / 0.425 | 0.998 / 0.539 |
| mixed | naz | 5988 | 0.124 / 0.463 | 0.979 / 0.740 | 0.109 / 0.461 | 0.985 / 0.740 | 0.099 / 0.461 | 0.986 / 0.740 |
| outbred | naz | 12000 | 0.105 / 0.014 | 0.979 / 1.000 | 0.098 / 0.009 | 0.987 / 1.000 | 0.092 / 0.007 | 0.987 / 1.000 |

**At one sample** the segments are placed as well. Over the three single samples, at 3x, 10x and
30x, 0.959 to 1.000 of positions fall on the right side (the hybrid's autozygous genome at 3x is the
lowest, 0.959). The outbred sample's autozygous share is 0.000004 or less at every depth.

**Where (b) is wrong.**

- **The outbred samples are put partly autozygous inside other samples' introgressed blocks.**
  In the 10-sample cohort 95 to 98 in 100 of their positions are right. At a block
  that other samples carry, the outbred sample is homozygous reference at every donor variant.
  Their cohort frequency is a few in twenty, so Hardy–Weinberg proportions read the homozygotes as
  a deficit of heterozygotes. This is real population structure, and an autozygous segment is a
  wrong name for it.
- **`F_naz` comes out at 0.09 to 0.13** for the outbred, hybrid and mixed samples, against a truth
  of 0. That is the same structure measured genome-wide: the coefficient is against pooled cohort
  frequencies, which `calling_priors.md` §7 says is what the prior should get (`F_IT`, not
  autozygosity alone). So the truth arm (c), with 0 there, is not the prior's ideal either.

### 3.3 Genotypes

True heterozygotes found, false heterozygotes, and true homozygous-alternative found, summed over the
group's samples. Each cell is (a) / (b) / (c).

**10 samples.** Each cell (a) genome-wide / (b) per-site / (c) true per-site.

| group | class | depth | true hets | found | false hets | true hom-alt | found |
|---|---|---|---|---|---|---|---|
| inbred | az | 3x | 0 | 0 / 0 / 0 | 13 / 3 / 3 | 23199 | 19213 / 19217 / 19217 |
| inbred | az | 10x | 0 | 0 / 0 / 0 | 1 / 0 / 0 | 23199 | 20203 / 20204 / 20204 |
| inbred | az | 30x | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 23199 | 20005 / 20005 / 20005 |
| inbred | block | 3x | 17450 | 5163 / 7354 / 7382 | 509 / 825 / 828 | 0 | 0 / 0 / 0 |
| inbred | block | 10x | 17450 | 13325 / 13994 / 14015 | 1564 / 1666 / 1666 | 0 | 0 / 0 / 0 |
| inbred | block | 30x | 17450 | 15201 / 15204 / 15204 | 1922 / 1926 / 1926 | 0 | 0 / 0 / 0 |
| hybrid | az | 3x | 0 | 0 / 0 / 0 | 83 / 1 / 1 | 2951 | 2398 / 2431 / 2431 |
| hybrid | az | 10x | 0 | 0 / 0 / 0 | 2 / 0 / 0 | 2951 | 2575 / 2576 / 2576 |
| hybrid | az | 30x | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 2951 | 2547 / 2547 / 2547 |
| hybrid | naz | 3x | 6606 | 3588 / 3703 / 3953 | 533 / 651 / 923 | 5904 | 4816 / 4769 / 4636 |
| hybrid | naz | 10x | 6606 | 5644 / 5645 / 5658 | 691 / 694 / 698 | 5904 | 5150 / 5149 / 5148 |
| hybrid | naz | 30x | 6606 | 5724 / 5724 / 5725 | 772 / 772 / 772 | 5904 | 5098 / 5098 / 5098 |
| mixed | az | 3x | 0 | 0 / 0 / 0 | 15 / 3 / 1 | 5468 | 4552 / 4556 / 4557 |
| mixed | az | 10x | 0 | 0 / 0 / 0 | 8 / 1 / 1 | 5468 | 4807 / 4808 / 4808 |
| mixed | az | 30x | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 5468 | 4763 / 4763 / 4763 |
| mixed | naz | 3x | 4737 | 2301 / 2617 / 2720 | 265 / 492 / 648 | 4198 | 3501 / 3419 / 3351 |
| mixed | naz | 10x | 4737 | 3982 / 4002 / 4012 | 516 / 520 / 523 | 4198 | 3679 / 3679 / 3679 |
| mixed | naz | 30x | 4737 | 4058 / 4060 / 4060 | 579 / 580 / 581 | 4198 | 3643 / 3643 / 3642 |
| outbred | naz | 3x | 8745 | 4971 / 4795 / 5080 | 1102 / 869 / 1300 | 7709 | 6137 / 6236 / 6047 |
| outbred | naz | 10x | 8745 | 7397 / 7377 / 7399 | 976 / 965 / 979 | 7709 | 6744 / 6748 / 6744 |
| outbred | naz | 30x | 8745 | 7525 / 7525 / 7525 | 1062 / 1061 / 1063 | 7709 | 6679 / 6679 / 6678 |

**50 samples.** Each cell (a) genome-wide / (b) per-site / (c) true per-site.

| group | class | depth | true hets | found | false hets | true hom-alt | found |
|---|---|---|---|---|---|---|---|
| inbred | az | 3x | 0 | 0 / 0 / 0 | 48 / 27 / 17 | 116937 | 96099 / 96106 / 96114 |
| inbred | az | 10x | 0 | 0 / 0 / 0 | 9 / 0 / 0 | 116937 | 100004 / 100008 / 100008 |
| inbred | az | 30x | 0 | 0 / 0 / 0 | 1 / 0 / 0 | 116937 | 98353 / 98354 / 98354 |
| inbred | block | 3x | 77952 | 21544 / 37311 / 37424 | 2166 / 4267 / 4303 | 0 | 0 / 0 / 0 |
| inbred | block | 10x | 77952 | 42234 / 44297 / 44336 | 4920 / 5300 / 5304 | 0 | 0 / 0 / 0 |
| inbred | block | 30x | 77952 | 67396 / 67422 / 67422 | 9161 / 9171 / 9171 | 0 | 0 / 0 / 0 |
| hybrid | az | 3x | 0 | 0 / 0 / 0 | 340 / 2 / 2 | 22795 | 18563 / 18701 / 18701 |
| hybrid | az | 10x | 0 | 0 / 0 / 0 | 18 / 0 / 0 | 22795 | 19473 / 19481 / 19481 |
| hybrid | az | 30x | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 22795 | 19179 / 19179 / 19179 |
| hybrid | naz | 3x | 27366 | 14724 / 15996 / 16727 | 2094 / 3017 / 3801 | 23918 | 19467 / 19142 / 18810 |
| hybrid | naz | 10x | 27366 | 22961 / 23021 / 23057 | 3238 / 3266 / 3277 | 23918 | 20420 / 20411 / 20409 |
| hybrid | naz | 30x | 27366 | 23147 / 23148 / 23148 | 3728 / 3730 / 3730 | 23918 | 20104 / 20104 / 20104 |
| mixed | az | 3x | 0 | 0 / 0 / 0 | 158 / 9 / 5 | 30130 | 24786 / 24850 / 24851 |
| mixed | az | 10x | 0 | 0 / 0 / 0 | 18 / 1 / 1 | 30130 | 25876 / 25883 / 25883 |
| mixed | az | 30x | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 30130 | 25464 / 25464 / 25464 |
| mixed | naz | 3x | 21870 | 11195 / 12613 / 13219 | 1367 / 2333 / 2975 | 19294 | 15891 / 15561 / 15326 |
| mixed | naz | 10x | 21870 | 18254 / 18350 / 18373 | 2583 / 2610 / 2626 | 19294 | 16499 / 16495 / 16488 |
| mixed | naz | 30x | 21870 | 18456 / 18464 / 18465 | 2993 / 2996 / 2997 | 19294 | 16243 / 16243 / 16242 |
| outbred | naz | 3x | 43803 | 26413 / 25566 / 26559 | 6000 / 5031 / 6206 | 38542 | 30536 / 30916 / 30453 |
| outbred | naz | 10x | 43803 | 36875 / 36829 / 36877 | 5306 / 5277 / 5308 | 38542 | 32934 / 32941 / 32935 |
| outbred | naz | 30x | 43803 | 37023 / 37022 / 37023 | 5996 / 5995 / 5995 | 38542 | 32418 / 32419 / 32419 |

**With 50 samples at 3x** the gains are larger, because the inbred lines' genome-wide coefficient
(about 0.95) suppresses their blocks' heterozygotes more. True heterozygotes found in the blocks go
from 21,544 to 37,311 (the true coefficient finds 37,424), for 2,101 more false ones (the true
coefficient adds 2,137). False heterozygotes in autozygous genome fall from 546 to 38. The outbred
samples lose 847 of 26,413 found heterozygotes and 969 false ones, and gain 380 homozygous-
alternative calls. At 30x the three arms differ by at most 26 genotypes in any row.

**At one sample** genotypes barely move: one sample is called at F = 0 today, and in its
autozygous genome the calls are homozygous already. Summed over the three single samples and three
depths, (b) removes 10 false heterozygotes in autozygous genome (10 to 0) and adds 9
homozygous-alternative calls found. No heterozygote is lost. (c) is identical to (b).

### 3.4 When the segments are good enough

**The question** is whether a sample's own fit, with no truth, can say when its segments are good
enough to call with. Four measures are recorded for every sample (spec §3.6):

| measure | what it is |
|---|---|
| decided share | the share of sites whose leave-one-out probability of autozygous genome is at most 0.1 or at least 0.9 |
| expected switches per Mb | expected moves between autozygous and non-autozygous genome per megabase, from the posteriors, across gaps of at most 100 kb |
| likelihood gain per site | the segment model's log-likelihood minus that of the same emissions without transitions (one autozygous probability for the whole sample), per site |
| sites per Mb | the sites the model read per megabase of the stretch they span |

They are scored against the truth in every simulated fit: 189 sample fits, over 1 sample (3 of
them), 10 and 50 samples, at 3x, 10x and 30x (`scripts/windowed_f/reliability_sim.py`;
`tmp/sim/reliability.samples.tsv`).

**Calibration.** Here are all 189 fits' sites pooled, by their leave-one-out probability of
autozygous genome, against the truth:

| leave-one-out probability of autozygous genome | sites | truly autozygous |
|---|---|---|
| 0.0-0.1 | 1,633,758 | 0.0001 |
| 0.1-0.2 | 35,190 | 0.0075 |
| 0.2-0.3 | 18,566 | 0.0130 |
| 0.3-0.4 | 13,558 | 0.0241 |
| 0.4-0.5 | 10,586 | 0.0361 |
| 0.5-0.6 | 10,660 | 0.0471 |
| 0.6-0.7 | 9,776 | 0.0789 |
| 0.7-0.8 | 11,219 | 0.1034 |
| 0.8-0.9 | 15,921 | 0.1327 |
| 0.9-1.0 | 1,884,774 | 0.9731 |

The two ends are right: 973 in 1,000 sites put at 0.9 or more are autozygous, and 1 in 10,000 put
under 0.1. **The middle is not calibrated.** A site put at 0.5 to 0.9 is autozygous only 5 to 13
times in 100, so the model overstates autozygosity wherever it is unsure. Those sites are mostly
the outbred samples' excursions inside other samples' blocks (§3.2), and they are few: 2.5 % of
sites lie between 0.1 and 0.9.

**What each candidate rule would do.** *Net genotypes* is (true heterozygotes found + true
homozygous-alternative found − false heterozygotes) with the segments, minus the same with the
fallback, summed over the samples the rule would send to the fallback. A positive number is what
falling back would give up.

| rule | pass | fail | state accuracy, pass / fail (mean) | net genotypes of the failing samples' segments | failing samples by group |
|---|---|---|---|---|---|
| decided >= 0.90 | 170 | 19 | 0.982 / 0.895 | +600 | hybrid 2, outbred 17 |
| decided >= 0.95 | 139 | 50 | 0.991 / 0.923 | +1015 | hybrid 12, mixed 5, outbred 33 |
| gain >= 0.005 | 150 | 39 | 0.983 / 0.936 | +645 | outbred 39 |
| gain >= 0.01 | 150 | 39 | 0.983 / 0.936 | +645 | outbred 39 |
| decided >= 0.90 and gain >= 0.005 | 148 | 41 | 0.984 / 0.935 | +722 | hybrid 2, outbred 39 |
| decided >= 0.95 or gain >= 0.01 | 156 | 33 | 0.984 / 0.925 | +596 | outbred 33 |
| switches <= 3 per Mb | 188 | 1 | 0.974 / 0.942 | +0 | mixed 1 |
| switches <= 5 per Mb | 189 | 0 | 0.973 / nan | +0 |  |
| decided >= 0.90 and switches <= 5 | 170 | 19 | 0.982 / 0.895 | +600 | hybrid 2, outbred 17 |

State accuracy by decided share:

| decided share | samples | state accuracy, min / mean | net genotypes, sum |
|---|---|---|---|
| 0.00–0.85 | 5 | 0.784 / 0.831 | +60 |
| 0.85–0.90 | 14 | 0.804 / 0.918 | +540 |
| 0.90–0.95 | 31 | 0.814 / 0.941 | +415 |
| 0.95–0.99 | 59 | 0.928 / 0.980 | +722 |
| 0.99–1.00 | 80 | 0.998 / 1.000 | +17882 |

**What this shows.**

- **The decided share predicts how accurate the states are.** Below 0.85 decided, states are right
  at 83 sites in 100 on average; above 0.99 decided, at 1,000 in 1,000. The likelihood gain says
  whether there is structure at all: every sample with true autozygous structure gains at least
  0.013 a site, and the outbred samples less than 0.005.
- **Neither predicts harm to genotypes in the simulation.** The samples a decided-share or gain
  rule would send back are almost all outbred. Their segments are wrong in places, yet they still
  gained 600 to 1,000 net genotypes against the fallback at 3x. A rule on either measure would give
  those up.
- **Expected switches separate the one case where segments did harm genotypes.** In the
  simulation they never exceed 3.1 a megabase. HG002, where the segments cost genotypes at 10x
  (§6), sits at 12.4 (10x) and 12.8 (30x): its segments average about 80 kb, and they track local
  diversity, not autozygosity.

**The rule: segments where expected switches are at most 5 a megabase, the fallback above**
(`MOST_SWITCHES_PER_MB`). Five a megabase is segments of 200 kb on average, against the hundreds of
kilobases to megabases that autozygous segments last in the plants this is for. The threshold sits
between the simulation's largest value, 3.1, and HG002's 12.4. **It rests on one failing real
sample, and should be read as provisional.**

**Who passes:**

| input | samples | segments | fallback |
|---|---|---|---|
| simulation, 1 / 10 / 50 samples, 3x / 10x / 30x | 189 fits | 189 | 0 |
| tomato1, about 3x | 63 | 63 | 0 |
| tomato1, full depth | 63 | 62 | 1: SRS3394697, 27.4 switches/Mb (its genome-wide F is 0.338, heterozygous well beyond its marked blocks) |
| tomato2, about 5x | 59 | 57 | 2: SRS1839242, 16.4 switches/Mb (2.2 Mb of mixed blocks); SRS1839272, 13.7 |
| HG002 chr20, 10x and 30x | 1 | 0 | 1 at each depth: 12.4 and 12.8 switches/Mb |

The tomato1 runs with heterozygous blocks (decided share, switches per Mb and likelihood gain per
site, about 3x / full depth):

| run | decided share | switches per Mb | gain per site | prior |
|---|---|---|---|---|
| SRS3394606 | 0.995 / 0.995 | 1.27 / 1.28 | 0.048 / 0.051 | segments / segments |
| SRS3394707 | 0.959 / 0.988 | 0.52 / 0.67 | 0.044 / 0.054 | segments / segments |
| SRS3394598 | 0.988 / 0.990 | 0.79 / 0.95 | 0.018 / 0.032 | segments / segments |
| SRS3394701 | 0.996 / 0.987 | 1.09 / 2.81 | 0.036 / 0.047 | segments / segments |
| SRS3394699 | 0.995 / 0.997 | 1.65 / 1.99 | 0.038 / 0.050 | segments / segments |
| SRS3394698 | 0.997 / 0.997 | 0.88 / 1.78 | 0.052 / 0.078 | segments / segments |
| SRS3394697 | 0.977 / 0.931 | 1.93 / 27.36 | 0.068 / 0.086 | segments / **fallback** |
| SRS3394695 | 0.998 / 0.991 | 0.85 / 2.66 | 0.058 / 0.079 | segments / segments |
| SRS3394641 | 0.997 / 0.996 | 1.50 / 1.68 | 0.059 / 0.067 | segments / segments |
| SRS3394641_SRR7279529 | 0.993 / 0.995 | 0.23 / 2.09 | 0.016 / 0.042 | segments / segments |

tomato2's seven samples with heterozygous blocks: SRS1839220 (0.980 decided, 0.32 switches/Mb,
0.100 gain), SRS1839250 (0.923, 0.98, 0.025), SRS1839258 (0.941, 0.68, 0.037), SRS1839221 (0.994,
0.31, 0.088), SRS1839242 (0.838, **16.37**, 0.035, falls back), SRS1839372 (0.974, 1.85, 0.022),
SRS1839375 (0.952, 0.82, 0.033). Every sample's measures are in `tmp/rel_t63x3f`, `tmp/rel_t63f`,
`tmp/t2_v5` and `tmp/rel_hg10`, `tmp/rel_hg30` (`reliability.samples.tsv`).

**What the rule does not catch.** SRS1839250, the tomato2 hybrid that loses 1,204 heterozygous
calls inside its heterozygous blocks (§5), passes: 0.98 switches a megabase. The outbred samples'
partly wrong states inside other samples' blocks also pass, and in the simulation they still gain
genotypes.

**What was not varied.** The simulation has one block divergence (a donor variant every 147 bases)
and block lengths of 150 to 400 kb; it does not vary divergence or block length beyond that, so
how the measures behave on shorter or less divergent blocks is not measured. The genotype arms
of §3.3 were run before the rule existed, with every sample on its segments; since the rule passes
every simulated sample, they are exactly the rule's outcome. On tomato the three samples that fall
back were not re-called under the rule.

## 4. tomato1 (63 runs, 80 regions of 100 kb)

The research's inputs and scoring (`local_inbreeding_2026-12-06.md` §2.1, §4.1). The about-3x calls
are scored against the same runs at full depth. Truth is where two full-depth runs, one with the
fitted F and one with F = 0, agree at GQ ≥ 20. Blocks are the owner's. Arm A is today's caller;
arm B the per-site coefficient. Both are this branch's build, on the candidate checkout's psps and
parameters.

### 4.1 About 3x

| runs | sites | true hets | found A / B | true hom-alt | called het A / B | true 0/0 called het A / B |
|---|---|---|---|---|---|---|
| 10 with het blocks | het blocks | 24,619 | 16,438 / 18,151 | 4,882 | 16 / 66 | 12 / 20 |
| | mixed blocks | 7,202 | 4,259 / 4,957 | 4,048 | 7 / 88 | 3 / 4 |
| | hom blocks | 2,936 | 1,434 / 1,133 | 69,956 | 119 / 27 | 11 / 0 |
| | outside blocks | 19,735 | 12,014 / 12,653 | 82,640 | 80 / 100 | 92 / 71 |
| 53 others | all | 15,649 | 3,602 / 4,164 | 511,972 | 201 / 366 | 111 / 132 |
| all 63 | all | 70,141 | **37,747 / 41,058** | 673,498 | **423 / 647** | 229 / 227 |

Genotypes the two arms both called and that differ, all 63 runs:

| | right in B | wrong in B |
|---|---|---|
| heterozygote gained | 4,507 | 648 |
| heterozygote lost | 426 (it was wrong) | 1,070 (it was right) |

25,098 further changes are moves to or from a no-call, almost all reference genotypes. The research
saw the same with its windowed rule and left them out.

**Against the research's offline 100 kb windows**, scored the same way (its §4.3):

| rule | true hets found, all 63 | false hets (true hom-alt called het) |
|---|---|---|
| genome-wide (today) | 37,745 | 423 |
| research, F lowered where a window is lower | 42,093 | 695 |
| **per-site model (this build)** | **41,058** | **647** |

The research's lowered-only rule finds 1,035 more true heterozygotes than the model, for 48 more
false ones. It never raises a coefficient, and so never loses a heterozygote. The model also raises
coefficients where a sample's genome-wide value was too low for its autozygous genome. That is where
its 1,070 lost heterozygotes are, and also where its false heterozygotes in homozygous blocks fall
(119 to 27).

### 4.2 Full depth

Heterozygous calls by block class, all 63 runs, SNPs and indels:

| sites | A | B | research's lowered-only rule (its §4.4) |
|---|---|---|---|
| het blocks | 26,851 | 27,722 | 28,030 |
| mixed blocks | 8,248 | 8,652 | 8,714 |
| hom blocks | 14,178 | **14,355** | 15,104 |
| outside blocks | 37,142 | 41,207 | 40,540 |

Inside heterozygous blocks the model adds 871 heterozygous calls. Inside homozygous blocks it adds
177, against 926 for the research's rule. Underneath the 177 are 1,729 calls moved towards
heterozygous and 1,568 moved away. **How the three-state versions compare here:** the two-state
model added 3,319 heterozygous calls in homozygous blocks. With clusters allowed up to 20 kb, 50 kb
apart, it removed 310, but cost a tomato2 hybrid 1,732 heterozygous calls inside its heterozygous
blocks (§5). The shipped bounds, 5 kb and 500 kb, trade the first back for the second.

## 5. tomato2 (59 cultivated samples, 160 regions of 200 kb, about 5x)

No truth: the owner's blocks are partial truth, heterozygous calls being expected inside
heterozygous blocks and rare inside homozygous ones (0.03 heterozygous SNVs a kb in the owner's
own calls). Arm A is today's caller and arm B the per-site coefficient, both this branch's build, on
the research's psps and parameters. Heterozygous calls (SNPs and indels, `PASS`):

| samples | sites | A | B | research's offline windows (its §4.5) |
|---|---|---|---|---|
| SRS1839220 (genome-wide F 0.113) | hom blocks | 1,578 | **34** | 36 |
| SRS1839258 (F 0.006) | hom blocks | 524 | **3** | 3 |
| SRS1839220 | het blocks | 30,037 | 30,677 | 30,803 |
| SRS1839258 | het blocks | 15,824 | 15,605 | 15,824 |
| SRS1839250 (F 0.000) | het blocks | 16,485 | **15,281** | — |
| SRS1839250 | outside blocks | 44,318 | 42,611 | 43,072 |
| all 59 | hom blocks | 8,457 | 5,442 | — |
| all 59 | het blocks | 67,940 | 67,406 | — |
| all 59 | mixed blocks | 19,228 | 18,772 | — |
| all 59 | outside blocks | 180,093 | 174,689 | — |

- **In the collapsed hybrids' homozygous blocks the model matches the research's offline windows:**
  2,102 heterozygous calls drop to 37 (the research's 39). Those samples' genome-wide coefficient is
  0 to 0.11; the model puts SRS1839220 42 % autozygous and SRS1839258 63 %.
- **Inside heterozygous blocks it loses some.** SRS1839250 loses 1,204 of 16,485 heterozygous
  calls inside its own heterozygous blocks (7 in 100). The model puts it 46 % autozygous, where the
  research found 38 of its 160 windows at F ≥ 0.9. Some of its blocks are put autozygous. Without
  truth this cannot be split into right and wrong, but the owner's blocks say the calls there should
  be heterozygous.
- **Outside blocks the four hybrids lose 2.5 to 12.5 % of their heterozygous calls** (SRS1839375
  47,434 to 46,242; SRS1839220 29,884 to 26,159), as the research's windows did (1 to 12 %). Those
  regions are homozygous by these samples' own likelihoods. SRS1839372 (MIM) loses 32 % of a smaller
  number, 2,389 to 1,622.

## 6. HG002 chromosome 20, one sample

The error-model worktree's psps (written with `--call-satellites`) and its parameters for each base.
Scored against GIAB v4.2.1 inside its confident regions, SNPs only.

| base | depth | true hets found A / B | true hom-alt found A / B | false het A / B | genotypes that differ | right in A / in B |
|---|---|---|---|---|---|---|
| candidate-main | 10x | 40,265 / 40,187 | 25,648 / 25,668 | 316 / 290 | 127 | 78 / 46 |
| candidate-main | 30x | 43,956 / 43,955 | 25,719 / 25,728 | 182 / 181 | 11 | 1 / 10 |
| error-model | 10x | 40,671 / 40,649 | 25,616 / 25,650 | 742 / 632 | 168 | 24 / 144 |
| error-model | 30x | 43,938 / 43,936 | 25,713 / 25,723 | 218 / 215 | 16 | 3 / 13 |

Out of 45,053 true heterozygotes and 26,255 true homozygous-alternative sites.

**HG002 does not come out non-autozygous everywhere.** The model puts 24 % of chr20 in the
autozygous state (23 to 24 % on the error-model base), in segments at the 50 kb floor. At one sample there
is no cohort frequency, and every homozygote counts as evidence for autozygosity. At HG002's
genotype frequencies (60 in 100 variant sites heterozygous) a homozygote is 1.8 times likelier
autozygous and a heterozygote 37 times less likely. So any stretch where fewer than about 1 variant
site in 7 is heterozygous turns autozygous. An outbred human genome has such stretches, and a
uniformly simulated one does not (§3.2).

**What it costs in genotypes is small and goes both ways.** On candidate-main at 10x the model is
worse: of 127 changed genotypes, today's caller is right in 78 and the model in 46. It loses 78
true heterozygotes and removes 26 false ones. At 30x it is better, 10 against 1. On the error-model
base it is better at both depths, 144 against 24 at 10x. There it removes 110 of the 742 false
heterozygotes that the corrected error multiplier allows.

**Under the reliability rule HG002 falls back** (§3.4). Its expected switches are 12.4 a megabase
at 10x and 12.8 at 30x, past the threshold of 5. It is called with its `[inbreeding]` coefficient,
0, exactly as today, so the table's arm A is what it gets. On candidate-main that recovers the 32
genotypes the segments lost at 10x. On the error-model base it gives up the segments' gain
(144 against 24 at 10x).

**A longer floor does not fix the segments.** Raising the one-sample autozygous floor to 1 Mb put 28 % of
chr20 autozygous, and at 10x left today's caller right in 148 of 215 changed genotypes against 63.
That change was reverted. Telling autozygosity from low local diversity in one human sample needs
per-site frequencies: a cohort, or a reference panel's.

## 7. On top of the error-model branch

The owner asked whether the autozygous state removes the heterozygous calls that the corrected
error multiplier adds inside homozygous blocks. tomato1 at full depth, 63 runs, heterozygous calls
(SNPs and indels) by block class. Three builds, each on the psps and parameters made for it:

| sites | candidate-main | error-model | error-model + per-site |
|---|---|---|---|
| het blocks | 26,851 | 27,296 | 28,121 |
| mixed blocks | 8,248 | 8,582 | 8,923 |
| hom blocks | 14,178 | **18,388** | **19,413** |
| outside blocks | 37,142 | 43,041 | 48,252 |

**No: it does not remove them, and adds 1,025 more.** Error-model adds 4,210 heterozygous calls
inside homozygous blocks. At full depth those calls stand on reads: the corrected multiplier makes
one or two variant reads enough for a heterozygote, and a 20-Phred prior does not outweigh them. The
per-site model then adds 1,025 more there (2,571 moved towards heterozygous, 1,733 away), as it adds
177 on candidate-main (§4.2). (This branch's count gives 14,178 → 18,388 where the error-model
report's `tomcmp.py` gives 14,756 → 17,980.)

At about 3x on the error-model base (the same truth as §4.1), the model finds 3,267 more true
heterozygotes (40,815 to 44,082, of 70,141), for 342 more false ones (796 to 1,138). True 0/0 sites
called heterozygous fall from 749 to 673, and in the homozygous blocks of the 10 runs with
heterozygous blocks false heterozygotes fall from 190 to 85.

## 8. Cost

All runs use 4 threads on the laptop. Up to three of these runs and other agents' work shared the
machine at once, so the wall-clock figures are inflated, and the CPU seconds are the steadier
measure. "With the step" is one `call-from-psps` with `PVC_AUTOZYGOSITY=estimate-and-call`: first
pass, fit, then calling.

### 8.1 Measured

| run | calling, genome-wide F: wall s / CPU s / peak MB | with the step: wall s / CPU s / peak MB | first pass s | fit s | sites | emission MB | segments | segments file MB |
|---|---|---|---|---|---|---|---|---|
| tomato1, about 3x, 63 samples, 8 Mb | 41 / 141 / 412 | 161 / 576 / 621 | 27 | 96 | 162,574 | 13.9 | 27,325 | 0.76 |
| tomato1, full depth, 63 samples, 8 Mb | 68 / 252 / 484 | 208 / 771 / 689 | 48 | 95 | 171,421 | 14.7 | 38,628 | 1.07 |
| tomato2, about 5x, 59 samples, 32 Mb | 108 / 383 / 415 | 587 / 2010 / 769 | 104 | 350 | 257,819 | 24.5 | 86,933 | 2.42 |
| HG002 chr20, 10x, 1 sample, 64 Mb | 14 / 21 / 191 | 29 / 39 / 264 | 9 | 1 | 89,657 | 0.6 | 7,039 | 0.17 |
| HG002 chr20, 30x, 1 sample, 64 Mb | 17 / 28 / 203 | 31 / 48 / 289 | 10 | 1 | 94,719 | 0.4 | 7,118 | 0.17 |

The simulation, 12 Mb, at each cohort size and depth:

| run | calling, genome-wide F: wall s / CPU s / peak MB | with the step: wall s / CPU s / peak MB | first pass s | fit s | sites | emission MB | segments | segments file MB |
|---|---|---|---|---|---|---|---|---|
| simulation, 1 sample, 3x | 2 / 2 / 71 | 3 / 4 / 87 | 1 | 0 | 5,136 | 0.0 | 85 | 0.00 |
| simulation, 1 sample, 10x | 2 / 3 / 68 | 4 / 5 / 83 | 2 | 0 | 7,508 | 0.1 | 19 | 0.00 |
| simulation, 1 sample, 30x | 2 / 3 / 78 | 4 / 6 / 89 | 2 | 0 | 7,720 | 0.0 | 19 | 0.00 |
| simulation, 10 samples, 3x | 7 / 20 / 143 | 17 / 49 / 226 | 6 | 3 | 13,853 | 0.3 | 2,381 | 0.08 |
| simulation, 10 samples, 10x | 6 / 21 / 153 | 15 / 50 / 224 | 6 | 2 | 17,760 | 0.4 | 3,416 | 0.12 |
| simulation, 10 samples, 30x | 148 / 44 / 200 | 293 / 95 / 275 | 149 | 6 | 18,155 | 0.3 | 3,529 | 0.13 |
| simulation, 50 samples, 3x | 142 / 132 / 212 | 355 / 336 / 308 | 255 | 34 | 20,078 | 1.4 | 10,248 | 0.37 |
| simulation, 50 samples, 10x | 32 / 116 / 251 | 107 / 296 / 294 | 32 | 12 | 21,487 | 1.7 | 10,523 | 0.38 |
| simulation, 50 samples, 30x | 50 / 187 / 286 | 121 / 433 / 328 | 55 | 11 | 21,487 | 1.3 | 10,201 | 0.36 |

- **The first pass costs about one calling pass.** It is calling with every coefficient at 0 and
  no VCF written (tomato2: 104 s against 108 s for calling).
- **The fit is now the largest part** on real cohorts: 95 to 350 s on 4 threads. That is six
  starts of up to 60 forward-backward passes per sample over three states.
- **Peak memory rises by 50 to 60 %** (tomato2: 415 to 769 MB). The fit holds a batch of samples'
  likelihoods and each thread's working copy of one sample.
- **The emission file costs 1.4 to 1.6 bytes a site a sample** after compression, and is removed
  after the fit.
- **Segments: 450 to 1,500 a sample** on the tomato cohorts, 7,000 on HG002's chr20. That is far above
  the ~50 a sample the research expected. A segment starts wherever the coefficient moves by 0.05
  or the heterozygote penalty by 0.25. At about 5x the probability wanders enough to do that often,
  and every one of HG002's spurious autozygous excursions (§6) is two segments.

### 8.2 At 5,000 samples, extrapolated

For a tomato genome (780 Mb) and 5,000 samples, from the tomato2 figures (59 samples, 32 Mb):

| | how it scales | at 5,000 samples, 780 Mb |
|---|---|---|
| sites | tomato2 has 8.1 per kb at 59 samples; segregating sites grow like the harmonic number of the sample count, ×1.95 from 59 to 5,000 | about 12 million |
| first pass | one calling pass | doubles calling time |
| emission file (temporary) | 1.6 bytes a site a sample | about 100 GB |
| fit reads | each batch reads only its samples' slices; 2 GB of likelihoods a batch is 54 samples | 93 batches, the file read once in all |
| fit compute | parameters on at most 300,000 sites a sample (24 CPU s a sample at 258,000 in tomato2), then one pass over all sites (about 6 CPU s a sample) | about 34 CPU s a sample, 47 CPU hours, 1.5 h on 32 cores |
| fit memory | one sample's sites in working form, about 70 bytes a site plus one chromosome's forward-backward scratch | about 0.9 GB a thread, 29 GB at 32 threads |
| segments at calling | 1,470 a sample over 32 Mb in tomato2, 16 bytes each | about 36,000 a sample, 2.9 GB for 5,000 samples |
| segments file | 41 KB a sample over 32 Mb | about 5 GB |
| `[autozygosity]` rows | about 250 bytes a sample | 1.3 MB |

**Two of these do not fit the budget a 5,000-sample run should have.** The fit's working memory at
32 threads (29 GB) can be capped by fitting fewer samples at once, which the batch size already
allows. The segments held at calling (2.9 GB) are not capped: coarser cut rules, or quantising the
coefficient to fewer levels, would cut them, at a cost in prior resolution nobody has measured.
The thinned fit is built, and not exercised by any input here (§9).

## 9. Open problems

1. **The reliability rule rests on one failing real sample.** Expected switches above 5 a
   megabase send HG002 back to today's prior; nothing else in the simulation came near. More real
   cohorts, and a simulation with uneven diversity along the genome (the simulated outbred samples
   have it even, and come out clean), are what would test it. pvc does not estimate a single
   sample's coefficient (owner, 2026-12-06).
2. **Population structure read as autozygosity.** An outbred sample inside a block that other
   samples carry is pulled towards the autozygous state (§3.2). The same structure lifts `F_naz` to
   0.09–0.13 in samples whose true coefficient is 0. The second is what the prior should get
   (`calling_priors.md` §7); the first is not.
3. **Clusters against heterozygous stretches.** The cluster state's bounds trade tomato1's
   homozygous blocks (full depth, +177 heterozygous calls with these bounds, −310 with looser
   ones) against tomato2's heterozygous blocks. A cluster and a short heterozygous stretch look the
   same in genotype likelihoods. What tells them apart — depth, allele balance, mapping quality —
   is not in the emission file. Adding the pass's allele balance per site is the obvious next try.
   **Tried 2026-12-07 (§11.4):** stray reads in the emissions move SRS1839250's loss by 10 calls;
   1,053 of its 1,204 lost calls have no read of the second allele, so allele balance cannot help.
4. **Raising a coefficient costs some true heterozygotes.** At about 3x on tomato1 the model loses
   1,070 true heterozygotes where it raises a sample's coefficient above its genome-wide value; the
   research's lowered-only rule loses none (§4.1). A rule that never raises (`min(per-site,
   genome-wide)`) is the obvious alternative, but it would forgo the hybrids' gain (tomato2's
   homozygous blocks), so it is not a fix.
5. **The first pass is a whole calling pass.** Restricting it to biallelic SNP candidates would
   cut most of its cost; not done.
6. **`call-from-alignments` does not run the step**, and adoption needs a step of its own in place of
   the environment variable.
7. **Thinning the fit above 300,000 sites a sample** (§8) is built and unmeasured: no input here
   reaches it.
8. **The probability is not calibrated between 0.1 and 0.9** (§3.4): sites put at 0.5 to 0.9 are
   autozygous 5 to 13 times in 100. The prior uses it as it is. A calibration map fitted from
   simulation, or a coarser three-level use (autozygous / unsure / not), would remove the
   overstatement; neither is built.
9. **Not simulated**: block divergence other than one donor variant every 147 bases, blocks shorter
   than 150 kb, and diversity that varies along the genome.

## 10. Files, builds and commits

**Builds measured.** Every genotype figure in §3 to §8 comes from `windowed-f` at `29a849ee`, and on
the error-model base from `windowed-f-on-error-model` (`29a849ee` merged into `error-model` at
`04f682ab`). The reliability measures (§3.4) come from `e69c27cf`, refitting each run's kept
emission file with `examples/autozygosity_reliability.rs`; the model is the same, with the measures
added. The rule's fallback (`e69c27cf`) was not exercised in any calling run here: every simulated
sample passes it, HG002's fallback is today's call (arm A), and the three tomato samples that fall
back were not re-called. The baseline arm (a) is the same binary with
`PVC_AUTOZYGOSITY` unset; that path is today's caller (§2.2). Earlier versions measured along the
way (two states; clusters with their own rate; clusters of 20 kb) are named where their numbers
appear, in §2.3, §4.2 and §5.

**Tests.** `cargo test --lib --tests` in the dev container at `e69c27cf`: 5,565 passed, none
failed.

**Code.**

- `src/calling/local_inbreeding/model.rs`: the three-state model, the fit, and the leave-one-out
  probability.
- `src/calling/local_inbreeding/emission_file.rs`: the first pass's file.
- `src/calling/local_inbreeding/segments.rs`: segments, the segments file, the fingerprints and the
  refusals.
- `src/calling/local_inbreeding/mod.rs`: the hook calling reads, `inbreeding_at`, and the
  replacement test.
- `src/calling/inference/summarise_condition.rs`: the two places calling reads a sample's
  coefficient.
- `src/cli/call_from_psps/autozygosity.rs` and `src/cli/call_from_psps.rs`: the step around
  `call-from-psps`.
- `src/calling/parameters_file/`: the `[autozygosity]` section.
- `examples/autozygosity_probe.rs`: fits one sample of a kept emission file and prints each start's
  climb.
- `examples/autozygosity_reliability.rs`: refits every sample of a kept emission file and writes its
  reliability measures and each site's probability.

**Spec:** `doc/devel/ng/spec/local_autozygosity.md`, with a pointer from `calling_priors.md` §7.

**Scripts** (`scripts/windowed_f/`):

- `autozygosity_sim.py`, `sim_reads.sh`, `sim_pipeline.sh`, `queue_sim.sh`, `true_segments.py`,
  `score_sim.py`, `summarise_sim.py`: the simulation;
- `run_case.sh`, `queue_tomato1.sh`, `queue_tomato1_em.sh`, `queue_hg002.sh`: the real-data runs;
- `summarise_tomato1.py`, `transitions_tomato1.py`, `score_hg002.py`, `costs.py`: scoring;
- `reliability_sim.py`, `reliability_rules.py`: the reliability measures against the truth.

The tomato scoring reuses the research branch's `score_all.py`, `compare_arms.py` and
`summarise_arms.py` (branch `local-inbreeding`).

**Outputs** sit under this worktree's `tmp/` and are not committed: `tmp/sim/runs/<cohort>/<depth>/`;
`tmp/t63x3f_v5`, `tmp/t63f_v5` and `tmp/t2_v5` for the per-site arms of tomato1 and tomato2;
`tmp/t63x3f/base`, `tmp/t63f/base` and `tmp/t2b/base` for their genome-wide arms; `tmp/hg002/`.
The error-model base's outputs are under `pop_var_caller-windowed-f-em/tmp/`.

## 11. Why the per-site prior does not remove error-model's new heterozygotes, and stray reads in the emissions (2026-12-07)

*Branches `windowed-f-on-error-model` (commits `5d957c4c`, `832d6f6d`) and `windowed-f` (the
same, cherry-picked: `356fae09`, `2e782290`). The change touches only the first pass's likelihoods,
so it does not depend on error-model.*

### 11.1 Answer

**The circularity exists, but it explains only a fifth of the new heterozygous calls.** On the
error-model base, tomato1 at full depth (63 runs), 4,285 genotypes inside the owner's homozygous
blocks are heterozygous that candidate-main did not call heterozygous. The per-site model of §7
puts them in three places:

| where the model puts the sample at that site | new heterozygous calls | still heterozygous under the per-site prior |
|---|---|---|
| autozygous (coefficient 0.98 or more) | 3,169 | 1,689 |
| uncertain (0.9 to 0.98) | 235 | 190 |
| non-autozygous (under 0.9) | 881 | 835 |

- **Three in four sit where the model already gives the strongest prior it has**, 0.99, a 20-Phred
  charge on the heterozygote. Half of them stand on reads that outweigh it. Setting every sample's
  coefficient to 0.99 does no better: the model audit's run of that leaves 1,443 of the same
  3,169 heterozygous. That run brings the count in homozygous blocks back to candidate-main's
  because it also removes 1,668 of the 14,103 heterozygous calls candidate-main already made
  there, not because it removes these. No prior up to the cap removes them; only a change to the
  calling likelihoods could.
- **One in five sit where the model reads non-autozygous genome**, where every inbred line's
  non-autozygous coefficient is 0. That is where the circularity acts.
- **The circularity is concentrated in one sample.** SRS3394709's reads show the other allele at
  homozygous sites 6 times as often as the cohort's median sample (66 against 11 reads in 10,000).
  On the error-model base its sites where one minority read stands against five or more reads
  of the other allele, and the likelihoods favour a heterozygote by 10 Phred or more, rise from
  340 to 1,298. Its segments switch 38.6 times a megabase at full depth and 42.2 at about 3x,
  against 2.4 on candidate-main; under the reliability rule (§3.4) it falls back to its
  genome-wide coefficient. In §7's run, before the rule, it held 6,403 of the 35,372 calls in
  homozygous blocks at a coefficient under 0.5.
- **The 450 to 1,500 segments a sample are not the same symptom.** With the circularity removed
  (§11.3) the median sample has 447 segments on the error-model base and 440 on candidate-main,
  against 462 and 453 before. They come from the rule that cuts a segment at every 0.05 move of
  the coefficient (§8.1).

**The fix: let a homozygote's reads include stray reads.** Before the first pass's likelihoods
go into the emission file, each homozygote's likelihood allows reads that show the other allele
at the rate measured inside the owner's homozygous blocks: 18 reads in 10,000 everywhere, and 1.2
sites in 100 where 13 in 100 of the reads come from another copy of the sequence. A balanced site
keeps its weight; one minority read against eight or more reads stops favouring the heterozygote.
Calling's likelihoods are unchanged.

**What it does, against the same build without it** (heterozygous calls; tomato1 runs are scored
by the owner's blocks, 3x against full depth):

| input | measure | without | with |
|---|---|---|---|
| tomato1, error-model, full depth, 63 runs | heterozygous calls in homozygous blocks (genome-wide coefficient: 18,388) | 19,709 | **18,553** |
| | in heterozygous blocks (genome-wide: 27,296) | 28,045 | 28,038 |
| | samples falling back | 2 (SRS3394697, SRS3394709) | 1 (SRS3394697) |
| tomato1, candidate-main, full depth | in homozygous blocks (genome-wide: 14,178) | 14,500 | **14,352** |
| | in heterozygous blocks (genome-wide: 26,851) | 27,659 | 27,664 |
| tomato1, error-model, about 3x, scored against full depth | true heterozygotes found, of 70,141 (genome-wide: 40,815) | 43,290 | **44,006** |
| | true homozygous-alternative called heterozygous (genome-wide: 796) | 1,129 | **1,034** |
| | true 0/0 called heterozygous (genome-wide: 749) | 749 | 639 |
| tomato1, candidate-main, about 3x | true heterozygotes found (genome-wide: 37,747) | 41,058 | 41,131 |
| | true homozygous-alternative called heterozygous (genome-wide: 423) | 647 | 641 |
| tomato2, candidate-main, about 5x, 59 samples | SRS1839250, heterozygous calls in its heterozygous blocks (genome-wide: 16,485) | 15,285 | 15,275 |
| | collapsed hybrids' homozygous blocks, SRS1839220 + SRS1839258 (genome-wide: 2,102) | 37 | 37 |
| | all 59, heterozygous blocks (genome-wide: 67,940) | 67,380 | 67,359 |
| | all 59, homozygous blocks (genome-wide: 8,457) | 5,450 | 5,397 |
| simulation, 50 samples, 3x | inbred lines' blocks: true heterozygotes found, of 77,952 | 37,311 | 37,281 |
| | non-autozygous genome: true heterozygotes found, of 93,039 / false heterozygotes | 54,175 / 10,381 | 53,804 / 10,024 |
| simulation at 10x and 30x, and every one-sample run | any count | — | within 15 of without |
| HG002 chr20, 10x and 30x, both bases | genotypes changed against today's caller | 0 (falls back) | 0 (falls back) |

*Without* is this build with the stray reads switched off (`PVC_AUTOZYGOSITY_STRAY_READS=off`),
which is §7's model plus the reliability rule. It differs from §4.2 and §7 (14,355 and 19,413
there) because the rule now sends SRS3394697, and on error-model also SRS3394709, to the fallback.

- **On error-model, the per-site prior no longer adds heterozygous calls inside homozygous
  blocks** (+165 against the genome-wide coefficient, where it added 1,321), and at 3x it finds
  716 more true heterozygotes for 95 fewer false ones. It does not take the count back to
  candidate-main's 14,178: 1,730 new calls stay heterozygous where the model puts the sample in
  autozygous genome. Those need a change to calling's likelihoods, outside this model.
- **On candidate-main it changes little**: 148 fewer heterozygous calls inside homozygous blocks at
  full depth, and at 3x 73 more true heterozygotes for 6 fewer false ones.
- **It does not fix SRS1839250** (§5, open problem 3). That sample's loss is not an allele-balance
  problem (§11.4).
- **The simulation, which has no stray reads, barely moves.** At 3x in non-autozygous genome it
  gives up 371 of 54,175 true heterozygotes found and 357 of 10,381 false ones, and finds 130 more
  true homozygous-alternative genotypes. Nothing else, at any depth or cohort size, moves by more
  than 30.

### 11.2 How the diagnosis was made

`tmp/ab/diag.py` (error-model worktree) lists every call inside a homozygous block in three call
sets — candidate-main's genome-wide arm, error-model's genome-wide arm, error-model's per-site arm
— with the coefficient each sample's segments give at that position, the reads (`AD`), and the
heterozygous calls within 5 kb and 50 kb. `tmp/ab/vs099.py` adds the model audit's every-sample-0.99
run (`pop_var_caller-model-audit/tmp/runs/t63f/f099`). A *new* heterozygous call is one that is
heterozygous on error-model's genome-wide arm and not on candidate-main's.

**Which reads remain under the autozygous prior.** Of the 1,730 new calls that stay heterozygous
where the model says autozygous (coefficient at least 0.98, with the fix of §11.3 in), 1,124 have
balanced reads, 331 have the minority allele under 20 in 100 of the reads, and 275 have one
minority read against five or more. Their median genotype quality on error-model's genome-wide arm
is 9. These are mostly sites whose reads look heterozygous — the model audit traced 32 of a
random 80 new calls to reference reads from another haplotype — and a prior capped at 0.99 is
not meant to overrule reads that look like that.

**Where the circularity is.** At biallelic SNP sites inside homozygous blocks, error-model's
genome-wide arm, counting sites whose likelihoods favour the heterozygote by 10 Phred or more:

| sites where the model puts the sample | sample-sites | strong heterozygote evidence, balanced reads | strong, one minority read against 5 or more | strong, minority under 20 in 100 |
|---|---|---|---|---|
| autozygous on both bases | 1,588,436 | 7,785 | 1,890 | 1,139 |
| non-autozygous on both bases | 25,579 | 2,002 | 72 | 111 |
| non-autozygous only on error-model, autozygous on candidate-main | 4,228 | 376 | 83 | 49 |
| uncertain only on error-model, autozygous on candidate-main | 17,401 | 595 | 300 | 247 |

Where both bases read non-autozygous genome inside a homozygous block, the strong evidence is
balanced (2,002 of 2,185): those stretches look heterozygous on every model, and the owner's
100 kb blocks, which allow a few heterozygous sites in a hundred, can hide them. Where only
error-model reads non-autozygous or uncertain genome, skewed evidence is 679 of 1,650 strong
sites, 41 in 100 against 28 in 100 in autozygous genome. That excess is the circularity, and
SRS3394709 carries most of it (§11.1).

### 11.3 The change

**What is measured.** Inside the owner's homozygous blocks a sample is expected homozygous, so the
reads of the minority allele there say how often a homozygote's reads show the other allele. A
mixture fitted to that count at every sample and site with 8 reads or more (tomato1 at full depth,
63 runs, 1.05 million sample-sites; `tmp/ab/strayfit.py`) has three parts:

| part | share of sample-sites | minority reads |
|---|---|---|
| clean homozygote | 98.3 in 100 | 18 in 10,000 reads |
| a site carrying reads from another copy | 1.2 in 100 | 13 in 100 of its reads |
| heterozygous-looking | 0.5 in 100 | half |

The fit gives the same numbers on candidate-main's psps, and at 15 reads or more. tomato2 (59
samples, about 5x, 57,000 sample-sites) gives the same per-read rate, 18 in 10,000, and 3.1 sites
in 100 at 6.5 in 100 of their reads. The per-read rate is about 20 times what the base qualities
predict for a misread to that particular base. A model-free count gives the same spread between
samples: the median sample shows the minority allele on 11 reads in 10,000 at sites where one allele
has 10 reads or more and the other at most a fifth, SRS3394709 on 66.

**What changes.** Before the first pass writes a sample's likelihoods, each homozygote's likelihood
is raised, where that is larger, to the likelihood its reads would have if every read showing the
other allele were a stray read under that mixture (`emission_file::with_stray_reads`; spec §3.2).
Written against the heterozygote, whose reads show each allele half the time, `r` minority reads
and `a` majority reads at a homozygote have

```text
(1 − π) · (2e)^r · (2(1 − e))^a  +  π · (2f)^r · (2(1 − f))^a
```

times the heterozygote's likelihood, with `e` = 0.0018 the per-read rate, `π` = 0.012 the share of
sites carrying stray reads and `f` = 0.13 their share of reads. What that does to the evidence:

| reads (minority / majority) | a misread 1 time in 4,000 (Phred 36), no stray reads | with stray reads |
|---|---|---|
| 1 / 2 | heterozygote 500 to 1 | heterozygote 42 to 1 |
| 1 / 4 | heterozygote 125 to 1 | heterozygote 12 to 1 |
| 1 / 6 | heterozygote 31 to 1 | heterozygote 3 to 1 |
| 1 / 8 | heterozygote 8 to 1 | homozygote 1.2 to 1 |
| 1 / 10 | heterozygote 2 to 1 | homozygote 4 to 1 |
| 2 / 6 | heterozygote 60,000 to 1 | heterozygote 43 to 1 |
| 3 / 3 | heterozygote 10⁹ to 1 | heterozygote 900 to 1 |

**Why this and not dropping skewed sites.** Dropping a site whose minority fraction falls under a
threshold throws away the reads, and at 3x every site with reads of both alleles is skewed or
balanced by chance: one read against two is 33 in 100. The stray-read term keeps every site and
weighs it by how well each genotype explains its reads, so the same rule works at 3 reads and at
300.

**Why measured, and not a round number.** The first version allowed a stray read 2 times in 100
on every read. It took error-model's homozygous blocks further down (18,303) but cost real
heterozygotes at low depth: in the simulation, which has no stray reads, the outbred samples at 3x
(50 samples) lost 1,190 true heterozygotes; tomato2's heterozygous blocks lost 297 calls more than
without it; and one tomato1 sample at 3x on candidate-main (SRS3394663) fitted its
non-autozygous coefficient to the cap, which made the two states identical and sent it to the
fallback. The measured mixture charges a single minority read at 3x far less (42 to 1 for the
heterozygote at one read against two, against 6.5 to 1) and keeps four fifths of the full-depth
effect.

By stray-read setting (*e-m* error-model, *full* full depth, 3x scored against full depth):

| setting | e-m full: heterozygous calls in homozygous blocks | e-m full: in heterozygous blocks | e-m 3x: true heterozygotes found / true hom-alt called heterozygous | tomato2: SRS1839250 in its heterozygous blocks | simulation, 50 samples, 3x: outbred true heterozygotes found |
|---|---|---|---|---|---|
| off | 19,709 | 28,045 | 43,290 / 1,129 | 15,285 | 25,566 |
| measured mixture (shipped) | 18,553 | 28,038 | 44,006 / 1,034 | 15,275 | 25,392 |
| 0.005 a read | — | — | — | 15,243 | 25,274 |
| 0.01 a read | 18,610 | 28,044 | 43,907 / 995 | 15,220 | — |
| 0.02 a read | 18,303 | 28,036 | 43,757 / 948 | 15,181 | 24,376 |
| 0.05 a read | 17,624 | 28,026 | 42,836 / 841, four samples falling back | — | — |

**The measured rates are tomato1's.** They are constants, stated in `STRAY_READS`; another cohort's
paralogs and library may differ. Estimating them per sample from the first pass (SRS3394709 has
6 times the median's minority reads) would need the read counts in the emission file, two bytes a
site a sample more; not done (§11.5).

### 11.4 SRS1839250 is not an allele-balance problem

§5 lists SRS1839250 (tomato2, about 5x) losing 1,204 of its 16,485 heterozygous calls inside its
own heterozygous blocks, and §9 proposed allele balance as the way to tell a heterozygous stretch
from a cluster. The stray reads move that count by 10 (15,285 to 15,275), and a flat 0.02 a read
made it 104 worse. The lost calls show why (without stray reads, `tmp/t2b/base` against
`tmp/ab/t2/s0`):

| | heterozygous calls lost inside its heterozygous blocks |
|---|---|
| all | 1,204 |
| where the model puts it autozygous (coefficient 0.9 or more) | 951 |
| with no read of the second allele | 1,053 |
| with one read of the second allele | 117 |
| with two or more | 34 |

Their median depth is 2 reads. The genome-wide arm called 1,053 of them heterozygous although
no read showed the second allele, and there is no allele balance to read at a site with one
allele's reads only. The model puts 2,723
of the 28,107 records in this sample's heterozygous blocks in autozygous genome; whether those
stretches are autozygous or the blocks are coarser than the sample is what the owner's blocks
cannot settle at 5x.

Across tomato2 the stray reads change little: the collapsed hybrids' homozygous blocks stay at 37
heterozygous calls (2,102 at the genome-wide coefficient), all 59 samples' heterozygous blocks lose
21 more calls (67,380 to 67,359), their homozygous blocks 53 fewer (5,450 to 5,397), and outside
the blocks 662 fewer (175,333 to 174,671), spread over the hybrids. The same two samples fall back
(SRS1839242, SRS1839272).

### 11.5 What this leaves open

- **The heterozygous calls error-model adds where the model is sure the sample is autozygous**
  (1,730 at full depth) stand on reads that a 0.99 prior does not outweigh. Two in three have
  balanced reads. Whether they are right is a question for calling's likelihoods and the paralog filters,
  not for this model.
- **Per-sample stray-read rates.** The constants are tomato1's; a per-sample rate needs the read
  counts in the emission file.
- **Open problem 3 (§9) stays open**: SRS1839250's loss inside its heterozygous blocks is mostly
  calls with no read of the second allele (§11.4), which neither allele balance nor the cluster
  state can tell apart.

### 11.6 Files

- Code: `src/calling/local_inbreeding/emission_file.rs` (`StrayReads`, `STRAY_READS`,
  `with_stray_reads` and its test), `src/cli/call_from_psps/autozygosity.rs` (`site_row_of`;
  `PVC_AUTOZYGOSITY_STRAY_READS` for measurement: `off`, or three numbers).
- Spec: `doc/devel/ng/spec/local_autozygosity.md` §3.2.
- Tests: `cargo test --lib --tests` at `832d6f6d` (error-model base): 5,570 passed, none failed.
- Scripts and outputs, not committed: `tmp/ab/` in both worktrees — `diag.py`, `summ.py`,
  `skew.py`, `plskew.py`, `vs099.py`, `strayfit.py`, `strayrate.py`, the queues and scoring
  drivers, and every run (`tmp/ab/<case>/s<setting>/`, `sm` the shipped mixture, `s0` off).

## 12. The owner's four changes: a dedicated first pass, no fitted coefficient for the not-inbred state, contamination from the fit, and a two-step decision per sample (2026-12-07)

*Branch `windowed-f`, commits `b0444d79` (first pass), `93c78526` (not-inbred state at 0),
`c2b52843` (contamination), `87c4accb` (per-sample decision). Every figure names its data, depth and
sample count. "Previous build" is §11's (stray reads in the emissions, the switches rule with its
fallback); "genome-wide" is today's caller, one coefficient per sample.*

### 12.1 Answer

- **The first pass is now a walk of its own** over the psps' two-allele SNP loci: calling's merge
  and candidate selection, calling's read likelihoods and frequency loop at `F = 0`, and nothing
  after. Its numbers are calling's to the bit (a unit test against `call_locus`, clean and
  contaminated). The segments it gives agree with the old pass's at 99.2 to 100 positions in 100
  on every input. It is 9 to 20 % cheaper than the calling pass it replaces (63 tomato1 runs: 31
  against 39 s), because decoding the psps through the merge, which both do, is most of the cost
  (§12.2).
- **The not-inbred state is two independent copies.** In the simulation the hybrids and mixed
  samples get back true heterozygotes the fitted coefficient had suppressed, and their genotypes
  move to within about 150 of the true-coefficient arm's (§12.3).
- **Contamination from the fit replaces tomato1's stray-read constants.** With each read group's
  fraction fitted (`--sequencing-batches`), the two samples whose segments switched 24 to 36 times
  a megabase because of reads from another plant come out at 2.6 and 0.3, and are trusted (§12.4).
- **Each sample is judged in two steps, with no fallback** (§12.5):
  1. *inbred anywhere?* — the Bayesian information criterion between the segment model and the
     model with no inbred region, per site, above 0.02; otherwise all its regions are not inbred,
     called at 0, and the run goes on;
  2. *for an inbred sample, trustworthy?* — at most 5 switches a megabase and at least 0.75 of its
     sites decided; otherwise the run stops before calling, naming every such sample.
- **Where every sample lands:**

| input | samples | not inbred | segments | stopped |
|---|---|---|---|---|
| simulation, 10 and 50 samples, 3x/10x/30x | 180 fits | 36 (every outbred sample) | 144 | 0 |
| simulation, one sample alone, 3x/10x/30x | 9 fits | 9 (no cohort) | 0 | 0 |
| HG002, HG003, HG004 chr20, 10x and 30x, each alone | 6 | 6 (no cohort) | 0 | 0 |
| tomato1, about 3x, 63 runs | 63 | 0 | 62; 63 with contamination fitted | SRS3394709; none with contamination fitted |
| tomato1, full depth, 63 runs | 63 | 0 | 62 | SRS3394697, with or without contamination |
| tomato2, about 5x, 59 samples | 59 | 0 | 57; 58 with contamination fitted | SRS1839242 and SRS1839272; only SRS1839242 with contamination fitted |

- **HG002 ends not inbred, but only because it is alone.** The evidence it shows, 0.19 a site, is
  inside the simulated inbred lines' range. The cause is not the cluster state, the error model or
  contamination: without a cohort the model compares the sample's sites with its own genotype
  frequencies, one set for the whole chromosome, and any stretch where both copies carry the
  population's common haplotype looks inbred. HG002's two unrelated parents, run alone the same
  way, put 20 % of chr20 inbred-looking too, and the three coincide at 4.7 times the rate that
  independent placement would give (§12.7). So without a cohort the first step always answers
  *not inbred*, which is what today's caller does at one sample. **This is the one choice here the
  owner may want to overrule**: it gives up the one-sample segments, which in the simulation moved
  19 genotypes over three single samples and three depths.
- **The cluster state stays**: §12.8.

### 12.2 The first pass

**What it reads.** The walk is calling's psp merge and candidate selection
(`run::callers::walk_two_allele_snp_sites`). A repeat tract, or a locus wider than one base, is
passed over before its reads are shaped; a one-base locus whose selected candidates are not exactly
two single bases is passed over after selection. At each remaining locus
`summarise_condition::two_allele_site_likelihoods` runs calling's own steps to the end of the
frequency loop at every coefficient 0 and stops: no genotype, no quality, no record, no filter. A
site enters the emission file only where the loop puts at least half an expected alternative copy
in the cohort.

**The same segments.** The new pass against the old one (a calling pass at `F = 0`), both without
stray reads, the model otherwise unchanged, the coefficient compared every kilobase of the run's
regions (`tmp/c1/<case>/{old,new}`, `scripts/windowed_f/compare_estimates.py`):

| input | sites, old / new | samples whose decision changed | coefficient's mean difference | positions on the same side of 0.5 |
|---|---|---|---|---|
| tomato1, about 3x, 63 runs | 162,574 / 174,579 | 1 | 0.0034 | 0.9973 |
| tomato1, full depth, 63 runs | 171,421 / 178,757 | 0 | 0.0028 | 0.9976 |
| tomato1, full depth, first 10 runs | 83,010 / 85,933 | 1 (SRS3394599, 6.1 to 4.7 switches a megabase, across the old threshold) | 0.0017 | 0.9989 |
| tomato2, 59 samples | 257,819 / 273,841 | 0 | 0.0087 | 0.9923 |
| simulation, 10 and 50 samples, 3x/10x/30x | — | 0 | 0.0001 to 0.0038 | 0.9988 to 1.0000 |
| simulation, one sample | — | 0 | 0.0000 to 0.0004 | 1.0000 |
| HG002 chr20 alone, 10x / 30x | 89,657 / 91,535; 94,719 / 99,635 | 0 | autozygous share 0.0009 / 0.0011 apart | — |

The new pass keeps 2 to 7 % more sites: those a calling pass's site filters or a record with no
alternative genotype left out, and those whose third candidate calling's final prune would have
dropped.

**What it costs.** Estimate only (`PVC_AUTOZYGOSITY=estimate`), old pass against new, one run at a
time on an otherwise idle laptop, 4 threads (`scripts/windowed_f/queue_cost.sh`, `tmp/cost/`):

| input | first pass, old / new (s) | whole step, wall / CPU s, old / new | peak MB, old / new | emission file (temporary disk) |
|---|---|---|---|---|
| tomato1 full depth, 1 run, 8 Mb | 1.3 / 1.3 | 2.5 / 2.5; 2.5 / 2.5 | 245 / 217 | 27 KB |
| tomato1 full depth, 10 runs | 3.9 / 3.4 | 13.7 / 10.2; 42 / 29 | 371 / 340 | 1.8 MB |
| tomato1 full depth, 63 runs | 38.6 / 30.7 | 119 / 97; 437 / 355 | 653 / 657 | 15.4 MB |
| tomato2, 59 samples, 32 Mb | 71.7 / 65.2 | 277 / 265; 1,028 / 983 | 765 / 881 | 26.0 MB |

- **The pass is 9 to 20 % faster**, not more: both read every psp record the merge builds a locus
  from, repeat tracts included, and that decoding is most of the pass. Skipping repeat tracts inside
  the merge would be the next saving (spec §7).
- **Memory**: the step's peak is the fit's batch of likelihoods, not the pass's; it is within 15 %
  of the old step's. Calling alone peaks at 412 to 484 MB on these inputs (§8.1).
- **Temporary disk**: 1.4 to 1.6 bytes a site a sample, as before.
- **At 5,000 samples over a 780 Mb genome**, scaling the 63-run figure by samples and genome
  length (0.061 s a sample a megabase at 4 threads): about 66 hours on 4 threads for the pass,
  8 hours on 32, against a calling pass that costs about as much; the emission file about 100 GB
  and the fit as §8.2 gives. The extrapolation assumes the merge's cost grows linearly in samples,
  which §8.2 also assumed and nobody has measured past 63.

### 12.3 The not-inbred state at coefficient 0

The fitted coefficient of the not-inbred state came out 0.09 to 0.13 for the simulation's outbred,
hybrid and mixed samples, whose truth is 0 (§3.2): it measured population structure, not
inbreeding. Without it the not-inbred state is Hardy–Weinberg at the cohort's frequency without the
sample. Simulation, 50 samples at 3x, each cell genome-wide / previous build / this build / true
coefficient (`scripts/windowed_f/summarise_sim_arms.py`):

| group | class | true hets | found | false hets | true hom-alt found (of) |
|---|---|---|---|---|---|
| inbred lines | blocks | 77,952 | 21,544 / 37,281 / 37,314 / 37,424 | 2,166 / 4,265 / 4,263 / 4,303 | — |
| inbred lines | autozygous | 0 | — | 48 / 27 / 26 / 17 | 96,099 / 96,106 / 96,106 / 96,114 (116,937) |
| hybrids | not autozygous | 27,366 | 14,724 / 15,893 / 16,576 / 16,727 | 2,094 / 2,933 / 3,648 / 3,801 | 19,467 / 19,159 / 18,866 / 18,810 (23,918) |
| mixed | not autozygous | 21,870 | 11,195 / 12,519 / 13,089 / 13,219 | 1,367 / 2,259 / 2,858 / 2,975 | 15,891 / 15,586 / 15,368 / 15,326 (19,294) |
| outbred | not autozygous | 43,803 | 26,413 / 25,392 / 26,561 / 26,559 | 6,000 / 4,832 / 6,212 / 6,206 | 30,536 / 31,004 / 30,447 / 30,453 (38,542) |

- **The hybrids and mixed samples move towards the true coefficient's arm**: 683 and 570 more true
  heterozygotes found than the previous build, for 715 and 599 more false ones. The true
  coefficient does the same, more so (834 and 700 more found, 868 and 716 more false). At 3x a prior
  that expects heterozygotes calls more of both.
- **The outbred samples are now not inbred** (§12.5) and are called as the true coefficient calls
  them, 26,561 true heterozygotes against 26,559. The previous build lost 1,021 of theirs inside
  other samples' blocks.
- **At 10x and 30x** this build is within 50 genotypes of the true coefficient in every cell; 10
  samples at 3x give the same picture as 50 (`tmp/c5_sim_arms.md` has every cohort and depth).
- **States.** The outbred samples' positions are now on the right side of 0.5 everywhere (1.000,
  from 0.940 to 0.987). The hybrids' not-autozygous positions at 10 samples go from 0.945 to 0.926
  (10x), the largest loss: their heterozygote shortfall against the cohort's frequency is no longer
  absorbed by a fitted coefficient, and pulls some positions towards the inbred state.

### 12.4 Contamination from the fit

The first pass's likelihoods are calling's, so each read group's fitted contamination fraction
enters them as it enters calling, drawn against its batch's frequencies with the sample left out.
The tomato parameters files used so far fitted none (no `--sequencing-batches`). Each cohort was
refitted as one batch (`scripts/windowed_f/contamination_params.sh`):

| cohort | read groups with a fraction above 0 | largest |
|---|---|---|
| tomato1, about 3x | 2 of 61 | 0.015 (SRS3394709) |
| tomato1, full depth | 10 of 61 | 0.023 (SRS3394709) |
| tomato2 | 18 of 145 | 0.061 (SRS1839242), 0.039 (SRS1839272) |

What it does to the samples the rule stops (expected switches a megabase; decided share):

| sample | without contamination fitted | with |
|---|---|---|
| SRS3394709, tomato1 about 3x | 36.3; 0.910 — stopped | 2.6; 0.980 — segments |
| SRS3394697, tomato1 full depth | 27.9; 0.924 — stopped | 27.9; 0.924 — stopped |
| SRS1839272, tomato2 | 24.0; 0.788 — stopped | 0.3; 0.985 — segments |
| SRS1839242, tomato2 | 19.1; 0.832 — stopped | 23.3; 0.818 — stopped |

SRS3394709 is the sample §11 traced, whose reads show the other allele at homozygous sites six
times as often as the median sample's; a 1.5 % fraction does at the source what the stray-read
constants did by hand. SRS3394697 (genome-wide coefficient 0.34, heterozygous well beyond its
marked blocks) and SRS1839242 (2.2 Mb of mixed blocks) are not contamination cases, and the rule
stops them either way.

**Genotypes with contamination fitted**: both arms then carry the fractions, since calling's own
likelihoods use them too. Genome-wide / this build:

| input | samples | measure | genome-wide | this build |
|---|---|---|---|---|
| tomato1, about 3x, scored against full depth | all 63 (none stopped) | true hets found, of 70,141 | 37,650 | 41,108 |
| | | true hom-alt called het, of 673,498 | 278 | 679 |
| | | true 0/0 called het | 210 | 231 |
| tomato1, full depth | 62 (SRS3394697 stopped) | het calls in het blocks | 14,489 | 15,362 |
| | | in hom blocks | 10,885 | 12,226 |
| | | outside blocks | 26,231 | 30,529 |
| tomato2 | 58 (SRS1839242 stopped) | SRS1839250 in its het blocks | 16,462 | 15,264 |
| | | SRS1839220 + SRS1839258 in hom blocks | 2,086 | 33 |
| | | all 58 in hom blocks | 6,621 | 3,400 |
| | | all 58 in het blocks | 66,961 | 66,463 |

- **Fitting contamination lowers calling's own heterozygous calls inside tomato1's homozygous
  blocks at full depth**, 12,575 to 10,885 on the genome-wide arm and 13,353 to 12,226 with the
  segments: the reads from another plant that made those calls are now explained as such.
- **Against that lower baseline the segments add 1,341 there**, against 778 without contamination;
  where in the segments those calls sit was not traced.
- **At 3x every one of the 63 runs is called on its segments**, and the model finds 3,458 more true
  heterozygotes than the genome-wide arm for 401 more false ones, the same trade as §4.1.

### 12.5 The decision per sample

**Step one: the evidence of inbreeding.** For each sample the segment model is compared with the
model with no inbred region (every site Hardy–Weinberg at the cohort's frequency without the
sample, the false-heterozygote rate refitted): twice the log-likelihood gain, less `ln(sites)` for
each of the segment model's four extra parameters (two segment lengths, the cluster's length and
spacing). Divided by the sites (`tmp/c4_decision.tsv`, `scripts/windowed_f/decision_table.py`):

| group | fits | evidence a site | expected switches/Mb, highest | decided share, lowest |
|---|---|---|---|---|
| outbred, 10 samples | 6 | 0.001 to 0.013 | 3.8 | 0.81 |
| outbred, 50 samples | 30 | −0.002 to 0.004 | 3.8 | 0.79 |
| hybrids, 10 / 50 samples | 6 / 30 | 0.055 to 0.259 / 0.034 to 0.371 | 4.2 / 2.7 | 0.79 / 0.85 |
| mixed, 10 / 50 samples | 6 / 30 | 0.177 to 0.399 / 0.080 to 0.441 | 1.5 / 3.5 | 0.94 / 0.88 |
| inbred lines, 10 / 50 samples | 12 / 60 | 0.397 to 0.682 / 0.277 to 0.556 | 0.5 / 0.5 | 1.00 / 1.00 |
| one sample alone: outbred / hybrid / inbred line | 3 / 3 / 3 | −0.008 to 0.000 / 0.036 to 0.139 / 0.145 to 0.419 | 0.0 / 0.6 / 0.4 | 1.00 / 0.96 / 0.99 |
| tomato1, about 3x and full depth, 63 runs each | 126 | 0.036 to 1.42 | 36.3 (SRS3394709, 3x) | 0.91 |
| tomato2, 59 samples | 59 | 0.047 (SRS1839250) to 0.76 | 24.0 (SRS1839272) | 0.79 |
| HG002, HG003, HG004 alone, 10x and 30x | 6 | 0.171 to 0.195 | 14.3 | 0.94 |

- **Why per site.** The outbred samples' positive evidence is population structure: inside every
  block other samples carry, an outbred sample is homozygous for the common allele, which
  Hardy–Weinberg reads as a heterozygote shortfall. The more genome, the more such blocks, so a
  criterion not divided by the sites would call every outbred sample of a large cohort inbred.
- **The threshold, 0.02 a site**, sits between the outbred samples' highest, 0.013 (two outbred
  samples among eight carrying blocks), and the least-autozygous hybrids' lowest, 0.034 (true
  coefficient 0.12, 50 samples at 3x). The margin is a factor of 1.5 on one side and 1.7 on the
  other: it rests on one simulated block divergence and block length (§3.4's caveat).
- **No tomato sample is not inbred.** Cultivated tomato is self-pollinated, and the tomato2 hybrids
  carry long stretches where their parents share a haplotype; the lowest is SRS1839250, the hybrid
  of §11.4, at 0.047.

**Step two, for an inbred sample: can its segments be trusted?** In the simulation every inbred
sample has at most 4.2 expected switches a megabase and at least 0.79 of its sites decided; the
thresholds are 5 and 0.75. Every real sample above them is in §12.4.

**What a stopped sample would cost if it were called not inbred instead** (measured with
`PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred`): at about 3x SRS3394709, an inbred line, gets 6,013
true homozygous-alternative genotypes called heterozygous, against 156 under its genome-wide
coefficient and 49 under the previous build's fallback. A sample the step cannot read is not a
sample with no inbreeding, which is why the rule stops the run rather than calling it not inbred.

### 12.6 Genotypes on tomato and HG002

**tomato1 at about 3x, scored against full depth** (§4.1's truth), the 62 runs the rule lets
through (SRS3394709 stopped), genome-wide / previous build / this build:

| | true hets found, of 69,064 | true hom-alt called het, of 647,816 | true 0/0 called het |
|---|---|---|---|
| 62 runs | 37,344 / 40,798 / 40,930 | 267 / 592 / 657 | 200 / 213 / 226 |

This build finds 132 more true heterozygotes than the previous build, for 65 more false ones: the
stray-read allowance is gone and nothing replaces it where no contamination was fitted. With
contamination fitted, §12.4 gives the same cohort with all 63 runs.

**tomato1 at full depth**, heterozygous calls (SNPs and indels) by the owner's block class, the 62
runs the rule lets through (SRS3394697 stopped):

| sites | genome-wide | previous build | this build |
|---|---|---|---|
| het blocks | 14,500 | 15,311 | 15,368 |
| mixed blocks | 5,947 | 6,339 | 6,379 |
| hom blocks | 12,575 | 12,751 | 13,353 |
| outside blocks | 26,893 | 30,897 | 30,966 |

Inside homozygous blocks this build adds 778 heterozygous calls to the genome-wide arm's, where the
previous build added 176. The stray-read allowance, which took 148 off there on this base (§11.1),
is gone, and no contamination was fitted in these parameters; with it fitted the count is 12,226
(§12.4). SRS3394697 itself, called at 0 everywhere for measurement, would hold 2,146 heterozygous
calls in homozygous blocks against 1,603 at its genome-wide coefficient.

**tomato2**, heterozygous calls:

| samples | sites | genome-wide | previous build | this build |
|---|---|---|---|---|
| SRS1839250 | its het blocks | 16,485 | 15,275 | 15,291 |
| SRS1839220 + SRS1839258 | hom blocks | 2,102 | 37 | 35 |
| the 57 the rule lets through | het blocks | 67,136 | 66,555 | 66,592 |
| the 57 the rule lets through | outside blocks | 168,325 | 162,923 | 164,478 |
| all 59 | hom blocks | 8,457 | 5,397 | 5,338 |

tomato2 barely moves from the previous build: the collapsed hybrids' homozygous blocks stay at 35
heterozygous calls (2,102 genome-wide), and SRS1839250 still loses 1,194 of its 16,485 inside its
own heterozygous blocks (§11.4; open problem 3).

**HG002 chr20**, 10x and 30x: not inbred, so every genotype is today's caller's (0 changed at
either depth).

### 12.7 Why HG002 looks inbred on its own

HG002 alone puts 24 % of chr20 in inbred-looking segments, at the 50 kb floor, 12.5 to 13.2
switches a megabase, evidence 0.19 a site. The owner asked whether the cluster state, the error
model or contamination is the cause:

- **Not the cluster state**: it holds 0.5 % of the sites.
- **Not contamination**: a single-sample run fits none.
- **Not the error model**: 10x and 30x agree (0.188 and 0.195 a site; 23.8 and 23.7 %
  inbred-looking), and at 30x the likelihoods are sharp.
- **The comparison itself.** With one sample there is no cohort frequency, so the not-inbred state
  reads the sample's own genotype frequencies, one set for the whole chromosome. The sites are the
  sample's own variant sites, each heterozygous or homozygous for the alternative allele. Where both
  of HG002's copies carry the population's common haplotype and the reference carries another, a run
  of homozygous-alternative sites appears, and against one chromosome-wide heterozygote rate it
  looks inbred. A cohort's frequencies would expect it.

**The check: where the three GIAB samples put their segments.** HG003 and HG004 are HG002's
parents and are not related to each other. Their chr20 at 10x and 30x was read from `rick`'s GIAB
downsamples (seed 42) by byte range, without running anything there
(`tmp/giab_parents/fetch_chr20.sh`), and each was run alone like HG002. Every 1 kb of chr20, with
segments forced (`scripts/windowed_f/trio_overlap.py`):

| | 10x | 30x |
|---|---|---|
| inbred-looking share: HG002 / HG003 / HG004 | 0.234 / 0.202 / 0.208 | 0.235 / 0.198 / 0.206 |
| HG003 and HG004 both, against independent placement | 0.068 against 0.042 (1.6 times) | 0.065 against 0.041 (1.6 times) |
| all three, against independent placement | 0.046 against 0.010 (4.7 times) | 0.046 against 0.010 (4.9 times) |
| HG002's inbred-looking positions where both parents are inbred-looking too | 0.196 (independent 0.042) | 0.197 (independent 0.041) |

Two unrelated people's inbred-looking stretches coincide 1.6 times as often as chance would put
them, and their child's coincide with both of theirs nearly five times as often. Autozygosity in the
child, both copies from one ancestor, has no reason to sit where the parents' own stretches sit.
These are places where the population's haplotypes make many genomes homozygous.

**So without a cohort the first step answers not inbred** (spec §3.6). In the simulation, where
diversity is even along the genome, a single sample's segments were right; on a real genome they
cannot be told from the population's haplotype structure, and the model has no frequencies to tell
them apart with. What the simulation gives up: over the single inbred line and hybrid at 3x, 10x
and 30x, 10 false heterozygotes no longer removed and 9 homozygous-alternative calls not gained.

### 12.8 Is the cluster state still needed?

**Yes.** The cluster state (stretches of at most 5 kb inside autozygous genome whose sites look
heterozygous, called as autozygous; §2.3) was added while the not-inbred state still had a fitted
coefficient. Left out now (`PVC_AUTOZYGOSITY_CLUSTERS=off`), the tomato samples' segments break up
at every such stretch:

| input | samples the rule stops, with / without the cluster state | median expected switches a megabase, with / without |
|---|---|---|
| tomato1, about 3x, 63 runs | 1 / 46 | 1.3 / 7.9 |
| tomato1, full depth, 63 runs | 1 / 59 | 1.6 / 24.8 |
| tomato2, 59 samples | 2 / 20 | 0.9 / 4.0 |

Without it almost every tomato1 run at full depth would stop the run. In the simulation, which has
no collapsed paralogs or misplaced reads, it changes no count by more than 6 (50 samples at 3x).
Where it was seen to cost something, SRS1839250's heterozygous blocks (§11.4), it costs 195 calls
(15,291 with it, 15,486 without), and that sample is trusted either way.

### 12.9 Files

- Code: `src/run/callers/two_allele_sites.rs` (the walk); `src/run/psp_caller.rs`
  (`walk_two_allele_snp_sites`); `src/calling/inference/summarise_condition.rs`
  (`two_allele_site_likelihoods`) and `summarise_condition/tests/first_pass.rs`;
  `src/calling/local_inbreeding/first_pass.rs`; `model.rs` (`fit_not_inbred`,
  `evidence_of_inbreeding`, `judge_sample`, `Clusters`); `segments.rs` (format 3, outcomes);
  `src/cli/call_from_psps/autozygosity.rs` (the decision and the refusal).
- Spec: `doc/devel/ng/spec/local_autozygosity.md`, revised 2026-12-07.
- Scripts (`scripts/windowed_f/`): `estimate_case.sh`, `queue_first_pass.sh`, `queue_decision.sh`,
  `queue_calls.sh`, `compare_estimates.py`, `decision_table.py`, `summarise_sim_arms.py`,
  `trio_overlap.py`, `giab_parents.sh`, `contamination_params.sh`.
- Outputs, not committed, under this worktree's `tmp/`: `c1/` (old against new first pass), `c4/`
  (every input's estimate and measures), `c5/` (calls), `contam/`, `giab_parents/` (HG003 and
  HG004 chr20 slices, psps, parameters).
- Tests: `cargo test --lib --tests` in the dev container at `87c4accb`: 5,505 passed, none failed.

## 13. Where this stopped and what is next (2026-12-07)

**Built and committed on `windowed-f`** (nothing pushed or merged):

| commit | what |
|---|---|
| `b0444d79` | the dedicated first pass (change 1), with tests that it reads calling's numbers to the bit |
| `93c78526` | the not-inbred state at coefficient 0, nothing fitted for it (change 2); `PVC_AUTOZYGOSITY_CLUSTERS=off` for measurement |
| `c2b52843` | the stray-read constants removed; contamination comes from the parameters file's fit (change 3) |
| `87c4accb` | the two-step decision per sample, the refusal before calling, no fallback (change 4) |
| the commit after `87c4accb` | spec revision, this report's §12 and §13, the measurement scripts |

**Measured** (§12): every input of the brief — the simulation (1, 10, 50 samples; 3x, 10x, 30x),
tomato1 at about 3x and full depth, tomato2, HG002 chr20 at 10x and 30x, and HG003 and HG004 chr20
at 10x and 30x — with and without fitted contamination on tomato, and with and without the cluster
state. The headline numbers are in §12.1.

**Not done, and the exact next steps:**

1. **Owner's decision: single samples.** Without a cohort the decision always answers not inbred
   (§12.7). If the owner wants single inbred samples evaluated, that needs per-site frequencies from
   a reference panel; the rule is `judge_sample` in `src/calling/local_inbreeding/model.rs`.
2. **The step-one threshold (0.02 evidence a site) rests on one simulated block divergence and
   length.** Simulating shorter and less divergent blocks (open problem 9) would test its margins
   (1.5 below, 1.7 above).
3. **Where the 1,341 heterozygous calls the segments add inside tomato1's homozygous blocks at full
   depth sit** (contamination fitted, §12.4) was not traced; §11.2's `diag.py` (in
   `pop_var_caller-windowed-f-em/tmp/ab/`) is the tool to repeat.
4. **The first pass's cost** is the merge's decoding (§12.2); skipping repeat tracts inside the merge
   is the next saving, not built.
5. **HG003 and HG004 have no chr20 truth here** (rick holds only chr22's), so their genotypes were
   not scored; they were used for where their segments sit (§12.7).
6. **The emission file still holds no read counts**, so per-sample stray-read rates (§11.5) remain
   unmeasured; with contamination fitted they were not needed on these data.

**Inputs and scratch**, all under this worktree's `tmp/` and not committed:

- `tmp/c1/` (187 MB) — first pass old against new; `tmp/cost/` (104 MB) — the quiet cost runs;
- `tmp/c4/` (165 MB) — every input's estimate with the decision's measures, `tmp/c4_decision.tsv`;
- `tmp/c5/` (1.4 GB) — calls of this build (`az`), without the cluster state (`az_noclusters`),
  with contamination fitted (`*_contam/{base,az}`), and the GIAB trio's forced segments (`*/forced`);
- `tmp/contam/` — tomato parameters with contamination fitted, one batch each;
- `tmp/giab_parents/` (4.0 GB) — HG003 and HG004 chr20 CRAM slices at 10x and 30x (read by byte
  range from rick's `giab_wgs_benchmark/data/coverage_alignments/`), their psps and parameters;
- `tmp/subsets/` — parameters for the first 1 and 10 tomato1 runs;
- `tmp/beds/` — the region BEDs the comparisons read;
- `tmp/bin/pvc_c1`, `pvc_c4`, `pvc_c5` (the build of `87c4accb`), `pvc_old` (the build of
  `2e782290`).

**Files the owner may want deleted** (none was deleted here): the four CRAM slices in
`tmp/giab_parents/*.chr20.cram` (2.0 GB; keep if HG003/HG004 will be rerun), the copied rick
indexes `tmp/giab_parents/*.seed42.cram.crai`, the emission files kept under `tmp/c1/`, `tmp/c4/`,
`tmp/c5/` and `tmp/cost/` (`*.autozygosity_emissions.bin`), `tmp/c5/*/az_noclusters/calls.vcf.gz`,
the empty `tmp/c5nc/` symlinks, and `tmp/bin/pvc_c1` and `pvc_c4` (superseded by `pvc_c5`). The
worktree's `tmp/` is 30 GB in all, 20 GB of it the simulation's reads and alignments in `tmp/sim/`
from the earlier rounds.
