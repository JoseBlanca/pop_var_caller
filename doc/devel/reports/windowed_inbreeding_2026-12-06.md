# A sample's inbreeding coefficient along its genome: built and measured (2026-12-06)

*Branch `windowed-f` (from candidate-main `0550ddaf`), and `windowed-f-on-error-model` (the same
merged onto `error-model` at `04f682ab`). The design is in
`doc/devel/ng/spec/local_autozygosity.md`, dated, built and not adopted. Every figure names its
data, its depth and its sample count; a figure measured on one corner of the input range is a fact
about that corner.*

<!-- ANSWER -->

## 2. What was built

### 2.1 The model

At every site of a chromosome, each sample is in one of three hidden states:

- **autozygous**: its two copies are one ancestral copy. The genotype prior uses `F = 0.99`, the
  fitted-coefficient cap;
- **non-autozygous**: the prior uses the sample's own coefficient `F_naz`, fitted here;
- **a heterozygous cluster inside autozygous genome**: a stretch of up to 20 kb where sites show
  heterozygotes far more often than autozygosity allows (a collapsed paralog, misplaced reads).
  The prior treats it as autozygous.

A hidden Markov model along each chromosome reads each sample's genotype likelihoods at the
cohort's biallelic SNP sites. Its emissions mix each state's genotype prior with the likelihoods, at
the site's allele frequency with the sample left out. Each segment type has an expected length, and
the chance of a switch grows with the distance between sites. Per sample, Baum–Welch fits the
lengths, `F_naz`, and two heterozygote rates: the false-heterozygote floor shared by the autozygous
and non-autozygous states (at most 0.01), and the rate inside a cluster. It starts from six points
and keeps the best.

**The prior at a site is `Σ_s P(s | every other site) · P(genotype | s)`.** That probability leaves
out the site's own reads, which enter through the likelihood. Because the prior is linear in `F`,
this is the per-site coefficient `P(autozygous or cluster) · 0.99 + P(non-autozygous) · F_naz`.
**It replaces the genome-wide coefficient; it is never applied on top of it.** The genome-wide value
from `fitted_inbreeding_of` is not read on this path. A test pins this:
`the_per_site_coefficient_replaces_the_genome_wide_one_and_is_never_combined_with_it`.

**One sample** has no cohort frequency. Below 5 samples, the non-autozygous state takes the sample's
own genotype frequencies at its candidate sites, and `F_naz` offered to calling is 0, which is what
one sample gets today.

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

The design went through three measured corrections, all on real data, before these measurements:

- **A false-heterozygote floor**, capped at 0.01. Uncapped it reached 0.15 on a tomato2 hybrid and
  let the autozygous state explain partly heterozygous stretches.
- **A 50 kb floor on segment lengths.** An outbred simulated sample otherwise fitted 4.8 kb
  autozygous segments and called chance runs of homozygous sites autozygous.
- **The cluster state.** With two states, tomato1's inbred accessions came out 3 to 4 % non-autozygous
  at the 50 kb floor, which called those stretches at `F = 0`. At full depth (63 runs), heterozygous
  calls inside the owner's homozygous blocks then rose from 14,178 to 17,497. With the cluster state
  they fall, to 12,642.

<!-- RESULTS -->
