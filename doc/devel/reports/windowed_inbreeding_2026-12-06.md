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

C10_WINDOWS

C50_WINDOWS

**At one sample** the segments are placed as well. Over the three single samples, at 3x, 10x and
30x, 0.959 to 1.000 of positions fall on the right side (the hybrid's autozygous genome at 3x is the
lowest, 0.959). The outbred sample's autozygous share is 0.000004 or less at every depth.

**Where (b) is wrong.**

- **The outbred samples are put partly autozygous inside other samples' introgressed blocks.**
  92 to 95 in 100 of their positions are right, and their fitted share is 0.05 to 0.08. At a block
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

C10_GENOTYPES

C50_GENOTYPES

**At one sample** genotypes barely move: one sample is called at F = 0 today, and in its
autozygous genome the calls are homozygous already. Summed over the three single samples and three
depths, (b) removes 10 false heterozygotes in autozygous genome (10 to 0) and adds 9
homozygous-alternative calls found. No heterozygote is lost. (c) is identical to (b).

## 4. tomato1 (63 runs, 80 regions of 100 kb)

The research's inputs and scoring (`local_inbreeding_2026-12-06.md` §2.1, §4.1). The about-3x calls
are scored against the same runs at full depth. Truth is where two full-depth runs, one with the
fitted F and one with F = 0, agree at GQ ≥ 20. Blocks are the owner's. Arm A is today's caller;
arm B the per-site coefficient. Both are this branch's build, on the candidate checkout's psps and
parameters.

### 4.1 About 3x

| runs | sites | true hets | found A / B | true hom-alt | called het A / B | true 0/0 called het A / B |
|---|---|---|---|---|---|---|
| 10 with het blocks | het blocks | 24,619 | 16,438 / 18,137 | 4,882 | 16 / 66 | 12 / 19 |
| | mixed blocks | 7,202 | 4,259 / 4,927 | 4,048 | 7 / 85 | 3 / 4 |
| | hom blocks | 2,936 | 1,434 / 1,120 | 69,956 | 119 / 26 | 11 / 0 |
| | outside blocks | 19,735 | 12,014 / 12,611 | 82,640 | 80 / 103 | 92 / 64 |
| 53 others | all | 15,649 | 3,602 / 4,070 | 511,972 | 201 / 303 | 111 / 121 |
| all 63 | all | 70,141 | **37,747 / 40,865** | 673,498 | **423 / 583** | 229 / 208 |

Genotypes the two arms both called and that differ, all 63 runs:

| | right in B | wrong in B |
|---|---|---|
| heterozygote gained | 4,418 | 573 |
| heterozygote lost | 433 (it was wrong) | 1,156 (it was right) |

24,352 further changes are moves to or from a no-call, almost all reference genotypes. The research
saw the same with its windowed rule and left them out.

**Against the research's offline 100 kb windows**, scored the same way (its §4.3):

| rule | true hets found, all 63 | false hets (true hom-alt called het) |
|---|---|---|
| genome-wide (today) | 37,745 | 423 |
| research, F lowered where a window is lower | 42,093 | 695 |
| **per-site model (this build)** | **40,865** | **583** |

The research's lowered-only rule finds 1,228 more true heterozygotes than the model, for 112 more
false ones. It never raises a coefficient, and so never loses a heterozygote. The model also raises
coefficients where a sample's genome-wide value was too low for its autozygous genome. That is where
its 1,156 lost heterozygotes are, and also where its false heterozygotes in homozygous blocks fall
(119 to 26).

### 4.2 Full depth

Heterozygous calls by block class, all 63 runs, SNPs and indels:

| sites | A | B | research's lowered-only rule (its §4.4) |
|---|---|---|---|
| het blocks | 26,851 | 27,650 | 28,030 |
| mixed blocks | 8,248 | 8,536 | 8,714 |
| hom blocks | 14,178 | **13,868** | 15,104 |
| outside blocks | 37,142 | 40,843 | 40,540 |

The model moves heterozygous calls in the expected direction in both kinds of block: up in
heterozygous blocks, down in homozygous ones. The research's rule could only add them, 926 in
homozygous blocks.

T2_SECTION

## 6. HG002 chromosome 20, one sample

The error-model worktree's psps (written with `--call-satellites`) and its parameters for each base.
Scored against GIAB v4.2.1 inside its confident regions, SNPs only.

| base | depth | true hets found A / B | true hom-alt found A / B | false het A / B | genotypes that differ | right in A / in B |
|---|---|---|---|---|---|---|
| candidate-main | 10x | 40,265 / 40,184 | 25,648 / 25,669 | 316 / 290 | 131 | 81 / 47 |
| candidate-main | 30x | 43,956 / 43,955 | 25,719 / 25,730 | 182 / 181 | 14 | 1 / 12 |
| error-model | 10x | 40,671 / 40,636 | 25,616 / 25,659 | 742 / 612 | 212 | 38 / 173 |
| error-model | 30x | 43,938 / 43,936 | 25,713 / 25,726 | 218 / 213 | 23 | 3 / 18 |

Out of 45,053 true heterozygotes and 26,255 true homozygous-alternative sites.

**HG002 does not come out non-autozygous everywhere.** The model puts 24 % of chr20 in the
autozygous state (26 % on the error-model base), in segments at the 50 kb floor. At one sample there
is no cohort frequency, and every homozygote counts as evidence for autozygosity. At HG002's
genotype frequencies (60 in 100 variant sites heterozygous) a homozygote is 1.8 times likelier
autozygous and a heterozygote 37 times less likely. So any stretch where fewer than about 1 variant
site in 7 is heterozygous turns autozygous. An outbred human genome has such stretches, and a
uniformly simulated one does not (§3.2).

**What it costs in genotypes is small and goes both ways.** On candidate-main at 10x the model is
worse: of 131 changed genotypes, today's caller is right in 81 and the model in 47. It loses 81
true heterozygotes and removes 26 false ones. At 30x it is better, 12 against 1. On the error-model
base it is better at both depths, 173 against 38 at 10x. There it removes 130 of the 742 false
heterozygotes that the corrected error multiplier allows.

**A longer floor does not fix it.** Raising the one-sample autozygous floor to 1 Mb put 28 % of
chr20 autozygous, and at 10x left today's caller right in 148 of 215 changed genotypes against 63.
That change was reverted. Telling autozygosity from low local diversity in one human sample needs
per-site frequencies: a cohort, or a reference panel's.

## 7. On top of the error-model branch

The owner asked whether the autozygous state removes the heterozygous calls that the corrected
error multiplier adds inside homozygous blocks. tomato1 at full depth, 63 runs, heterozygous calls
(SNPs and indels) by block class. Three builds, each on the psps and parameters made for it:

| sites | candidate-main | error-model | error-model + per-site |
|---|---|---|---|
| het blocks | 26,851 | 27,296 | 28,064 |
| mixed blocks | 8,248 | 8,582 | 8,843 |
| hom blocks | 14,178 | **18,388** | **18,041** |
| outside blocks | 37,142 | 43,041 | 47,721 |

**It removes 347 of the 4,210** heterozygous calls that error-model adds inside homozygous blocks.
At full depth those calls stand on reads; the corrected multiplier makes one or two variant reads
enough for a heterozygote, and a 20-Phred prior does not outweigh them. (This branch's count method
gives 14,178 → 18,388 where the error-model report's `tomcmp.py` gives 14,756 → 17,980.)

At about 3x on the error-model base (the same truth as §4.1), the model finds 2,915 more true
heterozygotes (40,815 to 43,730, of 70,141), for 107 more false ones (796 to 903). True 0/0 sites
called heterozygous fall from 749 to 610. In the homozygous blocks of the 10 runs with
heterozygous blocks, false heterozygotes fall from 190 to 61.

COST_SECTION

OPEN_SECTION
