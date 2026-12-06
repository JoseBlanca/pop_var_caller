# A sample's inbreeding coefficient along its genome: built and measured (2026-12-06)

*Branch `windowed-f` (from candidate-main `0550ddaf`), and `windowed-f-on-error-model` (the same
merged onto `error-model` at `04f682ab`). The design is in
`doc/devel/ng/spec/local_autozygosity.md`, dated, built and not adopted. Every figure names its
data, its depth and its sample count; a figure measured on one corner of the input range is a fact
about that corner.*

## 1. Answer

**Built, not adopted.** It is a per-sample hidden Markov model along each chromosome, over the
cohort's biallelic SNP sites, read from the psps between `estimate-parameters` and calling. It has
three states: autozygous (F = 0.99), non-autozygous (F fitted), and short heterozygous clusters
inside autozygous genome, called as autozygous. Calling gets each sample's coefficient at every
site, from every other site's genotype likelihoods. **That coefficient replaces the genome-wide one
and is never applied on top of it.** It runs when `PVC_AUTOZYGOSITY` is set; unset, pvc is today's
caller. Segments go to a cohort-level file beside the parameters file, carrying fingerprints that
calling checks, and the fitted values go into a new `[autozygosity]` section. The psp format does
not change, so only the error-model branch's bump to 1.4 remains, and the merge with that branch is
clean. All 5,563 tests pass in the dev container.

**What it does, by input:**

- **Simulation** (12 Mb of tomato sequence; inbred lines with introgressed blocks, hybrids, outbred
  and mixed samples; 1, 10 and 50 samples; 3x, 10x and 30x). It places the segments.
  - **Placement.** In the 10-sample cohort, 99.8 in 100 of the inbred lines' autozygous positions
    and all of their block positions fall on the right side of 0.5, at every depth.
  - **Genotypes at 3x, 10 samples.** Inside the inbred lines' blocks it finds 7,354 true
    heterozygotes against 5,163 today. The true coefficient finds 7,382. False heterozygotes in
    autozygous genome fall from 111 to 7.
  - **Depth.** The gain shrinks at 10x (13,325 to 13,994 in the blocks) and is gone at 30x, where
    reads decide.
  - **Where it is wrong.** An outbred sample loses 176 of 4,971 true heterozygotes at 3x, because
    other samples' introgressions read as autozygosity in it.
  C50_ANSWER
- **tomato1, 63 runs, about 3x, scored against full depth.** It finds 3,311 more true
  heterozygotes (37,747 to 41,058 of 70,141), for 224 more false ones. The research's offline
  100 kb windows found 4,348 more, for 272 more false ones, by only ever lowering a coefficient.
  The model also raises coefficients, which costs it 1,070 true heterozygotes and removes 92 of the
  119 false ones in homozygous blocks.
- **tomato1 at full depth.** Heterozygous calls rise by 871 inside heterozygous blocks and by 177
  inside homozygous ones. The research's rule added 926 inside homozygous blocks, and the model's
  own two-state version 3,319.
- **tomato2, 59 samples, about 5x.** In the collapsed hybrids' homozygous blocks, 2,102
  heterozygous calls drop to 37, as the research's windows did (39). But one hybrid, SRS1839250,
  loses 1,204 of the 16,485 heterozygous calls inside its own heterozygous blocks.
- **HG002 chr20, one sample.** **It does not come out non-autozygous.** The model puts 24 % of the
  chromosome in the autozygous state, because one sample has no per-site frequencies to tell
  autozygosity from low local diversity.
  - **10x, candidate-main.** Of 127 changed genotypes today's caller is right in 78 and the model
    in 46.
  - **30x, candidate-main.** The model is right in 10 against 1.
  - **Error-model base.** The model is right in 144 against 24 at 10x, and 13 against 3 at 30x.
- **On top of error-model**, at full depth, it does not remove the 4,210 heterozygous calls that the
  corrected multiplier adds inside homozygous blocks. It adds 1,025 more.
- **Cost.**
  - **Today's cohorts.** The first pass costs about one calling pass and the fit 95 to 350 s on
    4 threads. A run with the step takes 3 to 5 times as long as calling alone.
  - **5,000 samples on a tomato genome, extrapolated.** About 100 GB of temporary disk and about
    47 CPU hours of fitting. 2.9 GB of segments are held during calling, which is not yet capped.

**Recommendation.**

- **Not as a default yet.** It earns its cost in cohorts at about 3 to 5x: the simulation's blocks,
  tomato1's heterozygous blocks, tomato2's collapsed hybrids. It does little at 30x.
- **Two failures should be fixed first.** One sample of an outbred species (HG002) comes out a
  quarter autozygous. Heterozygous stretches inside a hybrid (SRS1839250) are partly called
  autozygous.
- **The next steps**, in §9:
  - per-site frequencies from a reference panel for small cohorts;
  - allele balance in the emissions, to tell clusters from heterozygous stretches;
  - a coarser segment cut, for the memory at 5,000 samples.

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

C50_WINDOWS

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

SIM_COSTS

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

1. **One human sample.** Without per-site frequencies the model cannot tell autozygosity from low
   local diversity: HG002 comes out a quarter autozygous (§6). Options: a reference panel's
   frequencies in the first pass, or leaving a one-sample run at its genome-wide coefficient (0)
   unless the fit separates the states clearly. Neither is built. The simulated single samples,
   whose diversity is even along the genome, come out right.
2. **Population structure read as autozygosity.** An outbred sample inside a block that other
   samples carry is pulled towards the autozygous state (§3.2). The same structure lifts `F_naz` to
   0.09–0.13 in samples whose true coefficient is 0. The second is what the prior should get
   (`calling_priors.md` §7); the first is not.
3. **Clusters against heterozygous stretches.** The cluster state's bounds trade tomato1's
   homozygous blocks (full depth, +177 heterozygous calls with these bounds, −310 with looser
   ones) against tomato2's heterozygous blocks. A cluster and a short heterozygous stretch look the
   same in genotype likelihoods. What tells them apart — depth, allele balance, mapping quality —
   is not in the emission file. Adding the pass's allele balance per site is the obvious next try.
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

## 10. Files, builds and commits

**Builds measured.** Every figure in §3 to §8 comes from `windowed-f` at `29a849ee`, and on the
error-model base from `windowed-f-on-error-model`, which merges it into `error-model` at `04f682ab`.
Commits after `29a849ee` change no behaviour. The baseline arm (a) is the same binary with
`PVC_AUTOZYGOSITY` unset; that path is today's caller (§2.2). Earlier versions measured along the
way (two states; clusters with their own rate; clusters of 20 kb) are named where their numbers
appear, in §2.3, §4.2 and §5.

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

**Spec:** `doc/devel/ng/spec/local_autozygosity.md`, with a pointer from `calling_priors.md` §7.

**Scripts** (`scripts/windowed_f/`):

- `autozygosity_sim.py`, `sim_reads.sh`, `sim_pipeline.sh`, `queue_sim.sh`, `true_segments.py`,
  `score_sim.py`, `summarise_sim.py`: the simulation;
- `run_case.sh`, `queue_tomato1.sh`, `queue_tomato1_em.sh`, `queue_hg002.sh`: the real-data runs;
- `summarise_tomato1.py`, `transitions_tomato1.py`, `score_hg002.py`, `costs.py`: scoring.

The tomato scoring reuses the research branch's `score_all.py`, `compare_arms.py` and
`summarise_arms.py` (branch `local-inbreeding`).

**Outputs** sit under this worktree's `tmp/` and are not committed: `tmp/sim/runs/<cohort>/<depth>/`;
`tmp/t63x3f_v5`, `tmp/t63f_v5` and `tmp/t2_v5` for the per-site arms of tomato1 and tomato2;
`tmp/t63x3f/base`, `tmp/t63f/base` and `tmp/t2b/base` for their genome-wide arms; `tmp/hg002/`.
The error-model base's outputs are under `pop_var_caller-windowed-f-em/tmp/`.
