# The artifact tests as odds, not subtractions

**Status: MEASURED 2026-12-14, NOT ADOPTED, AND REMOVED FROM THE CODE 2027-01-02. It does worse
than the penalties where there is no contamination.** pvc subtracts the three penalties, as
[`calling_quality.md`](calling_quality.md) §6 says. Plan step 1 was built and scored on the laptop
(§9); steps 4–5 never were. The weakened penalties of §10 were measured and removed with it. The
code of both, and the switches named below, are in commit 50d5d9f3. The proposal would have replaced the
way [`calling_quality.md`](calling_quality.md) §6 applies its three artifact tests: the questions
the tests ask stay, and how their answer changes the site quality does not.

## 1. What this is

**The site quality is the caller's confidence that a site holds a real variant.** Today it is
built in two steps. The genotype model first says how unlikely it is that no sample carries the
variant: this is the *uncorrected quality*. Three tests then look at the *shape* of the variant
reads and each subtracts a number of Phred from it:

- **allele balance**: are there fewer variant reads than the called genotypes imply?
- **strand and read position**: do the variant reads pile on one strand, or at one end of the
  reads, more than the reference reads at the same site do?
- **low base quality**: do the variant reads carry more low base qualities than the reference
  reads?

Each test's Phred is a tail probability: how improbable the shape is if the site is real. It is
never compared with how probable the shape would be if the site were an artifact.

**This document proposes that each test become a comparison between two explanations of the
shape, a real variant and an artifact, and that the result combine with the uncorrected quality
as a probability rather than be subtracted from it.** A site is then wrong either because no
sample carries the variant or because its variant reads are an artifact. The corrected quality
is the chance of neither, in Phred.

### 1.1 Why now

**The read-stray model** ([`read_stray.md`](read_stray.md)) **lowers the uncorrected quality of
sites whose variant reads another explanation could account for**, as it should: misplaced reads
and reads from a contaminating sample. The subtracted penalties were sized when a true
heterozygote at 30x carried an uncorrected quality in the hundreds, so a true site could lose 40
Phred and still pass. Under read-stray it may carry 15 to 70, and the same subtraction takes it to
zero.

Measured on HG002 at 30x, 50 random 1-Mb windows, with HG003 reads mixed in at 10 %. Single
nucleotide variants (SNPs), against GIAB v4.2.1, as false / missed / wrong genotype:

| | false | missed | wrong genotype |
|---|---|---|---|
| read-stray off, penalties on (today's default) | 639 | 297 | 2,572 |
| read-stray on, penalties on | 41 | 1,687 | 150 |
| read-stray on, no allele-balance penalty | 50 | 1,222 | 159 |
| read-stray on, no penalties | 565 | 545 | 674 |

The penalties hide 1,142 of the 1,390 true SNPs that read-stray misses and the model-off run
calls. **But they cannot just be removed**: without contamination, turning them off takes false
SNPs on the same windows from 85 to 866 and wrong genotypes from 122 to 903. On a 63 Mb set of
regions rich in duplications, false SNPs go from 4,115 to 9,071. The penalties remove artifacts
the read-stray model does not catch.

**And the uncorrected quality alone cannot separate the two groups.** With every penalty off, the
866 false SNPs and the 1,142 recovered true ones sit in the same range of uncorrected quality:

| uncorrected quality | under 20 | 20–40 | 40–80 | 80 or more |
|---|---|---|---|---|
| false SNPs, no contamination | 504 | 180 | 134 | 48 |
| true SNPs the penalties hide, 10 % contamination | 360 | 408 | 333 | 34 |

So the information that separates them is in the shape of the reads, which the tests already
look at. What goes wrong is how their answer is applied.

**A site the penalties lose.** HG002 + 10 % HG003, chr1:61,775,301, a GIAB heterozygote. Ten reads
show A and 27 show the reference G. Three of the ten A reads are placed left of the site (most of
their aligned bases lie left of it) against 20 of the 27 G reads. The genotype model calls it 0/1
at an uncorrected quality of 46.1: with a fitted foreign share of 4.3 %, ten variant reads in 37
are not impossible from a reference sample. The read-position test then charges more than 46, and
the site is not written.

### 1.2 The second problem, which is not new

**A tail probability says nothing about whether an artifact would explain the shape better.**
`calling_quality.md` §6.2 says it of the allele-balance test: it "charges how improbable the split
is for the called genotypes, and never asks whether an artifact would explain it better". Three
patches compensate for that today, each tuned on one sample:

- the **strand test's ramp**: nothing charged at 3 variant reads or fewer, in full from 7
  (`BIAS_RAMP_NO_POWER_BELOW`, `BIAS_RAMP_FULL_POWER_AT`), because at 3 reads a real site is
  one-sided by chance often enough to be charged 10–17 Phred;
- the **allele-balance step**: nothing charged where the cohort shows the variant in 2 or 3
  fragments, because a true heterozygote at 9 reads shows 2 or fewer variant reads 9 times in 100
  (`ALLELE_BALANCE_NO_POWER_AT_OR_BELOW`);
- the **strand test's weight of 4** (`STRAND_PENALTY_WEIGHT`), because the uncorrected quality
  grows by about 30 Phred per variant read and the tail by a few, so at weight 1 a deep one-sided
  artifact outran its penalty (§6.5).

Each is the answer to "how much should this shape count, at this many reads?", given by hand at
the depths where it was measured. A comparison of two explanations answers it at every depth: at
3 reads neither explanation is favoured, and at 300 the favoured one wins by as much as the reads
show.

### 1.3 Goals

- **A true site whose uncorrected quality read-stray lowered loses only as much as its shape
  justifies.** A site with a normal shape keeps nearly all of its quality, whatever that quality
  is.
- **An artifact site goes to zero however deep it is sequenced**, as the subtraction with weight 4
  does today.
- **No ramps, steps or weights tuned by depth.** The comparison has no power at 3 reads by
  construction and full power at 300.
- **One correction for every run**, read-stray on or off.

### 1.4 Non-goals

- **The genotypes do not change.** Like the penalties, this changes the site quality and
  nothing else. Putting the artifact into the genotype likelihood is in §7.
- **The 248 true SNPs read-stray misses for other reasons at 10 % contamination.** Of 400 checked
  from the 925 still missed with the allele-balance penalty off, 101 are called 0/0: the model
  explains their variant reads as foreign. That is the contamination model's question, not this
  one's.
- **Repeat tracts.** The STR path does not run these tests today (`calling_quality.md` §8.2), and
  this does not change that.

### 1.5 Vocabulary

- **Shape.** What the variant reads look like apart from how many there are: their share of the
  site, their strand, where the site falls in them, their base qualities.
- **Artifact kind.** One way a site's variant reads can be made by something other than a variant:
  a deficit of variant reads, a strand pile-up, a read-end pile-up, an excess of low base
  qualities. One kind per test.
- **Bayes factor.** How many times more probable the observed shape is if the site is an artifact
  of a given kind than if it is real. Above 1 the shape favours the artifact.
- **Prior rate of an artifact kind (π).** Before looking at a site's shape, the chance that a
  site with variant evidence is an artifact of that kind. Fitted over the run (§3.4).
- **Beta-binomial.** A count of reads with some property, out of n, when the chance of the
  property is not known exactly but drawn from a range of values. The strand test uses one today
  (`calling_quality.md` §6.5).

## 2. The design

**For each artifact kind, the shape's probability is computed twice: once if the site is real,
once if it is an artifact of that kind.** Their ratio is the kind's Bayes factor. The prior
rates and the Bayes factors give the chance that the site is an artifact. The corrected quality
is the chance that the site is wrong in either way:

```
P(wrong) = P(no carrier) + P(some carrier) × P(artifact | shape)

                         Σⱼ πⱼ Bⱼ
P(artifact | shape) = ─────────────────
                      (1 − Σⱼ πⱼ) + Σⱼ πⱼ Bⱼ

corrected quality = −10 log₁₀ P(wrong)
```

where `P(no carrier)` is the uncorrected quality as a probability, `πⱼ` is the prior rate of
artifact kind `j` and `Bⱼ` its Bayes factor at this site.

**What this changes, in Phred.** The subtraction gives `uncorrected − penalty`. The combination
gives about the smaller of the uncorrected quality and the artifact's own quality,
`−10 log₁₀ P(artifact | shape)`. A site with a normal shape keeps its quality, so a heterozygote
that read-stray brought to 46 stays near 46. A site whose shape is decisive goes to zero whatever
its uncorrected quality, so depth cannot make an artifact confident.

### 2.1 What "real" predicts for each kind

The real explanation is today's test, unchanged in what it expects.

- **Strand and read position.** The variant reads' forward share, and their placed-left share,
  are drawn from a beta distribution built from the reference reads at the same site plus a prior
  worth 10 reads (`calling_quality.md` §6.5). New: the reference reads count as **at most a fixed
  number of reads' worth** of evidence, about 1,000 (§5.1). Without that cap, a variant whose
  reads differ innocently from the reference reads by a few percent would, once a cohort pools
  tens of thousands of reads, be judged an artifact. With it, the real explanation allows the
  variant reads' share to differ from the reference reads' share by as much as it does at true
  sites.
- **Low base quality.** The variant reads' share of bases below Phred 20, the same way.
- **Allele balance.** The variant read count is binomial at the share the called genotypes
  expect, with the same cap. **Under read-stray the expected share comes from the same read model
  as the genotype likelihood**: a heterozygote's own reads show the variant half the time, and its
  foreign and misplaced reads as `read_stray.md` §3.1 says. Without read-stray it is today's share.

### 2.2 What each artifact kind predicts

- **Strand, read position.** The variant reads' share is anything, with no reference to the
  reference reads. A beta distribution with both parameters ½ (Jeffreys'), which leans toward the
  extremes, where these artifacts sit. One kind for strand and one for read position. Today they
  share one penalty, the larger of the two.
- **Low base quality.** The variant reads' low-quality share is anything above the reference
  reads' share: only an excess is an artifact, as today.
- **Allele balance.** The variant reads' share is anything below the share the called genotypes
  expect, uniform on that range: only a deficit is an artifact, as today.

### 2.3 Worked through

Each Bayes factor below was computed with the formulas above, with a prior rate of 0.01 for each of the three kinds that apply at a site (allele balance, strand, read position).

| site | Bayes factors | uncorrected | corrected | today |
|---|---|---|---|---|
| HG002 + 10 % HG003, chr1:61,775,301, true 0/1 (§1.1) | strand 0.29, position 4.6, balance 21 | 46.1 | 6.8 | 0 |
| HG004 300x, chr3:107,848,623, no GIAB variant: 61 of 61 variant reads forward, 33 of 132 reference reads | strand 1.8 × 10²⁴ | about 440 | 0 | 0 (weight 4) |
| a heterozygote with 2 variant reads beside 9 reference reads | balance 6.1 | 3–18 | about 2.8–11 | step: none |
| 2,000 pooled variant reads 53 % forward beside 20,000 reference reads 50 % | strand e^(−2.3), reads capped at 1,000 | | unchanged | |
| the same, variant reads 70 % forward | strand e^(53) | | 0 | |

The first site keeps 6.8 and is written at the default minimum of 1. Its read-position split is
mildly suspicious, and a quality of 6.8 says so. With a prior rate of 0.003 it is 11.4; with 0.03,
3.4. That is why the rate is fitted (§3.4) rather than chosen.

## 3. Where it runs

### 3.1 What each record carries

**The same counts the tests read today**, the nine pooled numbers of `ArtifactTestCounts` with
the fragment and homozygous-carrier counts beside them, and the expected variant share under the
called genotypes. Nothing new is read from the psp.

### 3.2 When the correction is applied

**Today the penalties are applied as each record is assembled** (`correct_site_quality`, called
from `src/run/records.rs`), before the hidden-duplication filter spills it. The prior rates are
fitted over the whole run, so the corrected quality of the first record depends on the last.

**So the correction moves into the hidden-duplication filter's passes**
([`hidden_paralog_filter.md`](hidden_paralog_filter.md) §2), which already exist for the same
reason:

| pass | today | added |
|---|---|---|
| one: calling | each record spilled with its corrected quality | spilled with its uncorrected quality and its Bayes factors, one `f64` per kind |
| two: scoring | fits the hidden-duplication rate | also fits the prior rate of each artifact kind |
| three: writing | applies the hidden-duplication verdict | first computes the corrected quality, then applies the verdict and the minimum site quality |

**With the hidden-duplication filter off** (`--hidden-dup-fdr 0`) **the spill still runs** when
the correction does. Its cost is one sequential read of a file about the size of the VCF.

### 3.3 What the record says

Today's `ABPEN`, `SPPEN` and `BQPEN` INFO fields hold the Phred each penalty subtracted. Under
this design no kind subtracts a fixed amount, so they would be replaced by **the posterior
probability of each artifact kind**: four fields, allele balance, strand, read position, low base
quality. `--explain-loci` would print the Bayes factors and the prior rates beside them. The names
are the implementation plan's to choose.

### 3.4 Fitting the prior rates

**Each kind's prior rate is the average, over the run's sites with variant evidence, of the
chance that the site is an artifact of that kind.** It is fitted by the usual alternation: start
from a default rate, compute each site's posterior for each kind, average those into new rates,
repeat until they stop moving. Each site's posterior is weighted by its chance of having a
carrier, so a site with almost no variant evidence does not count.

**Few sites.** A run over a few regions has a few hundred sites, too few for a rate of 1 in 100
to be fitted reliably. The rate is pulled toward a default fitted on HG002 at 30x, worth a fixed
number of sites, as the hidden-duplication filter's rate is (`shrink=` and `pull_to=` in its
header line). The default and its weight go in the header.

**One rate per kind for the run.** The hidden-duplication filter fits its rate per 50 kb window;
whether artifact rates vary along the genome enough to need that is a measurement (§5.4).

## 4. The input range

**Three reads at a site.** The real and artifact explanations predict nearly the same thing about
two or three reads, so every Bayes factor is near 1 and the correction takes at most about the
prior rate, a fraction of a Phred. This is what the ramp and the step do today by hand. An
artifact at three reads is not caught, as it is not today.

**Three hundred reads.** A one-sided or short share is decisive at this depth, and the site goes to
zero: the HG004 site of §2.3. A true site with an innocent mild imbalance is protected by the cap on
how much the reference reads count (§2.1).

**One sample.** The prior rates are fitted over that sample's sites. A whole genome gives millions;
a few regions are pulled toward the default (§3.4).

**Thousands of samples.** The counts are pooled over the cohort as today, so the cost per site does
not grow with the cohort. The cap is what keeps a pooled count of tens of thousands of reads from
turning a few percent of innocent difference into an artifact. The fit's cost grows with the
number of sites, not samples.

**Read-stray off.** The correction applies unchanged; the allele-balance test's expected share is
today's. The comparison with today's penalties in §6 is made with read-stray both on and off.

## 5. Open questions, each with a recommendation

### 5.1 The cap on the reference reads' weight

**Recommended: 1,000 reads, then measured.** At 1,000 a variant whose pooled reads are 53 %
forward beside reference reads at 50 % is judged real (Bayes factor e^(−2.3)), and one at 70 % an
artifact (e^(53)). At 100 the 70 % site gets only e^(5.7). The measurement: the distribution of the
difference between variant and reference shares at GIAB true sites at 300x, where the shares are
well estimated.

### 5.2 The shape of the artifact explanation

**Recommended: Jeffreys' beta for strand and read position.** A uniform share spends as much
weight on 55 % as on 100 %. These artifacts sit near the extremes, and the U-shaped beta says so
without a new parameter. Measured against the uniform on the same runs.

### 5.3 What `--low-base-quality-weight` becomes

**Recommended: an on/off switch** (zero off, anything else on), since the prior rate now plays the
part the weight played. A change to the command line; the owner's call.

### 5.4 One prior rate per kind, or per window

**Recommended: one per run first.** Measure how much the fitted rate varies between 1-Mb windows on
HG002; go to windows only if the variation changes calls.

### 5.5 Reads or fragments

The allele-balance step counts fragments, so that two overlapping mates that both show a
sequencing error are not taken for two reads. **Recommended: fragments for the allele-balance kind
where the record has them**, reads elsewhere, as today.

## 6. How we know it works

Each run below is made three ways: today's penalties, the odds of this document, and no
correction. Each is made with read-stray on and off, scored against GIAB v4.2.1 with vcfeval on
SNPs and indels, and reported as false, missed and wrong genotype, with what changed listed
by uncorrected quality and read count.

| run | what it checks |
|---|---|
| HG002 30x, 50 random 1-Mb windows, with 0, 2, 5 and 10 % HG003 | the lost-heterozygote problem of §1.1 |
| HG002 30x, 63 Mb rich in duplications | the artifacts read-stray does not catch |
| HG002 5x and 10x, chromosome 20 | the heterozygotes the ramp and the step were added for (about 24,500 genome-wide at 10x) |
| HG002, HG003, HG004 at 300x, their benchmark regions | the deep one-sided artifacts the weight of 4 was set for |
| 63 tomato accessions at about 3x, tomato1's regions, against GATK's joint calls | the cohort at low depth |

The fitted prior rates are reported for each run, since how they vary across these corners is a
result in itself.

No merge bar is set in advance: the owner decides on the numbers.

## 7. Considered and not proposed

- **Scale each penalty by the uncorrected quality**, for example never take more than half of it.
  It would save the site of §1.1, but the half is a number with no meaning, and it would still
  never ask whether an artifact explains the shape better.
- **Turn the penalties off under read-stray.** Measured in §1.1: false SNPs 85 → 866 without
  contamination.
- **Lower the strand test's weight.** It moves one test of three; the allele-balance penalty alone
  hides 465 of the lost true SNPs at 10 % contamination.
- **Put the artifact into the genotype likelihood**, as a per-read mixture the genotype loop
  fits. That would let an artifact change a genotype as well as the site quality. Heavier, and
  the artifacts measured here are properties of the site, not of a sample's genotype. Left for
  after this one is measured.

## 8. What would go

If adopted, these become unnecessary and are removed after the §6 runs show what they would have
done is done by the odds: `STRAND_PENALTY_WEIGHT`, `BIAS_RAMP_NO_POWER_BELOW`,
`BIAS_RAMP_FULL_POWER_AT`, `ALLELE_BALANCE_NO_POWER_AT_OR_BELOW`,
`ALLELE_BALANCE_STEP_FEWEST_FRAGMENTS`, and the research switches `PVC_ALLELE_BALANCE_PENALTY` and
`PVC_ARTIFACT_PENALTIES`. `ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE` (the test is skipped when the
genotypes expect 90 % or more variant reads) may also go: a homozygous-variant sample with two
reference reads in 30 favours the real explanation without it. That is checked in the same runs.

## 9. Measured (2026-12-14)

HG002 30x, read-stray on. Every site that reached the correction was dumped with its uncorrected
quality and its four Bayes factors (`PVC_ARTIFACT_DUMP`), and scored offline against GIAB v4.2.1 by
position: *false* is a site written at no truth variant, *dropped* a truth SNP whose site was not
written. The penalties' column is read from the same runs' VCFs under today's penalties. The odds
use one combined kind (every shape free at once), rate 0.01, with the homozygous guard.

| run | penalties: false / dropped | odds: false / dropped |
|---|---|---|
| 50 windows, no HG003 | 358 / 32 | 422 / 30 |
| 2 % HG003 | 335 / 183 | 409 / 31 |
| 5 % HG003 | 322 / 485 | 391 / 28 |
| 10 % HG003 | 315 / 1,141 | 403 / 27 |
| 63 Mb rich in duplications, no HG003 | 4,093 / 753 | 7,511 / 212 |

**Contamination: the odds fix what they were built for.** At 10 % they drop 27 true SNPs where the
penalties drop 1,141.

**Without contamination they write more false sites, and on the duplication-rich regions far
more**: 3,418 more there, for 541 fewer dropped. No setting tried closes that gap:

- separate kinds (as §2.2), a combined kind, or both; rates from 0.001 to 0.1;
- a minimum site quality from 1 to 12;
- rates fitted by the alternation of §3.4, over the run or per band of uncorrected quality. Per
  band the fit is not identified at low quality: where the shape says little, the rate runs to
  its bound (up to 0.9).

**Why, as far as measured.** The false sites the penalties remove and the odds keep have a median
uncorrected quality of 15 to 21 and 4 to 16 variant reads, with several mild anomalies at once
(median log Bayes factors 2.6 for allele balance, 1.2 for strand, 2.8 for low base quality, on the
windows). At that depth the reads cannot say much against a real variant, and the odds say so. The
penalties remove them anyway: a tail charged at full weight, summed over three tests and subtracted
from a small quality, is stricter than the evidence. Without contamination most such sites are
false, so the strictness pays; with contamination many are true heterozygotes, and it does not.

**Two claims of this document were wrong:**

- §8: the homozygous guard is needed. Without it, under 10 % contamination, homozygous-variant
  sites with about 10 % reference reads (median uncorrected quality 450) were taken for
  allele-balance artifacts: 1,421 true SNPs dropped.
- §2: a site with a normal shape does not keep its quality whatever it is. The corrected quality
  cannot exceed what the shape rules out: at 30 reads with four kinds at 0.01, about 20. A site at
  316 was written at 16.5.

## 10. Penalties weakened as contamination rises (2026-12-14)

**Section 9 changes the reading of the odds.** At equal numbers of true SNPs dropped, the odds and
the penalties write about the same number of false sites; on the 63 Mb the odds write slightly
fewer (6,748 against 7,102 at about 270 dropped). Full-weight penalties are a stricter point on
the same trade-off curve. Which point is right depends on how many of the weak sites are real,
and contamination changes that. So the penalties are kept and weakened with the run's fitted
foreign share `s`: multiplied by `min(1, 0.003 / s)` (research switch
`PVC_PENALTY_CONTAMINATION_SCALE=on`, `PENALTY_FULL_UP_TO_FOREIGN_SHARE`). The 0.003 sits above the
share duplications alone give (0.0019 on the 63 Mb, 0.0007 on the windows) and below 2 %
contamination's (0.0105). **Empirical: chosen on the same runs it is measured on.**

Measured with vcfeval on HG002 30x, 50 random 1-Mb windows, read-stray on, SNPs. *Wrong genotype*
here is a call at a true variant with the wrong genotype (vcfeval's genotype-level false calls less
its allele-level ones).

| HG003 reads | fitted s | weight | penalties: false / missed / wrong genotype | weakened |
|---|---|---|---|---|
| 0 % | 0.0007 | 1 | 85 / 317 / 37 | byte-identical |
| 2 % | 0.0105 | 0.29 | 59 / 514 / 47 | 153 / 357 / 47 |
| 5 % | 0.024 | 0.13 | 43 / 885 / 59 | 260 / 418 / 59 |
| 10 % | 0.043 | 0.07 | 41 / 1,687 / 109 | 325 / 555 / 109 |

Indels, missed: 175 → 155, 206 → 150, 295 → 173 at 2, 5 and 10 %, false unchanged within 2.
Recovered true SNPs per extra false site: 1.7 at 2 %, 2.2 at 5 %, 4.0 at 10 %. For comparison,
read-stray off at 2 % gives 128 / 289 / 167.
