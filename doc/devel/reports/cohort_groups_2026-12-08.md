# Splitting a cohort into genetic groups from the psps, genome-wide and by region (2026-12-08)

*Research for `doc/devel/todo.md` topic 8 (population structure in the allele-frequency prior).
Branch `cohort-groups`. Nothing is built into pvc. The methods are Python scripts in
`benchmarks/cohort_groups/`. They read the genotype likelihoods that the inbreeding-segment model's
first pass writes from the psps (branch `windowed-f-en2`), so no genotype is ever called. Every figure
names its data, its cohort size and its depth. Laptop only, at most 3 threads.*

## 1. Answer

**How to split a cohort, genome-wide.**

1. Take each sample's expected allele copies at the cohort's two-allele SNP sites, from its genotype
   likelihoods. pvc's first pass already writes these likelihoods.
2. Build the samples' genetic covariance from those expected copies, leaving out the sites the
   hidden-duplication filter flags.
3. Keep an axis only if its eigenvalue, with the diagonal of the covariance set to zero, stands 1.5
   times above the largest eigenvalue that noise alone would give. This is the rule on branch
   `pop-structure`, here called the **Wigner rule** (§3.1).
4. Fit soft membership in axes + 1 groups by NGSadmix's model (§2), and pull each sample's frequency
   towards the cohort's by an amount that grows as its group gets smaller.

**Why the Wigner rule.** Of the four tests tried, it is the only one that never found structure where
there was none. It said 0 axes in every simulated single group:

- 10, 50 and 200 samples;
- 1x, 3x and 30x;
- with inbred samples;
- with a batch of noisy samples;
- with a batch whose reads are wrong at the same sites.

It found the real axes at F_ST 0.25 and 0.05 with 50 samples at 3x. Its blind spots are cheap:

- **Very weak structure (F_ST 0.01).** It finds nothing there. At that strength the pooled frequencies
  barely mislead the prior.
- **Cohorts of 10 samples or fewer.** It finds nothing there either. Groups of 3 to 5 samples give
  frequencies too noisy to help: they found more true heterozygotes but called about half as many
  false ones on top (§4.2).

**Hard groups, soft membership or continuous coordinates.** The question is what each gives the
genotype prior. Simulated, 50 samples at 3x, three groups at F_ST 0.25, number of axes set to the
truth:

| frequencies | outbred samples' fitted F (truth 0) | true heterozygotes found, of 120,173 | false heterozygotes |
|---|---|---|---|
| pooled (pvc today) | 0.10 to 0.26 | 83,440 | 10,928 |
| hard groups | 0.00 to 0.09 | 88,410 | 12,679 |
| soft membership | 0.00 to 0.06 | 88,864 | 12,939 |
| continuous coordinates | 0.00 to 0.07 | 88,443 | 12,668 |
| the true frequencies | 0.00 to 0.05 | 89,661 | 11,778 |

- **For outbred samples the three representations are within 0.5 in 100 of each other.** They
  recover 96 to 99 in 100 of what the true frequencies gain over the pooled ones.
- **Admixed samples separate them.** Hard groups put an admixed sample in one group, and its F comes
  out at up to 0.10. Soft and continuous both give 0.00 to 0.04 (§4.1).
- **I recommend soft membership.** It gives groups, which the frequency-spectrum study needs. The
  continuous coordinates do not.

**By region.** Group in windows of about 100 kb, and test each window's axes with the same rule.

- **No false regional structure on real psps.** In pvc's own 50-sample simulation, one population
  with eight introgressed blocks, none of the 91 background windows showed an axis, at 3x or 10x.
- **The blocks were found.** 24 of the 28 block windows did show one, and the window alone split the
  block's carriers from the rest exactly.
- **How many sites a window needs depends on how different the groups are, far more than on depth.**
  At 3x, about 50 common sites at F_ST 0.25, 200 to 400 at 0.10, and 800 to 1,600 at 0.05. A *common
  site* has cohort frequency between 0.05 and 0.95. At 10x about half as many; at 30x no fewer than
  at 10x.
- **Where regions share a few histories, pooling them works.** Clustering windows by the similarity
  of their local axes (lostruct's method) recovered three planted histories exactly. Grouping each
  window from all the windows of its cluster recovered groups a window alone could not: at F_ST 0.03,
  ARI 0.27 alone against 1.00 pooled. ARI, the *adjusted Rand index*, is 1 for identical groupings
  and 0 for chance.
- **Tomato does not show a few histories.** Every 100 kb window of tomato1 and every 200 kb window of
  tomato2 has one or two local axes. Clustering the windows gives no natural number of histories up
  to eight: the silhouette score, which measures how well windows fit their cluster, keeps rising.
  Tomato's regional structure looks like many local histories, so regions would have to be grouped
  one by one there, or by a model that lets membership change along the chromosome (§7).

**Tomato.**

- **tomato1** (63 runs, 80 regions of 100 kb) has 2 axes and three groups: 10, 7 and 46 runs. The
  grouping at about 3x is identical to full depth: ARI 1.00, axis coordinates correlated 0.999.
- **tomato2** (59 samples, about 5x) has 1 axis: 8 samples against 51.
- **Every second run of an accession lands beside its first run**, as it should.
- **Fitted F changes little.** Both cohorts are mostly inbred lines. Against the groups instead of the
  pooled frequencies, the median sample's F changes by 0.01 to 0.04. A few samples drop a lot:
  SRS3394697 from 0.38 to 0.04 at 3x.
- **No accession labels were available**, so §5 lists the groups for the owner to compare with what
  the accessions are.

**What the frequency-spectrum study gets (§6).** Per sample, and per region where regions are
grouped: a membership share in each of G groups, summing to 1. Groups are only as reliable as their
size allows:

- **Groups too small to be seen.** Below about 3 samples a group's alleles are too rare in a cohort of
  50 to pass the 0.05 cut that defines common sites.
- **Groups seen but with noisy frequencies.** Below about 5 samples a group's frequencies are too
  noisy to use on their own. The prior then pulls them towards the cohort's.

## 2. Methods tried

**Data in.** For every sample at every two-allele SNP site of the cohort, the likelihood of 0, 1 and 2
alternative copies. These are pvc's first-pass genotype likelihoods
(`PVC_AUTOZYGOSITY=estimate PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1 pvc call-from-psps` on branch
`windowed-f-en2`). They include each read group's calibrated error and, where fitted, contamination.
`emissions.py` reads the file.

**From likelihoods to expected copies.** A sample's expected alternative copies at a site are the
mean of its genotype posterior under a prior. At 3x the prior matters: with one read, the expected
copies sit close to the prior's. That is why PCAngsd iterates (below).

**Published methods, re-implemented in numpy** (`structure.py`). Installing PCAngsd itself was refused
by the session's permission checks, so I wrote its algorithm from the paper:

- **PCAngsd** (Meisner & Albrechtsen 2018). Each sample gets its own allele frequency at each site,
  from a straight-line fit to the leading axes. The expected copies are recomputed against those
  frequencies, and the fit repeated until it stops changing (15 to 76 rounds here). Its covariance
  keeps the genotype uncertainty on the diagonal. This is also how pvc's contamination fit builds its
  ancestry axes, except that the contamination fit does not iterate.
- **NGSadmix** (Skotte, Korneliussen & Albrechtsen 2013). Each sample is a mixture of G groups with
  shares Q, and each group has its own allele frequency at each site. Both are fitted to the
  likelihoods by EM, a maximum-likelihood fit. This gives *soft membership*.
- **Hard groups:** k-means on the leading axes.
- **lostruct** (Li & Ralph 2019). Each window's local structure is summarised by its top two axes.
  Windows are compared by the distance between those summaries, and clustered.

**Each sample's own frequency was always computed with that sample left out.** A sample's frequency
fitted with its own reads in it echoes its genotype back to it. A small group would then look like a
perfect fit.

**Simulations.** Two kinds:

- **Read counts drawn directly** (`glsim.py`). Each group's frequencies are drawn from shared ancestral
  frequencies by the Balding–Nichols model at a chosen F_ST. Ancestral frequencies follow a U-shaped
  spectrum, with many rare variants. Sample depths vary by about 40 in 100 around the mean, and inbred
  samples are 0.97 identical by descent. Errors are 1 in 100 reads. There is no mapping and no
  duplication. These cover the range cheaply: 6 to 1,000 samples, 1x to 30x.
- **pvc's own psps** of the inbreeding-segment simulation (`scripts/windowed_f/autozygosity_sim.py`;
  report `windowed_inbreeding_2026-12-06.md` §3.1). 50 samples over 12 Mb of tomato sequence at 3x and
  10x. The background is one random-mating population. Eight introgressed blocks are each carried, on
  one copy, by 2 to 11 inbred lines; donor variants sit every 147 bases.

The donor cohort of the stray-reads simulation was not used. Its psps are format 1.4, which the
current build refuses, and regenerating them was not worth it once the inbreeding simulation covered
the regional case.

## 3. How many axes are real

### 3.1 The four tests

- **The Wigner rule.** Take the covariance with its diagonal set to zero, so excess homozygosity does
  not enter it. Then keep each eigenvalue above 1.5 × 2s√N, where s is the spread of the off-diagonal
  entries and N the number of samples. 2s√N is where the eigenvalues of a matrix of pure noise end.
- **Tracy–Widom** (Patterson, Price & Reich 2006, EIGENSOFT's test). Each eigenvalue is tested against
  the distribution of the largest eigenvalue of pure noise, with the effective number of sites
  estimated from the eigenvalues themselves.
- **Parametric bootstrap.** Fit k + 1 groups by maximum likelihood, simulate cohorts from that fit
  with each sample's own read depth at each site, and compare the (k + 1)-th eigenvalue with the
  simulated ones (19 per axis).
- **Split-half.** Compute the axes from two disjoint halves of the sites, and keep those whose sample
  coordinates correlate at 0.9 or more.

### 3.2 Simulated cohorts (read counts drawn directly)

Axes found in three replicates. About 10,000 common sites each. Inbred: 50 to 70 in 100 samples at F
0.97.

| cohort | samples | depth | true axes | Wigner | Tracy–Widom | bootstrap | split-half |
|---|---|---|---|---|---|---|---|
| one group | 50 | 3x | 0 | 0 0 0 | 0 0 0 | 0 0 0 | 0 0 0 |
| one group, inbred | 10 | 3x | 0 | 0 0 0 | 0 0 0 | 0 0 0 | 0 0 1 |
| one group, inbred | 50 | 1x | 0 | 0 0 0 | 2 0 0 | 0 0 0 | 0 0 0 |
| one group, inbred | 50 | 3x | 0 | 0 0 0 | 1 0 0 | 0 0 5 | 0 0 0 |
| one group, inbred | 50 | 30x | 0 | 0 0 0 | 0 0 0 | 0 0 0 | 0 0 0 |
| one group, inbred | 200 | 3x | 0 | 0 0 0 | 10 10 10 | 0 0 0 | 0 0 0 |
| one group, 15 samples with 4 in 100 read errors | 50 | 3x | 0 | 0 0 0 | 1 0 0 | 0 0 0 | 0 0 0 |
| one group, 15 samples with 30 in 100 errors at the same 1 in 20 sites | 50 | 3x | 0 | 0 0 0 | 1 0 0 | 0 5 5 | 0 0 0 |
| three groups, F_ST 0.25 | 50 | 3x | 2 | 2 2 2 | 9 3 2 | 2 2 2 | 2 2 2 |
| three groups, F_ST 0.05 | 50 | 3x | 2 | 2 2 2 | 5 7 4 | 5 2 5 | 2 2 2 |
| three groups, F_ST 0.05 | 50 | 1x | 2 | 2 1 1 | 1 6 3 | 2 2 5 | 2 2 2 |
| three groups, F_ST 0.01 | 50 | 3x | 2 | 0 0 0 | 2 4 5 | 5 2 5 | 0 0 0 |
| three groups, F_ST 0.01 | 50 | 30x | 2 | 1 0 0 | 0 0 0 | 5 5 5 | 0 0 0 |
| two groups, F_ST 0.10, 10 admixed | 50 | 3x | 1 | 1 1 1 | 1 3 7 | 1 1 1 | 1 1 1 |
| two groups of 3, F_ST 0.25 | 6 | 3x | 1 | 0 0 0 | 0 0 0 | 1 1 1 | 1 1 6 |
| three groups of 2, F_ST 0.25 | 6 | 3x | 2 | 0 0 0 | 0 0 0 | 2 2 2 | 3 2 3 |
| two groups of 5, F_ST 0.05 | 10 | 3x | 1 | 0 0 0 | 0 0 0 | 5 5 5 | 3 1 1 |
| three groups, F_ST 0.25 | 10 | 3x | 2 | 0 0 0 | 0 0 0 | 2 2 2 | 2 2 2 |

What each test does:

- **Tracy–Widom is unusable here.** It found 10 axes in each replicate of a single group of 200
  samples. Its noise model assumes every sample is equally noisy. Inbred samples and uneven depth break
  that.
- **The bootstrap sees small cohorts' groups, but over-calls.** It is the only test that found the
  groups in 6 and 10 samples. It also found 5 axes where there were 2 or none, and read shared
  systematic errors as structure.

  Its null is hard to calibrate. Maximum-likelihood group frequencies at 3x are pushed towards 0 and
  1, which leaves the simulated cohorts too little genotype noise. A pull of 4 pseudo-copies towards
  the cohort frequency fixed most, not all, of that. Once one test passes by chance (1 time in 20), the
  later nulls are drawn from an arbitrary split and pass too, which is where the runs of 5 come from.
- **Split-half works in simulation and fails on tomato.** In tomato different chromosomes carry
  different groupings (§5), so axes from odd and even chromosomes do not agree.
- **The Wigner rule never invents an axis.** It misses F_ST 0.01, and every structure in 10 samples or
  fewer.

**The Wigner rule's 1.5 margin was set on branch `pop-structure`, not tuned here.** It is a knob, and
the one-group rows are the evidence that it is high enough at 50 samples. On the real cohorts below,
the last eigenvalue it kept stands 3 to 5 times above the next one (7.3 against 2.2 in tomato1 at 3x, 30.1 against 6.0 in tomato2), so the margin did not
decide anything there.

### 3.3 Real psps

| cohort | samples | depth | common sites | leading eigenvalues | Wigner | Tracy–Widom | split-half (odd vs even chromosomes) |
|---|---|---|---|---|---|---|---|
| inbreeding simulation (one population, eight blocks) | 50 | 3x | 15,751 | 3.18 2.45 1.08 0.73 0.51 0.34 0.03 | 2 | 6 | 0 |
| same | 50 | 10x | 17,671 | 5.71 4.60 1.86 1.49 0.97 0.55 0.02 | 2 | 6 | 0 |
| tomato1 | 63 | about 3x | 78,474 | 13.1 7.3 2.2 1.8 1.5 1.3 | 2 | 2 | 0 |
| tomato1 | 63 | full (about 10x) | 81,106 | 23.8 13.1 3.7 3.2 2.8 2.4 | 2 | 2 | 0 |
| tomato2 | 59 | about 5x | 95,148 | 30.1 6.0 3.3 2.3 1.8 1.0 | 1 | 6 | 0 |

**In the inbreeding simulation, the six leading eigenvalues are real.** Each is one or more of the
introgressed blocks. Donor variants are seven times as dense as background ones, so over half of the
common sites are donor sites. The Wigner rule's 2 axes are the two strongest blocks. Genome-wide axes
mix regional histories, which is the reason to group by region (§4.3).

The bootstrap on tomato1 at 3x called all 8 axes it tested. Each eigenvalue stood 10 to 400 times above
its null, because the read depths it simulates from are recovered approximately from the likelihoods.
Its result there is not usable.

## 4. What each representation gives the prior

### 4.1 Genome-wide, simulated (read counts drawn directly)

Outbred samples only, unless stated. Each sample's frequency is computed with that sample left out.
Its F is fitted against those frequencies, then its genotypes are called from the posterior with that
F. *Found:* true heterozygotes called heterozygous. *False:* homozygotes called heterozygous. Number of
axes: the truth.

| cohort | depth | frequencies | outbred F | found | false |
|---|---|---|---|---|---|
| 42 in three groups at F_ST 0.25, 8 admixed | 3x | pooled | 0.10 to 0.26 | 83,440 of 120,173 | 10,928 |
| | | hard | 0.00 to 0.09 | 88,410 | 12,679 |
| | | soft | 0.00 to 0.06 | 88,864 | 12,939 |
| | | soft, pulled towards the cohort (10 pseudo-copies) | 0.00 to 0.09 | 88,540 | 12,597 |
| | | continuous | 0.00 to 0.07 | 88,443 | 12,668 |
| | | truth | 0.00 to 0.05 | 89,661 | 11,778 |
| the same, admixed samples | 3x | pooled / hard / soft / continuous / truth | 0.00–0.10 / 0.01–0.10 / 0.00–0.04 / 0.00–0.04 / 0.00–0.03 | 19,622 / 19,355 / 19,895 / 19,879 / 19,948 of 26,770 | 3,137 / 3,164 / 3,084 / 3,072 / 2,957 |
| the same | 10x | pooled | 0.12 to 0.26 | 116,174 | 1,694 |
| | | soft | 0.00 to 0.06 | 116,547 | 1,540 |
| | | soft, pulled | 0.00 to 0.10 | 116,625 | 1,635 |
| | | truth | 0.00 to 0.03 | 116,775 | 1,533 |
| the same at F_ST 0.05 | 3x | pooled | 0.00 to 0.09 | 112,516 of 151,656 | 15,511 |
| | | soft | 0.00 to 0.05 | 112,884 | 15,842 |
| | | soft, pulled | 0.00 to 0.05 | 113,268 | 15,674 |
| | | truth | 0.00 to 0.04 | 113,988 | 14,767 |
| one group of 50, half inbred | 3x | every representation | 0.00 to 0.06 | 83,012 of 109,825 | 10,642 |

- **At 3x the structured priors also call more false heterozygotes than the true frequencies do**:
  about 1,000 more at F_ST 0.25. They expect more heterozygotes than pooled frequencies with an
  inflated F, which is right, and their own frequencies are noisier than the truth. At 10x the excess
  disappears.
- **With no structure every representation collapses to the pooled prior exactly**, because no axis is
  fitted.

### 4.2 Small groups

| cohort | depth | frequencies | outbred F | found | false |
|---|---|---|---|---|---|
| 30 samples: groups of 14, 13 and 3, F_ST 0.25 | 3x | pooled | 0.10 to 0.29 | 63,428 of 85,967 | 6,550 |
| | | soft | 0.00 to 0.12 | 66,003 | 7,753 |
| | | soft, pulled | 0.00 to 0.19 | 65,877 | 7,395 |
| | | truth | 0.00 to 0.05 | 67,203 | 7,014 |
| 8 samples: two groups of 4, F_ST 0.25 | 3x | pooled | 0.12 to 0.18 | 15,060 of 22,937 | 2,830 |
| | | soft | 0.01 to 0.10 | 15,772 | 3,397 |
| | | soft, pulled | 0.05 to 0.12 | 15,592 | 3,075 |
| | | truth | 0.00 to 0.04 | 16,549 | 2,612 |

**Small groups' frequencies cost false heterozygotes.**

- With 8 samples, soft membership finds 712 more true heterozygotes than the pooled prior and calls 567
  more false ones.
- Pulling the frequencies towards the cohort's by 10 pseudo-copies (5 samples' worth) halves the false
  ones (245 more) and keeps three quarters of the gain (532).
- With the group of 3 in 30 samples, the pull cuts the extra false heterozygotes from 1,203 to 845 and
  keeps 2,449 of 2,575 extra true ones.
- With groups of 14 to 20 the pull is nearly neutral at 3x, and costs 95 false heterozygotes at 10x.

The 10 pseudo-copies are a knob I set, not one fitted.

### 4.3 By region

**Sites a window needs.** Simulated, 50 samples in three groups, half inbred. Windows of m consecutive
common sites, grouped from the window alone into the true number of groups. Median ARI against the
truth, then the 10th percentile in brackets:

| F_ST | depth | 25 | 50 | 100 | 200 | 400 | 800 | 1,600 sites |
|---|---|---|---|---|---|---|---|---|
| 0.25 | 1x | 0.34 (0.18) | 0.71 (0.53) | 0.95 (0.87) | 1.00 (0.95) | 1.00 | 1.00 | 1.00 |
| 0.25 | 3x | 0.76 (0.50) | 1.00 (0.84) | 1.00 (0.95) | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.25 | 10x | 0.88 (0.73) | 1.00 (0.90) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.10 | 1x | 0.06 | 0.10 | 0.23 | 0.47 (0.26) | 0.84 (0.49) | 1.00 (0.94) | 1.00 |
| 0.10 | 3x | 0.11 | 0.34 | 0.69 (0.47) | 0.93 (0.84) | 1.00 | 1.00 | 1.00 |
| 0.10 | 10x | 0.18 | 0.55 | 0.88 (0.76) | 1.00 (0.94) | 1.00 | 1.00 | 1.00 |
| 0.05 | 1x | 0.04 | 0.06 | 0.09 | 0.13 | 0.23 | 0.41 | 0.42 |
| 0.05 | 3x | 0.05 | 0.14 | 0.23 | 0.41 | 0.75 (0.36) | 1.00 (0.43) | 1.00 |
| 0.05 | 10x | 0.09 | 0.19 | 0.28 | 0.60 (0.37) | 0.94 (0.82) | 1.00 | 1.00 |

30x gave the same as 10x to within 0.07. For scale: tomato1 has a median of 380 common sites per
100 kb, tomato2 96 per 200 kb, the inbreeding simulation 85 per 100 kb.

**A few histories, pooled.** Simulated: 80 regions of 500 sites (about 260 common sites each), 50
samples in three groups. Two introgressions, each carried on both copies by its own 10 to 12 samples,
in 15 and 12 regions. Windows clustered by their lostruct distance:

| depth | background F_ST | windows clustered into 3: ARI against the true histories | grouping, one region alone (median ARI) | grouping, all regions of its cluster |
|---|---|---|---|---|
| 3x | 0.10 | 1.00 | 1.00 / 1.00 / 0.98 | 1.00 / 1.00 / 1.00 |
| 3x | 0.03 | 1.00 | 0.27 / 0.36 / 0.46 | 1.00 / 1.00 / 0.77 |
| 10x | 0.10 | 1.00 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 |
| 10x | 0.03 | 1.00 | 0.29 / 0.33 / 0.40 | 1.00 / 1.00 / 0.75 |

Each grouping column is background / first introgression / second. The silhouette score picked 3
clusters at F_ST 0.10 (0.53 against at most 0.41 for 2 or 4 clusters). At F_ST 0.03 it barely did
(0.28 against 0.25 for 4 clusters).

**The inbreeding simulation's psps, windows of 100 kb.**

| depth | background windows with an axis | block windows with an axis | block windows whose split matches the carriers (ARI 1.00) |
|---|---|---|---|
| 3x | 0 of 91 | 24 of 28 | 24 of 24 |
| 10x | 0 of 91 | 21 of 28 | 21 of 21 |

The missed windows belong to the two blocks with the fewest carriers: block 2 (2 lines) and block 0
(3 lines), each carried on one copy. Their donor alleles sit at cohort frequency 0.02 to 0.03, below
the 0.05 cut, so the windows never see them.

**Tomato by region.**

| cohort | window | windows with ≥ 50 common sites | with 0 / 1 / 2 local axes | silhouette, 2 → 8 clusters of windows |
|---|---|---|---|---|
| tomato1, about 3x | 100 kb | 141 | 0 / 93 / 48 | 0.11 → 0.30, still rising |
| tomato2, about 5x | 200 kb | 201 | 0 / 190 / 11 | 0.13 → 0.39, still rising |

## 5. Tomato groups, for the owner to compare with the accessions

Genome-wide, 2 axes, k-means into three groups. The same at about 3x and at full depth:

- **tomato1, group A (10):** SRS3394606, 626, 686, 695, 696, 697, 698, 709, 710, 713.
- **tomato1, group B (7):** SRS3394599, 633, 663, 689 (both runs), 701, 702.
- **tomato1, group C (46):** the rest.
- **tomato2, 1 axis, group of 8:** SRS1839215, 219, 220, 221, 226, 264, 372, 379. The rest (51) form
  the other group.

**Fitted F against the pooled frequencies, then against each sample's continuous frequency** (median,
with the minimum in brackets). tomato1 at full depth:

- A: 0.96 (0.36) → 0.95 (0.18);
- B: 0.99 (0.96) → 0.96 (0.84);
- C: 0.98 (0.79) → 0.97 (0.72).

tomato2:

- the group of 8: 0.94 (0.18) → 0.90 (0.00);
- the rest: 0.99 → 0.98.

Inside the 46-run group C there are tight clusters of near-identical runs, for example SRS3394605, 632,
691, 705 and 706. These are relatives rather than population groups. With 8 axes, k-means splits them
into groups of 3 to 6 (`tmp/out/t63x3f.samples.tsv`).

## 6. For the frequency-spectrum study

- **Form of the labels.** Per sample, a membership share in each of G groups (NGSadmix Q), summing to
  1. By region: one such vector per sample per window, or per cluster of windows where windows share
  a history. A hard label is the largest share. I would use it only where that share is at least 0.9.
  Admixed samples have no hard label.
- **Group sizes.**
  - A group shows up only if its carriers' alleles pass the 0.05 cut: about 3 samples in 50 carrying
    a block on one copy do not.
  - Groups of 3 to 5 samples are seen, but their frequencies are noisy enough that the prior should
    pull them towards the cohort's (§4.2).
  - A frequency spectrum per group needs more than that. I would not give a group its own spectrum
    below about 10 samples.
- **One group is a legitimate answer** and the commonest at small cohort sizes: the Wigner rule gives 0
  axes below 10 samples, and in every structure-free simulation.

## 7. Across the range, and what is not settled

- **One sample:** nothing to group. If a cohort's groups have already been fitted, the sample's
  membership can be fitted against their frequencies with its own likelihoods. That is NGSadmix with
  the frequencies fixed, cheap and untested here. Otherwise it gets the pooled prior, today's
  behaviour.
- **2 to 10 samples:** the Wigner rule finds no axis, so the prior is pooled. The bootstrap could see
  structure here, but it over-calls elsewhere. If small cohorts matter, its null is the thing to fix.
- **Thousands of samples:** one thread, 5,000 common sites, simulated at 3x:

  | step | 250 samples | 1,000 samples |
  |---|---|---|
  | pooled frequencies (EM) | 4.7 s | 14 s |
  | covariance | 0.3 s | 0.2 s |
  | Wigner rule | under 0.1 s | under 0.1 s |
  | PCAngsd (15 to 22 rounds) | 0.8 s | 3.6 s |
  | NGSadmix, 100 rounds | 11.6 s | 43 s |

  NGSadmix and the EM grow with samples × sites, the covariance with samples² × sites. At 2,000 samples
  and 100,000 sites the covariance would be the cost pvc's contamination fit already measures (40 s on
  one thread at 2,000 × 35,000). The axes can be fitted on at most 1,000 samples and the rest
  projected.
- **Depth:** 3x and full depth gave identical tomato1 groups. In simulation, 1x needs two to four times
  the sites of 3x, and 3x about twice those of 10x.
- **Noise:**
  - The hidden-duplication sites were left out of tomato: 20,066 records flagged in tomato1's calls.
  - Random read errors in a batch (4 in 100 in 15 samples) created no axis under any test except
    Tracy–Widom.
  - Errors shared at the same sites across a batch did, under the bootstrap. pvc's error-prone-site
    class should be removed from the sites before the covariance is built, as the hidden-duplication
    sites are.
- **Not settled:**
  1. Tomato's regional structure does not cluster into a few histories. The model that fits it is
     membership that changes along each chromosome: a hidden Markov model per sample over the groups,
     with the groups' frequencies shared. It is local-ancestry inference, with the same machinery as
     the inbreeding-segment model. I did not build it.
  2. The 10 pseudo-copies and the Wigner margin of 1.5 are set, not fitted.
  3. Nothing here was run through calling. The genotype counts of §4 come from a most-probable call
     under the prior, not from pvc.

## 8. Files

- `benchmarks/cohort_groups/structure.py`: the methods.
- `glsim.py`: the read-count simulator.
- `emissions.py`: reads pvc's first-pass likelihood file.
- `exp_axes.py`, `exp_representations.py`, `exp_regional.py`: §3.2, §4.1–4.2 and §4.3's simulated
  tables.
- `real_cohort.py`, `real_regional.py`: §3.3, §4.3's real tables and §5. Set `SKIP_BOOTSTRAP=1` to skip
  the bootstrap.
- `exp_thinning.py`: §9, one common site per genome segment.
- `run_emissions.sh`: writes the likelihood file from psps.
- **Inputs:**
  - tomato1 and tomato2 likelihoods, written 2026-12-06 by branch `windowed-f` from the candidate
    checkout's psps (tomato1) and `pop_var_caller-local-inbreeding/tmp/t2f/psps` (tomato2), in
    `pop_var_caller-windowed-f/tmp/{rel_t63x3f,rel_t63f,t2_v5}` (moved 2026-12-15, when that
    worktree was removed, to `pop_var_caller-principled/tmp/from_windowed_f/`);
  - the inbreeding simulation's likelihoods, written today by `windowed-f-en2`'s build
    (`tmp/bin/pvc_wen2`) from `pop_var_caller-windowed-f-en2/tmp/m/psps/sim_c50_{3x,10x}`;
  - hidden-duplication positions from `pop_var_caller-windowed-f-en2/tmp/m/{t63x3f,t63f,t2}/base/calls.vcf.gz`.
- **Outputs** (not committed): this worktree's `tmp/out/` and `tmp/psp_runs/`.

## 9. One common site per genome segment (added 2026-12-08, after the owner's question)

**Question.** The owner proposed fitting the groups on one common site per segment of the analysed
genome, rather than on every common site: fewer sites, and a stretch dense in variants (a wild
introgression) no longer outvotes the rest. Owner decision after reading the first answer: 5,000
segments. This section checks that number. Script: `benchmarks/cohort_groups/exp_thinning.py`.

**How.** Common sites as in §3 (pooled minor-allele frequency 0.05 to 0.95). The analysed genome is
the stretches the sites cover (a gap over 100 kb ends a stretch: the tomato likelihood files hold
about 160 windows of 100 to 200 kb, not whole chromosomes). It is cut into S equal segments and the
site with the lowest random rank in each is kept; three draws of the ranks. The Wigner rule is
applied to the kept sites and the groups are fitted at the number of axes it keeps. Real cohorts are
compared with the fit on every common site (adjusted Rand index of the hard groups; largest change
in any sample's share). Simulated cohorts (independent sites, so a segment's site is a random site)
are compared with the true groups.

**Real cohorts.** Wigner axes, then agreement with every common site, the same in all three draws
unless shown:

| cohort | every common site | 1,000 segments | 5,000 segments | 10,000 segments |
|---|---|---|---|---|
| tomato1, 63 samples, about 3x | 78,474 sites, 2 axes | 997 sites, 2 axes, ARI 0.89–0.94 | 4,912 sites, 2 axes, ARI 0.89 | 9,545 sites, 2 axes, ARI 0.89 |
| tomato2, 59 samples, about 5x | 95,148 sites, 1 axis | 996 sites, 1 axis, ARI 0.82 | 4,370 sites, 1 axis, ARI 0.82 | 7,703 sites, 1 axis, ARI 0.91 |

The disagreement does not shrink from 1,000 to 10,000 segments, so it is not noise from having
fewer sites: spacing the sites changes how the genome is weighted. At 5,000 segments:

- tomato1's hard groups go from 10, 7 and 46 samples to 11, 8 and 44. One sample's largest share
  changes group (SRS3394714). The members of the group of 10 come out purer: SRS3394606's share in
  it goes from 0.66 to 0.91, SRS3394713's from 0.64 to 0.87. 12 of 63 samples change a share by more
  than 0.1, at most by 0.26.
- tomato2's group of 8 keeps its size. Two samples' largest share changes group (SRS1839244,
  SRS1839264); 7 of 59 change a share by more than 0.1, at most by 0.29 (SRS1839372, 0.71 → 1.00).

Which weighting is nearer the truth cannot be told without labels.

**The inbreeding simulation** (one population, eight introgressed blocks; §3.3), where any axis is a
block, not a group. Thinning did **not** remove the two block axes: 2 axes at 5,000 and 10,000
segments in every draw, and at 1,000 in 1 draw of 3. The leading eigenvalue fell from 1.57 to about
1.43 times the noise edge. The blocks are long enough that one site per segment still gives them a
large share of the sites. So spacing the sites does not protect a genome-wide fit from a few strong
regional histories; the regional fit (§4.3) is what would.

**Simulated groups** (§3.2's cohorts, 50 samples, 30,000 simulated sites, about 15,600 common).
Runs, out of 3, in which the Wigner rule found both true axes; the adjusted Rand index against the
true groups was 1.00 whenever it did, and 0.74 when it found one:

| cohort | every common site | 1,000 | 5,000 | 10,000 |
|---|---|---|---|---|
| three groups, F_ST 0.25, 3x | 3 | 3 | 3 | 3 |
| three groups, F_ST 0.05, 3x | 3 | 0 | 2 | 3 |
| three groups, F_ST 0.05, 1x | 1 | 0 | 0 | 1 |
| one group, inbred, 3x (no true axis) | 0 found in 3 | 0 in 3 | 0 in 3 | 0 in 3 |

**Reading.** At 5,000 segments nothing changes for groups as distinct as tomato's, and no false axis
appears. Groups at F_ST 0.05 are sometimes merged; the owner judged structure that weak irrelevant
to the prior. The fit is faster in proportion to the sites (about 3 to 15 s against 9 to 39 s per
simulated cohort here, Python, 3 threads).
