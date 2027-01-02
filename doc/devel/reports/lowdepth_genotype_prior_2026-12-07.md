# Low-depth genotype calibration: the one-sample prior counted too many heterozygotes

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `em-next2` was set aside for the base-quality recalibration, which is in `main` since 2027-01-02. See [`todo.md`](../todo.md), topic 2.

*2026-12-07, branch `lowdepth-gt` from `em-next` (a87b5680). HG002 chromosome 20 at 3×, 5×, 10× and
30×, one sample, parameters estimated from the run; tomato, 63 accessions over 80 regions at full
depth and thinned to about 3×. Scripts and runs under `tmp/` of the worktree.*

## Answer

**The prior was mis-specified, through the fit that supplies it, and the fix is in the fit's read
model.** At one sample the genotype prior's heterozygote-to-hom-alt ratio is the fitted density's
own. The fit counted clusters of poor-quality bases as heterozygotes, because its read model had one
error rate per read group, and that pushed the ratio to **4.1 heterozygotes for every hom-alt at 3×
and 3.4 at 10× and 30×**, where GIAB's truth at the same positions holds **1.85**. With a 4.1 : 1
prior, a site showing two variant reads and no reference read lands at a posterior of 0.50 between
`0/1` and `1/1`; **28 in 100 such sites are truly heterozygous**.

The fix charges each read that the fit takes to be an error its own claimed quality, exactly as
calling already does. The ratio falls to 2.6–2.8 at every depth, the (0 ref, 2 alt) posterior to
0.41 at 3× and 0.37 at 10×, and the call there is `1/1` with a margin a parameter wobble cannot
cross. **It does not reach the truth fraction** (0.28 at 3×, 0.19 at 10×): census positions outside
GIAB's confident regions, and single disagreeing reads at 3×, still inflate the heterozygosity. Both
are measured below.

**Effect, missed SNPs at candidate-main's false-SNP count** (vcfeval, genotype must match):

| depth | candidate-main | em-next | this branch | this branch, em-next's error calibration |
|---:|---:|---:|---:|---:|
| 3× (4,686 false) | 37,919 | 50,131 | **37,108** | 37,111 |
| 10× (820 false) | 4,527 | 4,052 | 4,026 | **4,014** |
| 30× (138 false) | 547 | **523** | 582 | **521** |

**The 30× loss comes from a side effect, not from the prior.** The same fit hands calling its error
multiplier and its share of noisy sites. With reads weighed, the noisy class nearly vanishes and the
multiplier rises from 0.50 to 0.68; calling the same psps with the new prior and em-next's
calibration (last column) is the best of the four at every depth. **Recommendation:** keep the fit
change, and treat the calibration it now hands to calling as the open question — the calling path
needs the noisy class for something the fit no longer needs it for (§6).

Tomato: the cohort prior is unchanged and none of the builds is on a knife-edge there; heterozygous
calls inside the owner's homozygous blocks fall by 159 at about 3× and 67 at full depth (§5).

Commits: `e100319b` (the fit change, tests, spec), and this report's commit.

**Added the same day (§8):** `e100319b` broke the fit's convergence wherever many reads reach the
cap of one half — all three starts at the 200-pass limit and four hours on tomato at full depth.
`50eb5e71` makes the cap smooth and the maximisation and slopes match the likelihood; tomato
converges in 26 full-data passes again. On HG002 the corrected fit reaches a different maximum,
which moves the error calibration handed to calling by orders of magnitude; that is open.

## 1. What the truth says

At GIAB-confident chromosome-20 positions, reads counted by `bcftools mpileup` (mapping quality ≥ 20,
base quality ≥ 13), the share of sites truly heterozygous among those truly variant, by what the
sample's reads showed. *(0 ref, k alt)* means no reference read and *k* variant reads. Positions with
no truth record are `0/0`. 5× is the 10× alignment halved (`samtools --subsample 0.5`).

| reads shown | 3× | 5× | 10× |
|---|---:|---:|---:|
| 0 ref, 1 alt | 0.44 (3,834 of 8,694) | 0.44 | 0.28 |
| 0 ref, 2 alt | **0.28** (2,459 of 8,730) | **0.29** (1,178 of 4,098) | **0.20** (71 of 361) |
| 0 ref, 3 alt | 0.17 (1,083 of 6,505) | 0.16 | 0.14 |
| 0 ref, 4 alt | 0.09 | 0.09 | 0.08 |
| 1 ref, 1 alt | 0.998 (but 11,073 of 16,345 such sites are `0/0`) | 0.998 | 0.98 |
| 1 ref, 2 alt | 0.996 | 0.999 | 0.98 |
| 1 ref, 3 alt | 0.997 | 0.995 | 0.995 |

`0/0` is rare at (0 ref, 2 alt): 40 of 8,779 sites at 3×. So the posterior of `0/1` there should be
about 0.28 at 3× and 5×, and a little lower at 10×, where the sites with only two reads are the
thinly covered ones. At 30× there are 14 such sites, too few to say anything.

The same fractions follow from the read likelihood and the truth's own ratio. Each read is a half
under `0/1` and nearly one under `1/1`, so two variant reads favour `1/1` by 4 to 1; with 1.85
heterozygotes for every hom-alt the posterior of `0/1` is `(1.85/4) / (1 + 1.85/4)` = 0.32. Three
reads: `(1.85/8) / (1 + 1.85/8)` = 0.19, against 0.17 measured.

## 2. Where the 4 : 1 came from

**The arithmetic.** At one diploid sample with no cohort to add, the prior is a Dirichlet with
concentrations `α_ref` and `α_alt` (`calling_priors.md` §3.1, §4), and

```text
P(0/1) : P(1/1)  =  2·α_ref·α_alt : α_alt·(1 + α_alt)  =  2·α_ref : (1 + α_alt)
```

The HG002 3× parameters file held `α_ref` = 2.041 and `α_alt` = 0.00246: **4.07 : 1**. The read
likelihood ratio at (0 ref, 2 alt) is PL 6, a factor of 4 against `0/1`, so

```text
posterior of 0/1  =  (4.07 / 4) / (1 + 4.07 / 4)  =  0.504
```

which is the 0.505 the merge agent saw. The soft-clip rescue's run had `α_ref` = 1.980, a ratio of
3.96 and a posterior of 0.497. **A three-percent move in `α_ref` crossed one half.**

**The parts that do not set it, checked:**

- **The site-quality count prior** (`calling_quality.md` §5.4, the false-singletons fix) sets QUAL,
  the odds the site is variant at all. It does not enter the genotype posterior.
- **The inbreeding coefficient** is 0 for HG002 (`warrant = "defaulted"`); at zero the mixture of
  §3.2 is the random-mating term alone.
- **The cohort term** of §6 is zero at one sample.

**What does set it.** Since `ordinary_site_prior_moments.md` §2 the pair is solved from two
integrals of the fitted frequency density, the expected heterozygosity `H` and the mean alternative
frequency `E[f]`. For one sample those are its own `P(het)` and `P(het)/2 + P(hom-alt)`, so the
ratio is just what the fit measured: at 30×, `H` = 0.00159 and `E[f²]` = `E[f] − H/2` = 0.00047, a
ratio of 3.4. **The spec's arithmetic is right; its input was wrong.** The spec's own "defensible
2 : 1" of §2.3 is the neutral shape, and §4.1 replaced it with the fitted density deliberately.

**Is 1.85 the right target?** It is HG002's ratio over the 1.79 million census positions in GIAB's
confident regions: 1,465 heterozygous and 792 hom-alt SNPs. Over all of chromosome 20, pvc's own 30×
calls give 1.8 (65,858 heterozygous genotypes, 36,535 hom-alt).

## 3. Why the fit counted too many heterozygotes

The fit's per-position genotype posteriors were dumped beside each census position (an
environment-gated dump in `estimate-parameters`, not committed) and joined to GIAB.

**At 30×**, where a genotype is not in doubt:

| census positions | count | heterozygote mass | hom-alt mass |
|---|---:|---:|---:|
| confident, truth `0/1` | 1,465 | 1,386 | 0 |
| confident, truth `1/1` | 908 (792 SNPs) | 3 | 781 |
| confident, truth `0/0` | 1,787,218 | **502** | 0 |
| outside the confident regions | 212,418 | **1,281** | 161 |

In **461 of the 502** heterozygote-mass units on true `0/0` positions, the variant bases average
below Phred 20. At chr20:265,079 the census holds 27 reads and 7 G; all 27 have mapping quality 60
and the seven G are Phred 5 to 7 (`samtools mpileup -Q 0 -s`). With one error rate per read group
(1.4 in 1,000 at 30×), seven disagreeing reads in 27 has no explanation but a heterozygote. Outside
the confident regions 338 of the heterozygote mass is on such bases and 769 on bases at Phred 20 or
better.

**At 3×** the confident `0/0` positions carried 1,623 heterozygote-mass units, three times the 30×
figure: a single poor base among three reads looks as much like a heterozygote as seven among 27.

## 4. The fix and what it does

**The change** (`e100319b`). Each non-reference census entry carries the summed Phred its reads
claimed (census version 8, two bytes an entry). A read the fit takes to be an error — every
non-reference read under the all-reference genotype, every read not on the candidate allele
otherwise — is charged

```text
ε · (ε̄ / ē) / 3,     capped so that ε · (ε̄ / ē) ≤ ½
```

`ε` is the read group's fitted rate, `ε̄` the geometric mean of the entry's claimed errors, `ē` the
read group's arithmetic mean claimed error. That is calling's calibrated error and its cap
(`read_likelihoods.md` §3.2). The factor `ε̄/ē` does not depend on `ε`, so every maximisation and
every slope in the error rates is unchanged; the fit's
`plain_passes_never_lower_the_log_likelihood` test still passes. Spec: `calling_priors.md` §4.3,
`parameter_prepass_joint_fit.md` §3.1.

**The fitted prior, HG002:**

| depth | `α_ref`, em-next | `α_ref`, this branch | prior `0/1 : 1/1` | expected heterozygosity | noisy share | multiplier |
|---:|---:|---:|---:|---:|---:|---:|
| 3× | 2.04 | 1.39 | 2.78 | 0.00161 → 0.00115 | 0.039 → 0.5 (one class) | 0.36 → 1.40 |
| 10× | 1.69 | 1.32 | 2.64 | 0.00155 → 0.00121 | 0.0127 → 0.0001 | 0.50 → 0.70 |
| 30× | 1.69 | 1.35 | 2.71 | 0.00159 → 0.00127 | 0.0121 → 0.0003 | 0.50 → 0.68 |

At 3× the noisy class is no longer determined (its share sits at a half with both multipliers
equal), which is the single-class model.

**Calibration, called SNPs in the confident regions, binned by the called genotype's posterior**
(fraction of calls whose genotype matches GIAB):

| posterior | 3× em-next | 3× this branch | 10× em-next | 10× this branch |
|---|---:|---:|---:|---:|
| 0.50–0.60 | 0.29 (8,130 calls) | 0.71 (8,329) | 0.71 (404) | 0.33 (151) |
| 0.60–0.70 | 0.82 (6,539) | 0.58 (113) | 0.58 (128) | 0.65 (408) |
| 0.70–0.80 | 0.89 (4,343) | 0.82 (6,632) | 0.82 (684) | 0.79 (688) |
| 0.80–0.90 | 0.92 (2,728) | 0.89 (4,567) | 0.85 (1,200) | 0.86 (1,102) |
| 0.90–0.99 | 0.90 (2,967) | 0.92 (5,360) | 0.96 (10,522) | 0.93 (7,347) |
| 0.99–1 | 0.993 (13,863) | 0.993 (13,742) | 0.996 (55,323) | 0.994 (58,981) |

At 3× em-next's 8,130 calls at posterior 0.50–0.60 were right 29 times in 100 — they were the
(0 ref, 2 alt) sites called `0/1`. On this branch the same sites are called `1/1` at 0.595 and are
right 71 times in 100: the call is right, the posterior is still 0.12 too low. At 10× the calls
above 0.9 are slightly over-confident on this branch (0.93 right in the 0.90–0.99 bin against 0.96),
which goes with the higher multiplier.

**The knife-edge.** The merge agent's flip needed `α_ref` to move by 3%. The log-odds of `0/1` at
(0 ref, 2 alt) is now `ln(2.78/4)` = −0.36; a 3% move in `α_ref` moves it by 0.03. Counted as
calls whose posterior lies between 0.4 and 0.6, the 3× number is unchanged (10,622 against 10,592),
because a posterior of 0.595 is inside that window; what changed is which side of one half it is on
and how far.

**What is left, measured on the 3× census after the fix.**

| census positions | heterozygote mass | hom-alt mass | truth |
|---|---:|---:|---|
| confident | 1,626 | 689 | 1,465 het, 792 hom-alt SNPs |
| of which on truth `0/0` | 734 | 64 | — |
| outside the confident regions | 671 | 139 | — |

Two things keep the ratio above 1.85:

- **Outside the confident regions** heterozygote mass runs at 3.2 per thousand positions against
  0.65 hom-alt, a ratio near 5. Some of it is true variation in hard sequence, some duplications
  that the duplicated class cannot separate from heterozygotes at one sample. These positions are
  12 in 100 of the census and move the ratio from 2.4 to 2.8.
- **Inside them, at 3×,** single disagreeing reads at high quality. Grouped by what the reads
  showed, the fit's heterozygote share is right where reads are mixed — at (1 ref, 1 alt) on a
  2-read position, 7.7 in 100 by the fit and 7.7 by the truth — and too high where they are all
  variant: at (0 ref, 2 alt) the fit says 40 in 100 and the truth 29. The all-variant patterns
  carry no information about which genotype made them, so they follow the prior; a small excess
  from the mixed patterns is passed on to them.

## 5. Tomato

**The tomato prior does not move, and there is no knife-edge to remove.** The cohort's fitted pair
is the same to three figures before and after: `α_ref` 2.66 and 2.70 at about 3× and full depth,
`α_alt` 0.0070 and 0.0071. With 63 accessions the per-locus cohort term (`calling_priors.md` §6)
and the fitted inbreeding coefficients near 0.98 decide the genotype, and the inbreeding branch
puts the prior strongly on the homozygotes. What does move is the error calibration: the noisy
share falls from 0.020 to 0.003 at 3× and from 0.033 to 0.022 at full depth, and the read groups'
multipliers rise by 10 to 20 in 100.

**Heterozygous genotype calls, by the accession's state in the owner's introgression blocks**
(`tomhet.py`; a heterozygous call inside a homozygous block is most likely wrong, inside a
heterozygous block most likely right):

| run | records | het calls in het blocks | in mixed | in hom blocks | outside every block |
|---|---:|---:|---:|---:|---:|
| ~3×, em-next | 165,123 | 19,303 | 5,680 | 9,217 | 22,133 |
| ~3×, this branch | 165,007 | 19,174 | 5,604 | **9,058** | 21,183 |
| full, em-next | 182,586 | 27,769 | 8,984 | 18,031 | 40,429 |
| full, this branch | 182,516 | 27,750 | 8,977 | **17,964** | 39,536 |

At about 3× the branch drops 159 heterozygous calls in homozygous blocks and 129 in heterozygous
ones; at full depth 67 and 19. Both shifts are small against the totals and lean the right way.

**Calls whose posterior lies between 0.4 and 0.6:** 8.1 in 1,000 non-reference calls at about 3× on
em-next and 8.4 on this branch, 4.7 and 4.8 at full depth (candidate-main 9.1 and 4.7, error-model
8.1 and 4.7). None of the builds has the HG002 pattern of one in five calls sitting between `0/1`
and `1/1`.

## 6. The calibration calling receives

The fit writes two numbers calling uses besides the prior: each read group's error multiplier and
the share and multiplier of noisy sites (`read_likelihoods.md` §3.3). Weighing the reads changes
both, as the table in §4 shows. To separate the two effects, the same psps were called with this
branch's parameters file and em-next's `noisy_site_share` and `error_probability_multiplier` lines
pasted in (`tmp/chr20/runs/<depth>_q1/swapcal`):

| depth | false SNPs, this branch | missed at 138 / 820 / 4,686 false | false SNPs, swapped calibration | missed |
|---:|---:|---:|---:|---:|
| 3× | 4,669 | 37,108 | 4,650 | 37,111 |
| 10× | 1,386 | 4,026 | 995 | 4,014 |
| 30× | 169 | 582 | 157 | 521 |

**The prior alone is a gain at every depth; the calibration change costs 391 false SNPs at 10× and
61 missed at 30×.** The fit, with qualities, finds almost no position that needs a second error
class; calling, which already weighs qualities, still makes false calls the old noisy class
suppressed. So the old class was standing in for something both read models miss — candidates are
the clustered errors `low_base_quality.md` §2 measured (many reads at one site wrong the same way,
which no per-read model represents) and duplications. Not resolved here.

Indels moved little: missed at candidate-main's false count 6,803 / 1,475 / 146 against em-next's
7,877 / 1,455 / 142 at 3× / 10× / 30×.

## 7. Questions asked, answered

1. **Truth fractions:** §1. At (0 ref, 2 alt), 0.28 at 3×, 0.29 at 5×, 0.20 at 10×.
2. **Which parts of the prior set the ratio:** only `α_ref`, read off the fitted density (§2); the
   site-quality prior, `F` and the cohort term do not. The spec intends the density's own ratio;
   the density was wrong.
3. **Knife-edge elsewhere:** on HG002 at 3× all three builds have about 10,600 calls between 0.4
   and 0.6 (199, 198 and 195 in 1,000 non-reference calls for candidate-main, error-model and
   em-next); candidate-main and error-model called 9,877 and 10,302 of them `1/1`, em-next 10,476
   `0/1`. At 10× and 30× it is 7 to 15 in 1,000. Tomato: the cohort prior is unchanged and none of the builds is on a knife-edge there; heterozygous
calls inside the owner's homozygous blocks fall by 159 at about 3× and 67 at full depth (§5).
4. **Fix:** §4, with what it does not reach.

## 8. The fit stopped converging on tomato at full depth, and why

*Added 2026-12-07, after the noisy-class run on the same branch reported that the SNP/indel fit of
the 63 tomato accessions at full depth ran all three starts to the 200-pass limit and took four
hours, where em-next's took 20 minutes.*

**Cause: the fit's error-rate maximisation and its slopes did not use the likelihood the pass
reported.** §4's change charges a read taken as an error `min(ε · ε̄/ē, ½) / 3`. The commit said
the quality factor does not depend on `ε`, so nothing else had to change; that holds below the cap
of one half and not at it. A read at the cap is charged `½` whatever `ε` is, so its log-probability
has no slope in `ε`, but the error rate's maximisation and the rates' slopes still counted it as
`ε/3`, with slope `1/ε`. Two consequences:

- **The expectation-maximisation came to rest off the likelihood's peak.** It rests at the peak only
  when the function it maximises has the likelihood's slope at the current values (Fisher's
  identity). On tomato at full depth, where the mismapped-class rate is near 0.03, every read
  claiming more than about 17 times its read group's average error is at the cap. Plain passes
  lowered the reported log-likelihood — the log shows "log-likelihood fell" on most cycles of every
  start, which an expectation-maximisation pass cannot do on its own likelihood.
- **The Newton finish and the convergence test aimed at the wrong point**, because both read the
  same slopes. "Newton step rejected 4 times" on every cycle, and the remaining Newton step never
  fell below 0.075 log-likelihood units against the 0.01 it stops at.

On a drawn four-sample cohort given claimed qualities (new tests in `fit/information.rs`), the
old slopes disagreed with a central difference of the log-likelihood by up to a factor of 11 (the
first read group's clean rate: 4,228 against 366 log-likelihood units a unit of rate).

**A second defect came out once the slopes were right: the cap's corner.** `min(x, ½)` has a corner
in `ε`, and claimed qualities are whole Phred values, so thousands of reads reach the cap at the
same rate. With capped reads simply left out of the slopes, HG002 chromosome 20 at 3× settled with
its mismapped-class rate on such a corner: every start ran 200 passes with Newton steps accepted at
length 0.000 and "worth" 100 log-likelihood units, because at a corner the likelihood has no slope
for a Newton step to follow.

**Fix** (`parameter_prepass_joint_fit.md` §3.1, second amendment of 2026-12-07). The fit's cap is
smooth: a read taken as an error is charged `x / (1 + (2x)⁴)^(1/4) / 3`, `x = ε · ε̄/ē`, which is
within 1 in 1,000 of calling's `min(x, ½)` below `x = 0.09` and above `x = 2.8` and 16 in 100 lower
at `x = ½`. The share of each read's slope in `ε` the cap leaves, `1 / (1 + (2x)⁴)`, is what the
maximisation tallies and what the slopes count; the rest of the read is tallied apart. A read
group whose reads are not weighed has no cap, so a fit with the weighting off is unchanged to the
bit. Both properties are tested against central differences; both tests fail on the old code.

**Passes and time.** Laptop, 4 threads; the machine was shared with other sessions (load average
20 to 35) for the runs after the fix, so its times are upper bounds.

| run | subsample, start 1 | full data | SNP/indel fit stage |
|---|---|---|---|
| tomato full depth, em-next (unweighted) | 63 passes | 22 | 19 min 23 s |
| tomato full depth, `e100319b` | 116, log-likelihood falling | 200, 200, 200 (pass limit, all three starts) | 4 h 06 min |
| tomato full depth, fixed | 34 (starts 2 and 3 stopped heading there after 27 and 25) | 26 | 29 min 28 s |
| tomato ~3×, em-next | 46 | 18 | 10 min 57 s |
| tomato ~3×, `e100319b` | 156 | 25 | 17 min 25 s |
| tomato ~3×, fixed | 30 (starts 2 and 3 stopped heading there) | 23 | 20 min 44 s |
| HG002 3×, `e100319b` | 200 (pass limit); start 2 converged in 18 | 14 | 41 s |
| HG002 3×, fixed | 14 | 5 | 10 s |
| HG002 10×, `e100319b` | 200 (pass limit); start 2 converged in 18 | 7 | 32 s |
| HG002 10×, fixed | 23 | 6 | 21 s |
| HG002 30×, `e100319b` | 12 | 70 | 57 s |
| HG002 30×, fixed | 26 | 6 | 20 s |

**Tomato's parameters** move little against em-next and somewhat against `e100319b`, whose fit
had stopped short (medians over the 63 read groups; full depth):

| | em-next | `e100319b` | fixed |
|---|---:|---:|---:|
| mismapped share | 0.0328 | 0.0221 | 0.0335 |
| invariant share | 0.875 | 0.868 | 0.864 |
| allele-frequency shape a | 0.0631 | 0.0598 | 0.0575 |
| ordinary error rate, median | 0.00238 | 0.00248 | 0.00237 |
| mismapped error rate, median | 0.0208 | 0.0286 | 0.0195 |
| error multiplier handed to calling, median | 0.951 | 0.988 | 0.939 |
| prior `α_ref` | 2.701 | 2.704 | 2.701 |
| inbreeding F, median | 0.980 | 0.983 | 0.983 |

At about 3× `e100319b`'s fit had converged, but to a resting point off the peak, and the fixed fit
moves its noise classes back toward em-next's:

| ~3× | em-next | `e100319b` | fixed |
|---|---:|---:|---:|
| mismapped share | 0.0197 | 0.0031 | 0.0245 |
| ordinary error rate, median | 0.00244 | 0.00275 | 0.00241 |
| mismapped error rate, median | 0.0276 | 0.0909 | 0.0228 |
| error multiplier handed to calling, median | 0.976 | 1.094 | 0.960 |
| noisy-site multiplier, median | 9.2 | 27.0 | 7.7 |
| prior `α_ref` | 2.661 | 2.662 | 2.661 |

The genotype prior (`α_ref`) moves by less than 1 in 1,000 at both depths. The error calibration
handed to calling moves by up to 19 in 100 at about 3× and 7 in 100 at full depth against
`e100319b`; tomato was not re-called with the fixed parameters.

**HG002's parameters change beyond noise, and that is not convergence noise.** The brief for this
fix asked that HG002 chromosome 20's parameters stay where they were. They do not, because the
fits there had not reached the likelihood's peak either: at 3× and 10× `e100319b`'s first start ran
to the pass limit heading somewhere with a higher log-likelihood than the start that converged
(−12,644.8 against −12,655.6 at 3×), and the fit returned the converged one. With the slopes right,
every depth reaches that higher maximum, and it is a different shape of answer: the two noise
classes stop being "ordinary positions" and "a few mismapped ones" and split the positions into a
near error-free class and a class at a few errors in 1,000. At 3× `e100319b`'s answer already had
that shape (its second class at the rate's lower bound and half the positions); at 10× and 30× it is
new.

| depth | | mismapped share | ordinary rate | mismapped rate | multiplier to calling | `α_ref` |
|---:|---|---:|---:|---:|---:|---:|
| 3× | `e100319b` | 0.50 (bound) | 0.00527 | 0.00010 (bound) | 1.40 | 1.393 |
| 3× | fixed | 0.138 | 0.00298 | 0.00010 (bound) | 0.688 | 1.419 |
| 10× | `e100319b` | 0.00011 | 0.00261 | 0.110 | 0.696 | 1.322 |
| 10× | fixed | 0.50 (bound) | 0.00023 | 0.00462 | 0.060 | 1.344 |
| 30× | `e100319b` | 0.00033 | 0.00256 | 0.155 | 0.681 | 1.354 |
| 30× | fixed | 0.440 | 0.0000010 (bound) | 0.00527 | 0.00027 | 1.408 |

The genotype prior moves by 2 to 4 in 100 (`α_ref`). The error calibration handed to calling moves
by orders of magnitude, because calling reads the ordinary class's rate as the read group's rate,
and the ordinary class is now the error-free one. Calling HG002 with the fixed parameters
(vcfeval, genotype must match, as in §6):

| depth | missed SNPs, `e100319b` → fixed | false SNPs | missed indels | false indels |
|---:|---:|---:|---:|---:|
| 3× | 37,108 → 37,064 | 4,669 → 4,781 | 6,803 → 6,778 | 901 → 902 |
| 30× | 518 → 405 | 169 → 263 | 146 → 140 | 88 → 112 |

**What this leaves open, and a recommendation.** With one sample and reads weighed by their
qualities, the two-class error model is not identified as "ordinary versus mismapped": the
likelihood prefers using the second class for the spread of error rates between positions. That
is a question about the model, not about convergence, and it is the same question §6 left open —
what the noisy class is for once reads carry their own qualities. Options, none built: give the
classes an order or a floor tied to the read group's claimed error, so the ordinary class cannot
become error-free; hand calling the share-weighted mean rate rather than the ordinary class's; or
drop the second class when reads are weighed and a cohort is a single sample. **Recommendation:**
keep this fix — a fit whose resting point is not its likelihood's peak is wrong at every depth and
cohort size — and decide the noisy class's role before trusting the one-sample calibration; on
tomato, where 63 samples share the cohort parameters, the classes keep their meaning and the fix
only restores convergence.

Commits: `50eb5e71` (the fix, tests, spec, re-recorded checksums), and this section's commit.

## Files

- `tmp/truth/` — pileups and `truth_fractions.py` output; `tmp/scripts/` — `truth_fractions.py`,
  `census_vs_truth.py`, `calibration.py`, `knife_edge.py`.
- `tmp/chr20/runs/<depth>_q1/` — this branch's psps, parameters, calls, census dumps; `swapcal/`.
- `tmp/dump/` — em-next's fit dumped at 3× and 30×.
- `tmp/tomato/` — tomato runs.
- `tmp/tomato/t63{f,x3f}_softcap/` — the fixed fit on tomato, with per-pass traces
  (`*.trace.tsv`, `PVC_JOINT_FIT_TRACE`); `tmp/chr20/runs/hg{3,10,30}_softcap/` and
  `tmp/chr20/trace/` — the same on HG002; `tmp/scripts/compare_params.py` compares two parameters
  files.
