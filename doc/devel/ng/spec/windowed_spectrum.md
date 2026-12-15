# ng — the allele-frequency spectrum per window of the genome

**Closed, 2026-12-15: measured, not built** (owner's decision). A spectrum per window does not call
genotypes better than the genome-wide one: in 28 simulated cohorts (20 to 500 samples, 3 and 30
reads) no window gained more than 2 wrong genotypes per 1,000, and on tomato1 at 3 reads, scored
against full depth, each region's own spectrum made 0.5 more errors per 1,000 with no better
calibration (report `doc/devel/reports/sfs_shape_2026-12-10_r.md`, R8 and its tomato1 addendum).
Calling keeps the genome-wide spectrum. The text below is kept as the design that was measured.

**Status (before closing):** draft, 2026-12-10, revised the same day after an adversarial review and again after
R1–R4 were measured (`doc/devel/reports/sfs_shape_2026-12-10_r.md`). **Not settled:** R5–R7 are open
(§9), plus two questions no measurement settles. The build starts only after R5–R7 and the owner's
approval (implementation plan [`../impl_plan/windowed_spectrum.md`](../impl_plan/windowed_spectrum.md),
checkpoint R).

**What R1–R4 settled (2026-12-10):** calling reads a seed per window (R1); each window is fitted on
all its sites, no cross-fitting (R2); the first pass writes its dropped candidates and the cache
counts never-candidate positions with their depth (R3); the spectrum fit uses each sample's
genome-wide F, so it does not read the segment model's output (R4).

**Stands on:** the first pass of the inbreeding-segment model,
[`local_autozygosity.md`](local_autozygosity.md) on branch `windowed-f` (not merged): its walk and its
emission file, changed as §5 says. Since R4 it does not read the segments.

**Composes with:** the group-weighted prior on branch `principled`
(`doc/devel/ng/impl_plan/cohort_groups_prior.md`), whose concentration is `α_seed + n_i · f′_i`: the
window's seed takes the place of `α_seed`, and nothing else in it changes.

**Evidence:** `doc/devel/reports/sfs_shape_2026-12-08.md` (branch `sfs-research`) and the window-size
measurements of 2026-12-09/10, which the plan's step R0 adds to that report. All of it is simulation
plus tomato.

## 1. What this builds, and why

**The genotype prior has two ingredients.** At a site, before a sample's reads are seen, how likely
is each genotype?

1. **How common the allele is in the population.** Before the cohort's reads are seen, that is the
   *spectrum*: the distribution of allele frequencies over sites. It says how likely a site is to vary
   at all and, if it varies, how likely its allele is to be rare.
2. **Whether the sample's two copies are identical by descent there:** the inbreeding coefficient
   F. The segment model on `windowed-f` gives it per sample and per region.

**Today the spectrum is one curve for the whole genome and the whole cohort.** `estimate-parameters`
fits a four-number density (an invariant share, a fixed-non-reference share and a Beta,
`parameter_prepass_joint_fit.md` §2.1.2). Calling reads it only as a two-number Dirichlet *seed*,
`SpectrumSeed { alpha_ref, alpha_alt_total, regime }` (`src/calling/genotype_prior/mod.rs:492`),
stored in the parameters file under `[ordinary_site_prior]`.

**Regions of a genome have different histories,** so their spectra differ: introgressed blocks,
regions where the reference carries a foreign haplotype, regions under selection. The research
measured how much a spectrum per region raises the probability of held-out reads (report §4):

- tomato2, 200 kb regions: +420 to +800 nats per 1,000 positions with evidence;
- tomato1, 100 kb regions: +86 to +167 at about 11 reads, +53 to +143 at about 3;
- simulated crop and refintro cohorts: +23 to +137 per 1,000 true variable sites.

**Most of that gain moves the quality scores (QUAL, GQ), not the genotypes** (report §3.3);
genotypes move mainly with few samples at low depth. That is the honest size of the benefit. Every
cost and gain above was measured on **held-out** sites: the research fitted each window on half its
sites and scored the other half. Calling would fit and call the same sites (§3.5, §9 R2).

**What this builds:**

1. cut each chromosome into **spectrum windows**, once for the cohort, by a count of variable sites;
2. fit **one spectrum per window**, pulled toward a genome-wide spectrum, scoring each sample's reads
   with its genome-wide F (§2, R4);
3. hand calling **each window's seed** wherever it reads the genome-wide one today.

### 1.1 Non-goals

- **Not a spectrum per genetic group.** Groups now exist on `principled`; their prior adds group
  frequencies to the seed, so a seed per window serves them unchanged. A spectrum per group and
  window is deferred (§11).
- **Not a change to the segment model.** It runs first and does not read the spectrum (§2).
- **Not a change to `estimate-parameters`.** Its seed stays, and is what calling reads wherever
  windows are off (§4).
- **Not for STR allele lengths.** The STR path's own priors are untouched; where it reads the generic
  seed (flank pricing at bundles, `summarise_condition.rs:2397`) it reads the window's.

## 2. Where it runs

```text
generate-psps → estimate-parameters
   → call-from-psps:
       first pass over the psps (windowed-f)          → emission file
       segment model per sample (windowed-f)          → segments file          (step 1)
       spectrum windows: cut, then fit (this spec)    → spectrum file          (steps 2, 3)
       calling, reading both files                                              (step 4)
```

**Measured (R4): per-site F does not matter to the spectrum fit; the step uses each sample's
genome-wide F and does not wait for the segments.** With 21 samples (a third outbred, a third
F = 0.5, a third inbred lines), fitting with the genome-wide F or with the true per-site F gave calls
within 0.4 wrong genotypes per 1,000 of each other, and spectra within a total variation of 0.1 in
100: a window pools many samples, and one sample's local error in F moves it little. Not tested: a
family whose samples share their inbred segments. The reasoning that led to the first draft's order
is kept below for the record.

**Why the first draft put it after the segment model.** The two depend on each other in one direction only.

- **The spectrum fit needs F.** Scored with each sample's single genome-wide F, the fit is right on
  average and wrong locally. In a sample's non-inbred stretches it under-expects heterozygotes, which
  pushes the window's spectrum toward intermediate frequencies; in its inbred stretches it over-expects
  them, which pushes it toward rare and fixed alleles. The error is largest for samples of
  intermediate F, such as hybrids. Its size is not measured (§9 R4).
- **The segment model does not need the spectrum** in a cohort. Its expected heterozygotes come from
  each site's own cohort frequency at F = 0, with the sample left out (`local_autozygosity.md` §3.2),
  which is better information than any spectrum.

**The spectrum windows are not cut from the segments.** Segments belong to one sample (sample A
inbred from 1.0 to 3.2 Mb, sample B from 2.5 to 6 Mb); the spectrum belongs to the population.
Within one spectrum window, each sample's reads are scored with its own F.

### 2.1 When the step runs, and what it needs

While not adopted, the step is gated by `PVC_SPECTRUM_WINDOWS` = `estimate` | `use` |
`estimate-and-call`, as the segment model is by `PVC_AUTOZYGOSITY` (`local_autozygosity.md` §6).

| situation | what happens |
|---|---|
| `PVC_SPECTRUM_WINDOWS` set, `PVC_AUTOZYGOSITY` unset | refused before any work: the step needs the first pass and the segments |
| windows off by §4's rule | the step writes no spectrum file and the run log says why; calling reads the parameters-file seed, as today |
| every sample's F declared (`--inbreeding`) | the first pass still runs (it is what writes the emission file); the segments file holds `declared` blocks; the fit uses the declared F |
| a sample of ploidy other than 2 | open (§9, after the table). `P(g \| f, F)` below is diploid; the segment model keeps such samples at their genome-wide F |
| `call-from-psps --regions` | open, and decided together with `windowed-f`, which has not settled it either: the genome-wide blend and the window cut need the whole genome, while `--regions` jobs (merged on main, `call_from_psps_regions.md`) each see part of it |
| `call-from-alignments` | not run, as the segment model is not |

## 3. The model

### 3.1 The spectrum

A spectrum is a set of weights on a fixed grid of allele frequencies: one cell at f = 0 (the site does
not vary in the population), one at f = 1 (every copy carries the non-reference allele), and interior
cells spaced evenly on the log-odds scale between 10⁻⁵ and 1 − 10⁻⁵. The non-reference allele is the
one that differs from the reference, so mass near f = 1 means the reference carries a rare allele.

The grid has 122 cells (120 interior) in the research. Whether 20 is enough is §9 R6.

**A site's likelihood under a spectrum.** With `L_j(g)` sample j's genotype likelihoods (0, 1 or 2
non-reference copies) and `F_ij` its coefficient at the site:

```text
P(reads at i | spectrum w) = Σ_cells w(f) · Π_j Σ_g L_j(g) · P(g | f, F_ij)

P(g | f, F): Hardy–Weinberg mixed with the identical-by-descent branch
   g = 0: (1−f)²(1−F) + (1−f)F      g = 1: 2f(1−f)(1−F)      g = 2: f²(1−F) + fF
```

**F_ij is the sample's genome-wide F** (R4). *First draft:* the segments file's value, the same coefficient calling reads at that position
(`local_autozygosity.md` §4.2). Because `P(g | f, F)` is linear in F, scoring with `F = 0.99 × P(inbred)`
equals averaging the two states' priors by their probabilities. A segment holds the leave-one-out value
of its first site and changes only at steps of 0.05 in F or 0.25 in −ln(1 − F). So at most sites the
value is not that site's own leave-one-out one, and includes a little of its own reads. That is the
same value calling uses; the effect on the fit is measured in §9 R4.

### 3.2 What one sample can say

**With N samples, a site's reads depend on the spectrum only through its moments up to order 2N.** One
diploid sample shows a site's spectrum only through two numbers: the chance of a heterozygote and of a
non-reference homozygote. That is why `parameter_prepass_joint_fit.md` §2.1.2 rejected free grid
weights (Lindsay 1983), and it holds per window too. With one sample, a window's spectrum is that
sample's local heterozygosity — a coarse runs-of-homozygosity estimate — which is what
`local_autozygosity.md` §3.5–3.6 refused to use, because HG002 alone came out a quarter "autozygous"
from shared haplotypes. **So windows are off below 5 samples** (§4). The pull toward the genome-wide
curve is what keeps the free weights sane at 5 samples and up.

### 3.3 The theoretical curve: the shape the fit is pulled toward

A four-number curve fitted by maximum likelihood over the grid:

```text
density(f) ∝ (1−f)·f^(−γ) + ρ·(1−f)^(1−γ)     on the interior cells
plus a mass at f = 0 and a mass at f = 1
```

γ is the slope of the rare-allele end (γ = 1 is the neutral 1/f spectrum); ρ adds weight at the common
end, where the alleles of a reference that carries foreign haplotypes sit. It replaces the Beta as the
*pull target* only: the Beta has no room for alleles at 0.5 to 0.99, which tomato2 has (report §3.1:
+175 nats per 1,000 positions for this curve over pvc's density). Calling still reads seeds (§6).

**Fitting, fixed exactly** so the Rust port and the research code agree (§10.1): the parameters on an
unbounded scale (log-odds for the two masses, log for ρ, γ bounded to [0, 2]), L-BFGS-B with bounds,
three fixed starts, the best kept. *Open:* the exact starts and the gradient (numerical in the
research). Fixed in R1 by changing `sfslib.py` to the rule the Rust will follow.

### 3.4 The blend, genome-wide and per window

**The blend** estimates the spectrum's free weights by expectation–maximisation with a Dirichlet
prior whose pseudocounts are `c × target + 10⁻³` per cell. A small c lets the data move every cell; a
large c holds the curve at the target.

- **c ladder:** 0, 10, 100, 10³, 10⁴, 10⁵, 10⁶ — the research's (`sfslib.py`), including 0.
- **Choice of c:** an inner split, deterministic: alternate sites (sorted by position) fit and score;
  the c with the best held-out log-likelihood is kept, then the blend is refitted on all sites at that
  c. (The research drew the split at random with a fixed seed; R1 changes it to alternate sites.)
- **Stopping:** relative change in log-likelihood below 10⁻⁷, or 2,000 iterations, starting from the
  target.

Two blends:

- **Genome-wide blend:** target = the theoretical curve fitted genome-wide. Fitted on up to 60,000
  sites spread evenly along the genome (the research's memory cap).
- **Window blend:** target = the genome-wide blend; c chosen per window. A window that does not
  differ picks a large c and keeps the genome-wide spectrum.

### 3.5 Fitted on the sites it then calls

**Settled (R2): in-sample.** Fitting on all of a window's rows against fitting on the other half
moved wrong genotypes by −2.4 to +0.2 per 1,000 and left the share of wrong 99%-confident genotypes
unchanged (11 cohorts, 5 to 63 samples, 3 and 10 reads). The question as first posed:

Calling uses a window's spectrum at the same sites the spectrum was fitted on. Every measurement so far
fitted on half the sites and scored the other half, so the in-sample cost is unknown. It is worst with
a small c, a narrow peak and few samples: a site props up the peak that then raises its own genotype's
prior, inflating GQ and QUAL. Two options, open (§9 R2):

- **(a) In-sample:** fit on all of the window's sites, call them all. Simplest.
- **(b) Cross-fitted:** fit each half (alternate sites) and call it with the other half's spectrum.
  Twice the fits, no reuse of a site's own reads.

### 3.6 Window size

**A window closes when it holds 500 expected variable sites, and never before 50 kb.** Windows do not
cross a chromosome end. A chromosome's last window, if it holds fewer than 250 expected variable sites,
joins the one before.

- *Expected variable sites* = Σ over the window's sites of P(at least one sample carries a
  non-reference copy | reads), under the genome-wide blend with each sample's F. In simulation, with
  exact likelihoods at every position, the planted F and no emission-file threshold, this came to 0.98
  to 1.03 times the true count over 1 to 63 samples at 3 and 10 reads, and 0.93 to 1.15 per 200 kb
  window (5th to 95th centile). With pvc's emission file it depends on §5's treatment of the positions
  the file leaves out; R3 remeasures it.
- *500*: the cost of fitting a window rather than using the genome-wide spectrum, as extra wrong
  genotypes per 1,000 true non-reference genotypes, worst window of 20, all cohorts outbred (F = 0),
  held-out sites:

  | sites per window | 10 reads, 1–10 samples (12 cohorts) | 3 reads, 5 samples (3 cohorts) |
  |---|---|---|
  | 100 | +40 | +31 |
  | 250 | +11 | +12 |
  | 500 | +4 | +16 |

  These measure cost, not benefit: in the neutral and bottleneck scenarios every window shares the
  genome's spectrum. A benefit was seen in refintro only: about 1 wrong genotype per 1,000 saved at
  10 reads, 3 to 29 at 3 reads.
- *50 kb*: the owner's floor, so a diverse group does not get windows of a few kilobases. Not
  measured. In a large cohort, where 500 expected variable sites come in far less than 50 kb, the floor
  decides the window size.
- *250 for the last window*: a choice, not measured.

## 4. When windows are on

**Off by default; on only where a measurement shows a benefit larger than the cost.** Today that is:

| cohort | mean depth | windows | evidence |
|---|---|---|---|
| fewer than 5 samples | any | off | §3.2; 1 sample at 3 reads: windows cost +10 to +29 on average |
| 5 or more samples | 3 reads or more | **on, provisionally** | 5 samples at 3 reads: worst window +16, refintro saves 3 to 29. Not measured at 20, 63 or 500 samples, at F > 0, or above 10 reads: §9 R5 |
| any | under 3 reads | off | 1 read: worst window up to +68 at 500 sites |

*Mean depth* is the median over samples of each sample's mean depth, from the parameters file's
coverage fit. 3 reads is the lowest depth measured with windows on, not a boundary found.

**Where windows are off, calling reads the parameters-file seed, exactly as today.** Not the
genome-wide blend: that would be an unmeasured change in its own right (§9 R3 measures how the two
differ).

## 5. Inputs

### 5.1 Sites: the emission file

The first pass writes, at every two-allele SNP site where the cohort holds at least half an expected
non-reference copy (`FEWEST_ALTERNATIVE_COPIES`, `first_pass.rs:27` on `windowed-f`), each sample's
three genotype likelihoods (Phred, relative to the best, capped at 255) and the site's cohort
frequency (`local_autozygosity.md` §4.1). The spectrum fit reads that file, so **the file must outlive
the segment model's fit** until the spectrum fit has read it.

### 5.2 What the emission file leaves out

The spectrum needs every position of the window's ground, and the emission file holds only part of it.
Three groups are missing, and each needs its own treatment:

| missing | why it matters | treatment |
|---|---|---|
| **two-allele SNP candidates under 0.5 expected copies** | in a large cohort at 3 reads these are much of the singleton class, the end that sets γ | the first pass writes them too, with their real likelihoods, to the spectrum's input (a threshold for the segment model only) |
| **positions that never became candidates** | they carry the mass at f = 0; at 3 reads a heterozygote shows no non-reference read one time in eight, so some variable positions are among them | counted per window, with each sample's depth histogram there, by the observation cache, which already sees every position's depth (`observation_cache.rs`, `accumulator.observe`, about lines 603–650); psps hold a record with its depth at every covered position but no per-window summary, and the first pass sees only candidate loci. New code, no format change |
| **multi-allelic, indel and STR positions** | not two-allele SNPs | left out of the spectrum's ground altogether, numerator and denominator |

**For never-candidate positions, the likelihood uses the depth distribution, not the mean.** A position
read d times with every read showing the reference gives a heterozygote `2^(−d)`. Averaged over depth,
that is `E[2^(−D)]`, not `2^(−E[D])`: at a Poisson mean of 3 the first is 0.22 and the second 0.125.
Positions with no reads carry no evidence and are left out.

**Measured (R3):** in simulation, this treatment gives 0.99 to 1.01 times the true count of variable
sites and the same seed to four digits as having every position; the emission file alone gives 1.4
to 3.6 times the true count and an alternative concentration 50 to 700 times too large. Dropped
candidates held 0.2 to 1.4 % of true variable sites, never-candidates 0.03 to 8.5 % (8.5 % at 5
samples, 3 reads). The simulation's depth is Poisson, so the depth term is exact there by
construction; real depth is not.

*Rejected:* fitting the window spectrum over candidate sites only and scaling its mass at f = 0. A
spectrum fitted on sites selected for showing non-reference reads, then used as the prior at those
sites, counts the selecting evidence twice.

## 6. What calling reads

**Option A of the first draft, now the design: a seed per window.** Calling reads the seed in three
places, all from one genome-wide pair today:

1. the per-locus Dirichlet concentration that starts the frequency loop (`fill_locus_concentration`,
   `seed_generic.rs:394`, called at `summarise_condition.rs:2367`);
2. the site quality's Beta-Binomial prior (`SiteQualityPrior::from(parameters.prior_seed())`,
   `summarise_condition.rs:1429`; `calling_quality.md` §5.4);
3. the STR flank pricing at bundles (`summarise_condition.rs:2397`).

Each window's spectrum is reduced to a seed the way `estimate-parameters`' density is: its mean
non-reference frequency E[f] and its heterozygosity E[2f(1−f)] go through
`seed_from_population_moments` (`seed_generic.rs:251`). Calling finds the locus's window by binary
search on position, as `windowed-f`'s `SampleSegments::coefficient_at` does; a locus that straddles a
boundary takes the window of its first base.

**Measured (R1): two moments are enough.** Given calling's exact posterior, a window's seed (as a
Beta) against its full grid: at most 0.7 wrong genotypes per 1,000 worse, and 1.4 better in one
cohort (5 and 63 samples, 3 reads). Genome-wide, refintro with 5 samples lost 2.6, where the Beta
has no room for the reference's foreign alleles near f = 1. 500 samples and QUAL calibration are
R5–R6. The alternative, the grid itself as the prior in
calling's frequency loop, would replace the Dirichlet-multinomial update for two-allele sites; it is
deferred to its own spec (§11) and built only if R1 shows the seed loses calls.

**The position set must match.** `alpha_alt_total` is per position, on the position set behind
`p_invariant` in `estimate-parameters`' fit. A window spectrum fitted over a different set (§5.2) moves
`alpha_alt_total` by the ratio of the two counts, which moves the site-quality toll by a constant
number of Phred and would look like a window effect. §9 R3 compares the genome-wide blend's seed with
the parameters-file seed on tomato1 and tomato2; if they differ beyond what the spectra's difference
explains, the position sets are reconciled before calling reads window seeds. *R3 could not settle
it:* the research's tomato dumps hold only positions with evidence. On those positions the blend's
seed has about half the alternative concentration of pvc's four-number density's (tomato2 0.30
against 0.63; tomato1 0.46 against 0.77), so turning windows on moves the site-quality term by the
change of form as well. Measured in the build (plan D5).

**Guard.** `total_for_diversity` asserts, in release builds, that the heterozygosity stays below its
ceiling (`seed_generic.rs` about :153), and `seed_from_population_moments` asserts heterozygosity
≤ 0.5 (about :262). Both were argued for the four-number density with clamped shapes, not for a free
122-cell blend. A window whose moments fail either condition takes the genome-wide blend's seed; the
spectrum file marks it, and the run log counts such windows. Each window's seed regime is written in
the spectrum file, and the run log gives the count of windows in each regime.

## 7. Storage

**The spectrum file** sits beside the parameters file, named after it with `.spectrum_windows.tsv`
appended. It carries the segments file's two digests plus the segments file's own digest, so a spectrum
fitted against other segments is refused:

```text
##pvc-spectrum-windows=1
##parameters-digest=<16 hex>
##psp-set-digest=<16 hex>
##segments-digest=<16 hex>
##grid=<cells>
genome <c> <seed α_ref> <seed α_alt_total> <regime> <w(0)> … <w(1)>                the genome-wide blend
<contig> <start> <end> <c> <seed α_ref> <seed α_alt_total> <regime> <w(0)> … <w(1)>  one line a window
```

(tab-separated). **Calling reads the seed columns, not the weights**, so the seed it uses is the one
computed once at fit time; the weights are kept for diagnosis and research. Floats are written in
shortest round-trip form.

Calling refuses a file that is missing (with `PVC_SPECTRUM_WINDOWS=use`), carries a digest other than
the run's, names a contig the reference lacks, or whose windows overlap or leave a gap on a chromosome
(design principle 3). Size: tomato's 800 Mb at about 60 kb a window is about 13,000 lines of 122
numbers.

**Not in the psps**, for the reason the segments are not (`local_autozygosity.md` §4.3): it depends on
the cohort.

## 8. Cost

**Not yet within budget at thousands of samples; this is a risk to retire in R and F.**

- A window costs sites × samples × grid × 3 operations to build its site-by-cell matrix. At 30 million
  emission sites, 3,000 samples and 122 cells that is about 3 × 10¹⁶ operations for the whole genome,
  around 40 times calling's own per-site genotype work.
- The matrix is built **twice**: once for the window cut (expected variable sites need every site
  before windows exist) and once for the fits. Storing it instead would take 30 M × 122 × 8 bytes,
  about 29 GB.
- **The exact saving:** at a site, samples with the same (Phred triple, F) contribute the same factor.
  At low depth most samples fall in a handful of patterns, so the product over samples becomes a
  product over patterns, each raised to its count. Built from the start.
- A smaller grid (§9 R6) divides the cost by 6.
- **Memory:** one window at a time. Its matrix is sites × grid × 8 bytes; at large N the 50 kb floor
  binds and a window can hold several thousand variable sites — a few MB. The genome-wide fit's 60,000
  sites × 122 cells × 8 bytes is about 60 MB per copy.
- **Disk:** keeping the emission file through the fit costs 3 bytes × sites × samples (tomato2: about
  46 MB; 3,000 samples × 30 M sites: about 270 GB). Plus the sub-threshold sites of §5.2.
- **Budget:** at most the segment model's own fit time. Measured in F3, including a simulated cohort of
  at least 1,000 samples.

## 9. Open, each with the measurement that settles it

All measured in the research harness (`benchmarks/sfs_shape/`) before any Rust is written.

| | question | measurement | leaning |
|---|---|---|---|
| ~~R1~~ | **settled: yes** (§6). Does a two-moment seed per window give the calls the grid gives? | add the seed to `fit_size.py`, scored with calling's leave-one-out Dirichlet update; cohorts of 5, 10, 63 (`crop_n63_d3`) and a simulated 500 or more; wrong genotypes, singletons separately, and QUAL calibration (`conf99`) | seed, if within 2 per 1,000 |
| ~~R2~~ | **settled: in-sample** (§3.5). In-sample or cross-fitted windows? | rerun `fit_size.py` calling the sites it fitted, against the held-out numbers already recorded; GQ calibration too | in-sample if the difference is under 2 per 1,000 and calibration holds |
| ~~R3~~ | **settled, except the tomato seed comparison** (§5.2, §6). Never-candidate positions: where do their count and depth distribution come from, and does the expected-variable-site count stay near 1× with pvc's inputs? | check the psps' window coverage as a source; rerun `expected_count.py` from emission-file-like rows (0.5-copy threshold, sub-threshold rows added, depth-distribution likelihood for the rest); compare the genome-wide blend's seed with the parameters-file seed on tomato1 and tomato2 | — |
| ~~R4~~ | **settled: not measurably; genome-wide F** (§2). How much does per-site F change the window spectra and the calls? | a simulation with inbred blocks of known boundaries (hybrids, F around 0.5; lines near 0.99); fit with the genome-wide F, the true per-site F, and segment-file-style values (first-site value, 0.05 / 0.25 steps) | segment-file values |
| R5 | Do windows still pay at 20, 63 and 500 samples, at F > 0, and at 30 reads? | `fit_size.py` on those cohorts | — |
| R6 | Is a grid of 20 cells enough? | R1's fits on 20 cells, at 63 and 500 samples, where cells near f = 0 are coarsest against 1/(2N) | 20, if within 1 per 1,000 and QUAL calibration holds |
| R7 | Does grouping samples by identical (Phred triple, F) give the saving §8 claims? | time the site-by-cell matrix with and without grouping on the 500-sample simulation, in numpy | — |

**Also open, not settled by R:** ploidy other than 2 (§2.1; leaning: such samples keep the
parameters-file seed); `--regions` jobs (§2.1); indels and multi-allelic sites read the
window of the SNP spectrum they fall in, inherited from today's single seed for all locus kinds,
never measured.

## 10. How we know it works

1. **Parity with the research code.** After R1 makes `sfslib.py` follow §3.3–3.4's exact rules, the
   Rust fit on the same inputs gives: the same c; log-likelihoods within 10⁻⁹ relative; weights within
   10⁻⁶ relative for cells of mass 10⁻⁴ or more; curve parameters within 10⁻⁴.
2. **Calling's lookup changes nothing when every window holds today's seed.** A `SpectrumWindows`
   built in the test, with every window's seed equal to `parameters.prior_seed()`, gives a VCF
   byte-identical to a run without windows. (Not through the file: a seed written as text and read
   back is tested separately, for round trip.)
3. **The step reproduces in Python.** A script reads the kept emission and segments files and writes
   the spectrum file; it matches the Rust one window by window, c included.
4. **Calls.** pvc's simulated cohorts with known genotypes (the inbreeding simulation and
   sim-dup-introg), at 5, 20 and 63 samples and 3 and 10 reads: wrong genotypes per 1,000 true
   non-reference genotypes against main. Bar: no cohort worse on average by more than +16 per 1,000
   (the research's worst window); a gain where windows differ.
5. **tomato:** no truth. QUAL calibration on the concordance of tomato1's 63 runs at full depth and at
   3 reads, and the count of changed calls.

## 11. Deferred, with a recommended home

- **Per-group spectra:** a spectrum per group and window, on top of `principled`'s group prior.
- **Calling's frequency loop against the exact posterior** (report `sfs_shape_2026-12-10_r.md`, R1):
  a separate investigation, owner 2026-12-10; todo.
- **The grid as calling's prior** (replacing the seed at two-allele sites): its own spec, if R1 or
  §10.4 shows the seed loses calls.
- **`call-from-alignments`:** with `windowed-f`'s support for it.
- **The theoretical curve in `estimate-parameters`** (report §7 point 1), for runs without windows: a
  change to `parameter_prepass_joint_fit.md`, separate from this.
- **Windows for fewer than 5 samples:** only with a measurement showing no harm on HG002 chromosome 20
  alone against GIAB truth (§3.2).
