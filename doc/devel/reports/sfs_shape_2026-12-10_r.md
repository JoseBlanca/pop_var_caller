# Windowed spectrum: answers to the spec's open questions (milestone R)

**Status:** done, 2026-12-15. R1 to R4 measured on the laptop, R5 to R7 on rick; R8 gives the
answers, and its tomato1 addendum the decision proposed: do not build the windowed spectrum.
Spec: [`../ng/spec/windowed_spectrum.md`](../ng/spec/windowed_spectrum.md) §9. Plan:
[`../ng/impl_plan/windowed_spectrum.md`](../ng/impl_plan/windowed_spectrum.md) milestone R. All of it
is simulation (`benchmarks/sfs_shape/simulate.py`): no mapping errors, contamination or paralogs.

**Measure throughout:** wrong genotypes per 1,000 true non-reference genotypes, on the calling half
of each window (rows alternate between fitting and calling), 20 windows of 500 truly variable sites
per cohort. "False" counts false variant calls at rows standing for at most 5 positions, per 1,000
true non-reference genotypes.

## R1 — is a two-number seed per window enough?

**Yes.** `seed_vs_grid.py` gives calling's exact posterior two spectra for the same window: the
window blend's full grid, and the Beta of the seed its two moments make
(`seed_from_population_moments`). The difference is the cost of the reduction alone.

| cohort | window, full grid | window, seed's Beta | genome-wide, full grid | genome-wide, seed's Beta |
|---|---|---|---|---|
| neutral, 5 samples, 3 reads | 272.0 | 270.6 | 271.7 | 271.7 |
| refintro, 5 samples, 3 reads | 148.4 | 149.1 | 145.6 | 148.2 |
| crop, 63 samples, 3 reads | 78.2 | 77.7 | 78.4 | 77.8 |
| refintro, 63 samples, 3 reads | 113.0 | 113.4 | 113.4 | 113.3 |

The reduction costs at most 1.4 per 1,000 per window, and 2.6 genome-wide in refintro with 5
samples, where the Beta has no room for the reference's foreign alleles near f = 1 (singletons
wrong 518 against 450 per 1,000 there). Within the spec's 2-per-1,000 bar for windows.

**A larger difference, outside this question: calling's frequency loop against the exact
posterior.** The same seed, used the way calling uses it (a Dirichlet-multinomial whose
concentration grows by the other samples' expected copies, iterated), gives different calls from
the exact leave-one-out posterior:

| cohort | exact posterior: wrong + false | calling's loop: wrong + false | singletons wrong, exact / loop |
|---|---|---|---|
| neutral, 5, 3 reads | 271.7 + 13.7 | 233.0 + 24.1 | 472 / 251 |
| bottleneck, 5, 3 reads | 291.2 + 13.2 | 229.9 + 42.8 | 527 / 256 |
| refintro, 5, 3 reads | 145.6 + 7.6 | 124.9 + 11.3 | 450 / 272 |
| crop, 63, 3 reads | 78.4 + 9.1 | 72.9 + 10.0 | 694 / 679 |
| structured, 63, 3 reads | 249.3 + 21.1 | 241.1 + 21.3 | 553 / 279 |
| neutral, 5, 10 reads | 15.9 + 1.5 | 14.9 + 3.7 | 52 / 46 |
| bottleneck, 5, 10 reads | 16.3 + 1.4 | 15.3 + 6.2 | 46 / 40 |
| neutral, 10, 10 reads | 12.6 + 1.0 | 12.2 + 2.8 | 48 / 42 |

At 3 reads calling's loop finds about twice as many true singletons and makes fewer errors in
total, at the price of up to three times the false calls; at 10 reads it makes more errors in
total. The loop adds the other samples' *expected* non-reference copies to the concentration, so
many small probabilities from uncertain samples add up to support a variant; the exact posterior
weighs them by their likelihood under each frequency. This is about calling's machinery, not the
spectrum, and is recorded here for the owner.

## R2 — fitted on the sites it calls

**No measurable cost.** Fitting each window on all its rows, calling rows included, against fitting
on the other half only (same cohorts as R1 plus 5 and 10 samples at 10 reads):

- full grid: −2.4 to +0.2 wrong per 1,000 (in-sample is never worse by more than 0.2);
- seed through calling's loop: −0.3 to +0.1;
- the share of genotypes called at ≥ 99% that are wrong: unchanged to two decimals in every cohort;
- the chosen pull c: the same median in 7 of 11 cohorts, one ladder step apart in the other 4.

At 500 variable sites a window, a site's own reads barely move the window's spectrum.

## R3 — positions the first pass does not write

**The spec's treatment reproduces the exact input; today's emission file alone does not.**
`pvc_view_count.py` splits each simulation's rows by what the first pass would do: written (half an
expected copy or more), dropped candidates (some non-reference read, under half a copy), and never
candidates (no non-reference read). Share of true variable sites in each group:

| cohort | written | dropped candidates | never candidates |
|---|---|---|---|
| neutral, 5, 3 reads | 91.0% | 0.4% | 8.5% |
| neutral, 5, 10 reads | 99.6% | 0.2% | 0.2% |
| crop, 63, 3 reads | 96.5% | 1.4% | 2.1% |
| refintro, 63, 10 reads | 99.7% | 0.3% | 0.03% |

Expected variable sites over the true count, genome-wide and per 200 kb window (5th–95th centile),
under each view's own genome-wide blend:

| cohort | exact rows | spec §5.2 (dropped candidates written; never candidates by depth) | emission file only |
|---|---|---|---|
| neutral, 5, 3 reads | 1.007 (0.90–1.17) | 1.006 (0.90–1.16) | 2.45 (1.72–3.58) |
| neutral, 5, 10 reads | 1.000 (0.99–1.02) | 1.000 (0.99–1.02) | 1.53 (1.08–2.11) |
| crop, 63, 3 reads | 0.987 (0.94–1.03) | 0.987 (0.94–1.03) | 3.57 (2.89–4.32) |
| refintro, 63, 10 reads | 1.000 (0.99–1.01) | 1.000 (0.99–1.01) | 1.38 (1.18–1.62) |

The seeds agree to four digits between the exact and the spec views; with the emission file only,
the alternative concentration is 50 to 700 times too large. **Caveat:** the simulation's depth is
Poisson, so the depth-distribution likelihood is exact by construction; real depth is not.

**Where the never-candidate counts and depths come from.** psps hold a record at every covered
position with its depth (`psp_record_encoding.md`), but nothing per window, and the first pass sees
only candidate loci. The observation cache already sees every position's depth
(`observation_cache.rs`, `accumulator.observe`, about line 603–650); a per-window, per-sample depth
histogram of positions that do not become candidates would be added there. New code, not a format
change.

**Not settled: the parameters-file seed against the genome-wide blend's on tomato.** The research's
tomato dumps hold only positions with evidence, so they cannot compare position sets. On those
positions the blend's seed has about half the alternative concentration of pvc's four-number
density's (tomato2 0.30 against 0.63; tomato1 at full depth 0.46 against 0.77; at 3 reads 0.49
against 0.80). Turning windows on therefore moves the site-quality term by the change of form as
well as by the windows. To be measured with the build's own first pass (plan D5).

## R4 — per-site F in the spectrum fit

**It makes no measurable difference to the calls.** `sitewise_f.py`, 21 samples (a third outbred, a
third F = 0.5, a third F = 0.99, autozygous segments of mean 1 Mb), 15 Mb. Each window blend fitted
with the sample's genome-wide F, with segment-file-style F from a two-state stand-in for the
segment model, and with the true per-site F; all calls made at the segment F.

| cohort | sample class | genome-wide spectrum | window, genome-wide F | window, segment F | window, true F |
|---|---|---|---|---|---|
| neutral, 10 reads | F 0 | 12.1 | 12.0 | 12.1 | 12.1 |
| | F 0.5 | 7.6 | 7.6 | 7.6 | 7.6 |
| neutral, 3 reads | F 0 | 218.2 | 218.2 | 218.2 | 217.9 |
| | F 0.5 | 156.8 | 157.4 | 157.5 | 157.7 |
| | F 0.99 | 31.9 | 32.2 | 32.0 | 32.0 |
| refintro, 3 reads | F 0 | 121.3 | 121.1 | 120.7 | 120.7 |
| | F 0.5 | 65.1 | 64.8 | 65.2 | 65.1 |
| | F 0.99 | 15.0 | 14.9 | 14.7 | 14.9 |

The window spectra fitted with the genome-wide F differ from those fitted with the true F by a total
variation of 0.06 to 0.09 in 100, and their heterozygosity by under 2 in 100. In a cohort, each
window pools many samples, and one sample's local error in F moves the pooled spectrum little.

**Caveats.** One cohort design (mixed classes); a cohort of hybrids whose segments line up (a
family) was not simulated. The stand-in segment model is cruder than `windowed-f`'s: its mean error
in F is 0.12 to 0.15 on outbred samples and 0.06 to 0.08 on hybrids.

**Consequence for the design:** the spectrum fit can use each sample's genome-wide F. The spectrum
step then does not depend on the segment model's output, only on the first pass.

## R5 — window size across the range of cohorts (2026-12-15)

**All 24 cohorts finished on rick.** Script
`benchmarks/sfs_shape/run_r5_r7_rick.sh` and `run_r5_rerun_rick.sh`; results
`~/pop_var_caller-windowed-priors/tmp/sfs_r5_r7/r5/` on rick; tables by
`summarize_fit_size.py`. Genome 50 Mb at 20 and 63 samples, 5 Mb at 500 samples (20 Mb ran out of
the memory guard). F0: every sample outbred; Fmix: a third each at F 0, 0.5 and 0.99. Each window
size holds n truly variable sites in its fitting half; 20 windows a size, fewer where the genome
holds fewer (500 samples: 7 to 8 windows of 2,500, 3 to 4 of 5,000).

The measure is the gap of the window's own 4-number theoretical fit to the genome-wide fit of the
same form, in wrong plus false genotypes per 1,000 true non-reference genotypes on the calling half:
the mean over windows, and the worst window. Positive is the window fit worse.

| cohort | genome-wide fit: wrong per 1,000 | n = 50: mean, worst | n = 250 | n = 500 | n = 1,000 | n = 5,000 |
|---|---|---|---|---|---|---|
| neutral, 20, 3 reads, F0 | 245–260 | +16.4, +332 | +0.0, +3.8 | +0.2, +2.1 | +0.1, +1.5 | −0.0, +0.4 |
| neutral, 20, 3 reads, Fmix | 181–199 | −1.6, +7.3 | +0.2, +2.5 | −0.3, +1.4 | +0.2, +1.3 | +0.0, +0.3 |
| refintro, 20, 3 reads, F0 | 191–213 | −1.9, +5.0 | +3.0, +51 | +3.0, +54 | +0.2, +2.5 | −0.0, +0.5 |
| refintro, 20, 3 reads, Fmix | 137–157 | +0.8, +5.1 | −0.1, +4.0 | +1.4, +34 | +0.8, +17 | +0.0, +0.3 |
| neutral, 63, 3 reads, F0 | 224–233 | −0.3, +1.9 | −0.0, +0.7 | −0.0, +0.7 | +0.0, +0.8 | −0.0, +0.1 |
| neutral, 63, 3 reads, Fmix | 162–180 | −0.8, +1.9 | +0.0, +1.6 | +0.1, +0.3 | +0.0, +0.4 | +0.0, +0.1 |
| refintro, 63, 3 reads, F0 | 187–190 | +0.6, +13.9 | −0.0, +0.7 | −0.0, +0.2 | +0.0, +0.5 | −0.0, +0.1 |
| refintro, 63, 3 reads, Fmix | 129–143 | +0.5, +4.8 | −0.0, +0.3 | +0.0, +0.3 | +0.0, +0.3 | +0.0, +0.1 |
| neutral, 500, 3 reads, F0 | 217–227 | −0.0, +0.4 | −0.0, +0.2 | −0.0, +0.1 | +0.0, +0.1 | +0.0, +0.0 |
| neutral, 500, 3 reads, Fmix | 160–165 | −0.0, +0.0 | −0.0, +0.0 | −0.0, +0.1 | −0.0, +0.1 | +0.0, +0.0 |
| refintro, 500, 3 reads, F0 | 165–179 | −0.0, +0.0 | −0.0, +0.0 | +0.0, +0.1 | −0.0, +0.0 | −0.0, +0.0 |
| refintro, 500, 3 reads, Fmix | 105–130 | −0.0, +0.0 | +0.0, +0.2 | −0.0, +0.1 | −0.0, +0.0 | −0.0, +0.0 |
| 30 reads: 20, 63 and 500 samples, neutral and refintro, F0 and Fmix (12 cohorts) | 0.0 | 0, 0 | 0, 0 | 0, 0 | 0, 0 | 0, 0 |

What the finished cohorts show so far:

- **At 20 samples, the worst windows each come down to one false call.** The window worse by 332
  per 1,000 (neutral, F0, 50 sites) and the refintro windows worse by 17 to 54 (250 to 1,000 sites)
  each hold a single false variant call at a sampled invariant row, which stands for 100 positions
  and so counts as 100 false calls; the script flags such a window *coarse*. In every one of them the
  window fit makes fewer errors at true variants than the genome-wide fit (53 against 62, 443 against
  446, 844 against 850). So the tail is real but measured from one event: a small window's fit puts
  a little more weight on rare variants, which calls an occasional variant where there is none and
  rescues a few true ones. Leaving the flagged windows out, the worst window at 20 samples and 3
  reads is worse by up to 11 per 1,000 at 50 to 100 sites, by at most 4 from 250 sites, and by at
  most 2.5 from 1,000.
- **At 63 and 500 samples every size from 250 up is within 1 per 1,000 of the genome-wide fit**,
  worst window included; at 500 samples even 50 sites are.
- **No window fit beats the genome-wide fit by more than 2 per 1,000 on average**, in any finished
  cohort, refintro included (the best mean is −1.9, refintro at 20 samples, 50 sites). In these
  simulations a window's own spectrum buys nothing measurable over the genome-wide one; what the
  window size decides is how much a bad window can cost.
- **At 30 reads the spectrum does not matter**: none of the twelve cohorts at 30 reads makes a
  single wrong genotype on the calling half with either fit, at any window size.

The spec's
choice of 500 expected variable sites holds at 63 and 500 samples. At 20 samples its cost is a few
false calls at invariant positions per window, worth measuring with more invariant rows (the script
keeps one in 100) before the floor is changed.

The column `visible≥2/variable` in the script's output counts positions where at least two samples
show a non-reference read, weighted by the positions a sampled invariant row stands for; at 500
samples sequencing errors alone put it above 100, so it is not a share.

## R6 — is a grid of 20 cells enough? (2026-12-14)

**No: 20 cells cost 2 to 5 wrong genotypes per 1,000 genome-wide, against the spec's bar of 1.**
`seed_vs_grid.py` with `SFS_CELLS=18` (18 interior cells, 20 in all) and with the full 120 interior
cells, at 3 reads and F 0, windows of 500 variable sites; results
`~/pop_var_caller-windowed-priors/tmp/sfs_r5_r7/r6/` on rick, tables by `summarize_seed_vs_grid.py`.
The table gives the genome-wide spectrum used as the full grid by calling's exact posterior: wrong
genotypes plus false variant calls, per 1,000 true non-reference genotypes on the calling half.

| cohort | 120 cells: wrong + false | 20 cells: wrong + false | difference | −log p(true genotype), 120 / 20 |
|---|---|---|---|---|
| neutral, 63, 3 reads | 212.0 + 19.4 | 210.7 + 22.7 | +2.0 | 0.504 / 0.509 |
| refintro, 63, 3 reads | 158.2 + 13.8 | 157.4 + 16.4 | +1.9 | 0.379 / 0.383 |
| neutral, 500, 3 reads | 208.1 + 17.9 | 206.6 + 24.0 | +4.6 | 0.477 / 0.484 |
| refintro, 500, 3 reads | 132.8 + 12.2 | 132.3 + 15.6 | +2.9 | 0.303 / 0.308 |

The coarse grid misses one to two fewer true variants per 1,000 and makes three to six more false
calls, and it is worse at 500 samples than at 63, as expected: its first interior cell lies far
above 1/(2N), so it cannot hold the rare-variant mass a large cohort has. The probability given to
the true genotype is lower at every cohort, so calibration is worse too. **Keep the 122-cell grid**;
§8's factor of 6 is not available, and the cost has to come from grouping (R7).

The same runs repeat R1 at 63 and 500 samples. A window's own blend on the full grid is within 0.2
per 1,000 of the genome-wide blend in mean, worst window +1.5 to +3.4; the seed's Beta is within 0.5
of the full grid. Both agree with R1 and R5.

## R7 — does grouping samples by identical likelihoods save what §8 claims? (2026-12-15)

**Yes: 2.4 to 3 times faster, identical matrix, at 3 and at 30 reads.** `cost_probe.py` on 20,000 rows of the
500-sample cohorts builds the site-by-cell matrix per sample and once per distinct (Phred triple, F)
at each site, raised to its count.

| cohort | distinct patterns per site, of 500 samples | per sample | grouped | largest difference |
|---|---|---|---|---|
| neutral, 500, 3 reads, F0 | 37 | 28.7 s | 9.4 s | 5.5 × 10⁻¹¹ |
| neutral, 500, 3 reads, Fmix | 82 | 28.1 s | 11.8 s | 5.8 × 10⁻¹¹ |
| neutral, 500, 30 reads, F0 | 40 | 27.3 s | 9.2 s | 2.6 × 10⁻¹⁰ |
| neutral, 500, 30 reads, Fmix | 90 | 28.2 s | 11.4 s | 2.6 × 10⁻¹⁰ |

The saving is smaller than the pattern count suggests (500 samples in 37 patterns, but 3 times, not
13 times, faster), because building the patterns and the per-site bookkeeping cost time in numpy
that a compiled loop would not. At 30 reads the patterns are barely more varied (40 and 90 against
37 and 82): most samples at most sites are confidently homozygous for the reference, and their
Phred triples are identical at either depth.

## R8 — the answers, and whether to build (2026-12-15)

| | question | answer |
|---|---|---|
| R1 | Is a two-number seed per window enough? | Yes: within 1.4 per 1,000 of the window's full grid. |
| R2 | Fit a window on the sites it calls? | Yes: in-sample costs nothing measurable. |
| R3 | Positions the first pass does not write? | The first pass must write its dropped candidates, and the cache count never-candidate positions with their depth. |
| R4 | Per-site F in the fit? | Not needed: the genome-wide F gives the same calls. |
| R5 | Do windows pay at 20, 63 and 500 samples, F > 0, 30 reads? | No measurable gain anywhere (below). |
| R6 | Is a grid of 20 cells enough? | No: 2 to 5 more errors per 1,000. Keep 122. |
| R7 | Does grouping samples save time? | Yes: 2.4 to 3 times, at 3 and 30 reads. |

**What a window's own spectrum buys, in 24 simulated cohorts (R5) and 4 more (R6): nothing
measurable in the genotypes.**
- **At 30 reads:** neither spectrum makes a single error, in 12 cohorts.
- **At 3 reads, 63 and 500 samples:** windows of 250 variable sites or more are within 1 wrong
  genotype per 1,000 of the genome-wide spectrum, worst window included.
- **At 3 reads, 20 samples:** the best window size gains at most 1.9 per 1,000 on average, and the
  smallest windows can lose up to 11 per 1,000.
- **Confidence:** the share of wrong genotypes among those called with at least 99% confidence is the
  same with either spectrum in every cohort (1 to 3 per 100,000).

**What it would cost.** §8 put the site-by-cell matrix at about 40 times calling's own per-site
genotype work for 3,000 samples. R6 rules out the smaller grid (a factor of 6), and grouping saves a
factor of about 3 (R7), so the matrix stays about 13 times calling's work. On top of that come:
- milestones A to F of the plan;
- R3's changes to the inbreeding step's first pass;
- an emission file kept through the fit (about 270 GB at 3,000 samples and 30 million sites).

**What the simulations cannot show.** The spec's case for windows rests mostly on the quality scores
(QUAL, GQ), not the genotypes (spec §1), and on tomato. On held-out positions, real tomato regions
gained 420 to 800 nats per 1,000 positions from a spectrum of their own (tomato2) and 53 to 167
(tomato1). The simulated cohorts gained 23 to 137. So the simulations hold less difference between
regions than tomato does. They also have no mapping errors, contamination or paralogs.

**Recommendation: do not build the windowed spectrum on this evidence. Settle it with one
measurement on tomato1 first.**
- **The check:** tomato1's 63 samples at 3 reads, cut into windows of 500 variable sites, with
  genotypes called by the research code with the genome-wide spectrum and with each window's own.
  Score both against the same samples' calls at full depth (about 11 reads): disagreements per 1,000
  non-reference genotypes, and QUAL calibration.
- **What it needs:** the tomato1 tables of `dump_tomato.sh` regenerated (they are no longer on disk)
  and a scoring script. About a day of work on the laptop.
- **The decision rule:** if windows gain less than 2 per 1,000 there and calibration does not improve,
  drop the feature and close the spec as measured and not built. If they gain, R9 (the spec revision)
  goes ahead with the 122-cell grid and grouped samples.

## R8 addendum — the tomato1 check (2026-12-15)

**A region's own spectrum does not call tomato1 better at 3 reads: 0.5 more errors per 1,000, and
no better calibration.** Following the decision rule above, **drop the windowed spectrum.**

**Set-up.** tomato1's 63 runs over its 80 regions of 100 kb, at full depth (about 11 reads) and
thinned to about 3 reads. psps, parameters and calls by principled's pvc (5b62bb4d), with the tomato
catalog of the code-quality oracle's baseline (`tmp/tom/run.sh`). Every position tabulated by
`dump_psps.py`, which now also saves each row's non-reference base. Scored by
`tomato_window_calls.py`, tables by `summarize_tomato_windows.py`.
- **Truth:** each sample's genotype at full depth under the full-depth genome-wide spectrum, kept
  where its posterior is at least 0.99; a row is scored only where both sets hold it with the same
  non-reference base (789,701 rows at full depth).
- **Windows:** each region is one window. A region holds 701 to 3,934 rows with a confident
  non-reference genotype (median 1,771), so every window is above the spec's 500 variable sites.
- **Each sample's F** is its genome-wide coefficient from its set's parameters file (median 0.99 at 3
  reads, 0.95 at full depth). Ordinary positions only: the error-prone class is left out of both
  arms alike.

| spectrum at 3 reads | wrong at true non-ref genotypes | false non-ref calls | errors | wrong among ≥99% calls, per 10,000 | −log p(true), non-ref genotypes | −log p(true), all scored |
|---|---|---|---|---|---|---|
| genome-wide, 4-number curve | 93.4 | 14.1 | 107.5 | 0.60 | 0.3250 | 0.00150 |
| genome-wide, blend | 93.9 | 13.6 | 107.5 | 0.60 | 0.3251 | 0.00150 |
| region's 4-number curve | 92.8 | 15.6 | 108.4 | 0.59 | 0.3213 | 0.00152 |
| region's blend | 93.1 | 14.9 | 108.0 | 0.60 | 0.3196 | 0.00151 |

Per 1,000 true non-reference genotypes (1,070,302 in all), weighted by the positions a row stands for.

- **Errors.** The region's blend finds 0.8 more true non-reference genotypes per 1,000 and makes 1.3
  more false calls: 0.5 more errors in all. Region by region it is better in 35 of 80, worse in 45;
  the median region is worse by 0.2, the best better by 5.8, the worst worse by 14.1.
- **Calibration.** Among genotypes called with at least 99% posterior, the wrong ones are the same, 6
  in 100,000, with either spectrum. The probability given to the true genotype rises slightly at true
  non-reference genotypes (−log p from 0.3251 to 0.3196) and falls slightly over all scored
  genotypes (0.00150 to 0.00151): the region's spectrum moves probability toward variants, which
  helps where there is one and costs where there is not.
- **The large likelihood gains of spec §1 do not become calls.** tomato1's regions do differ: the
  split chose a pull toward the genome-wide spectrum of 0 or 10 (a nearly free regional spectrum) in
  36 of 80 regions. But at 63 samples the cohort's own reads at a site already say most of what a
  regional spectrum would.

**Limits.** Truth is itself a call, made with the genome-wide spectrum; at 11 reads and a posterior
of at least 0.99 the prior moves few of them, but a small lean toward that arm cannot be ruled out.
One cohort: 63 inbred accessions. The simulations (R5) cover 20 and 500 samples and found the same.

**Decision proposed:** close the windowed-spectrum spec as measured and not built; keep the
genome-wide spectrum. The research code stays in `benchmarks/sfs_shape/`.
