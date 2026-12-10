# Windowed spectrum: answers to the spec's open questions (milestone R)

**Status:** in progress, 2026-12-10. R1 to R4 measured on the laptop; R5 to R7 need rick.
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
