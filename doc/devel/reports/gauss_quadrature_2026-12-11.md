# Gaussian quadrature for the exact posterior's frequency integral

**Quadrature points chosen per site, from that site's own frequency posterior, give the exact
posterior to within 8 in 100,000 on every genotype probability, from 5 to 1,000 samples, at about 28
points a site.** The fixed alternatives each fail somewhere: Gauss–Jacobi with 20 points is exact up
to about 60 samples but moves probabilities by up to 0.9 at 1,000; the 40-point grid of the
frequency-loop report moves them by up to 0.08 at 1,000 and changes up to 748 calls per million.
This follows topic 12 (`freq_loop_2026-12-10.md`), which recommends the exact leave-one-out posterior
over a grid of about 40 frequencies and leaves the grid's size unchecked above 500 samples.

Sections 1 to 4 measure fixed points (Gauss–Jacobi and the grid); section 5 builds and measures the
per-site points; section 6 is the recommendation.

## 1. Why quadrature can be exact

The exact posterior averages a sample's genotype prior over the population frequency *p*, weighted
by the spectrum times the probability of every other sample's reads at *p*. With the calling seed's
Beta(α_alt, α_ref) as the spectrum, everything but the Beta density is a polynomial in *p*:

- a sample's genotype probability given *p*, with or without inbreeding, is a quadratic in *p*;
- so is one sample's read probability at *p*, Σ_g P(g | p, F)·L(g);
- the other n − 1 samples' product has degree 2(n − 1), and with the sample's own genotype prior the
  integrand has degree 2n.

Gauss–Jacobi quadrature with k points integrates any polynomial of degree up to 2k − 1 against a
Beta density exactly. **n + 1 points give the exact posterior for n samples.** All samples share the
same points, so leaving one sample out stays one subtraction per sample, as on the grid.

The seed's Beta is extreme (about 0.001 alternative pseudo-counts against 1 reference), which puts
almost all its weight against zero. scipy's `roots_jacobi` handles it: the points' moments match the
Beta's to 1 part in 10¹¹ at 21 points and 1 in 10⁵ at 501 points, and every weight is positive.

## 2. What was measured

`benchmarks/sfs_shape/quad_vs_grid.py` takes a simulated cohort, fits the genome-wide seed as
`seed_vs_grid.py` does, and computes every sample's genotype probabilities at up to 60,000 positions
(3,000 at 1,000 samples) with:

- **the reference**: Gauss–Jacobi with n + 1 points, which is exact. A second run with n + 21 points
  agrees with it to 4 parts in 10⁷ up to 200 samples and 6 in 10⁵ at 1,000;
- **the grid** of the frequency-loop report: 122, 40 or 20 frequencies, logit-spaced, with point
  masses at 0 and 1;
- **Gauss–Jacobi** with 4 to 40 points.

Cohorts (msprime, `simulate.py`, sequencing errors only): outbred, and an inbred crop (bottleneck,
every sample at F = 0.9); 5, 20 and 63 samples simulated here, 63 to 1,000 from the earlier
spectrum research (`pop_var_caller-sfs-research/tmp/grid2`, including one admixed cohort).

## 3. Results

**Table 1. Calls that differ from the exact posterior, per million genotypes.** A genotype is one
sample at one position; the call is the most probable genotype.

| cohort | samples | reads | grid 122 | grid 40 | GJ 12 | GJ 20 | GJ 40 |
|---|---|---|---|---|---|---|---|
| outbred | 5 | 1 | 6.7 | 20 | 0 | 0 | 0 |
| outbred | 5 | 3 | 0 | 10 | 0 | 0 | 0 |
| outbred | 20 | 1 | 2.5 | 25 | 0 | 0 | 0 |
| outbred | 20 | 3 | 0 | 7.5 | 0 | 0 | 0 |
| outbred | 63 | 3 | 0 | 171 | 259 | 0 | 0 |
| outbred | 200 | 3 | 0 | 329 | 788 | 227 | 0 |
| outbred | 1,000 | 3 | 50 | 521 | 561 | 224 | 56 |
| outbred | 1,000 | 10 | 3 | 17 | 38 | 28 | 5.7 |
| admixed | 1,000 | 3 | 144 | 748 | 637 | 621 | 36 |
| inbred crop | 5 | 3 | 0 | 0 | 0 | 0 | 0 |
| inbred crop | 20 | 3 | 0 | 2.5 | 0 | 0 | 0 |
| inbred crop | 63 | 3 | 0 | 0 | 0.8 | 0 | 0 |
| inbred crop | 200 | 3 | 0 | 1.5 | 186 | 16 | 0 |
| inbred crop | 1,000 | 3 | 0 | 2.7 | 106 | 28 | 1.0 |

**Table 2. Largest change in any genotype probability against the exact posterior.**

| cohort | samples | reads | grid 122 | grid 40 | GJ 20 | GJ 40 |
|---|---|---|---|---|---|---|
| outbred | 20 | 3 | 9e-05 | 0.002 | 6e-11 | 2e-10 |
| outbred | 63 | 3 | 0.0003 | 0.03 | 0.0005 | 3e-09 |
| outbred | 200 | 3 | 0.0008 | 0.06 | 0.1 | 5e-05 |
| outbred | 1,000 | 3 | 0.01 | 0.08 | 0.9 | 0.2 |
| inbred crop | 63 | 3 | 0.0002 | 0.01 | 3e-06 | 1e-08 |
| inbred crop | 1,000 | 3 | 0.008 | 0.06 | 0.9 | 0.05 |

Full tables, with 4, 6 and 8 points: `summarize_quad_vs_grid.py` on the JSON files.

What the tables say:

- **Up to 63 samples, 20 Gauss–Jacobi points change no call** in any cohort, and move no
  probability by more than 5 in 10,000. The 40-point grid changes up to 171 calls per million there,
  and moves probabilities by up to 0.03. At 5 samples 6 points are exact, as the degree argument says.
- **At 200 samples, 40 points still hold** (no call changed, largest move 5 in 100,000); 20 do not.
- **At 1,000 samples nothing tried is accurate.** At 3 reads, 40 points change 36 to 56 calls per million in
  the outbred and admixed cohorts, and at 3 or 10 reads move a probability by up to 0.3; even the
  122-point grid changes 50 to 144 per million at 3 reads. The reason is the one expected: with 2,000 chromosomes the frequency
  posterior at a common variant is a peak a few hundredths wide, and points placed from the spectrum
  alone, Gauss–Jacobi or logit grid, put one or two points inside it, or none.
- **The errors against the truth barely move.** Errors per 1,000 true variant genotypes differ
  between the exact posterior and 20 Gauss–Jacobi points by at most 1.1 (inbred crop, 1,000 samples:
  78.4 against 79.4), and between the exact posterior and the 40-point grid by at most 0.8. The
  approximations' errors are small beside genotyping's, but the point of the exact posterior is
  honest probabilities, and a probability moved by 0.9 is not honest.

**Cost.** Time scales with the number of points: 20 Gauss–Jacobi points ran in about a fifth of the
122-point grid's time (0.37 s against 1.8 s for 1.2 million genotypes, Python, one thread), and in
half the 40-point grid's.

## 4. What fixed points can do

- **Up to about 60 samples: Gauss–Jacobi with min(n + 1, 20) points.** Exact up to 19 samples;
  above that no call changed in these cohorts. Fewer points than the 40-point grid, and more accurate.
- **Up to about 200 samples: 40 points** held here.
- **Above that, no fixed set of points is accurate**, which section 5 addresses.

Untested: a spectrum that is not a Beta (the windowed or group spectrum when those arrive) needs its
own Gauss points, computed from its moments, and those computations are known to lose accuracy as
the number of points grows. Sites with three or more alleles are outside this report, as they are
outside topic 12's.

## 5. Points placed per site

`benchmarks/sfs_shape/quad_adaptive.py`. At each site, one set of points, shared by every sample there
(so leaving one sample out stays one subtraction), chosen in z = logit(p):

1. **The two ends**, [0, p_e] and [1 − p_e, 1] with p_e = 1 / (200 · n): 4 Gauss–Jacobi points each,
   with the Beta's own pile-up (p^(α_alt − 1) at 0) as the weight. Most of the seed's mass is here.
2. **The peak.** Newton's method on the whole cohort's log posterior in z finds its mode and width σ.
   Each sample's read probability is a quadratic in p, so the derivatives are exact and one Newton
   step costs one pass over the samples. 24 Gauss–Legendre points cover the mode ± 7σ.
3. **The rest** of [p_e, 1 − p_e] is cut into 12 equal cells in z. A cell is kept, with 3
   Gauss–Legendre points, if at its midpoint some sample's leave-one-out density reaches 1 in 10¹⁰
   of that sample's total, or a neighbouring cell's does. This catches the second hump that a
   sample's own reads can create, such as a singleton whose reads are removed.

Settings were chosen on two 1,000-sample cohorts: the error was in the peak's points, not the cells.
16 points across the peak left changes of up to 0.002, 24 up to 0.00006, and 32 up to 0.00005; more cells
or more points per cell changed nothing.

**Table 3. Per-site points against the exact posterior, on the same positions as Tables 1 and 2.**
"Work" counts evaluations of the samples' read probabilities: the final points, plus the scan's
dropped cells and the Newton passes.

| cohort | samples | reads | calls differing per million | largest probability change | points | work | largest change, GJ 40 | largest change, grid 40 |
|---|---|---|---|---|---|---|---|---|
| outbred | 5 | 1 | 3.3 | 8e-06 | 40.8 | 52.3 | 3e-10 | 0.002 |
| outbred | 5 | 3 | 0 | 6e-06 | 36.7 | 49.8 | 8e-11 | 0.001 |
| outbred | 20 | 1 | 0 | 2e-05 | 32.9 | 47.5 | 9e-10 | 0.0008 |
| outbred | 20 | 3 | 0 | 3e-05 | 31.8 | 46.8 | 2e-10 | 0.002 |
| outbred | 63 | 3 | 0 | 4e-05 | 28.8 | 44.8 | 3e-09 | 0.03 |
| outbred | 200 | 3 | 0 | 5e-05 | 27.3 | 44.0 | 5e-05 | 0.06 |
| outbred | 1,000 | 3 | 0 | 7e-05 | 27.6 | 44.3 | 0.2 | 0.08 |
| outbred | 1,000 | 10 | 0 | 4e-05 | 27.1 | 43.8 | 0.3 | 0.07 |
| admixed | 1,000 | 3 | 0 | 8e-05 | 29.9 | 46.4 | 0.1 | 0.08 |
| inbred crop | 5 | 3 | 0 | 2e-06 | 38.0 | 50.3 | 6e-10 | 0.0008 |
| inbred crop | 20 | 3 | 0 | 2e-05 | 30.4 | 45.5 | 5e-10 | 0.0005 |
| inbred crop | 63 | 3 | 0 | 3e-05 | 27.1 | 43.1 | 1e-08 | 0.01 |
| inbred crop | 200 | 3 | 0 | 4e-05 | 28.6 | 44.7 | 1e-07 | 0.04 |
| inbred crop | 1,000 | 3 | 0 | 6e-05 | 27.7 | 44.3 | 0.05 | 0.06 |

- **The largest change in any genotype probability is under 8 in 100,000 everywhere**, and grows
  only from 2 in a million at 5 samples to 8 in 100,000 at 1,000.
- **One call in 27 million changed in total** (1 of 300,000 at 5 samples, 1 read). Its probabilities
  moved by at most 8 in a million, so its two most probable genotypes were tied to within twice that.
  Errors per 1,000 true variant genotypes differ from the exact posterior's by at most 0.03.
- **Cost: about 44 evaluations a site, fairly constant across the range**, against 40 for the
  40-point grid and 20 for Gauss–Jacobi with 20 points. A Newton pass computes three sums where a
  point computes one, so the real ratio is a little above that count. The Python here loops over
  sites one at a time and its timings say nothing about a Rust version.
- The worst genotypes are at rare variants (1 to 4 copies in the cohort), as expected: their
  frequency posterior is skewed, the least like the bell the peak's points assume.

## 6. Recommendation

**Use per-site points at every cohort size.** One method covers the range, and its error is at most
8 in 100,000 on any genotype probability, against 0.08 to 0.9 for any fixed set of points at 1,000
samples. Below about 60 samples Gauss–Jacobi with min(n + 1, 20) points is exact and cheaper (20
evaluations against about 44), so it is a possible shortcut there. It is not needed: per-site points
are already accurate there, and the time per site is smallest at small cohorts.

Not covered: a spectrum that is not a Beta (the windowed or group spectrum) changes only the end
pieces' weights and the density in each point's weight, but is untested. Sites with three or more
alleles need a frequency per allele, and this method does not extend to them as it stands. Cohorts
above 1,000 samples narrow the peak further; the peak's points follow σ, so they should hold, but
that is untested.

## 7. Files

- `benchmarks/sfs_shape/quad_vs_grid.py`: the fixed-points comparison; `quad_adaptive.py`: per-site
  points; `adaptive_vs_exact.py` and `run_adaptive_vs_exact.sh`: their comparison; `summarize_quad_vs_grid.py`: the tables;
  `run_quad_vs_grid.sh`: simulates and runs cohorts under the 2 GB memory guard.
- Results: `tmp/quad/` in the `gauss-quad` worktree (JSON per cohort, `summary.md`).
- The 63-sample-and-above simulations on the laptop exceed 2 GB in `simulate.py` even at 2.5 Mb, so
  those cohorts were taken from the earlier spectrum research.
