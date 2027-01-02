//! **Each sample's inbreeding coefficient measured against its own groups' frequencies**
//! (`doc/devel/ng/impl_plan/cohort_groups_prior.md` §5).
//!
//! A cohort of two groups judged against its pooled frequencies has fewer heterozygotes than those
//! frequencies predict, in every sample — the Wahlund effect — so a coefficient measured against
//! them comes out inflated. Calling with group frequencies already accounts for that deficit; with
//! the inflated coefficient as well it would count it twice. So where the cohort has groups, each
//! sample's coefficient is measured afresh, against the frequency its groups give it.
//!
//! At each marker, sample `i`'s genotype prior is Hardy–Weinberg at `π`, mixed with identity by
//! descent at `F`:
//!
//! ```text
//! P(0) = (1−π)²·(1−F) + (1−π)·F     P(1) = 2π(1−π)·(1−F)     P(2) = π²·(1−F) + π·F
//! ```
//!
//! with `π = Σ_g Q_ig · F_g` its frequency from its groups, **its own copies taken out of each
//! group's** first, so its reads do not judge themselves. A sample's log-likelihood of `F` is the
//! sum over markers of the log of `Σ_G L(G) · P(G)`.
//!
//! **The coefficient is each sample's posterior mean under a prior fitted from the cohort**
//! (owner, 2026-12-21). Each sample's likelihood is taken on a grid of `F` from 0 to 0.99 in steps
//! of 0.01; the cohort's distribution of `F` over that grid is the one that makes all the samples'
//! likelihoods together most probable, fitted by EM (a nonparametric maximum-likelihood prior); each
//! sample's coefficient is then the mean of its posterior, and its standard error the posterior's
//! spread, the width of a grid step included. A deep sample's likelihood is narrow, so its own reads decide its coefficient. A shallow
//! sample's is nearly flat — a marker with one read adds the same to it whatever `F` — so it takes
//! what the rest of the cohort shows.
//!
//! **Why not each sample's own maximum.** In a simulated cohort of three groups at F_ST 0.25 on
//! 5,000 markers, outbred samples at 0.2 reads a marker came out at F 0.29, 0.25, 0 and 0.18, each
//! with a standard error of about 0.25, and one at 0.05 reads at 0.99. The joint fit's coefficient,
//! the other source, is no remedy there: on 2,000,000 positions it gives the same 0.2x samples 0.12
//! to 0.25, because the groups inflate every sample's homozygote excess (its 3x samples average
//! 0.18). With the cohort's prior, every one of those shallow samples comes out below 0.02. The
//! tests below hold that and two more cohorts: every sample inbred, and selfers mixed with
//! outcrossers.

use rayon::prelude::*;

use super::MarkerLikelihoods;

/// The largest coefficient, as the joint fit's coefficients are capped
/// (`fit::inbreeding::FITTED_INBREEDING_CAP`), and the grid's top.
pub const LARGEST: f64 = 0.99;

/// The grid's points: `F = k / 100` for `k` from 0 to 99, so its top is [`LARGEST`].
const GRID_POINTS: usize = 100;

/// The variance of a coefficient known only to the nearest grid point: a step's square over 12.
/// It is added to every posterior's, because a deep sample's whole posterior can sit on one point,
/// and its spread over the points is then exactly zero — a claim to know the coefficient exactly,
/// which the parameters file refuses.
const WITHIN_A_STEP: f64 = 1.0 / (12.0 * (GRID_POINTS * GRID_POINTS) as f64);

/// The prior's EM stops after this many rounds…
const MAX_ROUNDS: usize = 10_000;

/// …or once a round raises the cohort's log-likelihood by less than this.
const TOLERANCE: f64 = 1e-9;

/// Frequencies are held this far inside `(0, 1)`.
const FLOOR: f64 = 1e-6;

/// One sample's coefficient against its groups.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SampleInbreeding {
    /// The mean of its posterior over `F`, under the cohort's prior.
    pub coefficient: f64,
    /// The posterior's standard deviation, the width of a grid step included ([`WITHIN_A_STEP`]):
    /// never below 0.0029.
    pub standard_error: f64,
    /// The markers its reads say something about its inbreeding at: with two or more reads
    /// ([`MarkerLikelihoods::markers_informative_about_inbreeding`]). A marker with one read adds
    /// the same to the log-likelihood whatever `F`, so these are the markers its own evidence
    /// rests on; a sample with none takes the cohort's prior mean.
    pub informative_markers: usize,
}

/// **Each sample's inbreeding coefficient against its groups' frequencies**, in sample order: its
/// posterior mean under the prior the cohort's likelihoods give (module text).
///
/// `shares` and `frequencies` come from the same share fit; the frequencies are one half-round
/// ahead of the shares (the EM's last update), which at convergence differ negligibly.
///
/// `shares` is `samples × groups` and `frequencies` `markers × groups`, the share fit's.
#[must_use]
pub fn inbreeding_against_groups(
    table: &MarkerLikelihoods,
    shares: &[f64],
    frequencies: &[f64],
    groups: usize,
) -> Vec<SampleInbreeding> {
    let samples = table.samples();
    let markers = table.markers();
    // Each sample's leave-one-out frequency at each marker, `markers × samples`, as f32 and
    // written in place: 40 MB at 2,000 samples and 5,000 markers, beside the likelihood table's
    // 120 MB.
    let mut own_frequency = vec![0.0_f32; samples * markers];
    own_frequency
        .par_chunks_mut(samples.max(1))
        .enumerate()
        .for_each(|(marker, column)| {
            leave_one_out_frequencies(table, shares, frequencies, groups, marker, column);
        });
    // Each sample's log-likelihood at every grid point: one pass over its markers, each marker's
    // term `ln(a + b·F)` taken at the hundred points.
    let curves: Vec<[f64; GRID_POINTS]> = (0..samples)
        .into_par_iter()
        .map(|sample| {
            let mut curve = [0.0; GRID_POINTS];
            for marker in 0..markers {
                let l = table.of_marker(marker)[sample];
                let p = f64::from(own_frequency[marker * samples + sample]);
                let q = 1.0 - p;
                let (l0, l1, l2) = (f64::from(l[0]), f64::from(l[1]), f64::from(l[2]));
                let unrelated = l0 * q * q + l1 * 2.0 * p * q + l2 * p * p;
                let identical = l0 * q + l2 * p;
                for (k, slot) in curve.iter_mut().enumerate() {
                    let f = grid_point(k);
                    let total = unrelated * (1.0 - f) + identical * f;
                    *slot += crate::float::ln(total.max(f64::MIN_POSITIVE));
                }
            }
            curve
        })
        .collect();
    let informative = table.markers_informative_about_inbreeding();
    posterior_means(&curves)
        .into_iter()
        .zip(informative)
        .map(
            |((coefficient, standard_error), informative_markers)| SampleInbreeding {
                coefficient,
                standard_error,
                informative_markers,
            },
        )
        .collect()
}

/// The `k`th point of the grid.
fn grid_point(k: usize) -> f64 {
    k as f64 / GRID_POINTS as f64
}

/// At one marker, each sample's frequency from its groups with its own expected copies taken out
/// of each group's, written over `out`, one entry a sample.
///
/// The groups' copies are credited as the share fit credits them: a sample's expected copies of
/// the allele are shared among its groups in proportion to `Q_ig · F_g`, and of the other allele
/// in proportion to `Q_ig · (1 − F_g)`.
fn leave_one_out_frequencies(
    table: &MarkerLikelihoods,
    shares: &[f64],
    frequencies: &[f64],
    groups: usize,
    marker: usize,
    out: &mut [f32],
) {
    let here = &frequencies[marker * groups..(marker + 1) * groups];
    let likelihoods = table.of_marker(marker);
    let samples = likelihoods.len();
    let mut credit_alt = vec![0.0; samples * groups];
    let mut credit_ref = vec![0.0; samples * groups];
    let mut total_alt = vec![0.0; groups];
    let mut total_ref = vec![0.0; groups];
    for (i, l) in likelihoods.iter().enumerate() {
        let q = &shares[i * groups..(i + 1) * groups];
        let pi = q
            .iter()
            .zip(here)
            .map(|(s, f)| s * f)
            .sum::<f64>()
            .clamp(FLOOR, 1.0 - FLOOR);
        let w = [
            f64::from(l[0]) * (1.0 - pi) * (1.0 - pi),
            f64::from(l[1]) * 2.0 * pi * (1.0 - pi),
            f64::from(l[2]) * pi * pi,
        ];
        let sum = w[0] + w[1] + w[2];
        let copies = if sum > 0.0 {
            (w[1] + 2.0 * w[2]) / sum
        } else {
            2.0 * pi
        };
        for g in 0..groups {
            let a = copies * q[g] * here[g] / pi;
            let r = (2.0 - copies) * q[g] * (1.0 - here[g]) / (1.0 - pi);
            credit_alt[i * groups + g] = a;
            credit_ref[i * groups + g] = r;
            total_alt[g] += a;
            total_ref[g] += r;
        }
    }
    for (i, slot) in out.iter_mut().enumerate() {
        *slot = {
            let q = &shares[i * groups..(i + 1) * groups];
            let pi: f64 = (0..groups)
                .map(|g| {
                    let alt = total_alt[g] - credit_alt[i * groups + g];
                    let all = alt + total_ref[g] - credit_ref[i * groups + g];
                    let f = if all > 1e-9 { alt / all } else { here[g] };
                    q[g] * f.clamp(FLOOR, 1.0 - FLOOR)
                })
                .sum();
            pi.clamp(FLOOR, 1.0 - FLOOR) as f32
        };
    }
}

/// **Each sample's posterior mean and standard deviation over the grid**, under the prior over
/// the grid that makes every sample's likelihood together most probable.
///
/// `curves` holds each sample's log-likelihood at the grid's points. The prior is fitted by EM from
/// a flat start: each round, a point's weight becomes the samples' mean posterior there. Each
/// round raises the cohort's log-likelihood, so the stop on its gain is reached; the samples are
/// summed in order, so the answer does not depend on the thread count.
///
/// # Panics
///
/// On a log-likelihood that is not a finite number, or a sample the prior leaves no probability:
/// either would come back as a coefficient that is not a number, which a cap by `f64::min`
/// turns into 0.99.
fn posterior_means(curves: &[[f64; GRID_POINTS]]) -> Vec<(f64, f64)> {
    for (sample, curve) in curves.iter().enumerate() {
        assert!(
            curve.iter().all(|x| x.is_finite()),
            "sample {sample}'s log-likelihood of its inbreeding coefficient is not a number \
             somewhere on the grid: {curve:?}"
        );
    }
    // Each curve scaled so its largest is one: the posterior is unchanged, and nothing underflows.
    let likelihoods: Vec<[f64; GRID_POINTS]> = curves
        .iter()
        .map(|curve| {
            let top = curve.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            curve.map(|x| crate::float::exp(x - top))
        })
        .collect();
    let mut prior = [1.0 / GRID_POINTS as f64; GRID_POINTS];
    let mut last = f64::NEG_INFINITY;
    for _ in 0..MAX_ROUNDS {
        let mut next = [0.0; GRID_POINTS];
        let mut log_likelihood = 0.0;
        for likelihood in &likelihoods {
            let evidence: f64 = likelihood.iter().zip(&prior).map(|(l, w)| l * w).sum();
            log_likelihood += crate::float::ln(evidence);
            for k in 0..GRID_POINTS {
                next[k] += likelihood[k] * prior[k] / evidence;
            }
        }
        let samples = likelihoods.len().max(1) as f64;
        prior = next.map(|weight| weight / samples);
        if log_likelihood - last < TOLERANCE {
            break;
        }
        last = log_likelihood;
    }
    likelihoods
        .iter()
        .map(|likelihood| {
            let posterior: Vec<f64> = likelihood.iter().zip(&prior).map(|(l, w)| l * w).collect();
            let evidence: f64 = posterior.iter().sum();
            assert!(
                evidence > 0.0,
                "the cohort's prior leaves a sample's inbreeding coefficient no probability \
                 (its evidence is {evidence})"
            );
            let mean = (0..GRID_POINTS)
                .map(|k| grid_point(k) * posterior[k])
                .sum::<f64>()
                / evidence;
            let variance = (0..GRID_POINTS)
                .map(|k| {
                    let off = grid_point(k) - mean;
                    off * off * posterior[k]
                })
                .sum::<f64>()
                / evidence;
            (mean.clamp(0.0, LARGEST), (variance + WITHIN_A_STEP).sqrt())
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sample's log-likelihood on the grid, as `n` markers each favouring `F = at` would give.
    fn narrow_at(at: f64, n: f64) -> [f64; GRID_POINTS] {
        std::array::from_fn(|k| {
            let off = grid_point(k) - at;
            -n * off * off
        })
    }

    #[test]
    fn a_sample_with_no_evidence_takes_the_cohorts_mean() {
        let mut curves = vec![narrow_at(0.0, 1e5); 3];
        curves.extend(vec![narrow_at(0.9, 1e5); 1]);
        curves.push([0.0; GRID_POINTS]);
        let means = posterior_means(&curves);
        assert!(
            means[0].0 < 1e-3 && (means[3].0 - 0.9).abs() < 1e-3,
            "{means:?}"
        );
        // Four in five of the cohort's mass at 0 and one at 0.9 — the flat sample counts too, and
        // the prior it is fitted to puts its mass where the others are.
        let (mean, spread) = means[4];
        assert!((mean - 0.9 / 4.0).abs() < 0.01, "{mean}");
        assert!(spread > 0.3, "{spread}");
    }

    #[test]
    fn one_sample_keeps_its_own_peak() {
        let means = posterior_means(&[narrow_at(0.37, 1e4)]);
        assert!((means[0].0 - 0.37).abs() < 0.005, "{means:?}");
    }

    /// **A sample whose whole posterior sits on one grid point still has a standard error.** One of
    /// 63 tomato accessions at full depth, outbred, came out at F 1e-281 with a spread of exactly
    /// zero, and `estimate-parameters` refused to write its own file.
    #[test]
    fn a_coefficient_held_at_one_grid_point_is_known_to_the_grids_step() {
        let (mean, spread) = posterior_means(&[narrow_at(0.0, 1e9), narrow_at(0.9, 1e9)])[0];
        assert!(mean < 1e-9, "{mean}");
        assert!((spread - 0.01 / 12.0_f64.sqrt()).abs() < 1e-6, "{spread}");
    }

    /// **A likelihood that is not a number stops the fit.** It used to come back as a coefficient
    /// that is not a number, which the caller of this module caps with `f64::min` — and `min`
    /// returns its other argument, so the sample was written as inbred at 0.99, fitted here. No
    /// input is known to give one; the check is what keeps a later defect from being written as
    /// a measurement.
    #[test]
    #[should_panic(expected = "is not a number")]
    fn a_likelihood_that_is_not_a_number_stops_the_fit() {
        let _ = posterior_means(&[narrow_at(0.2, 1e4), [f64::NAN; GRID_POINTS]]);
    }

    #[test]
    fn an_empty_cohort_gives_nothing() {
        assert!(posterior_means(&[]).is_empty());
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`).
    mod review_2026_12_25 {
        use super::*;

        /// **The spread reported is a standard deviation.** Three samples at 0 and one at 0.9
        /// leave a sample with no evidence the cohort's prior, three parts in four at 0 and one
        /// at 0.9: mean 0.225, standard deviation `0.9·√(0.75·0.25)` = 0.3897. (The square root
        /// of the mean absolute deviation would be 0.58.)
        #[test]
        fn a_sample_with_no_evidence_has_the_priors_standard_deviation() {
            let mut curves = vec![narrow_at(0.0, 1e5); 3];
            curves.push(narrow_at(0.9, 1e5));
            curves.push([0.0; GRID_POINTS]);
            let (mean, spread) = posterior_means(&curves)[4];
            assert!((mean - 0.225).abs() < 0.005, "{mean}");
            let want = 0.9 * (0.75_f64 * 0.25).sqrt();
            assert!((spread - want).abs() < 0.005, "{spread} against {want}");
        }

        /// **A sample's frequency with its own copies taken out, by hand.** One group at 0.3
        /// and three samples: one whose reads leave a reference homozygote and a heterozygote
        /// equally likely, one known alternative homozygote, one known reference homozygote.
        /// The first holds `2pq / (q² + 2pq)` = 0.42/0.91 expected copies of the allele. Without
        /// the third sample the group holds `0.42/0.91 + 2` copies of the allele in four:
        /// 0.61538; without the second, `0.42/0.91` in four: 0.11538.
        #[test]
        fn the_frequency_without_a_sample_is_the_others_copies_over_their_chromosomes() {
            let mut table = MarkerLikelihoods::new(3);
            table.push(0.3, &[[1.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]);
            let mut out = [0.0_f32; 3];
            leave_one_out_frequencies(&table, &[1.0, 1.0, 1.0], &[0.3], 1, 0, &mut out);
            let uncertain = 0.42 / 0.91;
            for (got, want) in out
                .iter()
                .zip([2.0 / 4.0, uncertain / 4.0, (uncertain + 2.0) / 4.0])
            {
                assert!(
                    (f64::from(*got) - want).abs() < 1e-6,
                    "{out:?} against {want}"
                );
            }
        }
    }

    /// **A sample alone in its group is compared with the group's own frequency.** With its
    /// copies taken out nothing is left to estimate one from.
    #[test]
    fn a_sample_alone_in_its_group_keeps_the_group_s_frequency() {
        let mut table = MarkerLikelihoods::new(3);
        table.push(0.4, &[[1.0, 0.1, 0.0], [0.1, 1.0, 0.1], [0.0, 0.1, 1.0]]);
        let shares = [1.0, 0.0, 1.0, 0.0, 0.0, 1.0];
        let mut own = [0.0_f32; 3];
        leave_one_out_frequencies(&table, &shares, &[0.25, 0.7], 2, 0, &mut own);
        assert!((own[2] - 0.7).abs() < 1e-6, "{own:?}");
    }
}
