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
//! group's** first, so its reads do not judge themselves. `F` maximises the sum over markers of the
//! log of `Σ_G L(G) · P(G)`, inside `[0, 0.99]`, by golden-section search: the log-likelihood is
//! a sum of logs of functions linear in `F`, so it is concave and has one maximum there.

use rayon::prelude::*;

use super::MarkerLikelihoods;

/// The largest coefficient the search returns, as the joint fit's coefficients are capped
/// (`fit::inbreeding::FITTED_INBREEDING_CAP`).
pub const LARGEST: f64 = 0.99;

/// Golden-section steps: the bracket shrinks by 0.618 a step, so 40 take `[0, 0.99]` below 1e-8.
const STEPS: usize = 40;

/// Frequencies are held this far inside `(0, 1)`.
const FLOOR: f64 = 1e-6;

/// One sample's coefficient against its groups, and how many markers it was measured from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SampleInbreeding {
    pub coefficient: f64,
    /// The markers its reads say something about its inbreeding at: with two or more reads
    /// ([`MarkerLikelihoods::markers_informative_about_inbreeding`]). A marker with one read adds
    /// the same to the log-likelihood whatever `F`, so these are the markers the number rests on.
    pub informative_markers: usize,
}

/// **Each sample's inbreeding coefficient against its groups' frequencies**, in sample order;
/// `None` for a sample with fewer than `min_informative_markers` markers its reads say something
/// about its inbreeding at, which is too little to measure it from.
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
    min_informative_markers: usize,
) -> Vec<Option<SampleInbreeding>> {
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
    let informative = table.markers_informative_about_inbreeding();
    (0..samples)
        .into_par_iter()
        .map(|sample| {
            (informative[sample] >= min_informative_markers).then(|| {
                let log_likelihood = |f: f64| -> f64 {
                    (0..markers)
                        .map(|marker| {
                            let l = table.of_marker(marker)[sample];
                            let p = f64::from(own_frequency[marker * samples + sample]);
                            let q = 1.0 - p;
                            let total = f64::from(l[0]) * (q * q * (1.0 - f) + q * f)
                                + f64::from(l[1]) * 2.0 * p * q * (1.0 - f)
                                + f64::from(l[2]) * (p * p * (1.0 - f) + p * f);
                            crate::float::ln(total.max(f64::MIN_POSITIVE))
                        })
                        .sum()
                };
                SampleInbreeding {
                    coefficient: golden_section_maximum(log_likelihood, 0.0, LARGEST),
                    informative_markers: informative[sample],
                }
            })
        })
        .collect()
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

/// The maximum of a function with one maximum in `[low, high]`, to within 1e-8.
fn golden_section_maximum(f: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    let (start, end) = (low, high);
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let mut a = high - ratio * (high - low);
    let mut b = low + ratio * (high - low);
    let (mut fa, mut fb) = (f(a), f(b));
    for _ in 0..STEPS {
        if fa < fb {
            low = a;
            a = b;
            fa = fb;
            b = low + ratio * (high - low);
            fb = f(b);
        } else {
            high = b;
            b = a;
            fb = fa;
            a = high - ratio * (high - low);
            fa = f(a);
        }
    }
    // The search's bracket never reaches its ends; an end that beats the middle is the answer.
    let middle = (low + high) / 2.0;
    [middle, start, end]
        .into_iter()
        .map(|x| (x, f(x)))
        .fold((middle, f64::NEG_INFINITY), |best, here| {
            if here.1 > best.1 { here } else { best }
        })
        .0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_search_finds_an_interior_maximum_and_an_end() {
        let at = golden_section_maximum(|x| -(x - 0.3) * (x - 0.3), 0.0, LARGEST);
        assert!((at - 0.3).abs() < 1e-6, "{at}");
        assert_eq!(golden_section_maximum(|x| -x, 0.0, LARGEST), 0.0);
        assert_eq!(golden_section_maximum(|x| x, 0.0, LARGEST), LARGEST);
    }
}
