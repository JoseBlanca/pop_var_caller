//! **Each sample's share in each group**: `NGSadmix`'s EM (Skotte, Korneliussen & Albrechtsen
//! 2013), fitted to the genotype likelihoods.
//!
//! The model: at marker `s`, sample `i`'s allele frequency is `πᵢₛ = Σ_g Qᵢg Fₛg` — its shares `Q`
//! in the groups times the groups' frequencies `F` there — and its genotype is drawn from
//! Hardy–Weinberg at `πᵢₛ`. Each round takes every sample's expected allele copies under its
//! current genotype posterior, credits each copy to the groups in proportion to how likely each was
//! to have supplied it, and re-estimates `F` from the credited copies at each marker and `Q` from
//! each sample's credited copies over all markers.
//!
//! **It works from likelihoods, never from called genotypes**, which is what makes it usable at a
//! few reads a position: a sample with one read at a marker contributes the little that read says.

use rayon::prelude::*;

use super::MarkerLikelihoods;

/// Frequencies and shares are held this far inside `(0, 1)`, so a log or a ratio never meets a
/// zero.
const FLOOR: f64 = 1e-6;

/// How many markers one task of a round takes; each task's sums over its markers are added in task
/// order, so the answer does not depend on the number of threads.
const MARKERS_A_TASK: usize = 64;

/// A hard group's members start with this much share in each other group, so no share starts at a
/// zero the EM could not leave.
const START_ELSEWHERE: f64 = 0.02;

/// The fitted shares and how the fit ended.
#[derive(Debug, Clone, PartialEq)]
pub struct AdmixtureFit {
    /// `shares[sample * groups + group]`, each sample's summing to one.
    pub shares: Vec<f64>,
    /// Rounds run.
    pub rounds: u32,
    /// Whether the log-likelihood stopped rising (rather than the rounds running out).
    pub converged: bool,
    /// The log-likelihood of the last round's starting point.
    pub log_likelihood: f64,
    /// `frequencies[marker * groups + group]`: each group's allele frequency at each marker, from
    /// the last round.
    pub frequencies: Vec<f64>,
}

/// The EM from hard groups `start` (`0..groups`, one entry a sample): until a round raises the
/// log-likelihood by less than `tolerance` of itself, or `max_rounds`.
///
/// **A sample with no hard group (`None`) starts at the cohort's group proportions**, and takes
/// no part in the groups' starting frequencies: it is a sample with too few reads to be placed,
/// and the proportions are what the cohort says about a sample nothing else is known of.
///
/// # Panics
///
/// When `start` does not hold one entry a sample, or a group is not below `groups`.
#[must_use]
pub fn fit_admixture(
    table: &MarkerLikelihoods,
    start: &[Option<usize>],
    groups: usize,
    max_rounds: u32,
    tolerance: f64,
) -> AdmixtureFit {
    let samples = table.samples();
    let markers = table.markers();
    assert_eq!(start.len(), samples, "one starting entry a sample");
    assert!(
        start.iter().flatten().all(|&g| g < groups),
        "starting groups below {groups}"
    );

    let mut proportions = vec![0.0; groups];
    for &g in start.iter().flatten() {
        proportions[g] += 1.0;
    }
    normalise(&mut proportions);
    let mut shares = vec![START_ELSEWHERE; samples * groups];
    for (i, g) in start.iter().enumerate() {
        let row = &mut shares[i * groups..(i + 1) * groups];
        match g {
            Some(g) => row[*g] = 1.0,
            None => row.copy_from_slice(&proportions),
        }
        normalise(row);
    }
    let mut frequencies = starting_frequencies(table, start, groups);

    let mut previous = f64::NEG_INFINITY;
    let mut log_likelihood = f64::NEG_INFINITY;
    let mut rounds = 0;
    let mut converged = false;
    let mut next_frequencies = vec![0.0; markers * groups];
    while rounds < max_rounds {
        rounds += 1;
        let partials: Vec<(Vec<f64>, f64)> = next_frequencies
            .par_chunks_mut(MARKERS_A_TASK * groups)
            .enumerate()
            .map(|(task, out)| {
                let first = task * MARKERS_A_TASK;
                one_task(table, &shares, &frequencies, groups, first, out)
            })
            .collect();
        let mut credited = vec![0.0; samples * groups];
        log_likelihood = 0.0;
        for (part, ll) in &partials {
            for (sum, x) in credited.iter_mut().zip(part) {
                *sum += x;
            }
            log_likelihood += ll;
        }
        std::mem::swap(&mut frequencies, &mut next_frequencies);
        for (row, credit) in shares.chunks_mut(groups).zip(credited.chunks(groups)) {
            for (share, c) in row.iter_mut().zip(credit) {
                *share = (c / (2.0 * markers as f64)).max(FLOOR);
            }
            normalise(row);
        }
        if log_likelihood - previous < tolerance * log_likelihood.abs() {
            converged = true;
            break;
        }
        previous = log_likelihood;
    }
    AdmixtureFit {
        shares,
        rounds,
        converged,
        log_likelihood,
        frequencies,
    }
}

/// One task's markers: their next frequencies into `out`, and the copies they credit to each
/// sample's groups with their log-likelihood.
fn one_task(
    table: &MarkerLikelihoods,
    shares: &[f64],
    frequencies: &[f64],
    groups: usize,
    first: usize,
    out: &mut [f64],
) -> (Vec<f64>, f64) {
    let samples = table.samples();
    let mut credited = vec![0.0; samples * groups];
    let mut log_likelihood = 0.0;
    let mut alternative = vec![0.0; groups];
    let mut reference = vec![0.0; groups];
    for (offset, next) in out.chunks_mut(groups).enumerate() {
        let marker = first + offset;
        let here = &frequencies[marker * groups..(marker + 1) * groups];
        alternative.fill(0.0);
        reference.fill(0.0);
        for (i, likelihood) in table.of_marker(marker).iter().enumerate() {
            let q = &shares[i * groups..(i + 1) * groups];
            let pi = q
                .iter()
                .zip(here)
                .map(|(share, f)| share * f)
                .sum::<f64>()
                .clamp(FLOOR, 1.0 - FLOOR);
            let weights = [
                f64::from(likelihood[0]) * (1.0 - pi) * (1.0 - pi),
                f64::from(likelihood[1]) * 2.0 * pi * (1.0 - pi),
                f64::from(likelihood[2]) * pi * pi,
            ];
            let total = weights[0] + weights[1] + weights[2];
            log_likelihood += crate::float::ln(total.max(f64::MIN_POSITIVE));
            let copies = if total > 0.0 {
                (weights[1] + 2.0 * weights[2]) / total
            } else {
                2.0 * pi
            };
            let credit = &mut credited[i * groups..(i + 1) * groups];
            for g in 0..groups {
                let from_alt = copies * q[g] * here[g] / pi;
                let from_ref = (2.0 - copies) * q[g] * (1.0 - here[g]) / (1.0 - pi);
                alternative[g] += from_alt;
                reference[g] += from_ref;
                credit[g] += from_alt + from_ref;
            }
        }
        for g in 0..groups {
            let total = alternative[g] + reference[g];
            next[g] = if total > 0.0 {
                (alternative[g] / total).clamp(FLOOR, 1.0 - FLOOR)
            } else {
                here[g]
            };
        }
    }
    (credited, log_likelihood)
}

/// Each group's frequency at each marker from its hard members' expected copies under a prior at
/// the pooled frequency (samples without a hard group left out); `markers × groups`.
fn starting_frequencies(
    table: &MarkerLikelihoods,
    start: &[Option<usize>],
    groups: usize,
) -> Vec<f64> {
    let markers = table.markers();
    let mut members = vec![0_usize; groups];
    for &g in start.iter().flatten() {
        members[g] += 1;
    }
    let mut frequencies = vec![0.0; markers * groups];
    let mut dosages = vec![0.0; table.samples()];
    for marker in 0..markers {
        table.dosages(marker, &mut dosages);
        let row = &mut frequencies[marker * groups..(marker + 1) * groups];
        for (g, d) in start.iter().zip(&dosages) {
            if let Some(g) = g {
                row[*g] += d;
            }
        }
        for (g, f) in row.iter_mut().enumerate() {
            *f = if members[g] > 0 {
                (*f / (2.0 * members[g] as f64)).clamp(FLOOR, 1.0 - FLOOR)
            } else {
                table.pooled(marker)
            };
        }
    }
    frequencies
}

fn normalise(row: &mut [f64]) {
    let total: f64 = row.iter().sum();
    for x in row {
        *x /= total;
    }
}
