use super::*;
use crate::calling::genotype_table::GenotypeTable;
use crate::calling::inference::exact_posterior::SampleRow;
use crate::genetics::lgamma;
use crate::types::Ploidy;

include!("fixtures.rs");

const ERROR: f64 = 0.01;
/// tomato16's fitted seed: `α_ref`, and `α_alt` in total, split equally among the alternatives.
const ALPHA_REF: f64 = 4.750927245651561;
const ALPHA_ALT_TOTAL: f64 = 0.010773839211546753;

fn seed(allele_count: usize) -> Vec<f64> {
    let mut out = vec![ALPHA_ALT_TOTAL / (allele_count - 1) as f64; allele_count];
    out[0] = ALPHA_REF;
    out
}

/// Diploid genotype log-likelihoods in the VCF order from per-allele read counts: a read showing
/// `x` from `(a, b)` has probability `½q(x | a) + ½q(x | b)`, `q = 1 − e` or `e/3`.
fn log_likelihoods(counts: &[u32]) -> Vec<LogProb> {
    let allele_count = counts.len();
    let q = |x: usize, a: usize| if x == a { 1.0 - ERROR } else { ERROR / 3.0 };
    let mut out = Vec::new();
    for b in 0..allele_count {
        for a in 0..=b {
            let value: f64 = counts
                .iter()
                .enumerate()
                .map(|(x, &n)| f64::from(n) * float::ln(0.5 * q(x, a) + 0.5 * q(x, b)))
                .sum();
            out.push(LogProb(value));
        }
    }
    out
}

/// Inbreeding alternating 0.99 and 0, as the fixtures do.
fn inbreeding(row: usize) -> InbreedingF {
    InbreedingF::try_new(if row.is_multiple_of(2) { 0.99 } else { 0.0 }).unwrap()
}

fn run(
    logs: &[Vec<LogProb>],
    allele_count: usize,
    shares: &[Vec<f64>],
    drift_fst: &[f64],
) -> MinorAllelesScratch {
    let table = GenotypeTable::build(Ploidy::DIPLOID, allele_count);
    let mut scratch = MinorAllelesScratch::default();
    scratch.compute(
        logs.iter()
            .zip(shares)
            .enumerate()
            .map(|(row, (l, s))| MultiAlleleRow {
                log_likelihoods: l,
                inbreeding: inbreeding(row),
                shares: s,
            }),
        &table.view(),
        &seed(allele_count),
        drift_fst,
    );
    scratch
}

fn one_group<const K: usize>(counts: &[[u32; K]]) -> (Vec<Vec<LogProb>>, MinorAllelesScratch) {
    let logs: Vec<Vec<LogProb>> = counts.iter().map(|c| log_likelihoods(c)).collect();
    let shares = vec![vec![1.0]; logs.len()];
    let scratch = run(&logs, K, &shares, &[]);
    (logs, scratch)
}

fn largest_difference<const G: usize>(scratch: &MinorAllelesScratch, want: &[[f64; G]]) -> f64 {
    want.iter()
        .enumerate()
        .flat_map(|(row, w)| {
            scratch
                .posterior(row)
                .iter()
                .zip(w)
                .map(|(a, b)| (a - b).abs())
        })
        .fold(0.0, f64::max)
}

/// The prototype's grid is dense, pvc's points are chosen per site; the two-allele module was
/// measured within 8 in 100,000 of the exact integral.
const AGAINST_THE_PROTOTYPE: f64 = 1e-4;

#[test]
fn three_alleles_with_the_reference_major_match_the_prototype() {
    let (_, scratch) = one_group(&REFERENCE_MAJOR_COUNTS);
    assert_eq!(scratch.major_allele(), 0);
    let worst = largest_difference(&scratch, &REFERENCE_MAJOR_POSTERIOR);
    assert!(worst < AGAINST_THE_PROTOTYPE, "largest difference {worst}");
}

#[test]
fn three_alleles_with_an_alternative_major_match_the_prototype() {
    let (_, scratch) = one_group(&ALTERNATIVE_MAJOR_COUNTS);
    assert_eq!(scratch.major_allele(), 1);
    let worst = largest_difference(&scratch, &ALTERNATIVE_MAJOR_POSTERIOR);
    assert!(worst < AGAINST_THE_PROTOTYPE, "largest difference {worst}");
}

#[test]
fn four_alleles_match_the_prototype() {
    let (_, scratch) = one_group(&FOUR_ALLELES_COUNTS);
    let worst = largest_difference(&scratch, &FOUR_ALLELES_POSTERIOR);
    assert!(worst < AGAINST_THE_PROTOTYPE, "largest difference {worst}");
}

#[test]
fn a_split_cohort_matches_the_prototype() {
    let logs: Vec<Vec<LogProb>> = SPLIT_COUNTS.iter().map(|c| log_likelihoods(c)).collect();
    let shares: Vec<Vec<f64>> = (0..logs.len())
        .map(|row| match row {
            0..8 => vec![1.0, 0.0],
            8..14 => vec![0.0, 1.0],
            _ => vec![0.5, 0.5],
        })
        .collect();
    let scratch = run(&logs, 3, &shares, &[0.3, 0.3]);
    let worst = largest_difference(&scratch, &SPLIT_POSTERIOR);
    assert!(worst < AGAINST_THE_PROTOTYPE, "largest difference {worst}");
}

#[test]
fn two_alleles_with_the_reference_major_are_the_two_allele_exact_posterior() {
    let counts: [[u32; 2]; 8] = [
        [10, 0],
        [5, 5],
        [9, 1],
        [0, 8],
        [7, 0],
        [3, 3],
        [11, 0],
        [2, 0],
    ];
    let (logs, scratch) = one_group(&counts);
    assert_eq!(scratch.major_allele(), 0);
    let mut exact = ExactPosteriorScratch::default();
    exact.compute(
        logs.iter().enumerate().map(|(row, l)| SampleRow {
            log_likelihoods: l,
            inbreeding: inbreeding(row),
        }),
        &[0, 1, 2],
        2,
        [ALPHA_REF, ALPHA_ALT_TOTAL],
    );
    for row in 0..logs.len() {
        for (a, b) in scratch.posterior(row).iter().zip(exact.posterior(row)) {
            assert!(
                (a - b).abs() < 1e-11,
                "row {row}: {:?} against {:?}",
                scratch.posterior(row),
                exact.posterior(row)
            );
        }
    }
}

#[test]
fn one_sample_gets_the_dirichlet_multinomial_prior() {
    // With no other sample, the prior is the seed's Dirichlet-multinomial, the loop's.
    let counts = [3, 2, 1];
    let logs = [log_likelihoods(&counts)];
    let alpha = seed(3);
    let total: f64 = alpha.iter().sum();
    for f in [0.0, 0.99] {
        let table = GenotypeTable::build(Ploidy::DIPLOID, 3);
        let mut scratch = MinorAllelesScratch::default();
        scratch.compute(
            logs.iter().map(|l| MultiAlleleRow {
                log_likelihoods: l,
                inbreeding: InbreedingF::try_new(f).unwrap(),
                shares: &[1.0],
            }),
            &table.view(),
            &alpha,
            &[],
        );
        let mut want = Vec::new();
        for b in 0..3 {
            for a in 0..=b {
                let prior = if a == b {
                    (1.0 - f) * alpha[a] * (alpha[a] + 1.0) / (total * (total + 1.0))
                        + f * alpha[a] / total
                } else {
                    (1.0 - f) * 2.0 * alpha[a] * alpha[b] / (total * (total + 1.0))
                };
                want.push(float::exp(logs[0][want.len()].get()) * prior);
            }
        }
        let sum: f64 = want.iter().sum();
        let want: Vec<f64> = want.iter().map(|w| w / sum).collect();
        let worst = scratch
            .posterior(0)
            .iter()
            .zip(&want)
            .map(|(got, want)| (got - want).abs())
            .fold(0.0, f64::max);
        // The Beta's moments come from the two-allele integral's points, not a closed form:
        // measured 5e-9 here.
        assert!(
            worst < 1e-7,
            "F {f}: largest difference {worst}: {:?} against {want:?}",
            scratch.posterior(0)
        );
    }
}

#[test]
fn relabelling_the_minor_alleles_relabels_the_answer() {
    let (_, scratch) = one_group(&REFERENCE_MAJOR_COUNTS);
    let swapped: Vec<[u32; 3]> = REFERENCE_MAJOR_COUNTS
        .iter()
        .map(|c| [c[0], c[2], c[1]])
        .collect();
    let (_, other) = one_group(&swapped);
    // Genotype order (0,0) (0,1) (1,1) (0,2) (1,2) (2,2): swapping alleles 1 and 2 maps
    // 1 ↔ 3 and 2 ↔ 5.
    let map = [0, 3, 5, 1, 4, 2];
    for row in 0..REFERENCE_MAJOR_COUNTS.len() {
        for (g, &h) in map.iter().enumerate() {
            let (a, b) = (scratch.posterior(row)[g], other.posterior(row)[h]);
            assert!(
                (a - b).abs() < 1e-12,
                "row {row} genotype {g}: {a} against {b}"
            );
        }
        let (c, d) = (scratch.expected_copies(row), other.expected_copies(row));
        assert!((c[1] - d[2]).abs() < 1e-12 && (c[2] - d[1]).abs() < 1e-12);
    }
}

#[test]
fn a_sample_whose_reads_said_nothing_holds_no_copies_and_moves_no_one() {
    let (_, without) = one_group(&REFERENCE_MAJOR_COUNTS);
    let mut counts = REFERENCE_MAJOR_COUNTS.to_vec();
    counts.push([0, 0, 0]);
    let logs: Vec<Vec<LogProb>> = counts.iter().map(|c| log_likelihoods(c)).collect();
    let shares = vec![vec![1.0]; logs.len()];
    let with = run(&logs, 3, &shares, &[]);
    let last = counts.len() - 1;
    assert!(with.expected_copies(last).iter().all(|&c| c == 0.0));
    // One more sample widens the integral's end pieces a little (they are a hundredth of a
    // chromosome), which moves the points; nothing else changes.
    for row in 0..last {
        for (a, b) in with.posterior(row).iter().zip(without.posterior(row)) {
            assert!((a - b).abs() < 1e-5, "row {row}: {a} against {b}");
        }
    }
}

#[test]
fn every_posterior_is_normalised_and_every_sample_carries_its_ploidy_in_copies() {
    let (_, scratch) = one_group(&FOUR_ALLELES_COUNTS);
    for row in 0..FOUR_ALLELES_COUNTS.len() {
        let total: f64 = scratch.posterior(row).iter().sum();
        assert!((total - 1.0).abs() < 1e-12);
        let copies: f64 = scratch.expected_copies(row).iter().sum();
        assert!((copies - 2.0).abs() < 1e-12);
    }
}

/// The call, the most probable genotype, of every row.
fn calls(scratch: &MinorAllelesScratch, rows: usize) -> Vec<usize> {
    (0..rows)
        .map(|row| {
            let posterior = scratch.posterior(row);
            (0..posterior.len()).fold(0, |best, g| {
                if posterior[g] > posterior[best] {
                    g
                } else {
                    best
                }
            })
        })
        .collect()
}

#[test]
fn running_the_preliminary_pass_to_convergence_changes_no_call() {
    // Spec §3.1: the preliminary pass only ranks the alleles and sets the starting shares.
    let split_shares: Vec<Vec<f64>> = (0..SPLIT_COUNTS.len())
        .map(|row| match row {
            0..8 => vec![1.0, 0.0],
            8..14 => vec![0.0, 1.0],
            _ => vec![0.5, 0.5],
        })
        .collect();
    type Case = (Vec<Vec<LogProb>>, usize, Vec<Vec<f64>>, Vec<f64>);
    let cases: [Case; 4] = [
        (
            REFERENCE_MAJOR_COUNTS
                .iter()
                .map(|c| log_likelihoods(c))
                .collect(),
            3,
            vec![vec![1.0]; REFERENCE_MAJOR_COUNTS.len()],
            vec![],
        ),
        (
            ALTERNATIVE_MAJOR_COUNTS
                .iter()
                .map(|c| log_likelihoods(c))
                .collect(),
            3,
            vec![vec![1.0]; ALTERNATIVE_MAJOR_COUNTS.len()],
            vec![],
        ),
        (
            FOUR_ALLELES_COUNTS
                .iter()
                .map(|c| log_likelihoods(c))
                .collect(),
            4,
            vec![vec![1.0]; FOUR_ALLELES_COUNTS.len()],
            vec![],
        ),
        (
            SPLIT_COUNTS.iter().map(|c| log_likelihoods(c)).collect(),
            3,
            split_shares,
            vec![0.3, 0.3],
        ),
    ];
    for (case, (logs, allele_count, shares, drift_fst)) in cases.iter().enumerate() {
        let table = GenotypeTable::build(Ploidy::DIPLOID, *allele_count);
        let mut by_passes = Vec::new();
        for passes in [PRELIMINARY_PASSES, 200] {
            let mut scratch = MinorAllelesScratch::default();
            scratch.compute_with_passes(
                logs.iter()
                    .zip(shares)
                    .enumerate()
                    .map(|(row, (l, s))| MultiAlleleRow {
                        log_likelihoods: l,
                        inbreeding: inbreeding(row),
                        shares: s,
                    }),
                &table.view(),
                &seed(*allele_count),
                drift_fst,
                passes,
            );
            by_passes.push(calls(&scratch, logs.len()));
        }
        assert_eq!(by_passes[0], by_passes[1], "case {case}");
    }
}

#[test]
fn one_sample_at_ploidy_four_gets_the_dirichlet_multinomial_prior() {
    // At ploidy four the share rows are written at degree four and the prior reads every moment
    // of the share up to the fourth (spec §3.4–3.5).
    let ploidy = Ploidy::try_new(4).unwrap();
    let table = GenotypeTable::build(ploidy, 3);
    let view = table.view();
    let genotype_count = view.genotype_count();
    let counts = view.genotype_allele_counts();
    // Any likelihoods: the posterior is the likelihood times the prior.
    let logs: Vec<LogProb> = (0..genotype_count)
        .map(|g| LogProb(-0.37 * (g % 5) as f64 - 0.11 * (g % 3) as f64))
        .collect();
    let alpha = [1.3, 0.4, 0.25];
    let total: f64 = alpha.iter().sum();
    for f in [0.0, 0.6] {
        let mut scratch = MinorAllelesScratch::default();
        scratch.compute(
            std::iter::once(MultiAlleleRow {
                log_likelihoods: &logs,
                inbreeding: InbreedingF::try_new(f).unwrap(),
                shares: &[1.0],
            }),
            &view,
            &alpha,
            &[],
        );
        let mut want: Vec<f64> = (0..genotype_count)
            .map(|g| {
                let c = &counts[g * 3..(g + 1) * 3];
                let mut log_outbred =
                    view.log_multinomial_coeffs()[g] + lgamma(total) - lgamma(total + 4.0);
                for a in 0..3 {
                    log_outbred += lgamma(alpha[a] + f64::from(c[a])) - lgamma(alpha[a]);
                }
                let by_descent = (0..3)
                    .find(|&a| c[a] == 4)
                    .map_or(0.0, |a| alpha[a] / total);
                float::exp(logs[g].get()) * ((1.0 - f) * float::exp(log_outbred) + f * by_descent)
            })
            .collect();
        let sum: f64 = want.iter().sum();
        want.iter_mut().for_each(|w| *w /= sum);
        let worst = scratch
            .posterior(0)
            .iter()
            .zip(&want)
            .map(|(got, want)| (got - want).abs())
            .fold(0.0, f64::max);
        assert!(worst < 1e-7, "F {f}: largest difference {worst}");
    }
}

#[test]
fn a_split_cohort_with_almost_no_minor_copies_holds_the_shares_drift_in_range() {
    // At F_ST 0.79 and one weak read of each minor allele the share's own F_ST,
    // `F_ST / (F_ST + (1 − F_ST) u0)`, is above 0.99, outside what the grouped integral takes;
    // it is held at 0.99 (spec §3.4). The oracle's tomato16 run met this.
    let mut counts = [[10_u32, 0, 0]; 16];
    counts[3] = [9, 1, 0];
    counts[12] = [9, 0, 1];
    let logs: Vec<Vec<LogProb>> = counts.iter().map(|c| log_likelihoods(c)).collect();
    let shares: Vec<Vec<f64>> = (0..logs.len())
        .map(|row| {
            if row < 8 {
                vec![1.0, 0.0]
            } else {
                vec![0.0, 1.0]
            }
        })
        .collect();
    let scratch = run(&logs, 3, &shares, &[0.79, 0.79]);
    for row in 0..logs.len() {
        let total: f64 = scratch.posterior(row).iter().sum();
        assert!((total - 1.0).abs() < 1e-12, "row {row}");
    }
}

/// **Normalised share moments stay those of a share**: `E[s]² ≤ E[s²] ≤ E[s]`. The review's case
/// (2026-12-20): means summing to 0.99 with one allele's mean 0.985 and second moment 0.980 gave
/// a normalised second moment above its mean, a negative cross moment for the pair, and a prior
/// of 0 for its genotype.
#[test]
fn normalised_share_moments_stay_those_of_a_share() {
    let mut mean = [0.985, 0.003, 0.002];
    let mut second = [0.980, 0.000_02, 0.000_01];
    normalise_share_moments(&mut mean, &mut second);
    assert!((mean.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    for (m, s) in mean.iter().zip(&second) {
        assert!(*s <= *m && *s >= m * m, "mean {m}, second moment {s}");
    }
    // Moments already in range are only divided.
    let mut mean = [0.5, 0.3, 0.2];
    let mut second = [0.3, 0.1, 0.05];
    normalise_share_moments(&mut mean, &mut second);
    assert_eq!(second, [0.3, 0.1, 0.05]);
}
