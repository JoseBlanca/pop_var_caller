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

/// [`run`] with the seed and each row's inbreeding given.
fn run_with(
    logs: &[Vec<LogProb>],
    allele_count: usize,
    shares: &[Vec<f64>],
    drift_fst: &[f64],
    seed: &[f64],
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
        seed,
        drift_fst,
    );
    scratch
}

/// A cohort of `rows` samples in two groups at an STR-like locus of three alleles: two in three
/// show 20 reads of the reference allele, one in three 20 reads of allele 1, and sample 1 shows
/// `carrier` and has `carrier_shares` in the two groups. Allele 2's seed is the floor an STR
/// seed gives a length its fit put no mass on (`genotype_prior::seed_ssr`), 1e-12.
fn floor_allele_cohort(
    rows: usize,
    carrier: [u32; 3],
    carrier_shares: [f64; 2],
) -> (Vec<Vec<LogProb>>, Vec<Vec<f64>>, [f64; 3]) {
    let mut counts = vec![[20_u32, 0, 0]; rows];
    for (row, c) in counts.iter_mut().enumerate() {
        if row % 3 == 0 {
            *c = [0, 20, 0];
        }
    }
    counts[1] = carrier;
    let logs = counts.iter().map(|c| log_likelihoods(c)).collect();
    let shares = (0..rows)
        .map(|row| {
            if row == 1 {
                carrier_shares.to_vec()
            } else if row % 2 == 0 {
                vec![1.0, 0.0]
            } else {
                vec![0.0, 1.0]
            }
        })
        .collect();
    (logs, shares, [5.0, 0.3, 1e-12])
}

/// The genotypes of a diploid three-allele table, in its order.
const HOM_REF: usize = 0;
const HOM_FIRST: usize = 2;
const REF_SECOND: usize = 3;
const HOM_SECOND: usize = 5;

#[test]
fn an_allele_seeded_at_the_floor_does_not_stop_a_cohort_in_groups() {
    // Every sample wholly in one of two groups, none carrying allele 2, whose seed is 1e-12.
    // The integral over allele 1's share among the minor alleles then has a Beta seed of
    // (1e-12, 0.3), its end rule's last point rounds to a frequency of exactly 1, and the drift
    // Beta there had a second parameter of 0: `lgamma requires x > 0, got 0` stopped the run.
    let rows = 12;
    let (logs, shares, seed) = floor_allele_cohort(rows, [20, 0, 0], [0.0, 1.0]);
    let scratch = run_with(&logs, 3, &shares, &[0.2, 0.2], &seed);
    for row in 0..rows {
        let posterior = scratch.posterior(row);
        let total: f64 = posterior.iter().sum();
        assert!((total - 1.0).abs() < 1e-12, "row {row}: {posterior:?}");
        let called = if row % 3 == 0 && row != 1 {
            HOM_FIRST
        } else {
            HOM_REF
        };
        assert!(posterior[called] > 0.99, "row {row}: {posterior:?}");
    }
}

/// Sample 1's posterior in [`floor_allele_cohort`].
fn carrier_posterior(rows: usize, carrier: [u32; 3], carrier_shares: [f64; 2]) -> Vec<f64> {
    let (logs, shares, seed) = floor_allele_cohort(rows, carrier, carrier_shares);
    let scratch = run_with(&logs, 3, &shares, &[0.2, 0.2], &seed);
    for value in &scratch.fixed_shares {
        assert!(
            (0.0..=1.0).contains(value),
            "a share outside [0, 1]: {value}"
        );
    }
    scratch.posterior(1).to_vec()
}

#[test]
fn a_mixed_sample_whose_membership_row_sums_above_one_is_called() {
    // 0.6005 + 0.4 = 1.0005: a membership file is accepted with rows that sum to one within
    // 0.001. The sample's mixed frequency then had a mean above 1, the other minor allele a
    // share of −0.0005, the sample's likelihood of one copy of it a negative number, and the
    // run stopped with "sample row 1's posterior has no mass: -2634570195105352000000000".
    for rows in [12, 300, 1000] {
        let posterior = carrier_posterior(rows, [15, 0, 15], [0.6005, 0.4]);
        assert!(
            posterior[REF_SECOND] > 0.99,
            "{rows} samples: {posterior:?}"
        );
        let posterior = carrier_posterior(rows, [0, 0, 30], [0.6005, 0.4]);
        assert!(
            posterior[HOM_SECOND] > 0.99,
            "{rows} samples: {posterior:?}"
        );
    }
}

#[test]
fn a_mixed_sample_alone_in_carrying_an_allele_is_called_in_a_cohort_of_thousands() {
    // The share of an allele that only this sample carries, without the sample's own reads, is
    // its seed over the cohort's minor copies: 2e-15 at 300 samples, 2e-16 at 4,000. It was
    // computed as one less the other minor allele's share, which at that size is 0, or the
    // rounding of a row that sums to one within 2e-16.
    let summing_just_above_one = [0.600_000_000_000_000_2, 0.4];
    // Stopped the run: "posterior has no mass: -1.9e49".
    let posterior = carrier_posterior(1000, [0, 0, 30], summing_just_above_one);
    assert!(posterior[HOM_SECOND] > 0.99, "{posterior:?}");
    // Was called allele 1 / allele 2 with a posterior of 1.
    let posterior = carrier_posterior(2000, [0, 0, 30], [0.6, 0.4]);
    assert!(posterior[HOM_SECOND] > 0.99, "{posterior:?}");
    // Was called homozygous reference with a posterior of 0.99997.
    let posterior = carrier_posterior(4000, [15, 0, 15], summing_just_above_one);
    assert!(posterior[REF_SECOND] > 0.99, "{posterior:?}");
}

#[test]
fn in_one_group_a_sample_alone_in_carrying_an_allele_is_called_in_a_cohort_of_thousands() {
    // No groups at all, the same cohort that was called wrong with a mixed sample
    // ([`a_mixed_sample_alone_in_carrying_an_allele_is_called_in_a_cohort_of_thousands`]). This
    // path was right before that fix and is pinned here because the fix changed how the second
    // minor allele's share is summed on it too.
    for (carrier, called) in [([15, 0, 15], REF_SECOND), ([0, 0, 30], HOM_SECOND)] {
        let (logs, _, seed) = floor_allele_cohort(4000, carrier, [1.0, 0.0]);
        let shares = vec![vec![1.0]; logs.len()];
        let scratch = run_with(&logs, 3, &shares, &[], &seed);
        let posterior = scratch.posterior(1);
        assert!(posterior[called] > 0.99, "{carrier:?}: {posterior:?}");
    }
}

// ---------------------------------------------------------------- review of 2026-12-25
//
// Tests added by `tests_of_the_older_new_code_2026-12-25.md`: the method against the integral
// over every allele's frequency, worked here by expanding the integrand.

/// A polynomial in the allele frequencies: exponents → coefficient.
type Poly = std::collections::BTreeMap<Vec<u8>, f64>;

fn poly_mul(x: &Poly, y: &Poly) -> Poly {
    let mut out = Poly::new();
    for (ex, cx) in x {
        for (ey, cy) in y {
            let e: Vec<u8> = ex.iter().zip(ey).map(|(a, b)| a + b).collect();
            *out.entry(e).or_insert(0.0) += cx * cy;
        }
    }
    out
}

/// `P(genotype (a, b) | p, F)` as a polynomial.
fn genotype_poly(k: usize, a: usize, b: usize, f: f64) -> Poly {
    let mut out = Poly::new();
    let mut e = vec![0u8; k];
    e[a] += 1;
    e[b] += 1;
    if a == b {
        out.insert(e, 1.0 - f);
        let mut e1 = vec![0u8; k];
        e1[a] = 1;
        out.insert(e1, f);
    } else {
        out.insert(e, 2.0 * (1.0 - f));
    }
    out
}

fn dirichlet_mean(poly: &Poly, alpha: &[f64]) -> f64 {
    let total: f64 = alpha.iter().sum();
    poly.iter()
        .map(|(e, c)| {
            let mut v = *c;
            let mut degree = 0;
            for (k, &n) in e.iter().enumerate() {
                for r in 0..n {
                    v *= alpha[k] + f64::from(r);
                }
                degree += u32::from(n);
            }
            for r in 0..degree {
                v /= total + f64::from(r);
            }
            v
        })
        .sum()
}

/// Every sample's posterior by expanding the integrand and integrating each monomial against
/// the Dirichlet in closed form.
fn exact_by_expansion(logs: &[Vec<LogProb>], fs: &[f64], alpha: &[f64]) -> Vec<Vec<f64>> {
    let k = alpha.len();
    let pairs: Vec<(usize, usize)> = (0..k).flat_map(|b| (0..=b).map(move |a| (a, b))).collect();
    let read_poly = |j: usize| {
        let mut out = Poly::new();
        for (g, &(a, b)) in pairs.iter().enumerate() {
            let l = float::exp(logs[j][g].get());
            for (e, c) in genotype_poly(k, a, b, fs[j]) {
                *out.entry(e).or_insert(0.0) += l * c;
            }
        }
        out
    };
    (0..logs.len())
        .map(|i| {
            let mut others = Poly::new();
            others.insert(vec![0u8; k], 1.0);
            for j in 0..logs.len() {
                if j != i {
                    others = poly_mul(&others, &read_poly(j));
                }
            }
            let mut post: Vec<f64> = pairs
                .iter()
                .enumerate()
                .map(|(g, &(a, b))| {
                    float::exp(logs[i][g].get())
                        * dirichlet_mean(&poly_mul(&others, &genotype_poly(k, a, b, fs[i])), alpha)
                })
                .collect();
            let total: f64 = post.iter().sum();
            post.iter_mut().for_each(|v| *v /= total);
            post
        })
        .collect()
}

fn run_in_one_group(logs: &[Vec<LogProb>], fs: &[f64], alpha: &[f64]) -> MinorAllelesScratch {
    let table = GenotypeTable::build(Ploidy::DIPLOID, alpha.len());
    let mut scratch = MinorAllelesScratch::default();
    scratch.compute(
        logs.iter().zip(fs).map(|(l, &f)| MultiAlleleRow {
            log_likelihoods: l,
            inbreeding: InbreedingF::try_new(f).unwrap(),
            shares: &[1.0],
        }),
        &table.view(),
        alpha,
        &[],
    );
    scratch
}

fn largest_difference_from_the_expansion(counts: &[Vec<u32>], fs: &[f64], alpha: &[f64]) -> f64 {
    let logs: Vec<Vec<LogProb>> = counts.iter().map(|c| log_likelihoods(c)).collect();
    let got = run_in_one_group(&logs, fs, alpha);
    let want = exact_by_expansion(&logs, fs, alpha);
    let mut worst = 0.0_f64;
    for (row, want) in want.iter().enumerate() {
        for (g, w) in got.posterior(row).iter().zip(want) {
            worst = worst.max((g - w).abs());
        }
    }
    worst
}

/// **Inbred samples at three alleles follow the integral over both frequencies.** The method
/// takes the minor alleles together and then their shares (spec §2), which is not the exact
/// integral; on these cohorts it is within 8 in 100,000 of it (measured), so three terms the
/// prototype's fixtures leave free are held here: the likelihood of two minor copies identical
/// by descent (one allele twice, not the lumped "two minor copies"), the `1 − u` of a share's
/// by-descent term, and the inbreeding applied once in the share integral. Each, changed, moves
/// one of these by 3 to 400 in 10,000.
#[test]
fn inbred_samples_at_three_alleles_follow_the_integral_over_both_frequencies() {
    let deep = vec![
        vec![6, 0, 0],
        vec![3, 3, 0],
        vec![0, 4, 2],
        vec![5, 0, 1],
        vec![2, 0, 2],
    ];
    let two_carriers = vec![vec![3, 0, 0], vec![0, 2, 2], vec![0, 2, 2]];
    for (counts, alpha) in [
        (&deep, vec![1.0, 0.5, 0.3]),
        (&deep, vec![0.2, 0.2, 0.2]),
        (&two_carriers, seed(3)),
    ] {
        let fs = vec![0.5; counts.len()];
        let worst = largest_difference_from_the_expansion(counts, &fs, &alpha);
        assert!(worst < 1.5e-4, "seed {alpha:?}: largest difference {worst}");
    }
}

/// **Four alleles follow it too, where the alleles are common or the reads are few.** Two
/// things held: the by-descent term of a minor allele's share carries that allele's proportion
/// among the rest (seed `[3, 2, 2, 1]`, every sample inbred at 0.5: within 8 in 100,000,
/// measured), and the preliminary pass runs long enough to rank the alleles (two samples of
/// three showing alleles 2 and 3 only, under a seed that makes the reference common a priori:
/// one pass names the wrong major allele and the posteriors are off by 0.99; five give 7 in
/// 10,000).
#[test]
fn four_alleles_follow_the_integral_over_every_frequency() {
    let common = vec![
        vec![4, 0, 0, 0],
        vec![2, 2, 0, 0],
        vec![0, 0, 3, 1],
        vec![3, 0, 0, 2],
    ];
    let worst = largest_difference_from_the_expansion(&common, &[0.5; 4], &[3.0, 2.0, 2.0, 1.0]);
    assert!(worst < 2e-4, "common alleles: largest difference {worst}");
    let ranked_late = vec![vec![3, 0, 0, 0], vec![0, 0, 2, 2], vec![0, 0, 2, 2]];
    let worst = largest_difference_from_the_expansion(&ranked_late, &[0.0, 0.9, 0.3], &seed(4));
    assert!(
        worst < 2e-3,
        "two carriers of two rare alleles: largest difference {worst}"
    );
}

/// **Only the differences between a sample's log-likelihoods matter**, so a sample read at a
/// depth whose likelihoods are all below `e^-2000` gets the posterior its differences give.
#[test]
fn log_likelihoods_far_below_the_smallest_number_change_nothing() {
    let (logs, near) = one_group(&REFERENCE_MAJOR_COUNTS);
    let deep: Vec<Vec<LogProb>> = logs
        .iter()
        .map(|row| row.iter().map(|l| LogProb(l.get() - 2_000.0)).collect())
        .collect();
    let far = run(&deep, 3, &vec![vec![1.0]; deep.len()], &[]);
    for row in 0..deep.len() {
        for (a, b) in near.posterior(row).iter().zip(far.posterior(row)) {
            assert!((a - b).abs() < 1e-9, "row {row}: {a} against {b}");
        }
    }
}

/// **At four alleles too, swapping two of the minor alleles swaps the answer**: no allele is
/// taken before another where a sample carries two of them.
#[test]
fn relabelling_two_of_three_minor_alleles_relabels_the_answer() {
    let counts = [
        [6, 0, 0, 0],
        [3, 3, 0, 0],
        [0, 2, 1, 1],
        [4, 0, 0, 2],
        [0, 0, 1, 1],
    ];
    let (_, scratch) = one_group(&counts);
    let (_, other) = one_group(&counts.map(|[r, a, b, c]| [r, c, b, a]));
    // Genotypes (0,0) (0,1) (1,1) (0,2) (1,2) (2,2) (0,3) (1,3) (2,3) (3,3), alleles 1 and 3
    // swapped.
    let map = [0, 6, 9, 3, 8, 5, 1, 7, 4, 2];
    for row in 0..counts.len() {
        for (g, &h) in map.iter().enumerate() {
            let (a, b) = (scratch.posterior(row)[g], other.posterior(row)[h]);
            assert!(
                (a - b).abs() < 1e-12,
                "row {row} genotype {g}: {a} against {b}"
            );
        }
    }
}

/// **Two groups that hardly differ are called as one group is**, inbred samples with reads of
/// both minor alleles among them: two copies identical by descent are one allele twice, in
/// groups as without.
#[test]
fn two_groups_hardly_apart_are_called_as_one_group() {
    let counts = [
        [6, 0, 0],
        [0, 2, 2],
        [0, 2, 2],
        [5, 0, 0],
        [0, 1, 2],
        [1, 0, 0],
        [1, 1, 0],
        [4, 0, 0],
    ];
    let (logs, one) = one_group(&counts);
    let shares: Vec<Vec<f64>> = (0..counts.len())
        .map(|row| {
            if row < 4 {
                vec![1.0, 0.0]
            } else {
                vec![0.0, 1.0]
            }
        })
        .collect();
    let split = run(&logs, 3, &shares, &[0.001, 0.001]);
    let worst = (0..counts.len())
        .flat_map(|row| {
            one.posterior(row)
                .iter()
                .zip(split.posterior(row))
                .map(|(a, b)| (a - b).abs())
                .collect::<Vec<_>>()
        })
        .fold(0.0, f64::max);
    assert!(worst < 0.01, "largest difference {worst}");
}
