use super::*;

/// The posterior computed independently of the module's points: the integrand is a polynomial in
/// `p` (each sample contributes a quadratic), so expand it and integrate each power against the
/// Beta exactly, `E[p^d] ∝ Π_{r<d} (a + r) / (a + b + r)` relative to `E[p^0]`.
fn polynomial_reference(
    likelihoods: &[[f64; 3]],
    inbreeding: &[f64],
    seed: [f64; 2],
) -> Vec<[f64; 3]> {
    let [alpha_ref, alpha_alt] = seed;
    let (a, b) = (alpha_alt, alpha_ref);
    // m_j(p) = A + B p + C p²
    let coefficients = |l: &[f64; 3], f: f64| {
        let (l0, l1, l2) = (l[0], l[1], l[2]);
        [
            l0,
            -l0 * (2.0 - f) + 2.0 * (1.0 - f) * l1 + f * l2,
            (1.0 - f) * (l0 - 2.0 * l1 + l2),
        ]
    };
    let multiply = |x: &[f64], y: &[f64]| {
        let mut out = vec![0.0; x.len() + y.len() - 1];
        for (i, xi) in x.iter().enumerate() {
            for (j, yj) in y.iter().enumerate() {
                out[i + j] += xi * yj;
            }
        }
        out
    };
    let beta_moment = |d: usize| {
        (0..d)
            .map(|r| (a + r as f64) / (a + b + r as f64))
            .product::<f64>()
    };
    let integrate = |poly: &[f64]| {
        poly.iter()
            .enumerate()
            .map(|(d, c)| c * beta_moment(d))
            .sum::<f64>()
    };
    (0..likelihoods.len())
        .map(|i| {
            let mut others = vec![1.0];
            for j in 0..likelihoods.len() {
                if j != i {
                    others = multiply(&others, &coefficients(&likelihoods[j], inbreeding[j]));
                }
            }
            let f = inbreeding[i];
            // P(k | p, F) as polynomials in p
            let genotype_prior = [
                [1.0, -(2.0 - f), 1.0 - f],
                [0.0, 2.0 * (1.0 - f), -2.0 * (1.0 - f)],
                [0.0, f, 1.0 - f],
            ];
            let mut post = [0.0; 3];
            for k in 0..3 {
                post[k] = likelihoods[i][k] * integrate(&multiply(&others, &genotype_prior[k]));
            }
            let total: f64 = post.iter().sum();
            post.map(|v| v / total)
        })
        .collect()
}

/// The exact posterior by Gauss–Jacobi with `n + 1` points over the whole of `[0, 1]`, which
/// integrates the degree-`2n` integrand exactly against the Beta — the reference the
/// measurements were taken against (`gauss_quadrature_2026-12-11.md`).
fn gauss_jacobi_reference(
    likelihoods: &[[f64; 3]],
    inbreeding: &[f64],
    seed: [f64; 2],
) -> Vec<[f64; 3]> {
    let [alpha_ref, alpha_alt] = seed;
    let n = likelihoods.len();
    let (p, w) = jacobi_rule(n + 1, alpha_ref - 1.0, alpha_alt - 1.0, false);
    let m = |l: &[f64; 3], f: f64, p: f64| {
        (1.0 - f) * (l[0] * (1.0 - p) * (1.0 - p) + l[1] * 2.0 * p * (1.0 - p) + l[2] * p * p)
            + f * (l[0] * (1.0 - p) + l[2] * p)
    };
    let log_m: Vec<Vec<f64>> = (0..n)
        .map(|j| {
            p.iter()
                .map(|&p| float::ln(m(&likelihoods[j], inbreeding[j], p)))
                .collect()
        })
        .collect();
    let cohort: Vec<f64> = (0..p.len())
        .map(|t| (0..n).map(|j| log_m[j][t]).sum())
        .collect();
    (0..n)
        .map(|i| {
            let loo: Vec<f64> = (0..p.len())
                .map(|t| cohort[t] - log_m[i][t] + float::ln(w[t]))
                .collect();
            let top = loo.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let f = inbreeding[i];
            let mut post = [0.0; 3];
            for t in 0..p.len() {
                let e = float::exp(loo[t] - top);
                let q = p[t];
                post[0] += e * ((1.0 - f) * (1.0 - q) * (1.0 - q) + f * (1.0 - q));
                post[1] += e * (1.0 - f) * 2.0 * q * (1.0 - q);
                post[2] += e * ((1.0 - f) * q * q + f * q);
            }
            for k in 0..3 {
                post[k] *= likelihoods[i][k];
            }
            let total: f64 = post.iter().sum();
            post.map(|v| v / total)
        })
        .collect()
}

fn run(likelihoods: &[[f64; 3]], inbreeding: &[f64], seed: [f64; 2]) -> ExactPosteriorScratch {
    let logs: Vec<Vec<LogProb>> = likelihoods
        .iter()
        .map(|l| l.iter().map(|v| LogProb(float::ln(*v))).collect())
        .collect();
    let mut scratch = ExactPosteriorScratch::default();
    scratch.compute(
        logs.iter().zip(inbreeding).map(|(l, &f)| SampleRow {
            log_likelihoods: l,
            inbreeding: InbreedingF::try_new(f).unwrap(),
        }),
        &[0, 1, 2],
        2,
        seed,
    );
    scratch
}

/// Read likelihoods for `depth` reads of which `alternative` show the other base, error 1%.
fn reads(depth: u32, alternative: u32) -> [f64; 3] {
    let e: f64 = 0.01;
    let r = depth - alternative;
    [
        float::powi(1.0 - e, r as i32) * float::powi(e / 3.0, alternative as i32),
        float::powi(0.5, depth as i32),
        float::powi(e / 3.0, r as i32) * float::powi(1.0 - e, alternative as i32),
    ]
}

#[test]
fn the_legendre_tables_integrate_every_power_they_should() {
    for (nodes, weights) in [peak_rule(), cell_rule()] {
        let n = nodes.len();
        for d in 0..2 * n {
            let got: f64 = nodes
                .iter()
                .zip(weights)
                .map(|(x, w)| w * float::powi(*x, d as i32))
                .sum();
            let want = if d % 2 == 1 {
                0.0
            } else {
                2.0 / (d as f64 + 1.0)
            };
            assert!(
                (got - want).abs() < 1e-13,
                "{n} points, degree {d}: {got} against {want}"
            );
        }
    }
    let r = (0.6_f64).sqrt();
    assert!((CELL_NODES[0] + r).abs() < 1e-15 && CELL_NODES[1].abs() < 1e-15);
}

#[test]
fn jacobi_with_no_singular_factor_is_legendre() {
    let (t, w) = jacobi_unit(0.0, 0.0, false);
    // Legendre at END_POINTS points, from the Golub–Welsch rule's own textbook values.
    let x = [
        -0.861_136_311_594_052_6,
        -0.339_981_043_584_856_3,
        0.339_981_043_584_856_3,
        0.861_136_311_594_052_6,
    ];
    let wl = [
        0.347_854_845_137_453_9,
        0.652_145_154_862_546_1,
        0.652_145_154_862_546_1,
        0.347_854_845_137_453_9,
    ];
    let mut sorted = t;
    sorted.sort_by(f64::total_cmp);
    for j in 0..END_POINTS {
        assert!(
            (sorted[j] - 0.5 * (1.0 + x[j])).abs() < 1e-13,
            "{t:?} against {x:?}"
        );
    }
    let total: f64 = wl.iter().sum();
    for j in 0..END_POINTS {
        let i = t
            .iter()
            .position(|v| (v - sorted[j]).abs() < 1e-12)
            .unwrap();
        assert!((w[i] - wl[j] / total).abs() < 1e-13);
    }
}

/// Up to degree 2·4 − 1, the end rule is exact against the seed's pile-up, `t^(α_alt − 1)`,
/// including the extreme `α_alt` the calling seed has.
#[test]
fn the_end_rule_is_exact_against_the_seeds_pile_up() {
    for alpha_alt in [1e-3, 0.05, 0.5, 1.0, 3.0] {
        let beta = alpha_alt - 1.0;
        let (t, w) = jacobi_unit(0.0, beta, false);
        for d in 0..2 * END_POINTS {
            let got: f64 = t
                .iter()
                .zip(&w)
                .map(|(t, w)| w * float::powi(*t, d as i32))
                .sum();
            let want = alpha_alt / (alpha_alt + d as f64);
            assert!(
                ((got - want) / want).abs() < 1e-10,
                "α_alt {alpha_alt}, degree {d}: {got} against {want}"
            );
        }
        // the flipped rule is the same in s
        let (s, w) = jacobi_unit(beta, 0.0, true);
        for d in 0..2 * END_POINTS {
            let got: f64 = s
                .iter()
                .zip(&w)
                .map(|(s, w)| w * float::powi(*s, d as i32))
                .sum();
            let want = alpha_alt / (alpha_alt + d as f64);
            assert!(((got - want) / want).abs() < 1e-10);
        }
    }
}

#[test]
fn bernstein_matches_the_binomial() {
    let mut out = [0.0; 5];
    bernstein(0.3, 4, &mut out);
    let want = [0.2401, 0.4116, 0.2646, 0.0756, 0.0081];
    for (got, want) in out.iter().zip(want) {
        assert!((got - want).abs() < 1e-14, "{out:?}");
    }
}

fn largest_difference_between(x: &[[f64; 3]], y: &[[f64; 3]]) -> f64 {
    x.iter()
        .zip(y)
        .flat_map(|(a, b)| {
            a.iter()
                .zip(b)
                .map(|(a, b)| (a - b).abs())
                .collect::<Vec<_>>()
        })
        .fold(0.0, f64::max)
}

fn largest_difference(scratch: &ExactPosteriorScratch, reference: &[[f64; 3]]) -> f64 {
    reference
        .iter()
        .enumerate()
        .flat_map(|(row, want)| {
            scratch
                .posterior(row)
                .iter()
                .zip(want)
                .map(|(g, w)| (g - w).abs())
                .collect::<Vec<_>>()
        })
        .fold(0.0, f64::max)
}

/// The module's posterior against the exact polynomial integral, for small cohorts where the
/// expansion is well conditioned: one sample, a singleton, a common variant, inbred samples and
/// a sample with no reads.
#[test]
fn small_cohorts_match_the_exact_integral() {
    let seeds = [[1.0, 0.001], [0.9, 0.05], [2.0, 1.0]];
    let cohorts: Vec<(Vec<[f64; 3]>, Vec<f64>)> = vec![
        (vec![reads(3, 1)], vec![0.0]),
        (vec![reads(3, 1)], vec![0.9]),
        (
            vec![
                reads(3, 0),
                reads(2, 0),
                reads(4, 2),
                reads(3, 0),
                reads(1, 0),
            ],
            vec![0.0; 5],
        ),
        (
            vec![
                reads(3, 3),
                reads(2, 1),
                reads(4, 2),
                reads(0, 0),
                reads(5, 5),
                reads(3, 0),
            ],
            vec![0.0, 0.5, 0.9, 0.2, 0.9, 0.0],
        ),
        (
            vec![reads(10, 5), reads(8, 0), reads(9, 9), reads(1, 1)],
            vec![0.0; 4],
        ),
    ];
    for seed in seeds {
        for (likelihoods, inbreeding) in &cohorts {
            let scratch = run(likelihoods, inbreeding, seed);
            let reference = gauss_jacobi_reference(likelihoods, inbreeding, seed);
            let polynomial = polynomial_reference(likelihoods, inbreeding, seed);
            assert!(largest_difference_between(&polynomial, &reference) < 1e-9);
            let worst = largest_difference(&scratch, &reference);
            assert!(
                worst < 1e-5,
                "seed {seed:?}, {} samples: largest difference {worst}",
                likelihoods.len()
            );
        }
    }
}

/// Twenty samples at three reads, a rare and a common variant: still within the measured bound.
#[test]
fn twenty_samples_match_the_exact_integral() {
    for carriers in [1_u32, 8] {
        let likelihoods: Vec<[f64; 3]> = (0..20)
            .map(|i| {
                if i < carriers {
                    reads(3, 1 + i % 3)
                } else {
                    reads(3, 0)
                }
            })
            .collect();
        let inbreeding = vec![0.0; 20];
        let seed = [1.0, 0.001];
        let scratch = run(&likelihoods, &inbreeding, seed);
        let reference = gauss_jacobi_reference(&likelihoods, &inbreeding, seed);
        let worst = largest_difference(&scratch, &reference);
        assert!(
            worst < 1e-4,
            "{carriers} carriers: largest difference {worst}"
        );
        let polynomial = polynomial_reference(&likelihoods, &inbreeding, seed);
        eprintln!(
            "{carriers} carriers: polynomial against Gauss–Jacobi {}",
            largest_difference_between(&polynomial, &reference)
        );
        assert!(
            scratch.points_used() < 80,
            "{} points",
            scratch.points_used()
        );
    }
}

#[test]
fn a_sample_whose_reads_said_nothing_holds_no_copies() {
    let likelihoods = [reads(3, 1), [1.0, 1.0, 1.0], reads(2, 2)];
    let scratch = run(&likelihoods, &[0.0; 3], [1.0, 0.001]);
    assert_eq!(scratch.expected_copies(1), [0.0, 0.0]);
    let [reference, alternative] = scratch.expected_copies(2);
    assert!((reference + alternative - 2.0).abs() < 1e-12);
    assert!(alternative > 1.0);
}

/// A thousand samples, nobody carrying the variant but one sample with one read of it: the
/// call must not move from the reads' homozygous reference for anyone but that sample, and the
/// probabilities must sum to one.
#[test]
fn a_thousand_samples_give_finite_normalised_posteriors() {
    let mut likelihoods = vec![reads(3, 0); 1000];
    likelihoods[17] = reads(3, 1);
    likelihoods[400] = reads(4, 2);
    likelihoods[401] = reads(2, 2);
    let scratch = run(&likelihoods, &vec![0.0; 1000], [1.0, 0.001]);
    for row in 0..1000 {
        let post = scratch.posterior(row);
        let total: f64 = post.iter().sum();
        assert!((total - 1.0).abs() < 1e-12 && post.iter().all(|v| v.is_finite()));
    }
    // The prototype's numbers (`benchmarks/sfs_shape/quad_adaptive.py`) on the same reads: the
    // cohort's thousand non-carriers pull a 2-of-4 sample to a heterozygote at only 0.158.
    for (row, want) in [
        (0, [0.999949, 0.000051]),
        (400, [0.842095, 0.157905]),
        (17, [0.986469, 0.013531]),
    ] {
        let got = scratch.posterior(row);
        assert!(
            (got[0] - want[0]).abs() < 2e-6 && (got[1] - want[1]).abs() < 2e-6,
            "row {row}: {got:?} against {want:?}"
        );
    }
}

/// **Guards beyond the diploid, shallow cases the tests above cover** (review 2026-12-20,
/// `doc/devel/reports/reviews/exact_posterior_core_2026-12-20.md`): every ploidy the run accepts
/// against an exact integral computed without the module's points, hundreds of reads a sample, and
/// a scratch reused across sites.
mod beyond_diploid_and_shallow {
    use super::*;
    // The helpers are independent of the module's points: the binomial is computed from its definition
    // rather than with the module's `bernstein`, and every ploidy is handled, where the module's
    // own references (`polynomial_reference`, `gauss_jacobi_reference`) are diploid only.

    /// Read log-likelihoods of genotypes carrying `0..=m` alternative copies, for `depth` reads of
    /// which `alternative` show the alternative base, error 1%: a read from a chromosome carrying
    /// the alternative shows it with chance `1 − e`, one carrying the reference shows it with `e/3`.
    /// In logs, so hundreds of reads do not underflow before the module normalises the row.
    fn log_reads_at_ploidy(m: usize, depth: u32, alternative: u32) -> Vec<f64> {
        let e: f64 = 0.01;
        (0..=m)
            .map(|k| {
                let share = k as f64 / m as f64;
                let shows_alternative = share * (1.0 - e) + (1.0 - share) * e / 3.0;
                let shows_reference = share * e / 3.0 + (1.0 - share) * (1.0 - e);
                alternative as f64 * float::ln(shows_alternative)
                    + (depth - alternative) as f64 * float::ln(shows_reference)
            })
            .collect()
    }

    /// `C(m, k) p^k (1 − p)^(m − k)` for `k = 0..=m`, from the definition.
    fn binomial_row(m: usize, p: f64) -> Vec<f64> {
        let mut coefficient = 1.0_f64;
        (0..=m)
            .map(|k| {
                if k > 0 {
                    coefficient = coefficient * (m - k + 1) as f64 / k as f64;
                }
                coefficient * float::powi(p, k as i32) * float::powi(1.0 - p, (m - k) as i32)
            })
            .collect()
    }

    /// `P(k | p, F)` at ploidy `m`, the spec's §2.
    fn genotype_prior_row(m: usize, p: f64, f: f64) -> Vec<f64> {
        let mut row: Vec<f64> = binomial_row(m, p).iter().map(|b| (1.0 - f) * b).collect();
        row[0] += f * (1.0 - p);
        row[m] += f * p;
        row
    }

    /// The exact leave-one-out posterior at any ploidy, by Gauss–Jacobi over the whole of `[0, 1]`
    /// with enough points to integrate the degree-`m·n` integrand exactly against the Beta.
    fn reference_at_ploidy(
        log_likelihoods: &[Vec<f64>],
        inbreeding: &[f64],
        m: usize,
        seed: [f64; 2],
    ) -> Vec<Vec<f64>> {
        let [alpha_ref, alpha_alt] = seed;
        let n = log_likelihoods.len();
        let point_count = m * n / 2 + 2;
        let (p, w) = jacobi_rule(point_count, alpha_ref - 1.0, alpha_alt - 1.0, false);
        let likelihoods: Vec<Vec<f64>> = log_likelihoods
            .iter()
            .map(|row| {
                let top = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                row.iter().map(|v| float::exp(v - top)).collect()
            })
            .collect();
        let read_probability = |j: usize, p: f64| -> f64 {
            genotype_prior_row(m, p, inbreeding[j])
                .iter()
                .zip(&likelihoods[j])
                .map(|(g, l)| g * l)
                .sum()
        };
        let log_m: Vec<Vec<f64>> = (0..n)
            .map(|j| {
                p.iter()
                    .map(|&p| float::ln(read_probability(j, p)))
                    .collect()
            })
            .collect();
        let cohort: Vec<f64> = (0..p.len())
            .map(|t| (0..n).map(|j| log_m[j][t]).sum())
            .collect();
        (0..n)
            .map(|i| {
                let loo: Vec<f64> = (0..p.len())
                    .map(|t| cohort[t] - log_m[i][t] + float::ln(w[t]))
                    .collect();
                let top = loo.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let mut post = vec![0.0; m + 1];
                for t in 0..p.len() {
                    let e = float::exp(loo[t] - top);
                    for (k, g) in genotype_prior_row(m, p[t], inbreeding[i])
                        .iter()
                        .enumerate()
                    {
                        post[k] += e * g;
                    }
                }
                for k in 0..=m {
                    post[k] *= likelihoods[i][k];
                }
                let total: f64 = post.iter().sum();
                post.iter().map(|v| v / total).collect()
            })
            .collect()
    }

    /// The module's computation on log-likelihood rows at ploidy `m`, the table in copies order.
    fn run_at_ploidy(
        log_likelihoods: &[Vec<f64>],
        inbreeding: &[f64],
        m: usize,
        seed: [f64; 2],
    ) -> ExactPosteriorScratch {
        let logs: Vec<Vec<LogProb>> = log_likelihoods
            .iter()
            .map(|row| row.iter().map(|v| LogProb(*v)).collect())
            .collect();
        let copies: Vec<u32> = (0..=m as u32).collect();
        let mut scratch = ExactPosteriorScratch::default();
        scratch.compute(
            logs.iter().zip(inbreeding).map(|(l, &f)| SampleRow {
                log_likelihoods: l,
                inbreeding: InbreedingF::try_new(f).unwrap(),
            }),
            &copies,
            m,
            seed,
        );
        scratch
    }

    /// The largest absolute difference between the module's posteriors and a reference.
    fn largest_difference_at_ploidy(
        scratch: &ExactPosteriorScratch,
        reference: &[Vec<f64>],
    ) -> f64 {
        reference
            .iter()
            .enumerate()
            .flat_map(|(row, want)| {
                scratch
                    .posterior(row)
                    .iter()
                    .zip(want)
                    .map(|(g, w)| (g - w).abs())
                    .collect::<Vec<_>>()
            })
            .fold(0.0, f64::max)
    }

    /// **Every ploidy the run accepts gives the exact posterior, not only two.** The module has
    /// branches only a ploidy other than two reaches — Newton with no second derivative at one copy,
    /// the Bernstein derivatives above degree two, the inbred term landing on copy `m` — and every
    /// other test of it is diploid. Haploid, triploid, tetraploid and hexaploid cohorts of one, five
    /// and twelve samples, outbred and inbred, at a rare and at a common variant.
    #[test]
    fn every_ploidy_matches_the_exact_integral() {
        for m in [1_usize, 3, 4, 6] {
            let cohorts: Vec<(Vec<Vec<f64>>, Vec<f64>)> = vec![
                (vec![log_reads_at_ploidy(m, 3, 1)], vec![0.0]),
                (vec![log_reads_at_ploidy(m, 8, 8)], vec![0.7]),
                (
                    vec![
                        log_reads_at_ploidy(m, 3, 0),
                        log_reads_at_ploidy(m, 4, 1),
                        log_reads_at_ploidy(m, 0, 0),
                        log_reads_at_ploidy(m, 2, 0),
                        log_reads_at_ploidy(m, 5, 0),
                    ],
                    vec![0.0; 5],
                ),
                (
                    (0..12)
                        .map(|i| {
                            log_reads_at_ploidy(
                                m,
                                3 + (i % 4) as u32,
                                (i % 3) as u32 + u32::from(i % 2 == 0),
                            )
                        })
                        .collect(),
                    (0..12)
                        .map(|i| if i % 3 == 0 { 0.9 } else { 0.0 })
                        .collect(),
                ),
            ];
            for seed in [[1.0, 0.001], [2.0, 1.0]] {
                for (log_likelihoods, inbreeding) in &cohorts {
                    let scratch = run_at_ploidy(log_likelihoods, inbreeding, m, seed);
                    for row in 0..log_likelihoods.len() {
                        let post = scratch.posterior(row);
                        assert_eq!(post.len(), m + 1);
                        let total: f64 = post.iter().sum();
                        assert!((total - 1.0).abs() < 1e-12 && post.iter().all(|v| v.is_finite()));
                    }
                    let reference = reference_at_ploidy(log_likelihoods, inbreeding, m, seed);
                    let worst = largest_difference_at_ploidy(&scratch, &reference);
                    assert!(
                        worst < 1e-4,
                        "ploidy {m}, seed {seed:?}, {} samples: largest difference {worst}",
                        log_likelihoods.len()
                    );
                }
            }
        }
    }

    /// **The helpers agree with the module's own diploid reference**, so a failure above is about
    /// the ploidy and not about the helpers.
    #[test]
    fn the_any_ploidy_reference_is_the_diploid_one_at_two() {
        let linear = [reads(3, 1), reads(2, 0), reads(4, 2), reads(1, 1)];
        let inbreeding = [0.0, 0.5, 0.0, 0.9];
        let logs: Vec<Vec<f64>> = linear
            .iter()
            .map(|l| l.iter().map(|v| float::ln(*v)).collect())
            .collect();
        let seed = [1.0, 0.001];
        let ours = reference_at_ploidy(&logs, &inbreeding, 2, seed);
        let theirs = gauss_jacobi_reference(&linear, &inbreeding, seed);
        for (a, b) in ours.iter().zip(&theirs) {
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-12, "{a:?} against {b:?}");
            }
        }
    }

    /// **Hundreds of reads a sample give the exact posterior too.** Every other test of the module
    /// is at ten reads or fewer, and so were the quadrature measurements. At these depths a
    /// likelihood row normalised by its largest entry holds exact zeros — a heterozygote's two
    /// homozygotes at 600 reads are about `e^(−1,300)` below it — and the paths that read them (the
    /// read probability, Newton's derivatives, the posterior's total) are reached nowhere else.
    #[test]
    fn hundreds_of_reads_match_the_exact_integral() {
        let cohorts: Vec<(Vec<Vec<f64>>, Vec<f64>)> = vec![
            // one heterozygote at 600 reads, outbred and nearly fully inbred
            (vec![log_reads_at_ploidy(2, 600, 300)], vec![0.0]),
            (vec![log_reads_at_ploidy(2, 600, 300)], vec![0.99]),
            // thirty samples at 300 reads: 20 reference, 6 heterozygous, 4 alternative
            (
                (0..30)
                    .map(|i| match i {
                        0..20 => log_reads_at_ploidy(2, 300, 0),
                        20..26 => log_reads_at_ploidy(2, 300, 150),
                        _ => log_reads_at_ploidy(2, 300, 300),
                    })
                    .collect(),
                vec![0.0; 30],
            ),
            // a lone 400-read heterozygote among 200 reference samples at 100 reads, and depths
            // from none to 500 in one cohort
            (
                (0..201)
                    .map(|i| match i {
                        0 => log_reads_at_ploidy(2, 400, 200),
                        1..=50 => log_reads_at_ploidy(2, 0, 0),
                        51..=100 => log_reads_at_ploidy(2, 3, 0),
                        101..=150 => log_reads_at_ploidy(2, 100, 0),
                        _ => log_reads_at_ploidy(2, 500, 1),
                    })
                    .collect(),
                (0..201)
                    .map(|i| if i % 2 == 0 { 0.0 } else { 0.5 })
                    .collect(),
            ),
        ];
        for seed in [[1.0, 0.001], [1.0, 0.05]] {
            for (log_likelihoods, inbreeding) in &cohorts {
                let scratch = run_at_ploidy(log_likelihoods, inbreeding, 2, seed);
                for row in 0..log_likelihoods.len() {
                    let post = scratch.posterior(row);
                    let total: f64 = post.iter().sum();
                    assert!((total - 1.0).abs() < 1e-12 && post.iter().all(|v| v.is_finite()));
                }
                let reference = reference_at_ploidy(log_likelihoods, inbreeding, 2, seed);
                let worst = largest_difference_at_ploidy(&scratch, &reference);
                assert!(
                    worst < 1e-4,
                    "seed {seed:?}, {} samples: largest difference {worst}",
                    log_likelihoods.len()
                );
            }
        }
        // the 600-read heterozygote is called heterozygous even under F = 0.99, the prior's
        // `(1 − F)` on a heterozygote being far smaller than its reads' lead
        let scratch = run_at_ploidy(
            &[log_reads_at_ploidy(2, 600, 300)],
            &[0.99],
            2,
            [1.0, 0.001],
        );
        assert!(
            scratch.posterior(0)[1] > 0.999_999,
            "{:?}",
            scratch.posterior(0)
        );
    }

    /// **A worker's scratch carries nothing from one site to the next.** One scratch serves every
    /// site a worker calls, grown to the largest and never shrunk, and the Gauss–Jacobi end rules
    /// are cached by seed. A thousand-sample site under one seed, then a three-sample site under
    /// another, then the first seed again, must give bit for bit what a fresh scratch gives.
    #[test]
    fn a_reused_scratch_gives_the_bits_a_fresh_one_gives() {
        let to_rows = |likelihoods: &[[f64; 3]]| -> Vec<Vec<LogProb>> {
            likelihoods
                .iter()
                .map(|l| l.iter().map(|v| LogProb(float::ln(*v))).collect())
                .collect()
        };
        let compute =
            |scratch: &mut ExactPosteriorScratch, rows: &[Vec<LogProb>], f: f64, seed: [f64; 2]| {
                scratch.compute(
                    rows.iter().map(|l| SampleRow {
                        log_likelihoods: l,
                        inbreeding: InbreedingF::try_new(f).unwrap(),
                    }),
                    &[0, 1, 2],
                    2,
                    seed,
                );
            };
        let mut big = vec![reads(3, 0); 1000];
        big[3] = reads(4, 2);
        big[700] = reads(2, 2);
        let big = to_rows(&big);
        let small = to_rows(&[reads(3, 1), reads(1, 0), reads(6, 6)]);

        let mut reused = ExactPosteriorScratch::default();
        compute(&mut reused, &big, 0.0, [1.0, 0.001]);
        compute(&mut reused, &small, 0.3, [2.0, 1.0]);
        let mut fresh = ExactPosteriorScratch::default();
        compute(&mut fresh, &small, 0.3, [2.0, 1.0]);
        for row in 0..3 {
            assert_eq!(reused.posterior(row), fresh.posterior(row), "row {row}");
            assert_eq!(
                reused.expected_copies(row),
                fresh.expected_copies(row),
                "row {row}"
            );
            assert_eq!(
                reused.random_mating_prior(row),
                fresh.random_mating_prior(row),
                "row {row}"
            );
        }
        compute(&mut reused, &big, 0.0, [1.0, 0.001]);
        let mut fresh = ExactPosteriorScratch::default();
        compute(&mut fresh, &big, 0.0, [1.0, 0.001]);
        for row in [0, 3, 700, 999] {
            assert_eq!(reused.posterior(row), fresh.posterior(row), "row {row}");
        }
    }

    /// **The genotype table's order is the caller's, not the module's.** The module maps each
    /// genotype to its copies on the way in and back on the way out; a table listed as
    /// `[2, 0, 1]` alternative copies must give the same probabilities, listed in that order.
    #[test]
    fn a_table_in_another_order_gives_the_same_posteriors_in_that_order() {
        let likelihoods = [reads(3, 1), reads(2, 2), reads(5, 0), [1.0, 1.0, 1.0]];
        let inbreeding = [0.0, 0.5, 0.0, 0.9];
        let in_order = run(&likelihoods, &inbreeding, [1.0, 0.001]);

        let order = [2_u32, 0, 1];
        let permuted: Vec<Vec<LogProb>> = likelihoods
            .iter()
            .map(|l| {
                order
                    .iter()
                    .map(|&k| LogProb(float::ln(l[k as usize])))
                    .collect()
            })
            .collect();
        let mut scratch = ExactPosteriorScratch::default();
        scratch.compute(
            permuted.iter().zip(&inbreeding).map(|(l, &f)| SampleRow {
                log_likelihoods: l,
                inbreeding: InbreedingF::try_new(f).unwrap(),
            }),
            &order,
            2,
            [1.0, 0.001],
        );
        for row in 0..likelihoods.len() {
            for (genotype, &k) in order.iter().enumerate() {
                assert_eq!(
                    scratch.posterior(row)[genotype],
                    in_order.posterior(row)[k as usize],
                    "row {row}, genotype {genotype}"
                );
            }
            assert_eq!(scratch.expected_copies(row), in_order.expected_copies(row));
        }
    }
}

/// Tests added by the review of 2026-12-25 (`tests_of_the_older_new_code_2026-12-25.md`): each
/// closes a wrong change to the module that every earlier test let through.
mod review_2026_12_25 {
    use super::*;

    /// A cohort drawn from a fixed pseudo-random sequence: `n` samples at allele frequency
    /// `frequency` and inbreeding `f`, each with between zero and `2 · depth` reads at 1% error.
    fn drawn_cohort(n: usize, depth: u32, frequency: f64, f: f64, salt: u64) -> Vec<[f64; 3]> {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64 ^ salt.wrapping_mul(0xD129_0E5B_3C6E_F372);
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        (0..n)
            .map(|_| {
                let reads_here = (next() * (2 * depth + 1) as f64) as u32;
                let copies = if next() < f {
                    2 * (next() < frequency) as u32
                } else {
                    (next() < frequency) as u32 + (next() < frequency) as u32
                };
                let chance = [0.01, 0.5, 0.99][copies as usize];
                let alternative = (0..reads_here).filter(|_| next() < chance).count() as u32;
                reads(reads_here, alternative)
            })
            .collect()
    }

    /// The random-mating prior of `row`, exactly: what the posterior would be had that sample no
    /// reads and no inbreeding.
    fn exact_random_mating_prior(
        likelihoods: &[[f64; 3]],
        inbreeding: &[f64],
        seed: [f64; 2],
        row: usize,
    ) -> [f64; 3] {
        let mut likelihoods = likelihoods.to_vec();
        let mut inbreeding = inbreeding.to_vec();
        likelihoods[row] = [1.0; 3];
        inbreeding[row] = 0.0;
        gauss_jacobi_reference(&likelihoods, &inbreeding, seed)[row]
    }

    /// **Inbred cohorts of 40 and 200 samples, a lone deep sample, and a tight seed match the
    /// exact integral, in the posterior and in the random-mating prior.** The tests above reach
    /// 20 samples without inbreeding and six with it, and compare the posterior only. Five things
    /// they leave free each move one of these cohorts by more than 5 parts in 10,000, while the
    /// module as written is within 1 in 100,000 on all of them (measured): the peak's width (the
    /// square root of its curvature), the two derivatives of an inbred sample's read probability
    /// that find the peak, the step taken where the curvature is positive, and the weights of
    /// the three points of a cell away from the peak.
    #[test]
    fn inbred_and_large_cohorts_match_the_exact_integral_in_posterior_and_prior() {
        // (seed, samples, depth, frequency, F)
        let cases: [([f64; 2], usize, u32, f64, f64); 7] = [
            ([1.0, 0.001], 1, 30, 0.02, 0.0),
            ([0.9, 0.05], 200, 1, 0.0, 0.5),
            ([0.5, 0.5], 200, 1, 0.0, 0.0),
            ([2.0, 1.0], 200, 30, 0.3, 0.5),
            ([1.0, 0.001], 200, 3, 0.5, 0.5),
            ([1.0, 1.0], 40, 30, 0.5, 0.99),
            ([30.0, 3.0], 200, 150, 0.5, 0.0),
        ];
        for (seed, n, depth, frequency, f) in cases {
            let salt = (n as u64) * 1000 + depth as u64 * 7 + (frequency * 100.0) as u64;
            let likelihoods = drawn_cohort(n, depth, frequency, f, salt);
            let inbreeding = vec![f; n];
            let scratch = run(&likelihoods, &inbreeding, seed);
            let reference = gauss_jacobi_reference(&likelihoods, &inbreeding, seed);
            let worst = largest_difference(&scratch, &reference);
            assert!(
                worst < 1e-5,
                "seed {seed:?}, {n} samples, depth {depth}, frequency {frequency}, F {f}: \
                 posterior off by {worst}"
            );
            for row in 0..n.min(6) {
                let want = exact_random_mating_prior(&likelihoods, &inbreeding, seed, row);
                let got = scratch.random_mating_prior(row);
                let total: f64 = got.iter().sum();
                assert!((total - 1.0).abs() < 1e-12, "the prior sums to {total}");
                for k in 0..3 {
                    assert!(
                        (got[k] - want[k]).abs() < 1e-5,
                        "seed {seed:?}, {n} samples, depth {depth}, frequency {frequency}, F {f}, \
                         row {row}: prior {got:?} against {want:?}"
                    );
                }
            }
        }
    }

    /// **A sample's likelihoods count only relative to each other.** Reads by the thousand give
    /// log-likelihoods far below what `exp` can hold (−2,000 here, where `exp` underflows at
    /// −745); the row is scaled by its largest entry on the way in, so the posterior is the one
    /// the same row gives shifted up to zero.
    #[test]
    fn a_row_of_very_negative_log_likelihoods_gives_what_its_shifted_row_gives() {
        let rows = [reads(3, 1), reads(6, 3), reads(4, 0)];
        let compute = |shift: f64| {
            let logs: Vec<Vec<LogProb>> = rows
                .iter()
                .enumerate()
                .map(|(i, l)| {
                    l.iter()
                        .map(|v| LogProb(float::ln(*v) + if i == 1 { shift } else { 0.0 }))
                        .collect()
                })
                .collect();
            let mut scratch = ExactPosteriorScratch::default();
            scratch.compute(
                logs.iter().map(|l| SampleRow {
                    log_likelihoods: l,
                    inbreeding: InbreedingF::try_new(0.2).unwrap(),
                }),
                &[0, 1, 2],
                2,
                [1.0, 0.001],
            );
            scratch
        };
        let (plain, shifted) = (compute(0.0), compute(-2000.0));
        for row in 0..3 {
            for k in 0..3 {
                let (a, b) = (plain.posterior(row)[k], shifted.posterior(row)[k]);
                assert!((a - b).abs() < 1e-12, "row {row}: {a} against {b}");
            }
        }
    }

    /// **The end rules are rebuilt when either half of the seed changes.** They are cached by
    /// seed; a site under `[1, 0.001]` followed by one under `[1, 0.5]` — the same reference
    /// half, another alternative half — must give the bits a fresh scratch gives, and likewise
    /// with the reference half the one that changed.
    #[test]
    fn a_seed_that_changes_in_one_half_only_rebuilds_the_end_rules() {
        let rows: Vec<Vec<LogProb>> = [reads(3, 1), reads(1, 0), reads(6, 6)]
            .iter()
            .map(|l| l.iter().map(|v| LogProb(float::ln(*v))).collect())
            .collect();
        let compute = |scratch: &mut ExactPosteriorScratch, seed: [f64; 2]| {
            scratch.compute(
                rows.iter().map(|l| SampleRow {
                    log_likelihoods: l,
                    inbreeding: InbreedingF::try_new(0.1).unwrap(),
                }),
                &[0, 1, 2],
                2,
                seed,
            );
        };
        for (first, second) in [([1.0, 0.001], [1.0, 0.5]), ([1.0, 0.5], [0.2, 0.5])] {
            let mut reused = ExactPosteriorScratch::default();
            compute(&mut reused, first);
            compute(&mut reused, second);
            let mut fresh = ExactPosteriorScratch::default();
            compute(&mut fresh, second);
            for row in 0..3 {
                assert_eq!(
                    reused.posterior(row),
                    fresh.posterior(row),
                    "{first:?} then {second:?}"
                );
            }
        }
    }

    /// **Likelihoods handed in by copies, with a separate likelihood for two copies identical by
    /// descent.** At a site with three alleles or more the copies of the other alleles are
    /// lumped; two lumped copies may be two different alleles, but two copies identical by
    /// descent are one allele twice, so its likelihood is its own number. The random-mating prior
    /// of each sample is checked against the integral worked here from the definition,
    /// `m_j(p) = (1 − F)·Σ_k l_k·Binomial(k; 2, p) + F·(l_0·(1 − p) + l_by_descent·p)`,
    /// with rows whose largest entry is far from one, so the scaling of the row and of its
    /// by-descent likelihood must agree.
    #[test]
    fn rows_by_copies_use_their_own_by_descent_likelihood() {
        // (likelihood by copies, by descent, F)
        let rows: [([f64; 3], f64, f64); 4] = [
            ([0.002, 0.005, 0.009], 0.003, 0.6),
            ([1.0, 0.4, 0.05], 0.01, 0.3),
            ([30.0, 60.0, 60.0], 20.0, 0.8),
            ([0.3, 0.6, 0.2], 0.2, 0.0),
        ];
        let seed = [1.0, 0.3];
        let mut scratch = ExactPosteriorScratch::default();
        scratch.compute_from_copies(
            rows.iter().map(|(l, by_descent, f)| CopiesRow {
                likelihood_by_copies: l,
                all_alternative_by_descent: *by_descent,
                inbreeding: *f,
                uninformative: false,
            }),
            2,
            seed,
        );
        // Degree 2 a sample: 8 points integrate degree 15 exactly against the Beta.
        let (p, w) = jacobi_rule(8, seed[0] - 1.0, seed[1] - 1.0, false);
        let read_probability = |(l, by_descent, f): &([f64; 3], f64, f64), p: f64| {
            (1.0 - f) * (l[0] * (1.0 - p) * (1.0 - p) + l[1] * 2.0 * p * (1.0 - p) + l[2] * p * p)
                + f * (l[0] * (1.0 - p) + by_descent * p)
        };
        for row in 0..rows.len() {
            let mut want = [0.0; 3];
            for (p, w) in p.iter().zip(&w) {
                let others: f64 = (0..rows.len())
                    .filter(|j| *j != row)
                    .map(|j| read_probability(&rows[j], *p))
                    .product();
                want[0] += w * others * (1.0 - p) * (1.0 - p);
                want[1] += w * others * 2.0 * p * (1.0 - p);
                want[2] += w * others * p * p;
            }
            let total: f64 = want.iter().sum();
            let got = scratch.random_mating_prior(row);
            for k in 0..3 {
                assert!(
                    (got[k] - want[k] / total).abs() < 1e-6,
                    "row {row}: {got:?} against {:?}",
                    want.map(|v| v / total)
                );
            }
        }
    }
}
