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
        [l0, -l0 * (2.0 - f) + 2.0 * (1.0 - f) * l1 + f * l2, (1.0 - f) * (l0 - 2.0 * l1 + l2)]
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
    let beta_moment = |d: usize| (0..d).map(|r| (a + r as f64) / (a + b + r as f64)).product::<f64>();
    let integrate = |poly: &[f64]| poly.iter().enumerate().map(|(d, c)| c * beta_moment(d)).sum::<f64>();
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
    let log_m: Vec<Vec<f64>> =
        (0..n).map(|j| p.iter().map(|&p| float::ln(m(&likelihoods[j], inbreeding[j], p))).collect()).collect();
    let cohort: Vec<f64> = (0..p.len()).map(|t| (0..n).map(|j| log_m[j][t]).sum()).collect();
    (0..n)
        .map(|i| {
            let loo: Vec<f64> = (0..p.len()).map(|t| cohort[t] - log_m[i][t] + float::ln(w[t])).collect();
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
            let got: f64 = nodes.iter().zip(weights).map(|(x, w)| w * float::powi(*x, d as i32)).sum();
            let want = if d % 2 == 1 { 0.0 } else { 2.0 / (d as f64 + 1.0) };
            assert!((got - want).abs() < 1e-13, "{n} points, degree {d}: {got} against {want}");
        }
    }
    let r = (0.6_f64).sqrt();
    assert!((CELL_NODES[0] + r).abs() < 1e-15 && CELL_NODES[1].abs() < 1e-15);
}

#[test]
fn jacobi_with_no_singular_factor_is_legendre() {
    let (t, w) = jacobi_unit(0.0, 0.0, false);
    // Legendre at END_POINTS points, from the Golub–Welsch rule's own textbook values.
    let x = [-0.861_136_311_594_052_6, -0.339_981_043_584_856_3, 0.339_981_043_584_856_3, 0.861_136_311_594_052_6];
    let wl = [0.347_854_845_137_453_9, 0.652_145_154_862_546_1, 0.652_145_154_862_546_1, 0.347_854_845_137_453_9];
    let mut sorted = t;
    sorted.sort_by(f64::total_cmp);
    for j in 0..END_POINTS {
        assert!((sorted[j] - 0.5 * (1.0 + x[j])).abs() < 1e-13, "{t:?} against {x:?}");
    }
    let total: f64 = wl.iter().sum();
    for j in 0..END_POINTS {
        let i = t.iter().position(|v| (v - sorted[j]).abs() < 1e-12).unwrap();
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
            let got: f64 = t.iter().zip(&w).map(|(t, w)| w * float::powi(*t, d as i32)).sum();
            let want = alpha_alt / (alpha_alt + d as f64);
            assert!(
                ((got - want) / want).abs() < 1e-10,
                "α_alt {alpha_alt}, degree {d}: {got} against {want}"
            );
        }
        // the flipped rule is the same in s
        let (s, w) = jacobi_unit(beta, 0.0, true);
        for d in 0..2 * END_POINTS {
            let got: f64 = s.iter().zip(&w).map(|(s, w)| w * float::powi(*s, d as i32)).sum();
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
    x.iter().zip(y).flat_map(|(a, b)| a.iter().zip(b).map(|(a, b)| (a - b).abs()).collect::<Vec<_>>()).fold(0.0, f64::max)
}

fn largest_difference(scratch: &ExactPosteriorScratch, reference: &[[f64; 3]]) -> f64 {
    reference
        .iter()
        .enumerate()
        .flat_map(|(row, want)| {
            scratch.posterior(row).iter().zip(want).map(|(g, w)| (g - w).abs()).collect::<Vec<_>>()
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
        (vec![reads(3, 0), reads(2, 0), reads(4, 2), reads(3, 0), reads(1, 0)], vec![0.0; 5]),
        (
            vec![reads(3, 3), reads(2, 1), reads(4, 2), reads(0, 0), reads(5, 5), reads(3, 0)],
            vec![0.0, 0.5, 0.9, 0.2, 0.9, 0.0],
        ),
        (vec![reads(10, 5), reads(8, 0), reads(9, 9), reads(1, 1)], vec![0.0; 4]),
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
            .map(|i| if i < carriers { reads(3, 1 + i % 3) } else { reads(3, 0) })
            .collect();
        let inbreeding = vec![0.0; 20];
        let seed = [1.0, 0.001];
        let scratch = run(&likelihoods, &inbreeding, seed);
        let reference = gauss_jacobi_reference(&likelihoods, &inbreeding, seed);
        let worst = largest_difference(&scratch, &reference);
        assert!(worst < 1e-4, "{carriers} carriers: largest difference {worst}");
        let polynomial = polynomial_reference(&likelihoods, &inbreeding, seed);
        eprintln!("{carriers} carriers: polynomial against Gauss–Jacobi {}", largest_difference_between(&polynomial, &reference));
        assert!(scratch.points_used() < 80, "{} points", scratch.points_used());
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
    for (row, want) in [(0, [0.999949, 0.000051]), (400, [0.842095, 0.157905]), (17, [0.986469, 0.013531])] {
        let got = scratch.posterior(row);
        assert!(
            (got[0] - want[0]).abs() < 2e-6 && (got[1] - want[1]).abs() < 2e-6,
            "row {row}: {got:?} against {want:?}"
        );
    }
}
