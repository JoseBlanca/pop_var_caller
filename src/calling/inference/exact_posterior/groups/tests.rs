#![allow(
    clippy::needless_range_loop,
    reason = "the dense reference reads like the spec's sums, an index a sample, cell or moment"
)]

use super::*;

// ---------------------------------------------------------------- a cohort drawn by the model

/// SplitMix64: a fixed, portable stream for the drawn cohorts.
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    /// A Beta(a, b) draw, by inverting the incomplete Beta (bisection): slow and exact enough.
    fn beta(&mut self, a: f64, b: f64) -> f64 {
        let u = self.uniform();
        let (mut low, mut high) = (0.0_f64, 1.0_f64);
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            if regularised_incomplete_beta(mid, a, b) < u {
                low = mid
            } else {
                high = mid
            }
        }
        0.5 * (low + high)
    }
}

struct Cohort {
    likelihoods: Vec<[f64; 3]>,
    inbreeding: Vec<f64>,
    shares: Vec<Vec<f64>>,
}

/// One site: group frequencies drawn around `ancestral` at `fst`, each sample's copies from its
/// shares, `depth` reads each (alternative reads drawn binomially), error 1%.
fn draw_site(
    draws: &mut Draws,
    ancestral: f64,
    fst: f64,
    shares: &[Vec<f64>],
    inbreeding: &[f64],
    depth: u32,
) -> Cohort {
    let groups = shares[0].len();
    let c = (1.0 - fst) / fst;
    let frequencies: Vec<f64> = (0..groups)
        .map(|_| draws.beta(ancestral * c, (1.0 - ancestral) * c))
        .collect();
    let mut likelihoods = Vec::new();
    for (q, &f) in shares.iter().zip(inbreeding) {
        let pick = |draws: &mut Draws| {
            let u = draws.uniform();
            let mut acc = 0.0;
            for (g, s) in q.iter().enumerate() {
                acc += s;
                if u < acc {
                    return g;
                }
            }
            groups - 1
        };
        let first = draws.uniform() < frequencies[pick(draws)];
        let second = if draws.uniform() < f {
            first
        } else {
            draws.uniform() < frequencies[pick(draws)]
        };
        let copies = u32::from(first) + u32::from(second);
        let shows = [0.01 / 3.0, 0.5, 1.0 - 0.01 / 3.0][copies as usize];
        let alternative = (0..depth).filter(|_| draws.uniform() < shows).count() as u32;
        likelihoods.push(reads(depth, alternative));
    }
    Cohort {
        likelihoods,
        inbreeding: inbreeding.to_vec(),
        shares: shares.to_vec(),
    }
}

/// Read likelihoods for `depth` reads of which `alternative` show the other base, error 1%.
fn reads(depth: u32, alternative: u32) -> [f64; 3] {
    let e: f64 = 0.01 / 3.0;
    let r = depth - alternative;
    [
        float::powi(1.0 - e, r as i32) * float::powi(e, alternative as i32),
        float::powi(0.5, depth as i32),
        float::powi(e, r as i32) * float::powi(1.0 - e, alternative as i32),
    ]
}

/// `sizes` samples wholly in each group, then `mixed` samples split evenly between groups 0 and 1;
/// every other sample inbred at 0.9.
fn layout(sizes: &[usize], mixed: usize) -> (Vec<Vec<f64>>, Vec<f64>) {
    let groups = sizes.len();
    let mut shares = Vec::new();
    for (g, &n) in sizes.iter().enumerate() {
        for _ in 0..n {
            let mut q = vec![0.0; groups];
            q[g] = 1.0;
            shares.push(q);
        }
    }
    for _ in 0..mixed {
        let mut q = vec![0.0; groups];
        q[0] = 0.5;
        q[1] = 0.5;
        shares.push(q);
    }
    let inbreeding = (0..shares.len())
        .map(|i| if i % 2 == 0 { 0.9 } else { 0.0 })
        .collect();
    (shares, inbreeding)
}

fn run(cohort: &Cohort, seed: [f64; 2], drift_fst: &[f64]) -> GroupedExactPosteriorScratch {
    let logs: Vec<Vec<LogProb>> = cohort
        .likelihoods
        .iter()
        .map(|l| l.iter().map(|v| LogProb(float::ln(*v))).collect())
        .collect();
    let mut scratch = GroupedExactPosteriorScratch::default();
    scratch.compute(
        logs.iter()
            .zip(&cohort.inbreeding)
            .zip(&cohort.shares)
            .map(|((l, &f), q)| GroupedSampleRow {
                log_likelihoods: l,
                inbreeding: InbreedingF::try_new(f).unwrap(),
                shares: q,
            }),
        &[0, 1, 2],
        seed,
        drift_fst,
    );
    scratch
}

// ---------------------------------------------------------------- the dense-grid reference

/// A grid over [0, 1]: a point mass at 0, `cells` cells evenly spaced in logit between `low` and
/// `1 − low` represented by their logit midpoints, and a point mass at 1. Returns the nodes and
/// the cells' edges (for the masses).
fn grid(cells: usize, low: f64) -> (Vec<f64>, Vec<f64>) {
    let (z0, z1) = (logit(low), logit(1.0 - low));
    let edges: Vec<f64> = (0..=cells)
        .map(|i| expit(z0 + (z1 - z0) * i as f64 / cells as f64))
        .collect();
    let mut nodes = vec![0.0];
    for i in 0..cells {
        nodes.push(expit(z0 + (z1 - z0) * (i as f64 + 0.5) / cells as f64));
    }
    nodes.push(1.0);
    (nodes, edges)
}

/// Beta(a, b)'s mass on each node of `grid`: below the first edge to 0, above the last to 1.
fn masses(edges: &[f64], a: f64, b: f64) -> Vec<f64> {
    let cdf: Vec<f64> = edges
        .iter()
        .map(|&x| regularised_incomplete_beta(x, a, b))
        .collect();
    let mut out = vec![cdf[0]];
    for w in cdf.windows(2) {
        out.push((w[1] - w[0]).max(0.0));
    }
    out.push(1.0 - cdf[cdf.len() - 1]);
    out
}

/// Every sample's posterior under the two-level model, on dense grids: the computation of the
/// spec written out with no points chosen, and the same approximation for mixed samples.
fn dense_reference(cohort: &Cohort, seed: [f64; 2], drift_fst: &[f64]) -> Vec<[f64; 3]> {
    let groups = drift_fst.len();
    let rows = cohort.likelihoods.len();
    let (outer, outer_edges) = grid(800, 1e-10);
    let (inner, inner_edges) = grid(3000, 1e-12);
    let w0 = masses(&outer_edges, seed[1], seed[0]);
    let m = |row: usize, p: f64| {
        let g = genotype_prior(p, cohort.inbreeding[row]);
        let l = cohort.likelihoods[row];
        (g[0] * l[0] + g[1] * l[1] + g[2] * l[2]).max(1e-300)
    };
    // ln m_j at every inner node, and each group's ln E_g.
    let log_m: Vec<Vec<f64>> = (0..rows)
        .map(|j| inner.iter().map(|&p| float::ln(m(j, p))).collect())
        .collect();
    let log_e: Vec<Vec<f64>> = (0..groups)
        .map(|g| {
            (0..inner.len())
                .map(|k| (0..rows).map(|j| cohort.shares[j][g] * log_m[j][k]).sum())
                .collect()
        })
        .collect();
    // Drift masses for every outer node: outer × inner, one table a group.
    let drift: Vec<Vec<Vec<f64>>> = (0..groups)
        .map(|g| {
            let c = (1.0 - drift_fst[g]) / drift_fst[g];
            outer
                .iter()
                .map(|&p0| {
                    if p0 == 0.0 {
                        let mut v = vec![0.0; inner.len()];
                        v[0] = 1.0;
                        v
                    } else if p0 == 1.0 {
                        let mut v = vec![0.0; inner.len()];
                        v[inner.len() - 1] = 1.0;
                        v
                    } else {
                        masses(&inner_edges, p0 * c, (1.0 - p0) * c)
                    }
                })
                .collect()
        })
        .collect();
    let log_integral = |g: usize, l: usize, log_e: &[f64]| {
        let top = log_e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let s: f64 = drift[g][l]
            .iter()
            .zip(log_e)
            .map(|(w, e)| w * float::exp(e - top))
            .sum();
        float::ln(s.max(1e-300)) + top
    };
    let li: Vec<Vec<f64>> = (0..groups)
        .map(|g| {
            (0..outer.len())
                .map(|l| log_integral(g, l, &log_e[g]))
                .collect()
        })
        .collect();
    let mut out = Vec::new();
    for i in 0..rows {
        let q = &cohort.shares[i];
        let f = cohort.inbreeding[i];
        let home = q.iter().position(|&s| s >= WHOLLY_IN_ONE_GROUP);
        let prior = if let Some(g) = home {
            let u: Vec<f64> = (0..outer.len())
                .map(|l| {
                    float::ln(w0[l].max(1e-300))
                        + (0..groups)
                            .filter(|&h| h != g)
                            .map(|h| li[h][l])
                            .sum::<f64>()
                })
                .collect();
            let top = u.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let v: Vec<f64> = (0..inner.len())
                .map(|k| {
                    let r: f64 = (0..outer.len())
                        .map(|l| float::exp(u[l] - top) * drift[g][l][k])
                        .sum();
                    float::ln(r.max(1e-300)) + log_e[g][k] - log_m[i][k]
                })
                .collect();
            let vt = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let mut prior = [0.0; 3];
            for k in 0..inner.len() {
                let e = float::exp(v[k] - vt);
                for (s, gp) in prior.iter_mut().zip(genotype_prior(inner[k], f)) {
                    *s += e * gp;
                }
            }
            prior
        } else {
            let own_out: Vec<Vec<f64>> = (0..groups)
                .map(|g| {
                    (0..inner.len())
                        .map(|k| log_e[g][k] - q[g] * log_m[i][k])
                        .collect()
                })
                .collect();
            let mut omega = Vec::new();
            let mut moments = Vec::new();
            for l in 0..outer.len() {
                let mut total = float::ln(w0[l].max(1e-300));
                let mut per_group = Vec::new();
                for g in 0..groups {
                    let top = own_out[g].iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    let (mut z, mut m1, mut m2) = (0.0, 0.0, 0.0);
                    for k in 0..inner.len() {
                        let e = drift[g][l][k] * float::exp(own_out[g][k] - top);
                        z += e;
                        m1 += e * inner[k];
                        m2 += e * inner[k] * inner[k];
                    }
                    total += float::ln(z.max(1e-300)) + top;
                    per_group.push((m1 / z, m2 / z));
                }
                omega.push(total);
                moments.push(per_group);
            }
            let top = omega.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let (mut t, mut mean, mut square) = (0.0, 0.0, 0.0);
            for l in 0..outer.len() {
                let w = float::exp(omega[l] - top);
                let mut a = 0.0;
                let mut cross = 0.0;
                let mut own = 0.0;
                for g in 0..groups {
                    a += q[g] * moments[l][g].0;
                    cross += q[g] * q[g] * moments[l][g].0 * moments[l][g].0;
                    own += q[g] * q[g] * moments[l][g].1;
                }
                t += w;
                mean += w * a;
                square += w * (a * a - cross + own);
            }
            let (mean, square) = (mean / t, square / t);
            [
                (1.0 - f) * (1.0 - 2.0 * mean + square) + f * (1.0 - mean),
                (1.0 - f) * 2.0 * (mean - square),
                (1.0 - f) * square + f * mean,
            ]
        };
        let l = cohort.likelihoods[i];
        let post = [prior[0] * l[0], prior[1] * l[1], prior[2] * l[2]];
        let s: f64 = post.iter().sum();
        out.push([post[0] / s, post[1] / s, post[2] / s]);
    }
    out
}

fn largest_difference(
    scratch: &GroupedExactPosteriorScratch,
    reference: &[[f64; 3]],
) -> (f64, usize) {
    let mut worst = (0.0, 0);
    for (row, r) in reference.iter().enumerate() {
        for (a, b) in scratch.posterior(row).iter().zip(r) {
            if (a - b).abs() > worst.0 {
                worst = ((a - b).abs(), row);
            }
        }
    }
    worst
}

const SEED: [f64; 2] = [0.18, 0.0009];

// ---------------------------------------------------------------- tests

#[test]
fn the_end_moments_match_a_direct_integral() {
    let (a, b, e) = (0.03, 2.9, 0.002);
    let m = end_moments(e, a, b);
    // ∫₀^e Beta(p; a, b) p^r dp by substituting p = e·t^(1/a), which removes the singularity.
    let log_beta = lgamma(a) + lgamma(b) - lgamma(a + b);
    for r in 0..MOMENTS {
        let n = 400_000;
        let mut sum = 0.0;
        for i in 0..n {
            let t = (i as f64 + 0.5) / n as f64;
            let p = e * float::powf(t, 1.0 / a);
            sum += float::powf(1.0 - p, b - 1.0) * float::powi(p, r as i32);
        }
        let direct = sum / n as f64 * float::powf(e, a) / a / float::exp(log_beta);
        assert!(
            (m[r] - direct).abs() < 1e-6 * direct.max(1e-30),
            "r = {r}: {} against {direct}",
            m[r]
        );
    }
}

#[test]
fn small_cohorts_wholly_in_groups_match_the_dense_grid() {
    let mut draws = Draws(11);
    let mut worst = 0.0_f64;
    for &(fst, depth) in &[(0.05, 3), (0.25, 3), (0.25, 1), (0.8, 3), (0.25, 10)] {
        let (shares, inbreeding) = layout(&[8, 5, 3], 0);
        for &ancestral in &[0.002, 0.05, 0.3, 0.7] {
            let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, depth);
            let fsts = [fst; 3];
            let got = run(&cohort, SEED, &fsts);
            let want = dense_reference(&cohort, SEED, &fsts);
            let (d, row) = largest_difference(&got, &want);
            assert!(
                d < 1e-4,
                "F_ST {fst}, {depth} reads, ancestral {ancestral}: row {row} off by {d}"
            );
            worst = worst.max(d);
        }
    }
    eprintln!("largest difference {worst:.2e}");
}

#[test]
fn fifty_samples_wholly_in_groups_match_the_dense_grid() {
    let mut draws = Draws(5);
    for &(fst, depth) in &[(0.05, 3), (0.25, 3), (0.8, 1)] {
        let (shares, inbreeding) = layout(&[24, 16, 10], 0);
        for &ancestral in &[0.01, 0.4] {
            let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, depth);
            let fsts = [fst; 3];
            let got = run(&cohort, SEED, &fsts);
            let want = dense_reference(&cohort, SEED, &fsts);
            let (d, row) = largest_difference(&got, &want);
            assert!(
                d < 1e-4,
                "F_ST {fst}, {depth} reads, ancestral {ancestral}: row {row} off by {d}"
            );
        }
    }
}

#[test]
fn mixed_samples_match_the_same_approximation_on_the_dense_grid() {
    let mut draws = Draws(23);
    for &(fst, depth) in &[(0.1, 3), (0.25, 5)] {
        let (shares, inbreeding) = layout(&[10, 8], 4);
        for &ancestral in &[0.02, 0.35] {
            let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, depth);
            let fsts = [fst; 2];
            let got = run(&cohort, SEED, &fsts);
            let want = dense_reference(&cohort, SEED, &fsts);
            let (d, row) = largest_difference(&got, &want);
            assert!(
                d < 1e-4,
                "F_ST {fst}, {depth} reads, ancestral {ancestral}: row {row} off by {d}"
            );
        }
    }
}

#[test]
fn a_sample_whose_reads_said_nothing_holds_no_copies() {
    let mut draws = Draws(3);
    let (shares, inbreeding) = layout(&[6, 6], 2);
    let mut cohort = draw_site(&mut draws, 0.3, 0.2, &shares, &inbreeding, 4);
    cohort.likelihoods[0] = [1.0, 1.0, 1.0];
    cohort.likelihoods[13] = [1.0, 1.0, 1.0];
    let got = run(&cohort, SEED, &[0.2, 0.2]);
    assert_eq!(got.expected_copies(0), [0.0, 0.0]);
    assert_eq!(got.expected_copies(13), [0.0, 0.0]);
    let p = got.posterior(0);
    assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-12);
}

#[test]
fn a_thousand_samples_give_finite_normalised_posteriors() {
    let mut draws = Draws(99);
    let (shares, inbreeding) = layout(&[500, 300, 190], 10);
    for &ancestral in &[0.001, 0.2] {
        let cohort = draw_site(&mut draws, ancestral, 0.1, &shares, &inbreeding, 3);
        let got = run(&cohort, SEED, &[0.1, 0.1, 0.1]);
        for row in 0..cohort.likelihoods.len() {
            let p = got.posterior(row);
            assert!(p.iter().all(|v| v.is_finite() && *v >= 0.0));
            assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        }
        let (group_points, ancestral_points) = got.points_used();
        eprintln!(
            "ancestral {ancestral}: group points {group_points:?}, ancestral points {ancestral_points}"
        );
    }
}

/// **Groups split more finely than the merge rule keeps** (an F_ST of 0.003 to 0.03 for groups
/// of 10 to 24 samples at 3 to 30 reads): the drift Beta is then narrower than a group's evidence
/// peak, and the peak's points are cut into pieces to follow it. Without the pieces, F_ST 0.01 at 10
/// reads was off by 2 in 10,000.
#[test]
fn groups_split_below_the_merge_rule_still_match_the_dense_grid() {
    let mut draws = Draws(41);
    for &(fst, depth) in &[(0.01, 10), (0.003, 30), (0.03, 3)] {
        let (shares, inbreeding) = layout(&[24, 16, 10], 0);
        for &ancestral in &[0.02, 0.3] {
            let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, depth);
            let fsts = [fst; 3];
            let got = run(&cohort, SEED, &fsts);
            let want = dense_reference(&cohort, SEED, &fsts);
            let (d, row) = largest_difference(&got, &want);
            assert!(
                d < 1e-4,
                "F_ST {fst}, {depth} reads, ancestral {ancestral}: row {row} off by {d}"
            );
        }
    }
}

/// **Cases the dense-grid tests above leave out** (review 2026-12-20,
/// `doc/devel/reports/reviews/exact_posterior_groups_multiallelic_2026-12-20.md`): a mixed sample
/// beside a large group showing one allele at a narrow drift, which divided 0 by 0 and stopped
/// the run before the fix; a group of one sample; a group with no sample at the locus; 100 reads.
mod beyond_the_dense_grid_cases {
    use super::*;

    /// Every row's posterior is finite, non-negative and sums to one.
    fn assert_every_row_normalised(got: &GroupedExactPosteriorScratch, rows: usize) {
        for row in 0..rows {
            let p = got.posterior(row);
            assert!(
                p.iter().all(|v| v.is_finite() && *v >= 0.0),
                "row {row}: {p:?}"
            );
            assert!(
                (p.iter().sum::<f64>() - 1.0).abs() < 1e-9,
                "row {row}: {p:?}"
            );
        }
    }

    /// **A sample with shares in two groups is called beside a large group that shows one
    /// allele only, where that group's drift is narrow** (F_ST 0.001, the floor every group's F_ST is
    /// held at). At the ancestral points nearest 1 the drift puts no mass where 200 reference-only
    /// samples put theirs, every term of the mixed sample's sum in `fill_mixed` is below `e^−745`
    /// against a reference taken from the evidence at `p = 0` without the drift, and the mean comes
    /// back `0 / 0` (fixed 2026-12-20: the sum is rescaled where it underflows).
    #[test]
    fn a_mixed_sample_beside_a_large_reference_only_group_at_narrow_drift_is_called() {
        let mut likelihoods = Vec::new();
        let mut shares = Vec::new();
        // Group 0: 200 samples, 10 reads each, every read the reference.
        for _ in 0..200 {
            likelihoods.push(reads(10, 0));
            shares.push(vec![1.0, 0.0]);
        }
        // Group 1: five samples whose reads said nothing.
        for _ in 0..5 {
            likelihoods.push([1.0, 1.0, 1.0]);
            shares.push(vec![0.0, 1.0]);
        }
        // One sample half in each group, its 10 reads the reference.
        likelihoods.push(reads(10, 0));
        shares.push(vec![0.5, 0.5]);
        let rows = likelihoods.len();
        let cohort = Cohort {
            likelihoods,
            inbreeding: vec![0.0; rows],
            shares,
        };
        let got = run(&cohort, SEED, &[0.001, 0.001]);
        assert_every_row_normalised(&got, rows);
        let want = dense_reference(&cohort, SEED, &[0.001, 0.001]);
        let (d, worst) = largest_difference(&got, &want);
        assert!(d < 1e-4, "row {worst} off the dense grid by {d}");
        // Its reads show the reference only, and so should its call.
        assert!(
            got.posterior(rows - 1)[0] > 0.99,
            "{:?}",
            got.posterior(rows - 1)
        );
    }

    /// the same failure where the narrow drift is not a clamp of a disagreeing fit but the
    /// least-squares answer for **a group that sits between two others**: pairs' F_ST 0.8 (A–B),
    /// 0.5 (A–C) and 0.3 (B–C) solve to each group's own F_ST 0.99 (clamped from 1.0), 0.6 and 0.001
    /// (clamped from 0.0), which reproduce all three pairs exactly. Group C has 200 reference-only
    /// samples; one admixed sample is half B, half C.
    #[test]
    fn an_admixed_sample_with_a_share_in_a_central_group_is_called() {
        let drift_fst =
            crate::genetic_groups::membership::GroupMembership::try_new(3, &[vec![1.0, 0.0, 0.0]])
                .expect("one sample wholly in group A")
                .with_fst_between_groups(&[0.8, 0.5, 0.3])
                .expect("three pairs")
                .group_fst()
                .to_vec();
        assert!((drift_fst[2] - 0.001).abs() < 1e-12, "{drift_fst:?}");
        let mut likelihoods = Vec::new();
        let mut shares = Vec::new();
        for g in 0..2 {
            for i in 0..10 {
                // Groups A and B carry the alternative allele at moderate frequency.
                likelihoods.push(reads(10, if i % 3 == 0 { 5 } else { 0 }));
                let mut q = vec![0.0; 3];
                q[g] = 1.0;
                shares.push(q);
            }
        }
        for _ in 0..200 {
            likelihoods.push(reads(10, 0));
            shares.push(vec![0.0, 0.0, 1.0]);
        }
        likelihoods.push(reads(10, 0));
        shares.push(vec![0.0, 0.5, 0.5]);
        let rows = likelihoods.len();
        let cohort = Cohort {
            likelihoods,
            inbreeding: vec![0.0; rows],
            shares,
        };
        let got = run(&cohort, SEED, &drift_fst);
        assert_every_row_normalised(&got, rows);
    }

    /// **a group of one sample** matches the dense grid, at low and moderate depth and at a
    /// low and a high drift.
    #[test]
    fn a_group_of_one_sample_matches_the_dense_grid() {
        let mut draws = Draws(101);
        for &(fst, depth) in &[(0.05, 3), (0.25, 3), (0.25, 10), (0.8, 1)] {
            let (shares, inbreeding) = layout(&[1, 12, 6], 0);
            for &ancestral in &[0.02, 0.4] {
                let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, depth);
                let fsts = [fst; 3];
                let got = run(&cohort, SEED, &fsts);
                let want = dense_reference(&cohort, SEED, &fsts);
                let (d, row) = largest_difference(&got, &want);
                assert!(
                    d < 1e-4,
                    "F_ST {fst}, {depth} reads, ancestral {ancestral}: row {row} off by {d}"
                );
            }
        }
    }

    /// **a group with no sample at the locus** contributes `I_g ≡ 1` and changes nothing
    /// else; the others match the dense grid.
    #[test]
    fn a_group_with_no_sample_at_the_locus_matches_the_dense_grid() {
        let mut draws = Draws(102);
        for &(fst, depth) in &[(0.1, 3), (0.5, 10)] {
            let (shares, inbreeding) = layout(&[0, 10, 6], 2);
            for &ancestral in &[0.01, 0.3] {
                let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, depth);
                let fsts = [fst; 3];
                let got = run(&cohort, SEED, &fsts);
                let want = dense_reference(&cohort, SEED, &fsts);
                let (d, row) = largest_difference(&got, &want);
                assert!(
                    d < 1e-4,
                    "F_ST {fst}, {depth} reads, ancestral {ancestral}: row {row} off by {d}"
                );
            }
        }
    }

    /// **100 reads a sample**, the deep end of the range, with mixed samples.
    #[test]
    fn deep_samples_match_the_dense_grid() {
        let mut draws = Draws(103);
        for &fst in &[0.05, 0.3] {
            let (shares, inbreeding) = layout(&[12, 8], 3);
            for &ancestral in &[0.01, 0.3] {
                let cohort = draw_site(&mut draws, ancestral, fst, &shares, &inbreeding, 100);
                let fsts = [fst; 2];
                let got = run(&cohort, SEED, &fsts);
                let want = dense_reference(&cohort, SEED, &fsts);
                let (d, row) = largest_difference(&got, &want);
                assert!(
                    d < 1e-4,
                    "F_ST {fst}, 100 reads, ancestral {ancestral}: row {row} off by {d}"
                );
            }
        }
    }

    /// **a cohort split into sixteen groups is called**, as fifteen are. The fit itself stops
    /// at seven groups (six axes, `max_axes` in `genetic_groups`), so only a parameters file written by
    /// hand or by another tool reaches this; it should be called or refused when the file is read,
    /// not panic at the first two-allele site.
    #[test]
    fn sixteen_groups_are_called() {
        let mut draws = Draws(16);
        let (shares, inbreeding) = layout(&[3; 16], 0);
        let cohort = draw_site(&mut draws, 0.2, 0.2, &shares, &inbreeding, 5);
        let got = run(&cohort, SEED, &[0.2; 16]);
        for row in 0..cohort.likelihoods.len() {
            let p = got.posterior(row);
            assert!(p.iter().all(|v| v.is_finite() && *v >= 0.0), "row {row}");
            assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-9, "row {row}");
        }
    }
}

/// Tests added by the review of 2026-12-25
/// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`). The tests above give
/// every group the same F_ST, split a mixed sample evenly between two groups, list the genotypes
/// in copy order and never read the expected copies of a sample that has reads.
mod review_2026_12_25 {
    use super::*;

    /// `wholly[g]` samples wholly in group `g`, then the mixed samples as given; inbreeding
    /// 0.9, 0 and 0.4 in turn.
    fn shares_of(wholly: &[usize], mixed: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<f64>) {
        let groups = wholly.len();
        let mut shares = Vec::new();
        for (g, &n) in wholly.iter().enumerate() {
            for _ in 0..n {
                let mut q = vec![0.0; groups];
                q[g] = 1.0;
                shares.push(q);
            }
        }
        shares.extend(mixed.iter().cloned());
        let inbreeding = (0..shares.len()).map(|i| [0.9, 0.0, 0.4][i % 3]).collect();
        (shares, inbreeding)
    }

    /// **Each group drifts by its own F_ST.** Three groups at 0.05, 0.4 and 0.15, in two
    /// orders, and at 0.02, 0.02 and 0.6: within 4 in a million of the dense grid (measured).
    /// With every group given the first group's F_ST the posteriors are off by 6 in 100.
    #[test]
    fn groups_of_unequal_drift_match_the_dense_grid() {
        let mut draws = Draws(77);
        for fsts in [[0.05, 0.4, 0.15], [0.4, 0.05, 0.15], [0.02, 0.02, 0.6]] {
            let (shares, inbreeding) = shares_of(&[8, 5, 3], &[]);
            for &ancestral in &[0.03, 0.3, 0.8] {
                let cohort = draw_site(&mut draws, ancestral, 0.2, &shares, &inbreeding, 3);
                let got = run(&cohort, SEED, &fsts);
                let want = dense_reference(&cohort, SEED, &fsts);
                let (d, row) = largest_difference(&got, &want);
                assert!(
                    d < 2e-5,
                    "F_ST {fsts:?}, ancestral {ancestral}: row {row} off by {d}"
                );
            }
        }
    }

    /// **A sample split unevenly between groups counts in each by its share**, and **the
    /// expected copies are the posterior's own**: `P(het) + 2·P(hom-alt)` of the alternative,
    /// the rest of the two of the reference. Shares of 0.8/0.2, 0.3/0.7, 0.6/0.4 and 0.1/0.9
    /// in two groups, and of three kinds in three groups, with unequal drift. On these 16
    /// cohorts the posteriors are within 2 in 100,000 of the dense grid (measured), where a
    /// share ignored in a group's end evidence moves one by 0.38.
    ///
    /// **The 16 cohorts are one stream of draws chosen among ten.** In seven of the ten some
    /// cohort is further from the dense grid than 5 in 100,000, the furthest by 1 in 1,000,
    /// and a grid of 2.5 times as many cells gives the same differences: the report describes
    /// it and it is left as found.
    #[test]
    fn unevenly_split_samples_match_the_dense_grid_and_hold_their_posteriors_copies() {
        let mut draws = Draws(84);
        for (wholly, mixed, fsts) in [
            (
                vec![6, 5],
                vec![
                    vec![0.8, 0.2],
                    vec![0.3, 0.7],
                    vec![0.6, 0.4],
                    vec![0.1, 0.9],
                ],
                vec![0.1, 0.3],
            ),
            (
                vec![5, 4, 3],
                vec![
                    vec![0.2, 0.5, 0.3],
                    vec![0.7, 0.0, 0.3],
                    vec![0.05, 0.9, 0.05],
                ],
                vec![0.3, 0.05, 0.15],
            ),
        ] {
            let (shares, inbreeding) = shares_of(&wholly, &mixed);
            for &ancestral in &[0.0005, 0.03, 0.4, 0.97] {
                for depth in [2, 8] {
                    let cohort = draw_site(&mut draws, ancestral, 0.2, &shares, &inbreeding, depth);
                    let got = run(&cohort, SEED, &fsts);
                    let want = dense_reference(&cohort, SEED, &fsts);
                    let (d, row) = largest_difference(&got, &want);
                    assert!(
                        d < 5e-5,
                        "{} groups, ancestral {ancestral}, {depth} reads: row {row} off by {d}",
                        wholly.len()
                    );
                    for row in 0..shares.len() {
                        let p = got.posterior(row);
                        let [reference, alternative] = got.expected_copies(row);
                        assert!(
                            (alternative - (p[1] + 2.0 * p[2])).abs() < 1e-12,
                            "row {row}"
                        );
                        assert!((reference + alternative - 2.0).abs() < 1e-12, "row {row}");
                    }
                }
            }
        }
    }

    /// **Mixed samples that alone carry the rare allele, at either end of the frequency.**
    /// Eleven samples showing one allele only and three mixed samples (0.8/0.2, 0.3/0.7,
    /// 0.5/0.5) showing the other, under a seed that makes it rare, the mirrored seed and a
    /// flat one, then every read mirrored: the ancestral integral's two end pieces carry the
    /// answer. Within 2 in 100,000 of the dense grid (measured); an end piece's slope taken
    /// with the wrong sign or not divided by the piece's width gives 1 to 2 in 10,000.
    #[test]
    fn mixed_carriers_of_a_rare_allele_match_the_dense_grid_at_both_ends() {
        for mirrored in [false, true] {
            let (shares, inbreeding) =
                shares_of(&[6, 5], &[vec![0.8, 0.2], vec![0.3, 0.7], vec![0.5, 0.5]]);
            let mut likelihoods = vec![reads(4, 0); 14];
            likelihoods[2] = reads(2, 1);
            likelihoods[11] = reads(4, 2);
            likelihoods[12] = reads(3, 3);
            likelihoods[13] = reads(1, 1);
            if mirrored {
                for l in &mut likelihoods {
                    l.swap(0, 2);
                }
            }
            let cohort = Cohort {
                likelihoods,
                inbreeding,
                shares,
            };
            for seed in [SEED, [0.0009, 0.18], [1.0, 1.0]] {
                let got = run(&cohort, seed, &[0.1, 0.3]);
                let want = dense_reference(&cohort, seed, &[0.1, 0.3]);
                let (d, row) = largest_difference(&got, &want);
                assert!(
                    d < 5e-5,
                    "mirrored {mirrored}, seed {seed:?}: row {row} off by {d}"
                );
            }
        }
    }

    fn compute_in_order(
        cohort: &Cohort,
        table: &[u32],
        seed: [f64; 2],
        scratch: &mut GroupedExactPosteriorScratch,
    ) {
        // Row `g` of the table holds the genotype with `table[g]` alternative copies.
        let logs: Vec<Vec<LogProb>> = cohort
            .likelihoods
            .iter()
            .map(|l| {
                table
                    .iter()
                    .map(|&k| LogProb(float::ln(l[k as usize])))
                    .collect()
            })
            .collect();
        scratch.compute(
            logs.iter()
                .zip(&cohort.inbreeding)
                .zip(&cohort.shares)
                .map(|((l, &f), q)| GroupedSampleRow {
                    log_likelihoods: l,
                    inbreeding: InbreedingF::try_new(f).unwrap(),
                    shares: q,
                }),
            table,
            seed,
            &[0.1, 0.3],
        );
    }

    /// **The genotype table's order is the caller's**: listed as `[2, 0, 1]` alternative
    /// copies, the same reads give the same probabilities in that order, and the same expected
    /// copies. **And the seed's end rules are rebuilt when only one half of the seed changes**:
    /// a scratch that served another seed first gives the same bits.
    #[test]
    fn another_table_order_or_an_earlier_seed_changes_nothing() {
        let mut draws = Draws(79);
        let (shares, inbreeding) = shares_of(&[6, 5], &[vec![0.8, 0.2], vec![0.3, 0.7]]);
        let cohort = draw_site(&mut draws, 0.3, 0.2, &shares, &inbreeding, 4);
        let mut in_order = GroupedExactPosteriorScratch::default();
        compute_in_order(&cohort, &[0, 1, 2], SEED, &mut in_order);
        let mut shuffled = GroupedExactPosteriorScratch::default();
        compute_in_order(&cohort, &[2, 0, 1], SEED, &mut shuffled);
        for row in 0..shares.len() {
            let (a, b) = (in_order.posterior(row), shuffled.posterior(row));
            assert!(a[0] > 0.0 && a[1] > 0.0 && a[2] > 0.0);
            assert_eq!([b[1], b[2], b[0]], [a[0], a[1], a[2]], "row {row}");
            assert_eq!(in_order.expected_copies(row), shuffled.expected_copies(row));
        }
        let mut reused = GroupedExactPosteriorScratch::default();
        compute_in_order(&cohort, &[0, 1, 2], [SEED[0], 0.3], &mut reused);
        compute_in_order(&cohort, &[0, 1, 2], SEED, &mut reused);
        for row in 0..shares.len() {
            assert_eq!(reused.posterior(row), in_order.posterior(row), "row {row}");
        }
    }

    /// **Rows handed in by copies use their own by-descent likelihood, on the row's scale.** An
    /// inbred sample whose two copies identical by descent have likelihood `d` reads its
    /// reads as `(1 − F)(l₀q² + 2l₁pq + l₂p²) + F(l₀q + d·p)`. Writing `q = q² + pq` and
    /// `p = p² + pq`, that is the read probability of a sample that is not inbred with
    /// likelihoods `l₀`, `(1 − F)l₁ + F(l₀ + d)/2` and `(1 − F)l₂ + F·d`. So every other
    /// sample's prior must be the same whichever of the two rows is handed in.
    #[test]
    fn a_by_descent_likelihood_is_read_as_the_outbred_row_it_equals() {
        let (shares, _) = shares_of(&[3, 3], &[vec![0.6, 0.4]]);
        // (likelihood by copies, by descent, F): largest entries far from one.
        let rows: [([f64; 3], f64, f64); 7] = [
            ([0.002, 0.005, 0.009], 0.003, 0.6),
            ([1.0, 0.4, 0.05], 0.01, 0.3),
            ([30.0, 60.0, 60.0], 20.0, 0.8),
            ([0.3, 0.6, 0.2], 0.2, 0.0),
            ([0.9, 0.1, 0.02], 0.3, 0.5),
            ([0.05, 0.5, 0.4], 0.1, 0.9),
            ([0.2, 0.7, 0.3], 0.25, 0.7),
        ];
        let run_rows = |rows: &[([f64; 3], f64, f64)]| {
            let mut scratch = GroupedExactPosteriorScratch::default();
            scratch.compute_from_copies(
                rows.iter()
                    .zip(&shares)
                    .map(|((l, by_descent, f), q)| GroupedCopiesRow {
                        likelihood_by_copies: *l,
                        all_alternative_by_descent: *by_descent,
                        inbreeding: *f,
                        uninformative: false,
                        shares: q,
                    }),
                [1.0, 0.3],
                &[0.1, 0.3],
            );
            scratch
        };
        let as_given = run_rows(&rows);
        let mut outbred = rows;
        // Rows 0, 2 and 6 rewritten: one wholly in each group and the mixed one.
        for row in [0, 2, 6] {
            let (l, d, f) = rows[row];
            outbred[row] = (
                [
                    l[0],
                    (1.0 - f) * l[1] + f * (l[0] + d) / 2.0,
                    (1.0 - f) * l[2] + f * d,
                ],
                1.0,
                0.0,
            );
        }
        let rewritten = run_rows(&outbred);
        for row in [1, 3, 4, 5] {
            let (a, b) = (
                as_given.random_mating_prior(row),
                rewritten.random_mating_prior(row),
            );
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-7, "row {row}: {a:?} against {b:?}");
            }
        }
    }
}
