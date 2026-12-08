//! **How many axes of variation stand above noise**: the Wigner rule
//! (`doc/devel/reports/cohort_groups_2026-12-08.md` §3).
//!
//! The similarity matrix's diagonal is set to zero, because it carries each sample's own genotype
//! uncertainty, which at a few reads a position is large and uneven across samples. What remains,
//! for a cohort with no structure, is close to a random symmetric matrix, whose eigenvalues stay
//! below `2s√N` — Wigner's semicircle edge, `s` the spread of the off-diagonal entries and `N` the
//! samples. An eigenvalue above that edge, with a safety margin, is an axis the cohort really
//! varies along.
//!
//! **Why this rule and not Tracy–Widom or a bootstrap.** On simulated cohorts at 3x it found no axis
//! in any cohort of one group, inbred or not, with uneven depth or with a noisy batch; Tracy–Widom
//! found ten in one group of 200, and a parametric bootstrap read shared read errors as structure
//! (report §3.2). Its cost is what it misses: groups at `F_ST` 0.01, and any group in ten samples
//! or fewer.

use crate::linear_algebra::{KrylovShape, jacobi_rotations, leading_eigenpairs};

/// What the rule found.
#[derive(Debug, Clone, PartialEq)]
pub struct AxesAboveNoise {
    /// The leading eigenvalues of the matrix with its diagonal set to zero, largest first: one more
    /// than the most axes the rule may keep, or every one for a small cohort.
    pub leading_eigenvalues: Vec<f64>,
    /// The eigenvalue an axis must exceed: the margin times `2s√N`.
    pub noise_edge: f64,
    /// The eigenvectors of the kept axes: `vectors[axis][sample]`.
    pub vectors: Vec<Vec<f64>>,
    /// `false` where the Krylov solver (above 64 samples) stopped at its restart limit short of
    /// full precision; the axes are then used as they stand, and the caller says so.
    pub solver_converged: bool,
}

impl AxesAboveNoise {
    /// How many axes stand above the edge.
    #[must_use]
    pub fn kept(&self) -> usize {
        self.vectors.len()
    }
}

/// Up to this many samples the full Jacobi solve; above, the Krylov solver, whose basis
/// (`kept + depth × block`) must be narrower than the matrix.
const KRYLOV_SHAPE: KrylovShape = KrylovShape {
    block: 8,
    depth: 6,
    kept: 16,
};

/// The axes of `similarity` (`samples × samples`, row-major, symmetric) that stand above
/// `margin × 2s√N`, at most `max_axes` of them.
///
/// # Panics
///
/// When `similarity` is not `samples × samples`, or `max_axes + 1` exceeds the Krylov block (7).
#[must_use]
pub fn axes_above_noise(
    similarity: &[f64],
    samples: usize,
    max_axes: usize,
    margin: f64,
) -> AxesAboveNoise {
    assert_eq!(
        similarity.len(),
        samples * samples,
        "a samples × samples matrix"
    );
    assert!(
        max_axes < KRYLOV_SHAPE.block,
        "at most {} axes",
        KRYLOV_SHAPE.block - 1
    );
    if samples < 2 {
        return AxesAboveNoise {
            leading_eigenvalues: Vec::new(),
            noise_edge: f64::INFINITY,
            vectors: Vec::new(),
            solver_converged: true,
        };
    }
    let mut off_diagonal = similarity.to_vec();
    for i in 0..samples {
        off_diagonal[i * samples + i] = 0.0;
    }
    let noise_edge =
        margin * 2.0 * spread_above_the_diagonal(&off_diagonal, samples) * (samples as f64).sqrt();
    let wanted = (max_axes + 1).min(samples);
    let (values, vectors, solver_converged) =
        leading_pairs(&off_diagonal, similarity, samples, wanted);
    let kept = values
        .iter()
        .take(max_axes)
        .take_while(|&&value| value > noise_edge)
        .count();
    AxesAboveNoise {
        leading_eigenvalues: values,
        noise_edge,
        vectors: vectors.into_iter().take(kept).collect(),
        solver_converged,
    }
}

/// The standard deviation of the entries above the diagonal (over the entries, not an estimate
/// from a sample of them).
fn spread_above_the_diagonal(matrix: &[f64], samples: usize) -> f64 {
    let pairs = samples * (samples - 1) / 2;
    let mut sum = 0.0;
    for i in 0..samples {
        for j in i + 1..samples {
            sum += matrix[i * samples + j];
        }
    }
    let mean = sum / pairs as f64;
    let mut squares = 0.0;
    for i in 0..samples {
        for j in i + 1..samples {
            let deviation = matrix[i * samples + j] - mean;
            squares += deviation * deviation;
        }
    }
    (squares / pairs as f64).sqrt()
}

/// The `wanted` eigenpairs of largest eigenvalue of `off_diagonal`, largest first; vectors as
/// `[axis][sample]`; and whether the solver reached full precision.
///
/// **The Krylov solver needs a positive semi-definite matrix, and a matrix with a zero diagonal is
/// not one.** So it is given `off_diagonal + m·I`, `m` the largest diagonal entry of the full
/// `similarity` matrix. That is `similarity` plus the non-negative diagonal `m − similarity[i][i]`,
/// and so positive semi-definite; its eigenvectors are `off_diagonal`'s and its eigenvalues are
/// `off_diagonal`'s plus `m`, which is taken back off.
fn leading_pairs(
    off_diagonal: &[f64],
    similarity: &[f64],
    samples: usize,
    wanted: usize,
) -> (Vec<f64>, Vec<Vec<f64>>, bool) {
    if samples <= KRYLOV_SHAPE.kept + KRYLOV_SHAPE.depth * KRYLOV_SHAPE.block {
        let (values, v) = jacobi_rotations(off_diagonal, samples, 1e-18, 1e-15);
        let mut order: Vec<usize> = (0..samples).collect();
        order.sort_by(|&i, &j| values[j].total_cmp(&values[i]));
        let order = &order[..wanted];
        return (
            order.iter().map(|&axis| values[axis]).collect(),
            order
                .iter()
                .map(|&axis| (0..samples).map(|s| v[s * samples + axis]).collect())
                .collect(),
            true,
        );
    }
    let shift = (0..samples)
        .map(|i| similarity[i * samples + i])
        .fold(0.0_f64, f64::max);
    let mut shifted = off_diagonal.to_vec();
    for i in 0..samples {
        shifted[i * samples + i] = shift;
    }
    let pairs = leading_eigenpairs(&shifted, samples, wanted, KRYLOV_SHAPE);
    (
        pairs.values.iter().map(|value| value - shift).collect(),
        (0..wanted)
            .map(|axis| {
                (0..samples)
                    .map(|s| pairs.vectors[s * wanted + axis])
                    .collect()
            })
            .collect(),
        pairs.converged,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A matrix with one planted axis: samples split in two halves, +1 within a half and −1
    /// across, plus a small deterministic noise.
    fn two_halves(samples: usize, strength: f64) -> Vec<f64> {
        let mut m = vec![0.0; samples * samples];
        let mut state = 7_u64;
        for i in 0..samples {
            for j in i..samples {
                state = crate::splitmix::splitmix64(state);
                let noise = (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
                let sign = if (i < samples / 2) == (j < samples / 2) {
                    1.0
                } else {
                    -1.0
                };
                let value = strength * sign + noise;
                m[i * samples + j] = value;
                m[j * samples + i] = value;
            }
            m[i * samples + i] = 5.0;
        }
        m
    }

    #[test]
    fn a_planted_axis_is_kept_and_noise_is_not() {
        for samples in [40, 120] {
            let found = axes_above_noise(&two_halves(samples, 0.5), samples, 6, 1.5);
            assert_eq!(
                found.kept(),
                1,
                "{samples} samples: {:?}",
                found.leading_eigenvalues
            );
            let axis = &found.vectors[0];
            assert!(
                (0..samples).all(|s| ((axis[s] > 0.0) == (axis[0] > 0.0)) == (s < samples / 2)),
                "the axis separates the halves"
            );
            let noise = axes_above_noise(&two_halves(samples, 0.0), samples, 6, 1.5);
            assert_eq!(
                noise.kept(),
                0,
                "{samples} samples: {:?}",
                noise.leading_eigenvalues
            );
        }
    }

    #[test]
    fn the_two_solvers_agree() {
        // 80 samples go to the Krylov solver; its eigenvalues must be the full solve's.
        let samples = 80;
        let m = two_halves(samples, 0.3);
        let mut off = m.clone();
        for i in 0..samples {
            off[i * samples + i] = 0.0;
        }
        let (krylov, _, converged) = leading_pairs(&off, &m, samples, 4);
        assert!(converged);
        let (full, _) = jacobi_rotations(&off, samples, 1e-22, 1e-18);
        let mut full = full;
        full.sort_by(|a, b| b.total_cmp(a));
        for (k, f) in krylov.iter().zip(&full) {
            assert!((k - f).abs() < 1e-8 * f.abs().max(1.0), "{k} against {f}");
        }
    }
}
