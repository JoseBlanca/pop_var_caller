//! **Small matrix routines for the fits**, pure linear algebra with no model in it:
//!
//! - shared by the fits: a Cholesky factor, and cyclic Jacobi rotations for the eigenvectors of a
//!   symmetric matrix;
//! - used by the contamination fit alone: a restarted block Krylov method for the few leading
//!   eigenvectors of a matrix too large for the full Jacobi solve;
//! - used by the repeat-tract (STR) fit alone: its inverse and product of dense matrices, for the
//!   standard errors, and a banded symmetric matrix with its Cholesky factor, for Newton's method
//!   along each curve.
//!
//! Each fit keeps the parts of these that set its numbers: its own thresholds, its own ordering of
//! the eigenpairs, and its own order of summation when it turns a factor into an inverse. Apart
//! from the banded factor's log-determinant, which takes [`float::ln`], only `+ − × ÷` and `sqrt`
//! are used, each rounded exactly by IEEE 754, in a fixed order, so every routine gives the same
//! bits on every platform.
//!
//! A dense matrix is `n × n`, row-major, in one slice; a banded one keeps only its lower band
//! ([`SymmetricBand`]).

use rayon::prelude::*;

use crate::float;

/// **The lower-triangular Cholesky factor `L` of a symmetric matrix**, `matrix = L Lᵀ`, built row
/// by row; or the position of the first pivot not above its `floor` (or not finite), where the
/// factorisation stops.
///
/// A `floor` of zero everywhere asks only that the matrix be positive definite; the SNP/indel fit's
/// standard errors pass a share of each parameter's own curvature instead, to drop a parameter the
/// others mimic.
pub(super) fn cholesky_factor(matrix: &[f64], n: usize, floor: &[f64]) -> Result<Vec<f64>, usize> {
    let mut lower = vec![0.0; n * n];
    for row in 0..n {
        for column in 0..=row {
            let mut entry = matrix[row * n + column];
            for j in 0..column {
                entry -= lower[row * n + j] * lower[column * n + j];
            }
            if row == column {
                if !(entry > floor[row] && entry.is_finite()) {
                    return Err(row);
                }
                lower[row * n + row] = entry.sqrt();
            } else {
                lower[row * n + column] = entry / lower[column * n + column];
            }
        }
    }
    Ok(lower)
}

/// The inverse of a symmetric positive-definite matrix by its Cholesky factor
/// ([`cholesky_factor`]); `None` when it is not positive definite.
///
/// **The factor is shared with the SNP/indel fit's standard errors; the inverse is not.** This one
/// solves for each column of the identity by forward then backward substitution, and the SNP/indel
/// side forms `L⁻ᵀ L⁻¹`. The two sum in different orders, so moving this one to the other's would
/// change the last digits of the STR standard errors.
pub(super) fn dense_inverse(matrix: &[f64], size: usize) -> Option<Vec<f64>> {
    let lower = cholesky_factor(matrix, size, &vec![0.0; size]).ok()?;
    let mut inverse = vec![0.0; size * size];
    let mut column = vec![0.0; size];
    for target in 0..size {
        column.fill(0.0);
        column[target] = 1.0;
        for i in 0..size {
            let known: f64 = (0..i).map(|k| lower[i * size + k] * column[k]).sum();
            column[i] = (column[i] - known) / lower[i * size + i];
        }
        for i in (0..size).rev() {
            let known: f64 = ((i + 1)..size)
                .map(|k| lower[k * size + i] * column[k])
                .sum();
            column[i] = (column[i] - known) / lower[i * size + i];
        }
        for i in 0..size {
            inverse[i * size + target] = column[i];
        }
    }
    Some(inverse)
}

pub(super) fn dense_product(left: &[f64], right: &[f64], size: usize) -> Vec<f64> {
    let mut out = vec![0.0; size * size];
    for i in 0..size {
        for k in 0..size {
            let a = left[i * size + k];
            if a == 0.0 {
                continue;
            }
            for j in 0..size {
                out[i * size + j] += a * right[k * size + j];
            }
        }
    }
    out
}

/// **Cyclic Jacobi rotations of a symmetric matrix until it is diagonal**: its diagonal (the
/// eigenvalues, in no particular order) and the accumulated rotation `v`, whose column `i`
/// (`v[s * n + i]` for each `s`) is the eigenvector of `diagonal[i]`.
///
/// A sweep visits every pair above the diagonal and skips a pair whose entry is below
/// `skip_below` in size; the rotations stop once the sum of the squared entries above the diagonal
/// falls below `stop_below`, or after 100 sweeps. The two fits pass different thresholds (the
/// quadrature rule 10⁻²² and 10⁻¹⁸, the contamination fit's ancestry axes 10⁻¹⁸ and 10⁻¹⁵), so
/// they are arguments rather than constants here.
pub(super) fn jacobi_rotations(
    matrix: &[f64],
    n: usize,
    stop_below: f64,
    skip_below: f64,
) -> (Vec<f64>, Vec<f64>) {
    let mut a = matrix.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _ in 0..100 {
        let off: f64 = (0..n)
            .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
            .map(|(i, j)| a[i * n + j] * a[i * n + j])
            .sum();
        if off < stop_below {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p * n + q].abs() < skip_below {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * a[p * n + q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k * n + p], a[k * n + q]);
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p * n + k], a[q * n + k]);
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[k * n + p], v[k * n + q]);
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let diagonal = (0..n).map(|i| a[i * n + i]).collect();
    (diagonal, v)
}

/// **The `wanted` eigenpairs of largest eigenvalue of a large symmetric positive semi-definite
/// matrix**, by a restarted block Krylov method: `values` largest first, and `vectors`
/// `n × wanted`, row-major (`vectors[s * wanted + i]` is entry `s` of eigenvector `i`).
///
/// Each restart builds an orthonormal basis and solves the matrix's problem restricted to it
/// exactly, by [`jacobi_rotations`] (Rayleigh–Ritz). The basis is the `kept` leading solutions of
/// the last restart (none on the first), then `depth` blocks of `block` vectors: the first block is
/// the residuals `A x − θ x` of the `block` leading solutions (on the first restart, a fixed
/// starting block `Q`), and each later block is the matrix times the one before. Every new block
/// is orthogonalised against every column before it as soon as it is made, so no power of `A` is
/// ever formed and the basis stays orthonormal however far apart the eigenvalues are. It stops
/// once each of the `wanted` pairs has a residual `‖A x − θ x‖` no more than [`KRYLOV_TOLERANCE`]
/// times the largest `θ`, or after [`KRYLOV_MAX_RESTARTS`]; `restarts` says how many it took and
/// `converged` which of the two it was.
///
/// **Why Krylov and not plain subspace iteration.** Plain iteration multiplies the block by `A`
/// and solves again; vector `i` then converges at the rate `λ(block + 1) / λ(i)` a product. On a
/// cohort's similarity matrix the last axis asked for often sits at the top of the noise, a
/// fraction of a percent above the next eigenvalue, and plain iteration took more than a thousand
/// rounds there (1,161 at 500 samples of four subpopulations, 2026-11-30). A Krylov basis
/// converges as a Chebyshev polynomial does, roughly at the square root of that rate: nine
/// restarts of six products each on the same matrix.
///
/// **The same bits at any number of threads.** Only the products of the matrix with a block run
/// in parallel, a row per task, and each entry of a row is summed over the matrix's columns in
/// order. The starting block is fixed: a xorshift sequence from a constant seed, not a random
/// one.
///
/// **What it cannot tell apart, a full solve could not either.** Where eigenvalue `wanted` equals
/// eigenvalue `wanted + 1`, which of the tied vectors comes back is arbitrary, as is the order a
/// full solve lists equal eigenvalues in. Repeated eigenvalues among the `wanted` come back as some
/// orthonormal basis of their eigenspace. A matrix of rank below the basis is handled: a vector the
/// product sends into the span of the ones before it is replaced by the next vector of the fixed
/// sequence.
///
/// Needs `wanted ≤ block ≤ kept`, `depth × block ≥ kept` (the first restart, which has no kept
/// vectors yet, must still yield `kept` of them) and `kept + depth × block < n`; a basis as wide
/// as the matrix is the whole space, and the full solve is the right tool there.
pub(super) fn leading_eigenpairs(
    matrix: &[f64],
    n: usize,
    wanted: usize,
    shape: KrylovShape,
) -> LeadingEigenpairs {
    let KrylovShape { block, depth, kept } = shape;
    let width = kept + depth * block;
    assert!(
        wanted <= block && block <= kept && depth >= 1 && depth * block >= kept && width < n,
        "a Krylov basis needs wanted ≤ block ≤ kept ≤ depth × block and kept + depth × block < n"
    );
    assert!(
        matrix.iter().all(|x| x.is_finite()),
        "eigenvectors of a matrix with a NaN or infinite entry"
    );
    let mut sequence = StartingSequence(0x9e37_79b9_7f4a_7c15);
    // The basis and its image under the matrix, a column of `n` after another.
    let mut basis = vec![0.0; n * width];
    let mut image = vec![0.0; n * width];
    let mut rows = vec![0.0; n * block];
    let mut small = vec![0.0; width * width];
    let mut ritz = vec![0.0; n * kept];
    let mut ritz_image = vec![0.0; n * kept];
    // The first block is the fixed starting sequence; every later one grows from the residuals of
    // the leading Ritz vectors.
    let mut seed: Vec<f64> = (0..n * block).map(|_| sequence.next()).collect();
    // How many columns at the front of the basis are Ritz vectors kept from the last restart,
    // with their images already known.
    let mut held = 0;
    let mut restart = 0;
    loop {
        restart += 1;
        let mut columns = held..held + block;
        basis[columns.start * n..columns.end * n].copy_from_slice(&seed);
        for k in 0..depth {
            if k > 0 {
                basis[columns.start * n..columns.end * n]
                    .copy_from_slice(&image[(columns.start - block) * n..columns.start * n]);
            }
            orthonormalise(&mut basis, n, columns.clone(), &mut sequence);
            multiply(matrix, &basis, n, columns.clone(), &mut rows, &mut image);
            columns = columns.end..columns.end + block;
        }
        let width = held + depth * block;
        // `Vᵀ A V` on the basis, made exactly symmetric.
        for a in 0..width {
            for b in a..width {
                let column_a = &basis[a * n..(a + 1) * n];
                let image_b = &image[b * n..(b + 1) * n];
                small[a * width + b] = column_a.iter().zip(image_b).map(|(x, y)| x * y).sum();
            }
        }
        for a in 0..width {
            for b in 0..a {
                small[a * width + b] = small[b * width + a];
            }
        }
        let small = &small[..width * width];
        let size: f64 = small.iter().map(|x| x * x).sum::<f64>().sqrt();
        let (stop_below, skip_below) = if size > 0.0 {
            ((1e-17 * size) * (1e-17 * size), 1e-18 * size)
        } else {
            (f64::MIN_POSITIVE, f64::MIN_POSITIVE)
        };
        let (diagonal, w) = jacobi_rotations(small, width, stop_below, skip_below);
        let mut order: Vec<usize> = (0..width).collect();
        order.sort_by(|&i, &j| diagonal[j].total_cmp(&diagonal[i]));
        // The `kept` leading Ritz vectors `V W` and their images `A V W`, a column at a time.
        ritz.fill(0.0);
        ritz_image.fill(0.0);
        for (column, &axis) in order[..kept].iter().enumerate() {
            let (x, ax) = (
                &mut ritz[column * n..(column + 1) * n],
                &mut ritz_image[column * n..(column + 1) * n],
            );
            for k in 0..width {
                let weight = w[k * width + axis];
                let (v, av) = (&basis[k * n..(k + 1) * n], &image[k * n..(k + 1) * n]);
                for s in 0..n {
                    x[s] += weight * v[s];
                    ax[s] += weight * av[s];
                }
            }
        }
        let largest = order.iter().map(|&i| diagonal[i].abs()).fold(0.0, f64::max);
        let converged = (0..wanted).all(|column| {
            let theta = diagonal[order[column]];
            let (x, ax) = (
                &ritz[column * n..(column + 1) * n],
                &ritz_image[column * n..(column + 1) * n],
            );
            let residual: f64 = x
                .iter()
                .zip(ax)
                .map(|(x, ax)| (ax - theta * x) * (ax - theta * x))
                .sum::<f64>()
                .sqrt();
            residual <= KRYLOV_TOLERANCE * largest
        });
        if converged || restart == KRYLOV_MAX_RESTARTS {
            return LeadingEigenpairs {
                values: order[..wanted].iter().map(|&i| diagonal[i]).collect(),
                vectors: (0..n)
                    .flat_map(|s| (0..wanted).map(move |i| (s, i)))
                    .map(|(s, i)| ritz[i * n + s])
                    .collect(),
                restarts: restart,
                converged,
            };
        }
        // **Thick restart**: the `kept` leading Ritz vectors open the next basis with the images
        // already computed, so what the last basis learnt is not thrown away, and the next block
        // grows from the residuals `A x − θ x` of the leading `block` of them. Their images would
        // span the same space, but once the vectors are nearly converged the residual is what is
        // left of an image after taking the vector out, a part in 10¹¹, and Gram–Schmidt would
        // lose it to rounding.
        basis[..n * kept].copy_from_slice(&ritz);
        image[..n * kept].copy_from_slice(&ritz_image);
        for (column, slot) in seed.chunks_mut(n).enumerate() {
            let theta = diagonal[order[column]];
            let (x, ax) = (
                &ritz[column * n..(column + 1) * n],
                &ritz_image[column * n..(column + 1) * n],
            );
            for ((slot, x), ax) in slot.iter_mut().zip(x).zip(ax) {
                *slot = ax - theta * x;
            }
        }
        held = kept;
    }
}

/// The size of the basis [`leading_eigenpairs`] builds.
#[derive(Copy, Clone, Debug)]
pub(super) struct KrylovShape {
    /// The vectors a product by the matrix takes at once.
    pub(super) block: usize,
    /// The products by the matrix a restart takes.
    pub(super) depth: usize,
    /// The leading Ritz vectors a restart keeps.
    pub(super) kept: usize,
}

/// The answer of [`leading_eigenpairs`].
pub(super) struct LeadingEigenpairs {
    /// The eigenvalues, largest first.
    #[cfg_attr(
        not(test),
        expect(dead_code, reason = "the contamination fit uses the vectors alone")
    )]
    pub(super) values: Vec<f64>,
    /// `n × wanted`, row-major: `vectors[s * wanted + i]` is entry `s` of eigenvector `i`.
    pub(super) vectors: Vec<f64>,
    /// How many restarts it took.
    pub(super) restarts: usize,
    /// Whether every pair met [`KRYLOV_TOLERANCE`]; `false` where it stopped at
    /// [`KRYLOV_MAX_RESTARTS`] instead.
    pub(super) converged: bool,
}

/// A Ritz pair counts as converged once its residual is this share of the largest eigenvalue.
pub(super) const KRYLOV_TOLERANCE: f64 = 1e-12;

/// The restarts [`leading_eigenpairs`] gives up after.
pub(super) const KRYLOV_MAX_RESTARTS: usize = 500;

/// `A` times columns `columns` of the column-major `basis`, into the same columns of `image`.
/// A row of the product per task, through the row-major scratch `rows`; each entry is summed over
/// the matrix's columns in order, so the result does not depend on how the rows are shared out.
fn multiply(
    matrix: &[f64],
    basis: &[f64],
    n: usize,
    columns: std::ops::Range<usize>,
    rows: &mut [f64],
    image: &mut [f64],
) {
    let block = columns.len();
    let vectors = &basis[columns.start * n..columns.end * n];
    rows.par_chunks_mut(block)
        .zip(matrix.par_chunks(n))
        .for_each(|(out, row)| {
            for (c, slot) in out.iter_mut().enumerate() {
                *slot = row
                    .iter()
                    .zip(&vectors[c * n..(c + 1) * n])
                    .map(|(a, v)| a * v)
                    .sum();
            }
        });
    for (c, column) in columns.enumerate() {
        for s in 0..n {
            image[column * n + s] = rows[s * block + c];
        }
    }
}

/// The fixed sequence the Krylov basis starts from, and draws a replacement from where a vector
/// collapses: xorshift64, uniform on `[−1, 1)`.
struct StartingSequence(u64);

impl StartingSequence {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    }
}

/// **Gram–Schmidt, twice**, on columns `columns` of a column-major basis of
/// columns of `n`, against every column before each. A column that loses nearly all of itself to
/// the ones before it (the matrix sent it into their span) is replaced by a fresh vector from
/// `sequence` and taken again; with fewer columns than `n` a fresh vector cannot stay inside their
/// span, so a second replacement is never needed outside exact arithmetic's worst luck.
fn orthonormalise(
    basis: &mut [f64],
    n: usize,
    columns: std::ops::Range<usize>,
    sequence: &mut StartingSequence,
) {
    for column in columns {
        let (earlier, rest) = basis.split_at_mut(column * n);
        let here = &mut rest[..n];
        let mut attempts = 0;
        loop {
            let before = here.iter().map(|x| x * x).sum::<f64>().sqrt();
            for _ in 0..2 {
                for other in earlier.chunks(n) {
                    let dot: f64 = other.iter().zip(here.iter()).map(|(a, b)| a * b).sum();
                    for (slot, a) in here.iter_mut().zip(other) {
                        *slot -= dot * a;
                    }
                }
            }
            let after = here.iter().map(|x| x * x).sum::<f64>().sqrt();
            if after > 1e-8 * before && after > 0.0 {
                for slot in here.iter_mut() {
                    *slot /= after;
                }
                break;
            }
            attempts += 1;
            assert!(attempts < 16, "no vector outside the span of the basis");
            for slot in here.iter_mut() {
                *slot = sequence.next();
            }
        }
    }
}

/// A symmetric matrix kept as its lower band: entry `(i, i − d)` for `d ≤ width`.
#[derive(Clone)]
pub(super) struct SymmetricBand {
    pub(super) size: usize,
    width: usize,
    lower: Vec<f64>,
}

impl SymmetricBand {
    pub(super) fn zeros(size: usize, width: usize) -> Self {
        Self {
            size,
            width,
            lower: vec![0.0; size * (width + 1)],
        }
    }

    /// Adds `value` at `(row, column)` (and so at `(column, row)`).
    pub(super) fn add(&mut self, row: usize, column: usize, value: f64) {
        let (high, low) = if row >= column {
            (row, column)
        } else {
            (column, row)
        };
        let distance = high - low;
        debug_assert!(distance <= self.width, "outside the band");
        self.lower[high * (self.width + 1) + distance] += value;
    }

    /// The lower-triangular factor `L` with `L Lᵀ` this matrix, or `None` when it is not positive
    /// definite.
    pub(super) fn cholesky(mut self) -> Option<BandCholesky> {
        let w = self.width;
        let at = |lower: &[f64], i: usize, j: usize| lower[i * (w + 1) + (i - j)];
        for i in 0..self.size {
            let first = i.saturating_sub(w);
            for j in first..=i {
                let mut sum = at(&self.lower, i, j);
                for k in first.max(j.saturating_sub(w))..j {
                    sum -= at(&self.lower, i, k) * at(&self.lower, j, k);
                }
                let value = if i == j {
                    if sum <= 0.0 || !sum.is_finite() {
                        return None;
                    }
                    sum.sqrt()
                } else {
                    sum / at(&self.lower, j, j)
                };
                self.lower[i * (w + 1) + (i - j)] = value;
            }
        }
        Some(BandCholesky {
            size: self.size,
            width: w,
            lower: self.lower,
        })
    }
}

pub(super) struct BandCholesky {
    size: usize,
    width: usize,
    lower: Vec<f64>,
}

impl BandCholesky {
    fn at(&self, i: usize, j: usize) -> f64 {
        self.lower[i * (self.width + 1) + (i - j)]
    }

    pub(super) fn ln_determinant(&self) -> f64 {
        2.0 * (0..self.size)
            .map(|i| float::ln(self.at(i, i)))
            .sum::<f64>()
    }

    /// Overwrites `rhs` with the solution of `L Lᵀ x = rhs`.
    pub(super) fn solve(&self, rhs: &mut [f64]) {
        for i in 0..self.size {
            let known: f64 = (i.saturating_sub(self.width)..i)
                .map(|k| self.at(i, k) * rhs[k])
                .sum();
            rhs[i] = (rhs[i] - known) / self.at(i, i);
        }
        for i in (0..self.size).rev() {
            let known: f64 = ((i + 1)..(i + self.width + 1).min(self.size))
                .map(|k| self.at(k, i) * rhs[k])
                .sum();
            rhs[i] = (rhs[i] - known) / self.at(i, i);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_factor_times_its_transpose_is_the_matrix() {
        let matrix = [4.0, 2.0, 0.4, 2.0, 5.0, 1.0, 0.4, 1.0, 3.0];
        let lower = cholesky_factor(&matrix, 3, &[0.0; 3]).expect("positive definite");
        for row in 0..3 {
            for column in 0..3 {
                let product: f64 = (0..3)
                    .map(|j| lower[row * 3 + j] * lower[column * 3 + j])
                    .sum();
                assert!((product - matrix[row * 3 + column]).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn the_factor_stops_at_the_first_pivot_not_above_its_floor() {
        // The second row repeats the first, so nothing is left of its pivot.
        let matrix = [1.0, 1.0, 1.0, 1.0];
        assert_eq!(cholesky_factor(&matrix, 2, &[0.0; 2]), Err(1));
        assert_eq!(cholesky_factor(&[2.0], 1, &[3.0]), Err(0));
        assert_eq!(cholesky_factor(&[f64::NAN], 1, &[0.0]), Err(0));
    }

    #[test]
    fn the_rotations_find_the_eigenpairs_of_a_symmetric_matrix() {
        // [[2, 1], [1, 2]]: eigenvalues 1 and 3, along (1, −1) and (1, 1).
        let (diagonal, v) = jacobi_rotations(&[2.0, 1.0, 1.0, 2.0], 2, 1e-22, 1e-18);
        let mut values = diagonal.clone();
        values.sort_by(f64::total_cmp);
        assert!((values[0] - 1.0).abs() < 1e-12 && (values[1] - 3.0).abs() < 1e-12);
        for (i, value) in diagonal.iter().enumerate() {
            let vector = [v[i], v[2 + i]];
            let image = [2.0 * vector[0] + vector[1], vector[0] + 2.0 * vector[1]];
            assert!((image[0] - value * vector[0]).abs() < 1e-12);
            assert!((image[1] - value * vector[1]).abs() < 1e-12);
        }
    }

    /// **The banded Cholesky solves what a dense solve does**, on a random positive-definite
    /// matrix of bandwidth four.
    #[test]
    #[allow(
        clippy::needless_range_loop,
        reason = "fills dense[i][j] and dense[j][i] together"
    )]
    fn the_banded_solve_is_the_dense_one() {
        let (size, width) = (12, 4);
        let mut band = SymmetricBand::zeros(size, width);
        let mut dense = vec![vec![0.0; size]; size];
        let mut state = 7_u64;
        let mut uniform = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        for i in 0..size {
            for j in i.saturating_sub(width)..=i {
                let value = if i == j {
                    10.0 + uniform()
                } else {
                    uniform() - 0.5
                };
                band.add(i, j, value);
                dense[i][j] = value;
                dense[j][i] = value;
            }
        }
        let rhs: Vec<f64> = (0..size).map(|i| i as f64 - 3.0).collect();
        let mut solved = rhs.clone();
        band.cholesky()
            .expect("positive definite")
            .solve(&mut solved);
        for (row, expected) in dense.iter().zip(&rhs) {
            let product: f64 = row.iter().zip(&solved).map(|(a, x)| a * x).sum();
            assert!(
                (product - expected).abs() < 1e-10,
                "{product} against {expected}"
            );
        }
    }
    /// xorshift64 on `[0, 1)`, for the drawn matrices below.
    fn draws(seed: u64) -> impl FnMut() -> f64 {
        let mut state = seed;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    /// `X Xᵀ` for an `n × columns` matrix `X` whose first few columns are scaled up, so the
    /// leading eigenvalues stand apart the way a structured cohort's do.
    fn drawn_similarity(n: usize, columns: usize, seed: u64) -> Vec<f64> {
        let mut draw = draws(seed);
        let x: Vec<f64> = (0..n * columns)
            .map(|k| {
                let weight = match k % columns {
                    c if c < 6 => 6.0 - c as f64,
                    _ => 0.5,
                };
                weight * (draw() - 0.5)
            })
            .collect();
        let mut out = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                out[i * n + j] = (0..columns)
                    .map(|c| x[i * columns + c] * x[j * columns + c])
                    .sum();
            }
        }
        out
    }

    /// The `wanted` leading eigenpairs by the full Jacobi solve, laid out as
    /// [`leading_eigenpairs`] lays them out.
    fn by_jacobi(matrix: &[f64], n: usize, wanted: usize) -> (Vec<f64>, Vec<f64>) {
        let (diagonal, v) = jacobi_rotations(matrix, n, 1e-18, 1e-15);
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| diagonal[j].total_cmp(&diagonal[i]));
        let values = order[..wanted].iter().map(|&i| diagonal[i]).collect();
        let vectors = (0..n)
            .flat_map(|s| order[..wanted].iter().map(move |&i| (s, i)))
            .map(|(s, i)| v[s * n + i])
            .collect();
        (values, vectors)
    }

    /// `P = V Vᵀ`, the projector onto the span of `width` orthonormal columns.
    fn projector(vectors: &[f64], n: usize, width: usize) -> Vec<f64> {
        let mut out = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                out[i * n + j] = (0..width)
                    .map(|c| vectors[i * width + c] * vectors[j * width + c])
                    .sum();
            }
        }
        out
    }

    /// `H D H` for the Householder reflection `H = I − 2 u uᵀ / ‖u‖²` of a drawn `u`: a symmetric
    /// matrix with exactly the eigenvalues `d`, along the columns of `H`.
    fn with_eigenvalues(d: &[f64], seed: u64) -> (Vec<f64>, Vec<f64>) {
        let n = d.len();
        let mut draw = draws(seed);
        let u: Vec<f64> = (0..n).map(|_| draw() - 0.5).collect();
        let norm2: f64 = u.iter().map(|x| x * x).sum();
        let h: Vec<f64> = (0..n * n)
            .map(|k| f64::from(u8::from(k / n == k % n)) - 2.0 * u[k / n] * u[k % n] / norm2)
            .collect();
        let mut out = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                out[i * n + j] = (0..n).map(|k| h[i * n + k] * d[k] * h[j * n + k]).sum();
            }
        }
        (out, h)
    }

    /// **The Krylov method agrees with the full Jacobi solve to 10⁻⁹** on drawn matrices of
    /// three sizes: the eigenvalues, relative to the largest, and every coordinate of every
    /// vector once each vector's sign is matched.
    #[test]
    fn the_leading_eigenpairs_are_the_full_solves() {
        for (n, seed) in [(80, 0x11), (150, 0x22), (300, 0x33)] {
            let matrix = drawn_similarity(n, 2 * n, seed);
            let wanted = 4;
            let pairs = leading_eigenpairs(
                &matrix,
                n,
                wanted,
                KrylovShape {
                    block: 8,
                    depth: 4,
                    kept: 16,
                },
            );
            assert!(pairs.converged, "{n}: did not converge");
            let (values, vectors) = by_jacobi(&matrix, n, wanted);
            for i in 0..wanted {
                assert!(
                    (pairs.values[i] - values[i]).abs() < 1e-9 * values[0],
                    "{n}: eigenvalue {i}: {} against {}",
                    pairs.values[i],
                    values[i]
                );
                let dot: f64 = (0..n)
                    .map(|s| pairs.vectors[s * wanted + i] * vectors[s * wanted + i])
                    .sum();
                for s in 0..n {
                    let gap = (pairs.vectors[s * wanted + i]
                        - dot.signum() * vectors[s * wanted + i])
                        .abs();
                    assert!(gap < 1e-9, "{n}: vector {i}, entry {s} differs by {gap}");
                }
            }
        }
    }

    /// **Repeated eigenvalues.** Two equal leading eigenvalues come back as a basis of their
    /// plane; asking for one of the two returns a vector in that plane; asking for one more than
    /// a tie at the edge returns the whole tie's span.
    #[test]
    fn repeated_eigenvalues_come_back_as_their_eigenspace() {
        let mut d = vec![9.0, 9.0, 4.0, 4.0, 2.0];
        d.extend((0..25).map(|k| 1.0 / (k + 2) as f64));
        let n = d.len();
        let (matrix, h) = with_eigenvalues(&d, 0x44);
        // The eigenvectors of 9 are the first two columns of `h`.
        let plane: Vec<f64> = (0..n).flat_map(|s| [h[s * n], h[s * n + 1]]).collect();
        let plane_projector = projector(&plane, n, 2);
        for wanted in [1, 2] {
            let pairs = leading_eigenpairs(
                &matrix,
                n,
                wanted,
                KrylovShape {
                    block: 4,
                    depth: 3,
                    kept: 8,
                },
            );
            for value in &pairs.values {
                assert!((value - 9.0).abs() < 1e-10, "{wanted}: eigenvalue {value}");
            }
            // Every vector returned lies in the plane: projecting it changes nothing.
            for c in 0..wanted {
                for i in 0..n {
                    let projected: f64 = (0..n)
                        .map(|j| plane_projector[i * n + j] * pairs.vectors[j * wanted + c])
                        .sum();
                    assert!((projected - pairs.vectors[i * wanted + c]).abs() < 1e-9);
                }
            }
        }
        let pairs = leading_eigenpairs(
            &matrix,
            n,
            4,
            KrylovShape {
                block: 4,
                depth: 3,
                kept: 8,
            },
        );
        let four: Vec<f64> = (0..n)
            .flat_map(|s| (0..4).map(move |c| (s, c)))
            .map(|(s, c)| h[s * n + c])
            .collect();
        for (a, b) in projector(&pairs.vectors, n, 4)
            .iter()
            .zip(&projector(&four, n, 4))
        {
            assert!((a - b).abs() < 1e-9);
        }
    }

    /// **A matrix of rank below the block, and the zero matrix**, end in a few rounds with
    /// orthonormal vectors rather than dividing by zero.
    #[test]
    fn a_matrix_of_low_rank_or_zero_is_solved() {
        let n = 20;
        let v: Vec<f64> = (0..n).map(|s| 1.0 + s as f64 / 10.0).collect();
        let norm2: f64 = v.iter().map(|x| x * x).sum();
        let rank_one: Vec<f64> = (0..n * n).map(|k| v[k / n] * v[k % n]).collect();
        let pairs = leading_eigenpairs(
            &rank_one,
            n,
            3,
            KrylovShape {
                block: 4,
                depth: 2,
                kept: 8,
            },
        );
        assert!(
            pairs.restarts < 5,
            "rank one took {} restarts",
            pairs.restarts
        );
        assert!((pairs.values[0] - norm2).abs() < 1e-10 * norm2);
        assert!(pairs.values[1].abs() < 1e-10 * norm2 && pairs.values[2].abs() < 1e-10 * norm2);
        let along: f64 = (0..n)
            .map(|s| pairs.vectors[s * 3] * v[s])
            .sum::<f64>()
            .abs();
        assert!((along - norm2.sqrt()).abs() < 1e-10 * norm2.sqrt());

        let zero = vec![0.0; n * n];
        let pairs = leading_eigenpairs(
            &zero,
            n,
            3,
            KrylovShape {
                block: 4,
                depth: 2,
                kept: 8,
            },
        );
        assert_eq!(pairs.restarts, 1);
        assert_eq!(pairs.values, vec![0.0; 3]);
        for a in 0..3 {
            for b in 0..3 {
                let dot: f64 = (0..n)
                    .map(|s| pairs.vectors[s * 3 + a] * pairs.vectors[s * 3 + b])
                    .sum();
                assert!((dot - f64::from(u8::from(a == b))).abs() < 1e-12);
            }
        }
    }

    /// **The same bits at one thread and at four.**
    #[test]
    fn the_leading_eigenpairs_are_the_same_at_any_thread_count() {
        let n = 200;
        let matrix = drawn_similarity(n, 150, 0x55);
        let at = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("a thread pool")
                .install(|| {
                    leading_eigenpairs(
                        &matrix,
                        n,
                        4,
                        KrylovShape {
                            block: 8,
                            depth: 4,
                            kept: 16,
                        },
                    )
                })
        };
        let (one, four) = (at(1), at(4));
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(one.restarts, four.restarts);
        assert_eq!(bits(&one.values), bits(&four.values));
        assert_eq!(bits(&one.vectors), bits(&four.vectors));
    }

    /// **A shape whose first restart cannot yield the vectors it keeps is refused by name.** With
    /// one block of eight and sixteen kept, the first restart's basis has eight columns; until
    /// 2026-11-30 the assertion let it through and the solve panicked slicing sixteen Ritz vectors
    /// out of eight.
    #[test]
    #[should_panic(expected = "a Krylov basis needs")]
    fn a_first_restart_narrower_than_the_kept_vectors_is_refused() {
        let n = 30;
        let matrix = drawn_similarity(n, n, 0x66);
        leading_eigenpairs(
            &matrix,
            n,
            4,
            KrylovShape {
                block: 8,
                depth: 1,
                kept: 16,
            },
        );
    }
}
