//! **Depth measured over the bases that have reads**, and what it says of the reads a base there are.
//!
//! A window's depth is its reads' bases over the bases that have any (`window_coverage`): a base that
//! cannot have reads then counts for nothing. With many reads that is the depth. With few, the bases left
//! without reads by chance are left out too, and the measure hardly grows with the copies: at one
//! read a base it is 1.58, and three copies in place of two make it 1.92, 1.22 times more and not 1.5.

use crate::float::{exp, exp_m1, powf};

/// The fewest reads a base that anything here is computed for.
pub(super) const FEWEST_READS: f64 = 0.02;

/// The mean depth of the bases with reads where there are `reads` a base, each placed at random.
pub(super) fn reads_a_base(reads: f64) -> f64 {
    reads / -exp_m1(-reads)
}

/// **The reads a base that make `covered_depth`**, the inverse of [`reads_a_base`]; none where no
/// two reads overlap.
pub(super) fn true_reads_a_base(covered_depth: f64) -> f64 {
    if covered_depth.is_nan() || covered_depth <= 1.0 {
        return if covered_depth.is_nan() {
            covered_depth
        } else {
            0.0
        };
    }
    // Newton's steps from above. The curve bends upwards, so none goes past the answer.
    let mut reads = covered_depth;
    for _ in 0..60 {
        let step = (reads_a_base(reads) - covered_depth) / slope(reads);
        reads -= step;
        if step.abs() < 1e-9 * covered_depth {
            break;
        }
    }
    reads.max(0.0)
}

/// How much [`reads_a_base`] grows with the reads.
fn slope(reads: f64) -> f64 {
    if reads < 1e-3 {
        return 0.5;
    }
    let none = exp(-reads);
    (1.0 - none - reads * none) / ((1.0 - none) * (1.0 - none))
}

/// **The variance of a window's depth over the bases with reads, over its mean squared**, from which
/// reads happen to fall there: `reads` a base, each of `span` bases, in a window of `window`.
///
/// Two bases closer than a read's span are covered by the same reads in part. The variances of the reads'
/// bases and of the bases with reads, and what the two share, are sums over pairs of bases; the depth
/// is one over the other, to first order.
pub(super) fn scatter_of_covered_depth(reads: f64, span: f64, window: f64) -> f64 {
    let reads = reads.max(FEWEST_READS);
    // Distances up to this part of a read.
    let far = (window / span).min(1.0);
    // Pairs of bases, those pairs by the share of the reads of one that reach the other, and by
    // e^(reads x (share - 2)).
    let pairs = 2.0 * span * (window * far - span * far * far / 2.0);
    let shared = 2.0
        * span
        * (window * (far - far * far / 2.0) - span * (far * far / 2.0 - far * far * far / 3.0));
    let (near, at_far) = (exp(-reads), exp(-reads * (1.0 + far)));
    let both_empty = 2.0
        * span
        * (window * (near - at_far) / reads
            - span * (near - at_far * (1.0 + reads * far)) / (reads * reads));
    let none = exp(-reads);
    let (bases, covered) = (reads * window, window * -exp_m1(-reads));
    let of_bases = reads * shared / (bases * bases);
    let together = reads * none * shared / (bases * covered);
    let of_covered = (both_empty - none * none * pairs) / (covered * covered);
    (of_bases - 2.0 * together + of_covered).max(0.0)
}

/// By how many parts in 100 [`reads_a_base`] grows when the reads grow by one in 100.
pub(super) fn growth(reads: f64) -> f64 {
    slope(reads) * reads / reads_a_base(reads)
}

/// **How far a value is from its mean, in standard deviations of the normal curve it would be on**, if it
/// follows a gamma: `over_mean` is the value over the mean, and `variance` its variance over the mean
/// squared. The cube root of a gamma is nearly normal (Wilson and Hilferty, 1931).
pub(super) fn gamma_score(over_mean: f64, variance: f64) -> f64 {
    let ninth = variance / 9.0;
    (powf(over_mean.max(0.0), 1.0 / 3.0) - (1.0 - ninth)) / ninth.sqrt()
}
