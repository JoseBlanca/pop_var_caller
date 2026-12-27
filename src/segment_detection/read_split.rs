//! **How likely a sample's reads at one site are**, for every share of alternative copies that one
//! copy or a duplication can give.

use crate::float::{exp, ln};
use crate::genetics::lgamma;
use crate::paralog::DEFAULT_ALLELE_DISPERSION;

/// The share of a site's reads taken to be wrong: 1 in 100, whatever their base quality. The
/// summary holds no base quality (`segment_summary.md` §1), and inbred segments fitted with this
/// number were the ones fitted with the measured error rates (plan §2).
const MISREAD_SHARE: f64 = 0.01;

/// **The copies a sample can hold where it is duplicated**, all of them counted:
/// three when the extra copy
/// is on one chromosome, four when it is on both, six and eight for two and three extra copies on
/// both. The same as the hidden-duplication filter's. Eight stands for eight or more.
pub(super) const COPIES_WHEN_DUPLICATED: [u8; COPY_NUMBERS] = [3, 4, 6, 8];
/// How many there are.
pub(super) const COPY_NUMBERS: usize = 4;

/// **The share of a site's reads that are another copy's where only some of its reads are placed**,
/// in twenty-fourths: a sixth, a quarter, a third and a half, each as likely. A half is what one
/// whole extra copy on both chromosomes gives, and at a single site it is also a heterozygote's.
pub(super) const PATCH_READ_SHARES: [usize; PATCH_SHARES] = [4, 6, 8, 12];

/// How many there are.
pub(super) const PATCH_SHARES: usize = 4;

/// Reads of an allele above this are scaled down, keeping their share, so that the table below is
/// finite. A share is known well enough from 127 reads.
const MOST_READS: u32 = 127;

/// **The likelihood of one read count under every arrangement of copies**, each relative to the
/// most likely share of alternative copies, so that none underflows.
#[derive(Debug, Clone, Copy)]
pub(super) struct ReadLikelihood {
    /// With one copy: by how many of the two chromosomes carry the alternative allele.
    pub one_copy: [f32; 3],
    /// Duplicated: by copy number, by whether the extra copies carry the alternative allele (0 no,
    /// 1 yes), and by how many of the reference copy's two chromosomes do.
    ///
    /// With two or three extra copies on a chromosome, "yes" means at least one of
    /// them, each number being as likely.
    pub duplicated: [[[f32; 3]; 2]; COPY_NUMBERS],
    /// The same where **the extra copies are too different for all their reads to be placed here**:
    /// "yes" then means any share of the reads up to all the extra copies', in twenty-fourths, each
    /// as likely. A repeat family's distant copies look like this: in a stretch of the tomato that
    /// 42 of 63 accessions have at 2.6 to 3.2 times the depth, half of the sites where the copies
    /// differ show the alternative in fewer than one read in six.
    pub duplicated_in_part: [[[f32; 3]; 2]; COPY_NUMBERS],
    /// With some of another copy's reads placed here: by whether that copy carries the alternative
    /// allele, and by how many of the one copy's two chromosomes do. The mean over
    /// [`PATCH_READ_SHARES`], and at each.
    pub patch: [[f32; 3]; 2],
    pub patch_at: [[[f32; 3]; 2]; PATCH_SHARES],
}

/// [`ReadLikelihood`] for every pair of counts.
#[derive(Debug)]
pub(super) struct ReadLikelihoodTable {
    rows: Vec<ReadLikelihood>,
}

/// Reference and alternative reads, scaled to fit a byte each.
#[must_use]
pub(super) fn capped_reads(reference: f64, alternative: f64) -> [u8; 2] {
    let most = f64::from(MOST_READS);
    let scale = (most / reference.max(alternative)).min(1.0);
    [
        (reference * scale).round() as u8,
        (alternative * scale).round() as u8,
    ]
}

/// The logarithm of the beta-binomial probability of the counts, without the binomial
/// coefficient, at a share of alternative copies.
fn ln_likelihood_at(copies_share: f64, reference: f64, alternative: f64) -> f64 {
    let read_share = MISREAD_SHARE + copies_share * (1.0 - 2.0 * MISREAD_SHARE);
    let total = (1.0 - DEFAULT_ALLELE_DISPERSION) / DEFAULT_ALLELE_DISPERSION;
    let (a, b) = (read_share * total, (1.0 - read_share) * total);
    lgamma(alternative + a) + lgamma(reference + b)
        - lgamma(reference + alternative + total)
        - lgamma(a)
        - lgamma(b)
        + lgamma(total)
}

fn likelihood_of(reference: u32, alternative: u32) -> ReadLikelihood {
    let (r, a) = (f64::from(reference), f64::from(alternative));
    // Every share is a whole number of twenty-fourths.
    let mut by_share = [0.0f64; 25];
    for (twenty_fourths, value) in by_share.iter_mut().enumerate() {
        *value = ln_likelihood_at(twenty_fourths as f64 / 24.0, r, a);
    }
    let top = by_share.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let by_share = by_share.map(|value| exp(value - top));
    let mut duplicated = [[[0.0f32; 3]; 2]; COPY_NUMBERS];
    let mut duplicated_in_part = duplicated;
    for ((copies, by_extra), in_part) in COPIES_WHEN_DUPLICATED
        .iter()
        .zip(&mut duplicated)
        .zip(&mut duplicated_in_part)
    {
        let unit = 24 / usize::from(*copies);
        let extra = usize::from(*copies) - 2;
        for chromosomes in 0..3 {
            by_extra[0][chromosomes] = by_share[chromosomes * unit] as f32;
            // Extra copies on both chromosomes come in pairs.
            let step = if extra == 1 { 1 } else { 2 };
            let numbers = extra / step;
            let sum: f64 = (1..=numbers)
                .map(|n| by_share[(chromosomes + n * step) * unit])
                .sum();
            by_extra[1][chromosomes] = (sum / numbers as f64) as f32;
            let own = chromosomes * unit;
            let any_share = &by_share[own + 1..=own + extra * unit];
            in_part[0][chromosomes] = by_extra[0][chromosomes];
            in_part[1][chromosomes] =
                (any_share.iter().sum::<f64>() / any_share.len() as f64) as f32;
        }
    }
    let patch_at = PATCH_READ_SHARES.map(|share| {
        std::array::from_fn(|extra| {
            std::array::from_fn(|chromosomes| {
                by_share[(24 - share) / 2 * chromosomes + share * extra] as f32
            })
        })
    });
    let patch = std::array::from_fn(|extra| {
        std::array::from_fn(|chromosomes| {
            let sum: f32 = patch_at
                .iter()
                .map(|at: &[[f32; 3]; 2]| at[extra][chromosomes])
                .sum();
            sum / PATCH_SHARES as f32
        })
    });
    ReadLikelihood {
        patch,
        patch_at,
        one_copy: [by_share[0] as f32, by_share[12] as f32, by_share[24] as f32],
        duplicated,
        duplicated_in_part,
    }
}

impl ReadLikelihoodTable {
    pub(super) fn new() -> Self {
        let side = MOST_READS + 1;
        Self {
            rows: (0..side * side)
                .map(|cell| likelihood_of(cell / side, cell % side))
                .collect(),
        }
    }

    #[inline]
    pub(super) fn of(&self, reads: [u8; 2]) -> &ReadLikelihood {
        &self.rows[usize::from(reads[0]) * (MOST_READS as usize + 1) + usize::from(reads[1])]
    }
}

/// **How many times likelier a heterozygote makes the reads than a reference homozygote does**,
/// and an alternative homozygote.
#[must_use]
pub(super) fn odds_against_reference(row: &ReadLikelihood) -> [f64; 2] {
    let reference = f64::from(row.one_copy[0]).max(1e-30);
    [
        f64::from(row.one_copy[1]) / reference,
        f64::from(row.one_copy[2]) / reference,
    ]
}

/// The chance, relative to a reference homozygote's, that `reads` reads of a site where half the
/// copies differ all show the reference.
#[must_use]
pub(super) fn chance_unseen(reads: f64) -> f64 {
    exp(reads * ln(0.5 / (1.0 - MISREAD_SHARE)))
}
