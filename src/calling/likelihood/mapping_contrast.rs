//! **Reads of a minority allele that map far worse than the sample's other reads at the same
//! locus** — the chance each such read came from another copy of the sequence, for the SNP/indel
//! row's mismapping term.
//!
//! # The defect this answers
//!
//! At a homozygous site in duplicated or low-mappability sequence, a few reads from another copy
//! of the sequence (a paralog) often map here and show the reference base. On HG002 at 30x the
//! typical such site has 13 variant reads at mapping quality 63–70 and 3 reference reads at 24–32
//! (`doc/devel/reports/dv_gap_snp_breakdown_2026-12-05.md` §4.2). The read model already charges a
//! read's mapping quality, but as an error probability: a reference read at mapping quality 28 is
//! wrong with probability 1.6 in 1,000, so under `1/1` each of the three costs about 7.5 natural-log
//! units and the three together outweigh the heterozygote's 16 coin flips. pvc called such sites
//! `0/1` 2,342 times genome-wide, DeepVariant 946.
//!
//! **The aligner's mapping quality is the chance the read is misplaced if the reference holds
//! every copy of the sequence.** Where the individual carries a copy the reference lacks, or a
//! copy that differs from the reference's, the aligner is overconfident; but it is overconfident
//! for this locus's reads alone, and the sample's other reads at the same locus show what a read
//! that truly belongs here maps at.
//!
//! **The read-misplacement term (fix 1, `crate::read::misplacement`) does not reach these reads.**
//! It raises a read's error from its unexplained mismatches, and the reference reads at these
//! sites carry none (a median of 0–1 each): with no mismatch, a read at mapping quality 24 keeps
//! odds of `10^(−2.4) + 10⁻⁴`, and its charge barely moves. Nor can that term see the contrast
//! used here: it scores one read against its columns' base calls as the walk releases it, and the
//! reads have not yet been sorted onto alleles. The two compose: fix 1's larger error enters
//! `own(read | g)` below, and this term's `m` sits beside it.
//!
//! **Absolute mapping quality, as the aligner states it, is not the discriminator.** The
//! 2026-12-03 analysis found that trusting it more or less changes nothing, because in segmental
//! duplications it is too confident for every read alike (`tmp/dv_gap/genome/REPORT.md`). What
//! separates the homozygotes is **relative**: inside one sample at one site, the reference reads
//! map far worse than the variant reads. Among pvc's genome-wide heterozygous calls whose
//! reference reads are 30 in 100 or fewer and map 15 or more units worse, 810 are truth
//! homozygotes and 59 true heterozygotes. The aligner's number below serves only as the prior
//! that the contrast updates.
//!
//! # The model
//!
//! A read either belongs to this locus or was placed here from elsewhere. Its mapping quality `q`
//! is evidence between the two:
//!
//! ```text
//! P(read, q | g) = (1 − π) · own(read | g) · f_L(q)  +  π · U(read) · f_M(q)
//! ```
//!
//! - `π` is the prior chance the read is from elsewhere: the aligner's own claim, `10^(−q/10)`.
//! - `f_L` is how mapping quality is spread among reads that belong here: a normal distribution
//!   centred on the mean of the sample's **most-read allele** at this locus, with that allele's
//!   own spread or [`LOCUS_SPREAD_FLOOR`], whichever is larger.
//! - `f_M` is how it is spread among reads placed here from elsewhere: anything from 0 to 60,
//!   uniformly ([`MAPQ_VALUES`]).
//! - `U(read)` is what a read from elsewhere shows. It does not depend on the genotype, and the
//!   value that makes the read's own allele fully explained, 1, is taken.
//!
//! Dividing through by `f_L(q)`, which is the same for every genotype, leaves the row's own
//! mixture with one extra component:
//!
//! ```text
//! (1 − m) · own(read | g)  +  m,       m = π·LR / (1 − π + π·LR),   LR = f_M(q) / f_L(q)
//! ```
//!
//! `m` is what this module computes, one per allele of the sample: every complete observation of an
//! allele gets the same.
//!
//! # When it is zero
//!
//! - **The read is of the most-read allele.** That allele's reads define what belonging here
//!   looks like, so they cannot be outliers from it. A sample whose top allele is tied has no
//!   such reference and every `m` is zero: at three reads a position, one variant read and one
//!   reference read discount nothing.
//! - **The likelihood ratio is 1 or less.** Then the read's mapping quality is at least as likely
//!   among reads that belong here as among reads from elsewhere, and the aligner's claim, which
//!   the read's error probability already carries (spec `read_likelihoods.md` §3.1), is left as
//!   it is. At the floor's spread of 10 this is a deficit of about 13 mapping-quality units below
//!   the top allele's mean.
//!
//! Where every `m` is zero the row is the formula without this term, bit for bit: `(1 − 0)·x + 0`
//! is `x` in floating point.
//!
//! # What it reads, and why that satisfies the aggregation contract
//!
//! An observation carries the sum and the sum of squares of its reads' mapping qualities, not
//! each read's. An allele's reads are scored at their **mean** mapping quality, so pooling its reads
//! stays the same arithmetic as before (spec §2.3). The normal distribution's own likelihood needs
//! only the mean and the spread, which the two sums give.
//!
//! **Both means are over all the sample's read groups** (amended 2027-01-02). Which copy of the
//! sequence a read came from is a question about the locus and the sample, not about the lane. Until
//! then the other alleles were averaged within each read group, so dividing a sample's reads into
//! more read groups could leave its worst-mapped read alone in one. The share grows much faster than
//! the deficit, so that read was nearly ignored: 3 reads at 70, 31 and 27 beside 6 at 67 have shares of
//! 0, 0.17 and 0.7 one by one, and 0.0004 at their mean
//! (`doc/devel/reports/reviews/sample_over_several_read_groups_2027-01-02.md` §5, §6).
//!
//! # The range
//!
//! - **One sample or thousands**: the comparison is inside one sample at one locus. It reads no
//!   cohort quantity, so it is the same at one sample as at a thousand, and costs one pass over a
//!   sample's observations.
//! - **Three reads a position**: a tie between the top two alleles discounts nothing. Two variant
//!   reads at 60 against one reference read at 25 give the reference read `m` ≈ 0.37, which
//!   moves the evidence from about 4.8 natural-log units for `0/1` to about 0.8 for `1/1`: the
//!   prior, not the reads, decides such a site.
//! - **Hundreds of reads**: the top allele's spread is measured rather than floored, and the
//!   comparison is per allele, so a few low-quality reads among many good ones of the same
//!   allele are not singled out — they are pooled into that allele's mean.

use super::GenericObservation;
use crate::float;

/// The smallest spread, in mapping-quality units, that the reads belonging to a locus are
/// assumed to have. **It is needed because aligners cap mapping quality** — BWA at 60 — so a
/// locus's reads very often all report the same value and their measured spread is zero, which
/// would make every read a little below the cap an outlier.
pub const LOCUS_SPREAD_FLOOR: f64 = 10.0;

/// The number of mapping-quality values a read placed here from elsewhere is spread over, 0 to 60.
pub const MAPQ_VALUES: f64 = 61.0;

/// Fill `out` — one entry per observation in `supported`, cleared first — with each complete
/// observation's chance of having come from elsewhere, `m` in the module's formula.
pub fn fill_mismapped_shares(supported: &[GenericObservation], out: &mut Vec<f64>) {
    out.clear();
    out.resize(supported.len(), 0.0);
    // **The most-read allele, pooled over read groups.** Observations arrive ascending on
    // `(allele, read group)`, but nothing below relies on it: an allele is summed wherever its
    // rows are, which costs one pass per distinct allele and a sample shows few.
    let mut top: Option<(u16, u64, u64, u128)> = None; // (allele, reads, Σ q, Σ q²)
    let mut tied = false;
    for (at, observation) in supported.iter().enumerate() {
        let allele = observation.allele.get();
        if supported[..at].iter().any(|o| o.allele.get() == allele) {
            continue;
        }
        let (reads, sum, sum_sq) = supported[at..]
            .iter()
            .filter(|o| o.allele.get() == allele)
            .fold((0_u64, 0_u64, 0_u128), |(n, s, s2), o| {
                (
                    n + u64::from(o.num_reads),
                    s + u64::from(o.mapq_sum),
                    s2 + u128::from(o.mapq_sum_sq),
                )
            });
        match top {
            Some((_, top_reads, _, _)) if reads < top_reads => {}
            Some((_, top_reads, _, _)) if reads == top_reads => tied = true,
            _ => {
                top = Some((allele, reads, sum, sum_sq));
                tied = false;
            }
        }
    }
    let Some((top_allele, reads, sum, sum_sq)) = top else {
        return;
    };
    if tied || reads == 0 {
        return;
    }
    let reads_f = reads as f64;
    let locus_mean = sum as f64 / reads_f;
    let measured_variance = if reads >= 2 {
        ((sum_sq as f64 - (sum as f64) * locus_mean) / (reads_f - 1.0)).max(0.0)
    } else {
        0.0
    };
    let spread = measured_variance.sqrt().max(LOCUS_SPREAD_FLOOR);
    // ln f_M − ln of the normal density's constant: the ratio at zero deficit, in logs.
    let ln_ratio_at_zero_deficit =
        float::ln(spread * (2.0 * std::f64::consts::PI).sqrt()) - float::ln(MAPQ_VALUES);

    // **Each other allele's reads are judged at their mean over the sample's read groups**, as the
    // top allele's are, so the answer does not depend on how the reads were divided into read
    // groups. An allele's observations usually follow one another: its share is worked out once.
    let mut judged: Option<(u16, f64)> = None;
    for (slot, observation) in out.iter_mut().zip(supported) {
        let allele = observation.allele.get();
        if allele == top_allele || observation.num_reads == 0 {
            continue;
        }
        let share = match judged {
            Some((of, share)) if of == allele => share,
            _ => {
                let (reads, sum) = supported
                    .iter()
                    .filter(|o| o.allele.get() == allele)
                    .fold((0_u64, 0_u64), |(n, s), o| {
                        (n + u64::from(o.num_reads), s + u64::from(o.mapq_sum))
                    });
                let mean = sum as f64 / reads as f64;
                share_at(mean, locus_mean, spread, ln_ratio_at_zero_deficit)
            }
        };
        judged = Some((allele, share));
        *slot = share;
    }
}

/// `m` for reads of mean mapping quality `mean`, where the sample's most-read allele has mean
/// `locus_mean` and spread `spread` (the module's formula).
fn share_at(mean: f64, locus_mean: f64, spread: f64, ln_ratio_at_zero_deficit: f64) -> f64 {
    let deficit = locus_mean - mean;
    if deficit <= 0.0 {
        return 0.0;
    }
    let ln_ratio = ln_ratio_at_zero_deficit + deficit * deficit / (2.0 * spread * spread);
    if ln_ratio <= 0.0 {
        return 0.0;
    }
    let prior = float::powf(10.0, -mean / 10.0).min(1.0);
    let weighted = prior * float::exp(ln_ratio);
    if weighted.is_finite() {
        weighted / (1.0 - prior + weighted)
    } else {
        1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{AlleleId, ReadGroupId};

    fn observation(allele: u16, read_group: u32, mapqs: &[u32]) -> GenericObservation {
        GenericObservation {
            source_row: crate::calling::likelihood::GenericObservation::NO_SOURCE_ROW,
            misplacement: crate::types::MisplacementSums::NONE,
            allele: AlleleId(allele),
            read_group: ReadGroupId(read_group),
            num_reads: mapqs.len() as u32,
            q_sum: -7.0 * mapqs.len() as f64,
            forward_reads: 0.0,
            placed_left_reads: 0.0,
            low_quality_reads: 0,
            fragments: mapqs.len() as u32,
            mapq_sum: mapqs.iter().sum(),
            mapq_sum_sq: mapqs.iter().map(|q| u64::from(q * q)).sum(),
        }
    }

    fn shares(rows: &[GenericObservation]) -> Vec<f64> {
        let mut out = Vec::new();
        fill_mismapped_shares(rows, &mut out);
        out
    }

    /// The defect's own shape: 13 variant reads at 65 and 3 reference reads at 28. The reference
    /// reads come out as more likely from elsewhere than a third, the variant reads untouched.
    #[test]
    fn a_minority_far_below_the_majority_is_discounted() {
        let rows = [observation(0, 0, &[28; 3]), observation(1, 0, &[65; 13])];
        let m = shares(&rows);
        assert_eq!(m[1], 0.0);
        // π = 10^-2.8, LR = exp(37²/200) · 10·√(2π) / 61 ≈ 397, so m = π·LR / (1 − π + π·LR).
        let prior = float::powf(10.0, -2.8);
        let ratio =
            float::exp(37.0_f64 * 37.0 / 200.0) * 10.0 * (2.0 * std::f64::consts::PI).sqrt() / 61.0;
        let expected = prior * ratio / (1.0 - prior + prior * ratio);
        assert!(
            (m[0] - expected).abs() < 1e-12,
            "{} against {expected}",
            m[0]
        );
        assert!(m[0] > 0.3 && m[0] < 0.5, "{}", m[0]);
    }

    /// Reads that map as well as the majority are never discounted, which is what keeps a true
    /// heterozygote's row exactly what it was.
    #[test]
    fn a_minority_mapping_as_well_as_the_majority_is_left_alone() {
        let rows = [observation(0, 0, &[60; 4]), observation(1, 0, &[60; 12])];
        assert_eq!(shares(&rows), vec![0.0, 0.0]);
        // 12 units below: inside the floor's spread, so the ratio is below one.
        let rows = [observation(0, 0, &[48; 4]), observation(1, 0, &[60; 12])];
        assert_eq!(shares(&rows), vec![0.0, 0.0]);
    }

    /// A tie for the most-read allele leaves no reference to measure against: one read each at
    /// three reads a position discounts nothing, however the two map.
    #[test]
    fn a_tie_for_the_top_allele_discounts_nothing() {
        let rows = [observation(0, 0, &[20]), observation(1, 0, &[60])];
        assert_eq!(shares(&rows), vec![0.0, 0.0]);
    }

    /// The majority is never discounted, even when the minority maps far better: a few reads
    /// cannot declare many reads misplaced.
    #[test]
    fn the_majority_is_never_discounted() {
        let rows = [observation(0, 0, &[25; 10]), observation(1, 0, &[60; 2])];
        assert_eq!(shares(&rows), vec![0.0, 0.0]);
    }

    /// The top allele is the one with most reads over every read group, not the largest single
    /// observation.
    #[test]
    fn the_top_allele_is_pooled_over_read_groups() {
        let rows = [
            observation(0, 0, &[25; 5]),
            observation(1, 0, &[65; 3]),
            observation(1, 1, &[65; 3]),
        ];
        let m = shares(&rows);
        assert!(m[0] > 0.0);
        assert_eq!((m[1], m[2]), (0.0, 0.0));
    }

    /// A widely spread majority widens what belonging here looks like, so the same deficit
    /// counts for less.
    #[test]
    fn a_spread_majority_discounts_less_than_a_tight_one() {
        let tight = [observation(0, 0, &[30; 3]), observation(1, 0, &[60; 12])];
        let spread = [
            observation(0, 0, &[30; 3]),
            observation(1, 0, &[30, 40, 50, 60, 60, 60, 60, 60, 60, 70, 80, 90]),
        ];
        assert!(shares(&spread)[0] < shares(&tight)[0]);
    }

    /// A read at mapping quality 0 is, by the aligner's own account, as likely elsewhere as here;
    /// with a deficit behind it the share is one and the read drops out of every genotype alike.
    #[test]
    fn a_read_at_mapping_quality_zero_below_a_good_majority_drops_out() {
        let rows = [observation(0, 0, &[0]), observation(1, 0, &[60; 10])];
        assert_eq!(shares(&rows)[0], 1.0);
    }
    /// **How the sample's reads are divided into read groups does not change what they are worth.**
    /// A true heterozygote of HG002 (chr2:801474): 6 reference reads at 67 and 3 alternative reads
    /// at 70, 31 and 27. With each alternative read in a read group of its own, the one at 27 was
    /// taken as misplaced with chance 0.7, and the site was called `0/0`.
    #[test]
    fn a_minority_over_several_read_groups_is_judged_at_its_mean_over_them() {
        let one = shares(&[
            observation(0, 0, &[67; 6]),
            observation(1, 0, &[70, 31, 27]),
        ]);
        let several = shares(&[
            observation(0, 0, &[67; 2]),
            observation(0, 1, &[67; 3]),
            observation(0, 3, &[67; 1]),
            observation(1, 0, &[70]),
            observation(1, 1, &[31]),
            observation(1, 2, &[27]),
        ]);
        assert!(one[1] > 0.0 && one[1] < 1e-3, "{}", one[1]);
        assert_eq!(several, vec![0.0, 0.0, 0.0, one[1], one[1], one[1]]);
    }
}
