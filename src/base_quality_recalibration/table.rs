//! **From a read group's tally to its recalibration table** (spec §3.3).
//!
//! The table gives, for every stated quality, the error the walk charges a base of that quality,
//! as a natural log. It is the stated error times a ratio measured on the read group's own bases:
//! the mismatches counted, divided by the mismatches the stated qualities predict.
//!
//! For each read group:
//!
//! 1. A sample averaging fewer than [`MIN_MEAN_DEPTH`] reads a position keeps its stated
//!    qualities: the table is the identity.
//! 2. So does a read group with fewer than [`MIN_GROUP_MISMATCHES`] counted mismatches.
//! 3. Otherwise adjacent stated qualities are grouped, from the highest down, until each group has
//!    at least 100 counted mismatches; a remainder at the low end joins the group above it. Each
//!    group's ratio multiplies the stated errors of its qualities. A quality with no counted bases
//!    takes the ratio of the nearest quality that has some. With tomato's five quality values each
//!    group is one quality; with forty values, grouping keeps a rare quality from being set by a
//!    few counts.
//! 4. The errors are made non-increasing in quality: each becomes the largest error of any quality
//!    at or above it. Some places in the walk take the lowest quality over several bases and convert
//!    that one; the lowest quality must then give the largest error.
//! 5. Quality 0 keeps error 1. The walk sets a quality to 0 to charge a base nothing, and the table
//!    leaves that alone.
//! 6. No error is raised above [`MAX_RECALIBRATED_ERROR`] (¾); where the ratio would, the error is
//!    ¾, or the stated error if that is higher. So an identity table leaves every quality exactly as
//!    stated.

use super::position::SampleTally;
use super::{MAX_RECALIBRATED_ERROR, MIN_GROUP_MISMATCHES, MIN_MEAN_DEPTH, QUALITY_SLOTS};
use crate::float;
use crate::read::prepared_read::phred_to_ln_perr;
use crate::types::ReadGroupId;

/// One read group's counts from the first pass: for each stated quality, the counted bases and how
/// many of them differ from the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QualityTally {
    /// Counted bases at each stated quality.
    pub counted_bases: [u64; QUALITY_SLOTS],
    /// Of those, the bases that differ from the reference.
    pub mismatches: [u64; QUALITY_SLOTS],
}

impl Default for QualityTally {
    fn default() -> Self {
        Self {
            counted_bases: [0; QUALITY_SLOTS],
            mismatches: [0; QUALITY_SLOTS],
        }
    }
}

impl QualityTally {
    /// Count one base of stated quality `quality`, a mismatch or not.
    pub fn add(&mut self, quality: u8, is_mismatch: bool) {
        self.counted_bases[usize::from(quality)] += 1;
        if is_mismatch {
            self.mismatches[usize::from(quality)] += 1;
        }
    }

    /// Counted bases over every quality above 0. Quality 0 is the walk's mark for a base it
    /// charges nothing; its error is never recalibrated, so its bases do not enter the table.
    #[must_use]
    pub fn total_counted_bases(&self) -> u64 {
        self.counted_bases[1..].iter().sum()
    }

    /// Mismatches over every quality above 0 (see [`total_counted_bases`](Self::total_counted_bases)).
    #[must_use]
    pub fn total_mismatches(&self) -> u64 {
        self.mismatches[1..].iter().sum()
    }
}

/// For every stated quality, the natural log of the error the walk charges a base of that quality.
#[derive(Debug, Clone, PartialEq)]
pub struct RecalibrationTable {
    ln_errors: [f64; QUALITY_SLOTS],
}

impl RecalibrationTable {
    /// The table that charges every quality its stated error: exactly what
    /// [`phred_to_ln_perr`] gives, bit for bit.
    #[must_use]
    pub fn identity() -> Self {
        let mut ln_errors = [0.0; QUALITY_SLOTS];
        for (quality, ln_error) in ln_errors.iter_mut().enumerate() {
            *ln_error = phred_to_ln_perr(quality as u8);
        }
        Self { ln_errors }
    }

    /// The natural log of the error charged to a base of stated quality `quality`.
    #[inline]
    #[must_use]
    pub fn ln_error(&self, quality: u8) -> f64 {
        self.ln_errors[usize::from(quality)]
    }
}

/// Why a read group keeps its stated qualities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StatedQualitiesKept {
    /// The sample averaged fewer than 15 reads a position over the first pass (its mean depth).
    ShallowSample { mean_depth: f64 },
    /// The read group had fewer than 100 counted mismatches (its count).
    TooFewMismatches { mismatches: u64 },
}

/// One read group's outcome: its table, the counts it came from, and, for an identity table, why.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadGroupRecalibration {
    pub read_group: ReadGroupId,
    pub counted_bases: u64,
    pub mismatches: u64,
    /// `None` when the table was measured; the reason when the stated qualities were kept.
    pub stated_qualities_kept: Option<StatedQualitiesKept>,
    pub table: RecalibrationTable,
}

/// Every read group's outcome from one sample's tally (see the module documentation), in the order
/// of `tally.read_groups`.
#[must_use]
pub fn recalibrate(tally: &SampleTally) -> Vec<ReadGroupRecalibration> {
    let mean_depth = tally.mean_depth();
    tally
        .read_groups
        .iter()
        .map(|(read_group, counts)| {
            let mismatches = counts.total_mismatches();
            let stated_qualities_kept = if mean_depth < MIN_MEAN_DEPTH {
                Some(StatedQualitiesKept::ShallowSample { mean_depth })
            } else if mismatches < MIN_GROUP_MISMATCHES {
                Some(StatedQualitiesKept::TooFewMismatches { mismatches })
            } else {
                None
            };
            let table = match stated_qualities_kept {
                Some(_) => RecalibrationTable::identity(),
                None => table_from_tally(counts),
            };
            ReadGroupRecalibration {
                read_group: *read_group,
                counted_bases: counts.total_counted_bases(),
                mismatches,
                stated_qualities_kept,
                table,
            }
        })
        .collect()
}

/// The stated error of quality `quality`, as a probability.
fn stated_error(quality: usize) -> f64 {
    float::exp(phred_to_ln_perr(quality as u8))
}

/// The table measured from one read group's counts: steps 3 to 6 of the module documentation.
/// The 15-read and 100-mismatch rules are [`recalibrate`]'s, which alone calls this; with fewer
/// than 100 mismatches here all qualities form one group, and with none the table is the identity
/// (a ratio of 0 would charge every base nothing).
fn table_from_tally(counts: &QualityTally) -> RecalibrationTable {
    if counts.total_mismatches() == 0 {
        return RecalibrationTable::identity();
    }
    let ratios = ratio_by_quality(counts);
    let mut errors = [1.0_f64; QUALITY_SLOTS];
    for quality in 1..QUALITY_SLOTS {
        errors[quality] = stated_error(quality) * ratios[quality];
    }
    // Step 4: non-increasing in quality.
    for quality in (1..QUALITY_SLOTS - 1).rev() {
        errors[quality] = errors[quality].max(errors[quality + 1]);
    }
    let mut ln_errors = [0.0_f64; QUALITY_SLOTS];
    for quality in 1..QUALITY_SLOTS {
        // Step 6: no error raised above ¾.
        let error = if errors[quality] > MAX_RECALIBRATED_ERROR {
            MAX_RECALIBRATED_ERROR.max(stated_error(quality))
        } else {
            errors[quality]
        };
        ln_errors[quality] = float::ln(error);
    }
    // Step 5: quality 0 keeps error 1, whose log is 0.
    ln_errors[0] = 0.0;
    RecalibrationTable { ln_errors }
}

/// Each quality's ratio of counted to predicted mismatches, from the grouping of step 3. Entry 0 is
/// unused. With no counted bases at all, every ratio is 1.
fn ratio_by_quality(counts: &QualityTally) -> [f64; QUALITY_SLOTS] {
    // The qualities with counted bases, highest first, cut into groups of at least 100 mismatches.
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut open: Vec<usize> = Vec::new();
    let mut open_mismatches = 0u64;
    for quality in (1..QUALITY_SLOTS).rev() {
        if counts.counted_bases[quality] == 0 {
            continue;
        }
        open.push(quality);
        open_mismatches += counts.mismatches[quality];
        if open_mismatches >= MIN_GROUP_MISMATCHES {
            groups.push(std::mem::take(&mut open));
            open_mismatches = 0;
        }
    }
    if !open.is_empty() {
        match groups.last_mut() {
            Some(above) => above.extend(open),
            None => groups.push(open),
        }
    }

    // Each observed quality's ratio.
    let mut observed_ratio = [None::<f64>; QUALITY_SLOTS];
    for group in &groups {
        let mismatches: u64 = group.iter().map(|&q| counts.mismatches[q]).sum();
        let predicted: f64 = group
            .iter()
            .map(|&q| counts.counted_bases[q] as f64 * stated_error(q))
            .sum();
        let ratio = mismatches as f64 / predicted;
        for &quality in group {
            observed_ratio[quality] = Some(ratio);
        }
    }

    // Every other quality takes the ratio of the nearest observed one; on a tie, the higher.
    let mut ratios = [1.0_f64; QUALITY_SLOTS];
    for (quality, ratio_slot) in ratios.iter_mut().enumerate().skip(1) {
        let nearest = (0..QUALITY_SLOTS).find_map(|distance| {
            let above = quality + distance;
            let below = quality.checked_sub(distance).filter(|&q| q >= 1);
            [Some(above).filter(|&q| q < QUALITY_SLOTS), below]
                .into_iter()
                .flatten()
                .find_map(|q| observed_ratio[q])
        });
        if let Some(ratio) = nearest {
            *ratio_slot = ratio;
        }
    }
    ratios
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tally with, at each `(quality, bases, mismatches)`, those counts.
    fn tally(entries: &[(u8, u64, u64)]) -> QualityTally {
        let mut counts = QualityTally::default();
        for &(quality, bases, mismatches) in entries {
            counts.counted_bases[usize::from(quality)] = bases;
            counts.mismatches[usize::from(quality)] = mismatches;
        }
        counts
    }

    fn error(table: &RecalibrationTable, quality: u8) -> f64 {
        float::exp(table.ln_error(quality))
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * a.abs().max(b.abs())
    }

    #[test]
    fn the_identity_table_is_the_stated_conversion_bit_for_bit() {
        let identity = RecalibrationTable::identity();
        for quality in 0..=255u8 {
            assert_eq!(
                identity.ln_error(quality).to_bits(),
                phred_to_ln_perr(quality).to_bits()
            );
        }
    }

    #[test]
    fn each_well_counted_quality_gets_its_own_measured_rate() {
        // Quality 30 (stated 1 in 1,000) seen wrong twice as often; quality 20 (1 in 100) 1.5 times.
        let counts = tally(&[(30, 200_000, 400), (20, 20_000, 300)]);
        let table = table_from_tally(&counts);
        assert!(close(error(&table, 30), 0.002));
        assert!(close(error(&table, 20), 0.015));
    }

    #[test]
    fn rare_qualities_are_grouped_until_each_group_has_100_mismatches() {
        // 60 mismatches at each of qualities 40 to 36. From the top: {40, 39} reaches 120,
        // {38, 37} reaches 120, and 36's 60 are a remainder that joins {38, 37}. Grouped from
        // the bottom instead, the groups would be {36, 37} and {38, 39, 40}.
        let counts = tally(&[
            (40, 600_000, 60),
            (39, 400_000, 60),
            (38, 100_000, 60),
            (37, 100_000, 60),
            (36, 100_000, 60),
        ]);
        let table = table_from_tally(&counts);
        let ratio_top = 120.0 / (600_000.0 * stated_error(40) + 400_000.0 * stated_error(39));
        assert!(close(error(&table, 40), stated_error(40) * ratio_top));
        assert!(close(error(&table, 39), stated_error(39) * ratio_top));
        let ratio_low =
            180.0 / (100_000.0 * (stated_error(38) + stated_error(37) + stated_error(36)));
        for quality in [38, 37, 36] {
            assert!(close(
                error(&table, quality),
                stated_error(usize::from(quality)) * ratio_low
            ));
        }
    }

    #[test]
    fn a_quality_with_no_bases_takes_the_ratio_of_the_nearest_one_that_has_some() {
        // Quality 30 measured at twice its stated rate, quality 10 at three times.
        let counts = tally(&[(30, 100_000, 200), (10, 1_000, 300)]);
        let table = table_from_tally(&counts);
        // Quality 41, above everything counted, and 25, nearer 30 than 10, take quality 30's
        // ratio; 12, nearer 10, takes quality 10's.
        assert!(close(error(&table, 41), 2.0 * stated_error(41)));
        assert!(close(error(&table, 25), 2.0 * stated_error(25)));
        assert!(close(error(&table, 12), 3.0 * stated_error(12)));
        // Quality 20 is 10 from each; a tie goes to the higher quality.
        assert!(close(error(&table, 20), 2.0 * stated_error(20)));
    }

    #[test]
    fn a_tally_without_mismatches_gives_the_identity_table() {
        let counts = tally(&[(30, 100_000, 0)]);
        assert_eq!(table_from_tally(&counts), RecalibrationTable::identity());
    }

    #[test]
    fn a_lower_quality_is_never_charged_less_than_a_higher_one() {
        // Quality 20 measured at half its stated rate would fall below quality 25 measured at four
        // times its own.
        let counts = tally(&[(25, 100_000, 1_265), (20, 100_000, 500)]);
        let table = table_from_tally(&counts);
        assert!(error(&table, 20) >= error(&table, 25));
        for quality in 1..255u8 {
            assert!(table.ln_error(quality) >= table.ln_error(quality + 1));
        }
    }

    #[test]
    fn quality_0_keeps_error_1() {
        let counts = tally(&[(0, 1_000, 900), (30, 100_000, 500)]);
        let table = table_from_tally(&counts);
        assert_eq!(table.ln_error(0), 0.0);
        // Quality 0's counts do not enter quality 30's ratio of 5.
        assert!(close(error(&table, 30), 5.0 * stated_error(30)));
    }

    #[test]
    fn no_error_is_raised_above_three_quarters() {
        // Ratio about 5: quality 3 (stated 0.5) would become 2.5, and quality 2 (stated 0.63) 3.2.
        let counts = tally(&[(3, 1_000, 2_500)]);
        let table = table_from_tally(&counts);
        assert!(close(error(&table, 3), 0.75));
        assert!(close(error(&table, 2), 0.75));
        // Quality 1 states 0.79, above ¾ already, and keeps it.
        assert!(close(error(&table, 1), stated_error(1)));
    }

    /// A sample tally of one read group with these counts and this mean depth.
    fn sample(counts: QualityTally, mean_depth: u64) -> SampleTally {
        SampleTally {
            read_groups: vec![(ReadGroupId(7), counts)],
            positions: 1_000,
            depth_sum: 1_000 * mean_depth,
            dropped_positions: 0,
        }
    }

    #[test]
    fn a_sample_below_15_reads_a_position_keeps_its_stated_qualities() {
        let outcome = recalibrate(&sample(tally(&[(30, 100_000, 500)]), 14));
        assert_eq!(
            outcome[0].stated_qualities_kept,
            Some(StatedQualitiesKept::ShallowSample { mean_depth: 14.0 })
        );
        assert_eq!(outcome[0].table, RecalibrationTable::identity());
    }

    #[test]
    fn a_read_group_with_fewer_than_100_mismatches_keeps_its_stated_qualities() {
        let outcome = recalibrate(&sample(tally(&[(30, 100_000, 99)]), 20));
        assert_eq!(
            outcome[0].stated_qualities_kept,
            Some(StatedQualitiesKept::TooFewMismatches { mismatches: 99 })
        );
        assert_eq!(outcome[0].table, RecalibrationTable::identity());
    }

    #[test]
    fn a_deep_well_counted_read_group_is_recalibrated() {
        let outcome = recalibrate(&sample(tally(&[(30, 100_000, 100)]), 15));
        assert_eq!(outcome[0].read_group, ReadGroupId(7));
        assert_eq!(outcome[0].stated_qualities_kept, None);
        assert_eq!(
            (outcome[0].counted_bases, outcome[0].mismatches),
            (100_000, 100)
        );
        assert!(close(error(&outcome[0].table, 30), 0.001));
    }
}
