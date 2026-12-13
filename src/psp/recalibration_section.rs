//! **The header's record of the sample's base-quality recalibration**: what the first pass
//! measured for each read group and the table the walk then charged its reads by
//! (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4; psp format 1.4).
//!
//! The walk converts each base quality to an error when it writes a record, so a record holds
//! errors the table already set, and the table itself is gone unless the header keeps it. It is
//! kept so a run reading the file can say what was applied, and its report can print it.
//!
//! In the file:
//!
//! ```toml
//! [base-quality-recalibration]
//! mean-depth = 25.075
//! positions = 7999900
//! dropped-positions = 53374
//!
//! [[base-quality-recalibration.read-group]]
//! walk-local-id = 0
//! top-mapq = 60
//! fragment-bound = 812
//! fragment-bound-measured = true
//! paired = true
//!
//! [[base-quality-recalibration.read-group.quality]]
//! stated = 14
//! counted-bases = 8919743
//! mismatches = 309957
//! error = 0.0347
//! ```
//!
//! There is one `quality` row for each stated quality the first pass counted bases at: the
//! quality, the bases counted, how many of them differed from the reference, and the error the
//! table charged that quality. Those are the qualities the sample's reads carry; the table's values at
//! other qualities follow from these by the rules of spec §3.3 and are not repeated. `stated-qualities-kept` is present, as `shallow-sample` or
//! `too-few-mismatches`, where the table is the identity.
//!
//! **Each read group's row also carries its shape** (psp format 1.6, `read_stray.md` §3.4): the
//! highest MAPQ and the fragment-length bound the first pass measured, and whether its reads are
//! paired. It is what the read group's reads were classed against when the walk split each
//! observation by read class, recorded here because the same first pass measured it.

use serde::{Deserialize, Serialize};

use super::header::BrokenRule;
use crate::read::read_class::ReadGroupShape;
use crate::types::ReadGroupId;

/// The stated qualities the header records, 0 to 93: SAM's range of base qualities.
pub const RECORDED_QUALITIES: usize = 94;

/// The sample's recalibration, as the header records it.
#[derive(Debug, Clone, PartialEq)]
pub struct RecalibrationRecord {
    /// The sample's mean reads a position over the first pass's positions.
    pub mean_depth: f64,
    /// The positions the first pass counted at: an `A`, `C`, `G` or `T` reference.
    pub positions: u64,
    /// Of those, the positions dropped as a likely variant of the sample.
    pub dropped_positions: u64,
    /// One per read group, in the order of the header's read-group table.
    pub read_groups: Vec<ReadGroupRecalibrationRecord>,
}

/// One read group's recalibration, as the header records it.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadGroupRecalibrationRecord {
    /// The read group, by the walk-local number of the header's read-group table.
    pub walk_local_id: ReadGroupId,
    /// Why the table is the identity, or `None` where it was measured.
    pub stated_qualities_kept: Option<StatedQualitiesKeptReason>,
    /// One row for each stated quality with counted bases, in increasing quality.
    pub qualities: Vec<QualityRecalibrationRecord>,
    /// What the read group's reads were classed against ([`ReadGroupShape`]).
    pub shape: ReadGroupShape,
}

/// One stated quality of one read group: what the first pass counted, and the error charged.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QualityRecalibrationRecord {
    pub quality: u8,
    pub counted_bases: u64,
    /// Of the counted bases, those that differed from the reference.
    pub mismatches: u64,
    /// The error the table charged a base of this quality.
    pub error: f64,
}

/// Why a read group was charged its stated qualities.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum StatedQualitiesKeptReason {
    /// The sample averaged fewer than 15 reads a position over the first pass.
    ShallowSample,
    /// The read group had fewer than 100 counted mismatches.
    TooFewMismatches,
}

/// The `[base-quality-recalibration]` table.
#[derive(Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub(super) struct WireRecalibration {
    mean_depth: f64,
    positions: u64,
    dropped_positions: u64,
    #[serde(default)]
    read_group: Vec<WireReadGroupRecalibration>,
}

/// One `[[base-quality-recalibration.read-group]]` row.
#[derive(Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
struct WireReadGroupRecalibration {
    walk_local_id: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    stated_qualities_kept: Option<StatedQualitiesKeptReason>,
    top_mapq: u8,
    fragment_bound: u32,
    fragment_bound_measured: bool,
    paired: bool,
    #[serde(default)]
    quality: Vec<WireQuality>,
}

/// One `[[base-quality-recalibration.read-group.quality]]` row.
#[derive(Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
struct WireQuality {
    stated: u8,
    counted_bases: u64,
    mismatches: u64,
    error: f64,
}

impl From<&RecalibrationRecord> for WireRecalibration {
    fn from(record: &RecalibrationRecord) -> Self {
        let RecalibrationRecord {
            mean_depth,
            positions,
            dropped_positions,
            read_groups,
        } = record;
        Self {
            mean_depth: *mean_depth,
            positions: *positions,
            dropped_positions: *dropped_positions,
            read_group: read_groups
                .iter()
                .map(|group| WireReadGroupRecalibration {
                    walk_local_id: group.walk_local_id.get(),
                    stated_qualities_kept: group.stated_qualities_kept,
                    top_mapq: group.shape.top_mapq,
                    fragment_bound: group.shape.fragment_bound,
                    fragment_bound_measured: group.shape.fragment_bound_measured,
                    paired: group.shape.paired,
                    quality: group
                        .qualities
                        .iter()
                        .map(|row| WireQuality {
                            stated: row.quality,
                            counted_bases: row.counted_bases,
                            mismatches: row.mismatches,
                            error: row.error,
                        })
                        .collect(),
                })
                .collect(),
        }
    }
}

impl From<WireRecalibration> for RecalibrationRecord {
    fn from(wire: WireRecalibration) -> Self {
        Self {
            mean_depth: wire.mean_depth,
            positions: wire.positions,
            dropped_positions: wire.dropped_positions,
            read_groups: wire
                .read_group
                .into_iter()
                .map(|group| ReadGroupRecalibrationRecord {
                    walk_local_id: ReadGroupId(group.walk_local_id),
                    stated_qualities_kept: group.stated_qualities_kept,
                    shape: ReadGroupShape {
                        top_mapq: group.top_mapq,
                        fragment_bound: group.fragment_bound,
                        fragment_bound_measured: group.fragment_bound_measured,
                        paired: group.paired,
                    },
                    qualities: group
                        .quality
                        .into_iter()
                        .map(|row| QualityRecalibrationRecord {
                            quality: row.stated,
                            counted_bases: row.counted_bases,
                            mismatches: row.mismatches,
                            error: row.error,
                        })
                        .collect(),
                })
                .collect(),
        }
    }
}

/// The section's rules, held on both sides: one row per read group of the header's table, in its
/// order; the mean depth a number of reads; the rows in increasing quality from 0 to 93, mismatches
/// no more than the bases counted, every error a probability above 0 and at most 1.
pub(super) fn check_recalibration(
    record: &RecalibrationRecord,
    read_group_count: usize,
) -> Result<(), BrokenRule> {
    const AT: &str = "base-quality-recalibration";
    if !(record.mean_depth.is_finite() && record.mean_depth >= 0.0) {
        return Err(BrokenRule::new(
            format!("{AT}.mean-depth"),
            format!(
                "is {}; a mean depth is a number of reads, 0 or more",
                record.mean_depth
            ),
        ));
    }
    if record.dropped_positions > record.positions {
        return Err(BrokenRule::new(
            format!("{AT}.dropped-positions"),
            format!(
                "is {}, more than the {} positions counted at",
                record.dropped_positions, record.positions
            ),
        ));
    }
    if record.read_groups.len() != read_group_count {
        return Err(BrokenRule::new(
            format!("{AT}.read-group"),
            format!(
                "has {} rows and the header has {read_group_count} read groups; every read group \
                 has one",
                record.read_groups.len()
            ),
        ));
    }
    for (index, group) in record.read_groups.iter().enumerate() {
        let at = format!("{AT}.read-group[{index}]");
        if group.shape.fragment_bound == 0 {
            return Err(BrokenRule::new(
                format!("{at}.fragment-bound"),
                "is 0; a fragment-length bound is a length of at least one base".to_string(),
            ));
        }
        if group.walk_local_id.get() as usize != index {
            return Err(BrokenRule::new(
                format!("{at}.walk-local-id"),
                format!(
                    "is {}; row {index} is read group {index}, in the header's read-group order",
                    group.walk_local_id.get()
                ),
            ));
        }
        let in_order = group
            .qualities
            .windows(2)
            .all(|pair| pair[0].quality < pair[1].quality);
        if !in_order {
            return Err(BrokenRule::new(
                format!("{at}.qualities"),
                "is not in increasing quality, one row a quality".to_string(),
            ));
        }
        for row in &group.qualities {
            if usize::from(row.quality) >= RECORDED_QUALITIES {
                return Err(BrokenRule::new(
                    format!("{at}.qualities"),
                    format!(
                        "holds quality {}; SAM's base qualities run 0 to 93",
                        row.quality
                    ),
                ));
            }
            if row.mismatches > row.counted_bases {
                return Err(BrokenRule::new(
                    format!("{at}.qualities"),
                    format!(
                        "says {} mismatches among {} bases at quality {}; mismatches are counted \
                         among the bases",
                        row.mismatches, row.counted_bases, row.quality
                    ),
                ));
            }
            if !(row.error.is_finite() && row.error > 0.0 && row.error <= 1.0) {
                return Err(BrokenRule::new(
                    format!("{at}.qualities"),
                    format!(
                        "charges quality {} an error of {}; an error is a probability above 0 \
                         and at most 1",
                        row.quality, row.error
                    ),
                ));
            }
        }
    }
    Ok(())
}

impl RecalibrationRecord {
    /// A record for `read_group_count` read groups that each kept their stated qualities, for tests
    /// that build a header and are not about the recalibration.
    #[cfg(test)]
    #[must_use]
    pub fn stated_for_tests(read_group_count: usize) -> Self {
        Self {
            mean_depth: 3.0,
            positions: 1_000,
            dropped_positions: 0,
            read_groups: (0..read_group_count)
                .map(|index| ReadGroupRecalibrationRecord {
                    walk_local_id: ReadGroupId(index as u32),
                    stated_qualities_kept: Some(StatedQualitiesKeptReason::ShallowSample),
                    qualities: vec![QualityRecalibrationRecord {
                        quality: 30,
                        counted_bases: 1_000,
                        mismatches: 1,
                        error: 0.001,
                    }],
                    shape: ReadGroupShape::FALLBACK,
                })
                .collect(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::psp::header::{a_written_header_for_tests, read_groups_for_tests};
    use std::path::Path;

    fn measured() -> RecalibrationRecord {
        let mut record = RecalibrationRecord::stated_for_tests(read_groups_for_tests().len());
        record.mean_depth = 25.075;
        record.positions = 7_999_900;
        record.dropped_positions = 53_374;
        record.read_groups[0].stated_qualities_kept = None;
        record.read_groups[0].qualities = vec![
            QualityRecalibrationRecord {
                quality: 14,
                counted_bases: 8_919_743,
                mismatches: 309_957,
                error: 3.474_985e-2,
            },
            QualityRecalibrationRecord {
                quality: 36,
                counted_bases: 133_727_548,
                mismatches: 25_518,
                error: 1.908_141e-4,
            },
        ];
        record
    }

    #[test]
    fn a_measured_and_a_kept_read_group_come_back_from_the_file_as_written() {
        let mut header = a_written_header_for_tests();
        header.base_quality_recalibration = measured();
        let bytes = header.encode().expect("a valid header encodes");
        let (read_back, _) =
            crate::psp::Header::decode(&bytes, Path::new("test.psp")).expect("it decodes");
        assert_eq!(read_back.base_quality_recalibration, measured());
        let body = String::from_utf8_lossy(&bytes);
        assert!(body.contains("[base-quality-recalibration]"), "{body}");
        assert!(
            body.contains("stated-qualities-kept = \"shallow-sample\""),
            "{body}"
        );
    }

    #[test]
    fn the_rules_refuse_a_record_that_does_not_fit_the_header() {
        let groups = read_groups_for_tests().len();
        let check = |record: &RecalibrationRecord| check_recalibration(record, groups);
        assert!(check(&measured()).is_ok());

        let mut missing_a_row = measured();
        missing_a_row.read_groups.pop();
        assert!(check(&missing_a_row).is_err());

        let mut out_of_order = measured();
        out_of_order.read_groups[0].qualities.reverse();
        assert!(check(&out_of_order).is_err());

        let mut too_many_mismatches = measured();
        too_many_mismatches.read_groups[0].qualities[0].mismatches = 9_000_000;
        assert!(check(&too_many_mismatches).is_err());

        let mut an_error_of_zero = measured();
        an_error_of_zero.read_groups[0].qualities[1].error = 0.0;
        assert!(check(&an_error_of_zero).is_err());

        let mut a_negative_depth = measured();
        a_negative_depth.mean_depth = -1.0;
        assert!(check(&a_negative_depth).is_err());
    }
}
