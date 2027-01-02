//! **One sample's base-quality recalibration in a run**: the first pass over its alignments,
//! before its walk, and the tables the walk then charges each read by
//! (`doc/devel/ng/spec/base_quality_recalibration.md` §3.1, §3.4).
//!
//! Both ways a run walks a sample run it: `call-from-alignments` for each sample before the
//! cohort walk, `generate-psps` before the one sample's walk. The tables travel to the walk
//! through the read preparer ([`run_generators`](super::walker::run_generators)), and the outcome
//! per read group goes into the psp header and the run report.

use std::sync::Arc;

use super::RunError;
use super::walker::WalkReference;
use crate::base_quality_recalibration::{
    MIN_GROUP_MISMATCHES, MIN_MEAN_DEPTH, RUN_EXTENSION_CLASSES, ReadGroupRecalibration,
    RunClassMeasuredFrom, SampleQualityErrors, SampleTally, StatedQualitiesKept, choose_blocks,
    measure_sample, quality_errors_of, recalibrate,
};
use crate::float;
use crate::psp::{
    QualityRecalibrationRecord, RECORDED_QUALITIES, ReadGroupRecalibrationRecord,
    RecalibrationRecord, StatedQualitiesKeptReason,
};
use crate::read::input::SampleReads;
use crate::read::read_class::ReadGroupShape;
use crate::types::{GenomeRegion, ReadGroupId};

/// What one sample's first pass measured: its tally, and each read group's table with the counts
/// and reason behind it.
#[derive(Debug, Clone)]
pub struct SampleRecalibration {
    /// The sample's counts over the first pass's blocks.
    pub tally: SampleTally,
    /// One per read group of the sample, in the order the tally met them.
    pub outcomes: Vec<ReadGroupRecalibration>,
}

impl SampleRecalibration {
    /// Each read group's top MAPQ, fragment-length bound and pairing, in increasing read-group
    /// number: what its read classes are formed against (`read_stray.md` §3.4).
    #[must_use]
    pub fn read_group_shapes(&self) -> Vec<(ReadGroupId, ReadGroupShape)> {
        let mut shapes = self.tally.shapes();
        shapes.sort_by_key(|(read_group, _)| *read_group);
        shapes
    }

    /// The tables as the walk applies them, one per read group.
    #[must_use]
    pub fn quality_errors(&self) -> Arc<SampleQualityErrors> {
        Arc::new(quality_errors_of(&self.outcomes).with_shapes(self.read_group_shapes()))
    }

    /// **The record a psp header and a run report carry**: the sample's depth and, per read group
    /// in increasing read-group number, why its qualities were kept if they were, its counts at
    /// each quality from 0 to 93 with counted bases, and the error its table charged each.
    #[must_use]
    pub fn record(&self) -> RecalibrationRecord {
        let mut outcomes: Vec<&ReadGroupRecalibration> = self.outcomes.iter().collect();
        outcomes.sort_by_key(|outcome| outcome.read_group);
        let shapes = self.read_group_shapes();
        let read_groups = outcomes
            .into_iter()
            .map(|outcome| {
                let shape = shapes
                    .iter()
                    .find(|(group, _)| *group == outcome.read_group)
                    .map_or(ReadGroupShape::FALLBACK, |(_, shape)| *shape);
                let qualities = self
                    .tally
                    .read_groups
                    .iter()
                    .find(|(group, _)| *group == outcome.read_group)
                    .map(|(_, counts)| {
                        (0..RECORDED_QUALITIES)
                            .filter(|&quality| counts.counted_bases[quality] > 0)
                            .map(|quality| QualityRecalibrationRecord {
                                quality: quality as u8,
                                counted_bases: counts.counted_bases[quality],
                                mismatches: counts.mismatches[quality],
                                error: float::exp(outcome.table.ln_error(quality as u8)),
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                ReadGroupRecalibrationRecord {
                    walk_local_id: outcome.read_group,
                    stated_qualities_kept: outcome.stated_qualities_kept.map(|kept| match kept {
                        StatedQualitiesKept::ShallowSample { .. } => {
                            StatedQualitiesKeptReason::ShallowSample
                        }
                        StatedQualitiesKept::TooFewMismatches { .. } => {
                            StatedQualitiesKeptReason::TooFewMismatches
                        }
                    }),
                    qualities,
                    shape,
                }
            })
            .collect();
        RecalibrationRecord {
            mean_depth: self.tally.mean_depth(),
            positions: self.tally.positions,
            dropped_positions: self.tally.dropped_positions,
            read_groups,
        }
    }
}

/// Run one sample's first pass over `analysed_regions` and turn its counts into tables.
///
/// `read_groups` are the sample's, each with its `@RG ID`, so each gets an outcome even if none of
/// its bases is counted.
/// The blocks are chosen from `analysed_regions` alone, so every sample of a run reads the same
/// stretches.
pub(crate) fn recalibrate_sample(
    sample: &str,
    reads: &SampleReads,
    read_groups: &[(ReadGroupId, &str)],
    analysed_regions: &[GenomeRegion],
    reference: &WalkReference,
) -> Result<SampleRecalibration, RunError> {
    let blocks = choose_blocks(analysed_regions);
    let tally =
        measure_sample(reads, read_groups, &blocks, || reference.accessor()).map_err(|source| {
            RunError::Recalibrating {
                sample: sample.to_string(),
                source: Box::new(source),
            }
        })?;
    let outcomes = recalibrate(&tally);
    for (read_group, shape) in tally.shapes() {
        tracing::info!(
            "{sample}: read group {}: top MAPQ {}, fragment bound {} bases ({}), {}",
            read_group.get(),
            shape.top_mapq,
            shape.fragment_bound,
            if shape.fragment_bound_measured {
                "measured"
            } else {
                "default"
            },
            if shape.paired { "paired" } else { "single-end" },
        );
    }
    for outcome in &outcomes {
        for line in run_extension_lines(outcome) {
            tracing::info!("{sample}: {line}");
        }
    }
    Ok(SampleRecalibration { tally, outcomes })
}

/// One line per run class of `outcome`'s read group: its counted mismatches and, where it has its
/// own errors, whose counts they were measured on and the quality a base of that class is given at
/// stated qualities 10 to 40 (not yet in the psp header).
fn run_extension_lines(outcome: &ReadGroupRecalibration) -> Vec<String> {
    const RUNS: [&str; RUN_EXTENSION_CLASSES] = ["1", "2", "3", "4-5", "6+"];
    (0..RUN_EXTENSION_CLASSES)
        .map(|class| {
            let given: Vec<String> = (10u8..=40)
                .step_by(5)
                .map(|quality| {
                    format!(
                        "{quality} → {}",
                        outcome.table.run_extended_quality(class, quality)
                    )
                })
                .collect();
            format!(
                "read group {}: a base extending a run of {}: {} mismatches counted, measured on {}; \
                 stated → given quality {}",
                outcome.read_group.get(),
                RUNS[class],
                outcome.run_extension_mismatches[class],
                match outcome.run_extension_measured_from[class] {
                    RunClassMeasuredFrom::ReadGroup => "the read group",
                    RunClassMeasuredFrom::SampleReadGroupsPooled => "the sample's read groups pooled",
                    RunClassMeasuredFrom::NotMeasured => "nothing (too few mismatches)",
                },
                given.join(", ")
            )
        })
        .collect()
}

/// **What a run report says about one sample's recalibration**: the record a psp header carries,
/// with each read group's `@RG ID` beside it, row for row.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleRecalibrationReport {
    /// The sample, as its read groups name it.
    pub sample: String,
    /// What the first pass measured and the table charged.
    pub record: RecalibrationRecord,
    /// Each row's `@RG ID`, in the order of `record.read_groups`.
    pub read_group_names: Vec<String>,
}

impl SampleRecalibrationReport {
    /// A walked sample's: `names` gives the `@RG ID` of each of the run's read groups.
    #[must_use]
    pub fn of_walk(
        sample: &str,
        recalibration: &SampleRecalibration,
        name_of: impl Fn(ReadGroupId) -> String,
    ) -> Self {
        let record = recalibration.record();
        let read_group_names = record
            .read_groups
            .iter()
            .map(|group| name_of(group.walk_local_id))
            .collect();
        Self {
            sample: sample.to_string(),
            record,
            read_group_names,
        }
    }

    /// A stored sample's, from its psp header.
    #[must_use]
    pub fn of_header(header: &crate::psp::Header) -> Self {
        let read_group_names = header
            .base_quality_recalibration
            .read_groups
            .iter()
            .map(|group| {
                header
                    .read_groups
                    .iter()
                    .find(|identity| identity.walk_local_id == group.walk_local_id)
                    .map_or_else(
                        || group.walk_local_id.to_string(),
                        |identity| identity.id.clone(),
                    )
            })
            .collect();
        Self {
            sample: header.sample.clone(),
            record: header.base_quality_recalibration.clone(),
            read_group_names,
        }
    }

    /// The report's lines for this sample: its depth, then one line a read group saying what each
    /// stated quality was charged, in Phred, or why its stated qualities were kept.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut lines = vec![format!(
            "  {}: {:.1} reads a position over {} positions ({} dropped as likely variants of the \
             sample)",
            self.sample,
            self.record.mean_depth,
            self.record.positions,
            self.record.dropped_positions
        )];
        for (group, name) in self.record.read_groups.iter().zip(&self.read_group_names) {
            let phred = |error: f64| -10.0 * float::log10(error);
            let line = match group.stated_qualities_kept {
                Some(StatedQualitiesKeptReason::ShallowSample) => {
                    format!(
                        "stated qualities kept: the sample has fewer than {MIN_MEAN_DEPTH} reads \
                         a position"
                    )
                }
                Some(StatedQualitiesKeptReason::TooFewMismatches) => {
                    format!(
                        "stated qualities kept: fewer than {MIN_GROUP_MISMATCHES} mismatches \
                         counted"
                    )
                }
                None => {
                    let charged: Vec<String> = group
                        .qualities
                        .iter()
                        .filter(|row| row.quality > 0)
                        .map(|row| format!("{} → {:.1}", row.quality, phred(row.error)))
                        .collect();
                    format!("stated → charged quality: {}", charged.join(", "))
                }
            };
            lines.push(format!("    read group {name}: {line}"));
        }
        lines
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::psp::QualityRecalibrationRecord;

    #[test]
    fn the_report_says_what_each_quality_was_charged_or_why_it_was_not_recalibrated() {
        let mut record = RecalibrationRecord::stated_for_tests(2);
        record.mean_depth = 25.07;
        record.positions = 7_999_900;
        record.dropped_positions = 53_374;
        record.read_groups[0].stated_qualities_kept = None;
        record.read_groups[0].qualities = vec![
            QualityRecalibrationRecord {
                quality: 14,
                counted_bases: 8_919_743,
                mismatches: 309_957,
                error: 0.034_75,
            },
            QualityRecalibrationRecord {
                quality: 36,
                counted_bases: 133_727_548,
                mismatches: 25_518,
                error: 1.908e-4,
            },
        ];
        record.read_groups[1].stated_qualities_kept =
            Some(StatedQualitiesKeptReason::TooFewMismatches);
        let report = SampleRecalibrationReport {
            sample: "S1".to_string(),
            record,
            read_group_names: vec!["lane1".to_string(), "lane2".to_string()],
        };
        assert_eq!(
            report.lines(),
            vec![
                "  S1: 25.1 reads a position over 7999900 positions (53374 dropped as likely \
                 variants of the sample)"
                    .to_string(),
                "    read group lane1: stated → charged quality: 14 → 14.6, 36 → 37.2".to_string(),
                "    read group lane2: stated qualities kept: fewer than 100 mismatches counted"
                    .to_string(),
            ]
        );
    }
}
