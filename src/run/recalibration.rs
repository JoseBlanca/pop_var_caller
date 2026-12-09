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
    ReadGroupRecalibration, SampleQualityErrors, SampleTally, StatedQualitiesKept, choose_blocks,
    measure_sample, quality_errors_of, recalibrate,
};
use crate::float;
use crate::psp::{
    QualityRecalibrationRecord, RECORDED_QUALITIES, ReadGroupRecalibrationRecord,
    RecalibrationRecord, StatedQualitiesKeptReason,
};
use crate::read::input::SampleReads;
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
    /// The tables as the walk applies them, one per read group.
    #[must_use]
    pub fn quality_errors(&self) -> Arc<SampleQualityErrors> {
        Arc::new(quality_errors_of(&self.outcomes))
    }

    /// **The record a psp header and a run report carry**: the sample's depth and, per read group
    /// in increasing read-group number, why its qualities were kept if they were, its counts at
    /// each quality from 0 to 93 with counted bases, and the error its table charged each.
    #[must_use]
    pub fn record(&self) -> RecalibrationRecord {
        let mut outcomes: Vec<&ReadGroupRecalibration> = self.outcomes.iter().collect();
        outcomes.sort_by_key(|outcome| outcome.read_group);
        let read_groups = outcomes
            .into_iter()
            .map(|outcome| {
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
/// `read_groups` are the sample's, so each gets an outcome even if none of its bases is counted.
/// The blocks are chosen from `analysed_regions` alone, so every sample of a run reads the same
/// stretches.
pub(crate) fn recalibrate_sample(
    sample: &str,
    reads: &SampleReads,
    read_groups: &[ReadGroupId],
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
    Ok(SampleRecalibration { tally, outcomes })
}
