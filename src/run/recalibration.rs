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
    ReadGroupRecalibration, SampleQualityErrors, SampleTally, choose_blocks, measure_sample,
    quality_errors_of, recalibrate,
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
