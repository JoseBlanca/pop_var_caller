//! **`--segments` as the fits and the calling take it**: the file `detect-segments` wrote, matched
//! to the run's psps and samples.

use std::path::Path;

use crate::calling::local_inbreeding::LocalInbreeding;
use crate::calling::local_inbreeding::segments::{DECLARED, SampleSegments};
use crate::cli::inbreeding_segments::{AutozygosityStepError, psp_set_digest_of};
use crate::segment_detection::file::{self, DuplicatedSegments, SampleInFile, SegmentsFileError};

/// Why `--segments` could not be used.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentsOfTheRunError {
    #[error(transparent)]
    File(#[from] SegmentsFileError),
    /// A psp could not be opened to match the file with it.
    #[error(transparent)]
    Psps(#[from] AutozygosityStepError),
}

/// The segments of a run's samples, in the run's order.
#[derive(Debug)]
pub(crate) struct SegmentsOfTheRun {
    samples: Vec<SampleInFile>,
}

impl SegmentsOfTheRun {
    /// Read the file at `path` for a run over `psps`, and say what it holds.
    pub(crate) fn read(
        path: &Path,
        psps: &[std::path::PathBuf],
        sample_names: &[String],
        contig_names: &[String],
    ) -> Result<Self, SegmentsOfTheRunError> {
        let samples = file::read(path, psp_set_digest_of(psps)?, sample_names, contig_names)?;
        let with_duplicated = samples
            .iter()
            .filter(|it| !it.duplicated.is_empty())
            .count();
        let bases: u64 = samples
            .iter()
            .flat_map(|it| it.duplicated.iter())
            .map(|(_, segment)| segment.last + 1 - segment.first)
            .sum();
        tracing::info!(
            "segments: {} of {} samples have duplicated segments, {bases} bases in all; their \
             reads there are left out",
            with_duplicated,
            samples.len()
        );
        Ok(Self { samples })
    }

    pub(crate) fn duplicated(&self) -> Vec<DuplicatedSegments> {
        self.samples
            .iter()
            .map(|it| it.duplicated.clone())
            .collect()
    }

    /// Each sample's inbreeding along the genome. A sample whose coefficient the user supplied,
    /// `supplied` by the run's order, keeps it everywhere.
    pub(crate) fn inbreeding(&self, supplied: &[bool]) -> LocalInbreeding {
        let samples: Vec<SampleSegments> = self
            .samples
            .iter()
            .zip(supplied)
            .map(|(one, &supplied)| {
                if supplied {
                    SampleSegments::without_segments(&one.inbreeding.sample, DECLARED)
                } else {
                    one.inbreeding.clone()
                }
            })
            .collect();
        tracing::info!(
            "segments: inbreeding along the genome, samples by outcome: {}",
            crate::cli::inbreeding_segments::samples_by_outcome(&samples)
        );
        LocalInbreeding::Segments(std::sync::Arc::new(samples))
    }
}
