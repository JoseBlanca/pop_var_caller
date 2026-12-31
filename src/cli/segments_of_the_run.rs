//! **`--segments` as the fits and the calling take it**: the file `detect-segments` wrote, matched
//! to the run's psps and samples.

use std::path::{Path, PathBuf};

use crate::calling::local_inbreeding::LocalInbreeding;
use crate::calling::local_inbreeding::segments::{DECLARED, SampleSegments};
use crate::cli::inbreeding_segments::{
    AutozygosityStepError, psp_set_digest_of, read_parameters_file,
};
use crate::fasta::ContigList;
use crate::segment_detection::file::{
    self, DuplicatedSegments, SampleInFile, SegmentsFileError, TOO_FEW_SAMPLES,
};
use crate::types::{ContigId, GenomeRegion, Position};

/// Why `--segments` could not be used.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentsOfTheRunError {
    #[error(transparent)]
    File(#[from] SegmentsFileError),
    /// A psp could not be opened to match the file with it.
    #[error(transparent)]
    Psps(#[from] AutozygosityStepError),
    #[error("reading the segments file {path}: {source}")]
    Unreadable {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    /// The parameters were fitted with a segments file this run was not given.
    #[error(
        "the parameters file {parameters} was fitted with a segments file, each sample left out \
         in the segments it carries duplicated, and this run {given}. Give --segments the file it \
         was fitted with, or fit the parameters again {again}"
    )]
    FittedWithOtherSegments {
        parameters: PathBuf,
        given: &'static str,
        again: &'static str,
    },
}

/// The segments of a run's samples, in the run's order.
#[derive(Debug)]
pub(crate) struct SegmentsOfTheRun {
    /// The file's own, which the parameters fitted with it record.
    digest: String,
    samples: Vec<SampleInFile>,
}

impl SegmentsOfTheRun {
    /// Read the file at `path` for a run over `psps`, and say what it holds.
    pub(crate) fn read(
        path: &Path,
        psps: &[PathBuf],
        sample_names: &[String],
        contigs: &ContigList,
    ) -> Result<Self, SegmentsOfTheRunError> {
        // Read once: the digest is of the text whose lines are used.
        let text =
            std::fs::read_to_string(path).map_err(|source| SegmentsOfTheRunError::Unreadable {
                path: path.to_path_buf(),
                source,
            })?;
        let digest = format!("{:016x}", xxhash_rust::xxh3::xxh3_64(text.as_bytes()));
        let samples = file::read(path, &text, psp_set_digest_of(psps)?, sample_names, contigs)?;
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
        Ok(Self { digest, samples })
    }

    /// The digest of the file, as the parameters fitted with it record it.
    pub(crate) fn digest(&self) -> &str {
        &self.digest
    }

    /// **Whether segments were looked for in the cohort**, found or not. `detect-segments` looks for
    /// none in a cohort of fewer than five samples, and its file says so of every sample.
    pub(crate) fn were_looked_for(&self) -> bool {
        self.samples
            .iter()
            .all(|it| it.inbreeding.outcome != TOO_FEW_SAMPLES)
    }

    /// Where each sample is left out, for the census.
    pub(crate) fn duplicated_regions(&self) -> impl Iterator<Item = Vec<GenomeRegion>> + '_ {
        self.samples.iter().map(|one| {
            one.duplicated
                .iter()
                .map(|(contig, segment)| GenomeRegion {
                    contig: ContigId(contig),
                    start: Position(segment.first),
                    end: Position(segment.last),
                })
                .collect()
        })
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

/// **Refuse parameters fitted with a segments file this run was not given**: they describe the
/// samples without their duplicated segments, and this run would call them with those reads in.
/// Parameters fitted without one can be used with one, which the log says.
pub(crate) fn refuse_parameters_fitted_with_other_segments(
    parameters: &Path,
    given: Option<&SegmentsOfTheRun>,
) -> Result<(), SegmentsOfTheRunError> {
    let fitted_with = read_parameters_file(parameters)?
        .autozygosity
        .and_then(|section| section.segments_file);
    let refused = |given, again| SegmentsOfTheRunError::FittedWithOtherSegments {
        parameters: parameters.to_path_buf(),
        given,
        again,
    };
    match (fitted_with, given) {
        (Some(_), None) => Err(refused("was given none", "without --segments")),
        (Some(digest), Some(given)) if digest != given.digest => {
            Err(refused("was given another", "with this one"))
        }
        (None, Some(_)) => {
            tracing::warn!(
                "segments: the parameters file {} was fitted without them, so its numbers include \
                 the reads of the duplicated segments; `pvc estimate-parameters --segments` leaves \
                 them out",
                parameters.display()
            );
            Ok(())
        }
        _ => Ok(()),
    }
}
