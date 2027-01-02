//! **Looking for each sample's duplicated and inbred segments**, which `estimate-parameters` does
//! before its fits and `pvc dev detect-segments` does alone, for looking at them without fitting
//! (`doc/devel/ng/impl_plan/duplicated_and_inbred_segments.md` §7).
//!
//! It reads the segment summary that `generate-psps` leaves in each psp, never a record, and gives
//! one text file for the cohort ([`crate::segment_detection::file`]).
//!
//! **Nothing is looked for in a cohort of fewer than [`FEWEST_SAMPLES`]**: the other samples are what
//! tells a duplication from an uneven stretch of depth, and one human sample alone lost more true
//! variants to its segments than false ones (112 against 74).

use std::path::{Path, PathBuf};
use std::sync::Arc;

use clap::Args;
use thiserror::Error;

use crate::calling::local_inbreeding::model::FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES;
use crate::cli::generate_psps::PSP_FILE_EXTENSION;
use crate::cli::psp_inputs::{PspArgumentRefusal, psps_named};
use crate::cli::run_output::{FileNotWritten, write_replacing};
use crate::cli::segments_of_the_run::{SegmentsOfTheRunError, psp_set_digest_of};
use crate::fasta::{ContigEntry, ContigList};
use crate::parameter_estimation::progress::StageProgress;
use crate::reference_info::{
    ReferenceCheck, ReferenceInfoCache, ReferenceInfoError,
    read_reference_verifying_or_creating_fai,
};
use crate::run::{RunError, refuse_a_file_against_another_reference};
use crate::segment_detection::file::{CohortInFile, SampleInFile, text_of};
use crate::segment_detection::{
    DetectionProgress, DetectionSettings, SegmentDetectionError, detect_segments,
};
use crate::segment_summary::{SegmentSummaryError, SegmentSummaryReader};

/// The smallest cohort segments are looked for in: the one `estimate-parameters` uses the cohort's
/// allele frequencies from.
pub const FEWEST_SAMPLES: usize = FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES;

/// Find each sample's duplicated and inbred segments, and write them as one file.
///
/// The file is the one `pvc estimate-parameters` makes before its fits, and its `--segments` takes
/// it.
#[derive(Debug, Args)]
pub struct DetectSegmentsArgs {
    /// The reference FASTA the psps' samples were aligned to.
    #[arg(long)]
    pub reference: PathBuf,

    /// A psp file, or a directory whose `.psp` files are all read. Repeat the option.
    ///
    /// Give the whole cohort: each sample is judged beside the others, so a sample's segments
    /// can change when others are added.
    #[arg(long = "psp", required = true, num_args = 1..)]
    pub psps: Vec<PathBuf>,

    /// Where to write the segments file.
    #[arg(long)]
    pub output: PathBuf,

    /// Replace the segments file and the log if they are already there.
    #[arg(long)]
    pub force: bool,

    /// Where to write the run's log. Defaults to `pvc_detect_segments.log` beside the segments
    /// file.
    #[arg(long)]
    pub log: Option<PathBuf>,

    /// Threads to use; 0 uses every core. The segments are the same at any number.
    #[arg(long, default_value_t = 0)]
    pub threads: usize,
}

/// Everything that can stop a `detect-segments` run.
#[non_exhaustive]
#[derive(Debug, Error)]
pub enum DetectSegmentsCliError {
    #[error(transparent)]
    Log(#[from] crate::cli::run_output::LogFileError),

    #[error("{} is already there; give --force to replace it", path.display())]
    OutputAlreadyThere { path: PathBuf },

    #[error("listing the psps in {}", path.display())]
    PspDirectory {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error(
        "--psp {} holds no .{PSP_FILE_EXTENSION} file; name the files themselves, or point at \
         the --output-dir a generate-psps run wrote",
        path.display()
    )]
    NoPspsInDirectory { path: PathBuf },

    #[error(transparent)]
    NotEnoughFileDescriptors(#[from] crate::open_files::PspsOverTheLimit),

    #[error("two of the psps are of the sample {sample}; give one psp a sample")]
    SampleTwice { sample: String },

    #[error(transparent)]
    Summary(#[from] SegmentSummaryError),

    /// Psps written before `generate-psps` gathered summaries.
    #[error(
        "{} of the {of} psps hold no segment summary, which duplicated segments are looked for in \
         ({}): they were written by an older pvc. Write them again with `pvc generate-psps`; or \
         give `pvc estimate-parameters` --no-duplicated-segments, to fit and call without looking \
         for duplicated segments",
        paths.len(),
        the_first_of(paths)
    )]
    NoSummaries { paths: Vec<PathBuf>, of: usize },

    #[error(
        "{samples} samples are too few to look for duplicated segments in: with fewer than \
         {FEWEST_SAMPLES} a duplication cannot be told from uneven depth. `pvc \
         estimate-parameters` fits them without, and estimates each sample's inbreeding along its \
         genome"
    )]
    TooFewSamples { samples: usize },

    #[error("reading the reference {}", path.display())]
    Reference {
        path: PathBuf,
        #[source]
        source: ReferenceInfoError,
    },

    /// A psp was not walked against the reference given.
    #[error(transparent)]
    AnotherReference(#[from] RunError),

    #[error("looking for the segments")]
    Detection(#[from] SegmentDetectionError),

    #[error(transparent)]
    Psps(#[from] SegmentsOfTheRunError),

    #[error(transparent)]
    NotWritten(#[from] FileNotWritten),
}

/// The first three of `paths`, and that there are more.
fn the_first_of(paths: &[PathBuf]) -> String {
    let mut text = paths
        .iter()
        .take(3)
        .map(|path| path.display().to_string())
        .collect::<Vec<_>>()
        .join(", ");
    if paths.len() > 3 {
        text.push_str(", …");
    }
    text
}

/// Run the command.
///
/// # Errors
///
/// Any variant of [`DetectSegmentsCliError`].
pub fn run_detect_segments(args: &DetectSegmentsArgs) -> Result<(), DetectSegmentsCliError> {
    if args.threads > 0 {
        // A pool already built means a second call in one process; the result is the same at any
        // width, so that is not worth an error.
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global();
    }
    let started = std::time::Instant::now();
    if !args.force && args.output.exists() {
        return Err(DetectSegmentsCliError::OutputAlreadyThere {
            path: args.output.clone(),
        });
    }
    let paths = psps_named(&args.psps).map_err(|refusal| match refusal {
        PspArgumentRefusal::Unlistable { path, source } => {
            DetectSegmentsCliError::PspDirectory { path, source }
        }
        PspArgumentRefusal::Empty { path } => DetectSegmentsCliError::NoPspsInDirectory { path },
    })?;
    crate::open_files::refuse_more_psps_than_the_limit(
        paths.len(),
        crate::open_files::DescriptorLimit::of_this_process(),
    )?;
    let log = args
        .log
        .clone()
        .unwrap_or_else(|| crate::cli::run_output::beside(&args.output, "pvc_detect_segments.log"));
    crate::cli::run_output::open_log(&log, args.force)?;
    tracing::info!(
        "pvc dev detect-segments: looking for duplicated and inbred segments in {} psp files, {} \
         threads",
        paths.len(),
        rayon::current_num_threads(),
    );
    tracing::info!("log: {}", log.display());
    tracing::debug!("input: reference {}", args.reference.display());
    for psp in &paths {
        tracing::debug!("input: psp {}", psp.display());
    }

    let mut readers = open_the_summaries(&paths)?;
    if readers.len() < FEWEST_SAMPLES {
        return Err(DetectSegmentsCliError::TooFewSamples {
            samples: readers.len(),
        });
    }
    refuse_another_reference(&args.reference, &readers)?;
    let text = segments_file_from(&mut readers, &paths, &args.reference)?;
    write_replacing(&args.output, text.as_bytes())?;
    tracing::info!(
        "done: segments of {} samples written to {} in {}",
        readers.len(),
        args.output.display(),
        crate::cli::run_output::elapsed_text(started.elapsed()),
    );
    Ok(())
}

/// **The segment summaries of a run's psps, in the order of their samples' names**, so that the
/// segments file does not depend on the order the psps were named in.
///
/// # Errors
///
/// A psp cannot be read or holds no summary, every such psp named at once; or two are of one sample.
pub(crate) fn open_the_summaries(
    paths: &[PathBuf],
) -> Result<Vec<SegmentSummaryReader>, DetectSegmentsCliError> {
    let mut readers = Vec::with_capacity(paths.len());
    let mut without = Vec::new();
    for path in paths {
        match SegmentSummaryReader::open(path) {
            Ok(reader) => readers.push(reader),
            Err(SegmentSummaryError::NoSummary { path }) => without.push(path),
            Err(other) => return Err(other.into()),
        }
    }
    if !without.is_empty() {
        return Err(DetectSegmentsCliError::NoSummaries {
            paths: without,
            of: paths.len(),
        });
    }
    readers.sort_by(|one, other| one.sample().cmp(other.sample()));
    if let Some(twice) = readers
        .windows(2)
        .find(|pair| pair[0].sample() == pair[1].sample())
    {
        return Err(DetectSegmentsCliError::SampleTwice {
            sample: twice[0].sample().to_owned(),
        });
    }
    Ok(readers)
}

/// **Look for the segments and give the text of their file.** `readers` are the summaries of the
/// psps at `paths`. That the psps are of `reference` is the caller's to check.
pub(crate) fn segments_file_from(
    readers: &mut [SegmentSummaryReader],
    paths: &[PathBuf],
    reference: &Path,
) -> Result<String, DetectSegmentsCliError> {
    let contigs = ContigList {
        entries: readers[0]
            .contigs()
            .iter()
            .map(|contig| ContigEntry {
                name: contig.name.clone(),
                length: contig.length,
                md5: None,
            })
            .collect(),
    };
    let cohort = CohortInFile {
        duplications_looked_for: true,
        samples: found_in(readers, reference)?,
    };
    Ok(text_of(psp_set_digest_of(paths)?, &cohort, &contigs))
}

/// **The psps must be of this reference**, by its checksums, as calling requires: with another of the
/// same contig names and lengths the GC content of every window would be wrong, and nothing would
/// say so. The FASTA is read to its end, and its index is written if it has none.
fn refuse_another_reference(
    fasta: &Path,
    readers: &[SegmentSummaryReader],
) -> Result<(), DetectSegmentsCliError> {
    let unreadable = |source| DetectSegmentsCliError::Reference {
        path: fasta.to_path_buf(),
        source,
    };
    let (mut reference, checked) = read_reference_verifying_or_creating_fai(
        &Arc::new(ReferenceInfoCache::new()),
        fasta.to_path_buf(),
        ReferenceCheck::VerifyAgainstIndex,
    )
    .map_err(unreadable)?;
    if let Some(checked) = checked {
        reference = checked.join().map_err(unreadable)?;
    }
    for reader in readers {
        refuse_a_file_against_another_reference(reader.header(), &reference)?;
    }
    Ok(())
}

/// The detection, with its progress and what it found said to the log.
fn found_in(
    readers: &mut [SegmentSummaryReader],
    reference: &Path,
) -> Result<Vec<SampleInFile>, DetectSegmentsCliError> {
    let stage = StageProgress::begin(format!(
        "looking for the duplicated and inbred segments of {} samples",
        readers.len()
    ));
    let found = detect_segments(
        readers,
        reference,
        &DetectionSettings::default(),
        |progress| match progress {
            DetectionProgress::Rates(round, rates, change) => {
                tracing::debug!(
                    "rates, round {round}: {change:.5} of the windows changed; {rates:?}"
                );
                stage.now_and_then(|into| {
                    format!("segments: round {round} of the cohort's rates, {into}")
                });
            }
            DetectionProgress::Piece(done, of, rounds) => {
                tracing::debug!("piece {done} of {of}: {rounds} rounds");
                stage.now_and_then(|into| {
                    format!("segments: {done} of {of} pieces of the genome, {into}")
                });
            }
        },
    )?;
    if found.pieces_not_settled > 0 {
        tracing::warn!(
            "{} piece(s) of the genome were still changing when the rounds ran out; their \
             segments are the last round's",
            found.pieces_not_settled
        );
    }
    let without_depth: Vec<&str> = found
        .samples
        .iter()
        .filter(|sample| sample.no_depth.is_some())
        .map(|sample| sample.sample.as_str())
        .collect();
    if !without_depth.is_empty() {
        tracing::warn!(
            "no duplicated segment could be looked for in {} sample(s), whose depth of one copy \
             could not be measured: {}",
            without_depth.len(),
            without_depth.join(", ")
        );
    }
    let samples: Vec<SampleInFile> = found.samples.iter().map(SampleInFile::found).collect();
    let with = |what: &dyn Fn(&SampleInFile) -> bool| samples.iter().filter(|it| what(it)).count();
    tracing::info!(
        "duplicated segments in {} of {} samples; inbreeding along the genome in {}, no inbred \
         segment in {}, not to be trusted in {}",
        with(&|it| !it.duplicated.is_empty()),
        samples.len(),
        with(&|it| it.inbreeding.segment_count() > 0),
        with(&|it| it.inbreeding.is_not_inbred()),
        with(&|it| it.inbreeding.is_untrustworthy()),
    );
    Ok(samples)
}
