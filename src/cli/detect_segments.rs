//! `detect-segments` — finding each sample's duplicated and inbred segments, before the fits and
//! the calling (`doc/devel/ng/impl_plan/duplicated_and_inbred_segments.md` §7).
//!
//! It reads the segment summary that `generate-psps` leaves in each psp, never a record, and
//! writes one text file for the cohort ([`crate::segment_detection::file`]).
//!
//! **A cohort of fewer than [`FEWEST_SAMPLES`] gets a file with no segments**, and the run says so:
//! the other samples are what tells a duplication from an uneven stretch of depth, and one human
//! sample alone lost more true variants to its segments than false ones (112 against 74).

use std::path::{Path, PathBuf};
use std::sync::Arc;

use clap::Args;
use thiserror::Error;

use crate::calling::local_inbreeding::model::FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES;
use crate::cli::generate_psps::PSP_FILE_EXTENSION;
use crate::cli::inbreeding_segments::{AutozygosityStepError, psp_set_digest_of, write_replacing};
use crate::cli::psp_inputs::{PspArgumentRefusal, psps_named};
use crate::fasta::{ContigEntry, ContigList};
use crate::reference_info::{
    ReferenceCheck, ReferenceInfoCache, ReferenceInfoError,
    read_reference_verifying_or_creating_fai,
};
use crate::run::{RunError, refuse_a_file_against_another_reference};
use crate::segment_detection::file::{SampleInFile, text_of};
use crate::segment_detection::{
    DetectionProgress, DetectionSettings, SegmentDetectionError, detect_segments,
};
use crate::segment_summary::{SegmentSummaryError, SegmentSummaryReader};

/// The smallest cohort segments are looked for in: the one `estimate-parameters` uses the cohort's
/// allele frequencies from.
pub const FEWEST_SAMPLES: usize = FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES;

/// Find each sample's duplicated and inbred segments, and write them as one file.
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
    File(#[from] AutozygosityStepError),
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
        "pvc detect-segments: looking for duplicated and inbred segments in {} psp files, {} \
         threads",
        paths.len(),
        rayon::current_num_threads(),
    );
    tracing::info!("log: {}", log.display());
    tracing::debug!("input: reference {}", args.reference.display());
    for psp in &paths {
        tracing::debug!("input: psp {}", psp.display());
    }

    let mut readers = paths
        .iter()
        .map(|path| SegmentSummaryReader::open(path))
        .collect::<Result<Vec<_>, _>>()?;
    let mut names = std::collections::HashSet::new();
    if let Some(twice) = readers
        .iter()
        .find(|it| !names.insert(it.sample().to_owned()))
    {
        return Err(DetectSegmentsCliError::SampleTwice {
            sample: twice.sample().to_owned(),
        });
    }
    refuse_another_reference(&args.reference, &readers)?;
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
    let samples = if readers.len() < FEWEST_SAMPLES {
        tracing::warn!(
            "no segments were looked for: with fewer than {FEWEST_SAMPLES} samples a duplication \
             cannot be told from uneven depth. The file says so, and the fits and the calling do \
             what they do without segments"
        );
        readers
            .iter()
            .map(|reader| SampleInFile::not_looked_at(reader.sample()))
            .collect()
    } else {
        found_in(&mut readers, args)?
    };
    let text = text_of(psp_set_digest_of(&paths)?, &samples, &contigs);
    write_replacing(&args.output, text.as_bytes())?;
    tracing::info!(
        "done: segments of {} samples written to {} in {}",
        samples.len(),
        args.output.display(),
        crate::cli::run_output::elapsed_text(started.elapsed()),
    );
    Ok(())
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
    args: &DetectSegmentsArgs,
) -> Result<Vec<SampleInFile>, DetectSegmentsCliError> {
    let found = detect_segments(
        readers,
        &args.reference,
        &DetectionSettings::default(),
        |progress| match progress {
            DetectionProgress::Rates(round, rates, change) => tracing::debug!(
                "rates, round {round}: {change:.5} of the windows changed; {rates:?}"
            ),
            DetectionProgress::Piece(done, of, rounds) => {
                tracing::debug!("piece {done} of {of}: {rounds} rounds");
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
