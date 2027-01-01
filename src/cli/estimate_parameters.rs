//! `estimate-parameters` — fitting a cohort's numbers from its censuses, and writing them down.
//!
//! **This is the file a calling run scores with.** Until it exists a run has two choices and
//! neither is a fit: the constants compiled into the binary, or a parameters file somebody hands
//! it. This command produces one from the cohort's own data — the per-library sequencing error
//! rates and base-quality calibrations, the population's allele-frequency density and the
//! genotype prior seeded from it, each library's contamination, and the repeat-tract slippage
//! ladder.
//!
//! # What it reads, and what it only checks
//!
//! **First each psp's segment summary**, to find each sample's duplicated and inbred segments
//! ([`detect_segments`](crate::cli::detect_segments)); they go to a file beside the output at once,
//! before the fits, which can take hours. Then **the fits read each psp's census**, without the
//! places each sample carries duplicated. Both are small objects in the file's tail. From each
//! header come the ground the walk covered and the repeat-tract criteria it cut that ground with
//! (`psp_census_pair.md` §5, §6).
//!
//! **The psps' records are read, once, only** to fit the misplacement tables of shallow samples, and
//! where no duplicated segment was looked for: fewer than five samples, or
//! `--no-duplicated-segments`. Each sample's inbreeding along its genome is then estimated from the
//! records under the numbers just fitted ([`inbreeding_segments`]; `local_autozygosity.md` §2), and
//! goes to the same file.
//!
//! # Why the reference and the catalog
//!
//! **A census stores a repeat tract by its index within its stratum and nothing else** — no
//! coordinate, no stratum — so the order has to be rebuilt by choosing the selection again, which
//! is a function of the seed, the reference, the analysed ground and the catalog. A selection
//! rebuilt from another reference or another catalog would index one stratum's tracts as
//! another's, which is a wrong answer rather than a failure, so nothing about the rebuild is
//! trusted:
//!
//! - **the reference and the catalog are compared with the psp headers first**, and refused as
//!   the wrong file, because that fix is to name the right one and it rebuilds nothing;
//! - **then every census's recorded settings are compared with the ones this run's selection
//!   records under**, and every sample that differs is named with the first setting that does and
//!   the command that regenerates it (`doc/devel/ng/spec/psp_census_pair.md`).
//!
//! # The inbreeding coefficient, and the three things it can be
//!
//! **The file this writes is the only way a coefficient reaches a calling run** — the calling
//! commands take no flag for it — so the ladder is resolved here, once, and written with the
//! warrant that says which rung it came from
//! ([`DeclaredInbreeding::of_each_sample_over`](crate::calling::parameters_file::DeclaredInbreeding::of_each_sample_over)):
//!
//! - **`supplied`** — `--inbreeding` was given. It overrides the fit, because a user who knows how
//!   their material was bred knows it whatever the cohort size (owner, 2026-08-27).
//! - **`fitted_here`** — nothing was stated, and this cohort's fit measured each sample's
//!   homozygote excess: how much less heterozygous it is than the fit's own allele frequencies
//!   predict. **Circular, and the run says so** rather than hiding it — it is the only fitted
//!   source since the runs-of-homozygosity estimator was removed.
//! - **`defaulted`** — nothing was stated and nothing could be fitted, so zero. **A single-sample
//!   run lands here even though the fit ran**, because one genome's totals cannot identify an
//!   excess and it comes out zero whatever the truth.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use clap::Args;
use thiserror::Error;

use crate::calling::parameters_file::{
    Autozygosity, DeclaredInbreeding, ParametersFile, ParametersFileError,
};
use crate::cli::detect_segments::{
    DetectSegmentsCliError, FEWEST_SAMPLES, open_the_summaries, segments_file_from,
};
use crate::cli::generate_psps::PSP_FILE_EXTENSION;
use crate::cli::psp_inputs::{PspArgumentRefusal, psps_named};
use crate::cli::run_ground::{self, GroundError};
use crate::cli::run_output::{FileNotWritten, write_replacing};
use crate::cli::segments_of_the_run::{
    SegmentsOfTheRun, SegmentsOfTheRunError, digest_of, path_beside, psp_set_digest_of,
};
use crate::parameter_estimation::joint::census::{
    CohortCensusEvidence, KeptLociPlaces, LeftOutLoci, SampleCensusEvidence,
};
use crate::parameter_estimation::joint::fit::{
    DuplicatedPositions, EarlierFit, FrequencyDensity, JointFitConfig, SiteClassNoise,
};
use crate::parameter_estimation::joint::loci::{ReferenceDigest, SelectionError, UnambiguousRuns};
use crate::parameter_estimation::joint::sequencing_batches::SequencingBatches;
use crate::parameter_estimation::joint::ssr_fit::penalised_fit::PenalisedFitConfig;
use crate::parameter_estimation::progress::StageProgress;
use crate::read::input::read_groups::ReadGroups;
use crate::reference_info::{
    ReferenceCheck, ReferenceInfo, ReferenceInfoError, read_reference_observing_or_creating_fai,
};
use crate::repeat_catalog::RepeatCatalogHeader;
use crate::run::{
    CensusCohortError, CensusPlan, CensusSelection, CensusesToRegenerate, CohortFitError,
    OpenPspCohort, RunError, Segmentation, THE_COMMAND_THAT_REWRITES_A_PSP,
    each_census_in_the_cohorts_psps, every_read_group_pooled, fit_a_cohort,
    fitted_inbreeding_with_groups, parameters_file_of, parameters_from_the_fit, read_groups_of,
    the_censuses_as_one_cohort, what_the_heads_say_about_every_census_in_a_cohort,
    what_the_run_says_about_every_census_in_a_cohort,
};
use crate::segment_detection::file::{CohortInFile, text_of};
use crate::types::{ContigId, InbreedingF, Ploidy, ReadGroupId};

mod first_pass_misplacement;
mod inbreeding_segments;
mod misplacement;
mod sequencing_batches_file;
#[cfg(test)]
mod tests;

pub use inbreeding_segments::AutozygosityStepError;
use sequencing_batches_file::DeclaredSampleBatches;

#[cfg(test)]
/// What this subcommand is called on the command line.
pub const SUBCOMMAND: &str = "estimate-parameters";

/// Fit a cohort's parameters from its censuses and write them as a parameters file.
#[derive(Debug, Args)]
pub struct EstimateParametersArgs {
    /// The reference FASTA the psps' samples were aligned to.
    #[arg(long)]
    pub reference: PathBuf,

    /// The repeat catalogue the psps were written with. Defaults to
    /// `<reference>.repeats.parquet`.
    #[arg(long)]
    pub catalog: Option<PathBuf>,

    /// A psp file, or a directory whose `.psp` files are all read. Repeat the option.
    ///
    /// Give the whole cohort: each sample is judged beside the others, in the fits and in the
    /// search for its duplicated segments.
    #[arg(long = "psp", required = true, num_args = 1..)]
    pub psps: Vec<PathBuf>,

    /// Where to write the parameters file, which `call-from-psps --parameters` reads.
    ///
    /// Each sample's segments are written beside it, as `<output>.segments.tsv`, and
    /// `call-from-psps` reads both, so keep the two files together. A duplicated segment is one
    /// that a sample carries in more copies than the reference has, whose copies' differences look
    /// like heterozygotes. An inbred one is where its two chromosome copies are identical because
    /// both come from one recent ancestor.
    ///
    /// With five samples or more, the segments are found first, and each sample is left out of the
    /// fits in those it carries duplicated. With fewer, a duplication cannot be told from uneven
    /// depth, so only the inbreeding along each genome is estimated, after the fits.
    #[arg(long)]
    pub output: PathBuf,

    /// Replace the parameters file, the segments file beside it and the log if they are already
    /// there.
    #[arg(long)]
    pub force: bool,

    /// Where to write the run's log. Defaults to `pvc_call_parameters.log` beside the parameters
    /// file.
    #[arg(long)]
    pub log: Option<std::path::PathBuf>,

    /// Copies of each chromosome in every sample. Only 2 is fitted; for another ploidy, call with
    /// `--defaults`.
    #[arg(long, default_value_t = 2)]
    pub ploidy: u8,

    /// The inbreeding coefficient of every sample, from 0 up to but not including 1, instead of
    /// fitting each sample's.
    ///
    /// Without it, each sample's coefficient is fitted from how much less heterozygous it is
    /// than the cohort's allele frequencies predict. Give it when you know how the material was
    /// bred: `--inbreeding 0` states that no sample is inbred, which is a claim, where leaving it
    /// out asks for the measured value. The file marks which it holds. The coefficient is used
    /// along the whole genome; duplicated segments are still looked for.
    #[arg(long)]
    pub inbreeding: Option<f64>,

    /// Threads to use; 0 uses every core. The fitted numbers are the same at any number.
    #[arg(long, default_value_t = 0)]
    pub threads: usize,

    /// Which samples were sequenced together, to estimate their contamination.
    ///
    /// Contamination is the share of a library's reads that came from another individual. It is
    /// estimated only with this file: two tab-separated columns, a sample name and a batch name,
    /// one sample a line (`#` starts a comment). A batch is a set of samples that could have
    /// contaminated one another, such as one sequencing experiment. Each listed sample's
    /// contamination is fitted against the other samples of its batch, so a batch needs two or
    /// more. A sample not listed is taken as uncontaminated.
    ///
    /// At about 2 reads a position, contamination of a few percent is not detected, so an
    /// estimate of 0 there does not show that a sample is clean.
    #[arg(long, value_name = "FILE")]
    pub sequencing_batches: Option<PathBuf>,

    /// **Removed; a run that gives it is refused** with
    /// [`EstimateParametersCliError::RemovedOption`]. Contamination is off unless
    /// `--sequencing-batches` names the samples to estimate it for, so there is nothing left to
    /// skip. Hidden from `--help`, and kept so that a script still passing it is told why.
    #[arg(long, hide = true)]
    pub skip_contamination: bool,

    /// A parameters file an earlier run of this command wrote, to start the SNP/indel fit from.
    ///
    /// For a cohort that has grown by a few samples since that run: the fit starts from the earlier
    /// run's numbers rather than searching from its usual starting points, and a sample or read
    /// group the earlier run did not have starts at the median of those it did. Every number is
    /// still fitted, so the answer is the one a run without this option reaches, to within the
    /// fit's stopping rule — about a tenth of a standard error. A file holding fewer than half of
    /// these samples or of their read groups is not used, and the log says so; nor is it when the
    /// fit from it does not converge, or when fewer than two samples have reads.
    #[arg(long, value_name = "FILE", help_heading = "Advanced")]
    pub start_from: Option<PathBuf>,

    /// A segments file already made for these same psps, to use instead of looking for the
    /// segments again.
    ///
    /// The `<output>.segments.tsv` that a run left when its fit failed or was stopped, or the file
    /// of `pvc dev detect-segments`. It is copied beside the parameters file, unless it is there
    /// already.
    #[arg(
        long,
        value_name = "FILE",
        conflicts_with = "no_duplicated_segments",
        help_heading = "Advanced"
    )]
    pub segments: Option<PathBuf>,

    /// Fit without looking for duplicated segments, to compare with a run that does.
    ///
    /// The fits then read every sample everywhere, and `call-from-psps` calls it everywhere and
    /// leaves duplications to its final filter. Each sample's inbreeding along its genome is
    /// estimated after the fits. This is what is always done with fewer than five samples.
    #[arg(long, help_heading = "Advanced")]
    pub no_duplicated_segments: bool,

    /// **Removed; a run that gives it is refused** with
    /// [`EstimateParametersCliError::RemovedOption`]. It chose how many repeat-tract strata the
    /// earlier fit held a per-stratum likelihood table for at once. The penalised fit builds a
    /// table for each class (the class's distinct rows of read counts) but holds only one class's
    /// table at a time, whatever the thread count, so its memory is fixed and there is nothing
    /// left for the option to choose. Hidden from `--help`, and kept so that a script still
    /// passing it is told why rather than told the option does not exist.
    #[arg(long, value_name = "N", hide = true)]
    pub str_param_estimates_at_once: Option<String>,
}

/// Everything that can stop an `estimate-parameters` run.
#[non_exhaustive]
#[derive(Debug, Error)]
pub enum EstimateParametersCliError {
    /// The run's log could not be opened.
    #[error(transparent)]
    Log(#[from] crate::cli::run_output::LogFileError),

    /// The `--sequencing-batches` file could not be read, or does not describe this run.
    #[error("--sequencing-batches {}: {why}", path.display())]
    SequencingBatches {
        /// The file.
        path: PathBuf,
        /// Why not.
        why: String,
    },

    /// The `--start-from` file could not be used.
    #[error("--start-from {}: {why}", path.display())]
    StartFrom {
        /// The file.
        path: PathBuf,
        /// Why not.
        why: String,
    },

    /// The reference could not be read.
    #[error("reading the reference {}", path.display())]
    Reference {
        /// The FASTA.
        path: PathBuf,
        /// What the reader said.
        #[source]
        source: ReferenceInfoError,
    },

    /// The reference holds no unambiguous stretch to select positions from.
    #[error("choosing this run's census positions")]
    CensusGround {
        /// What the selection said.
        #[source]
        source: SelectionError,
    },

    /// The ground could not be built.
    #[error("working out what ground this run covers")]
    Ground(#[from] GroundError),

    /// The selection could not be rebuilt.
    #[error("rebuilding the census selection these censuses were written against")]
    CensusNotPlanned {
        /// What the plan said.
        #[source]
        source: Box<RunError>,
    },

    /// A `--psp` naming a directory could not be listed.
    #[error("listing the psps in {}", path.display())]
    PspDirectory {
        /// The directory.
        path: PathBuf,
        /// What the filesystem said.
        #[source]
        source: std::io::Error,
    },

    /// A `--psp` directory holds no psp.
    #[error(
        "--psp {} holds no .{PSP_FILE_EXTENSION} file; name the files themselves, or point at \
         the --output-dir a generate-psps run wrote",
        path.display()
    )]
    NoPspsInDirectory {
        /// The directory.
        path: PathBuf,
    },

    /// **The run would hold more files open than this process may**: one a psp, checked before
    /// any is opened (`crate::open_files`).
    #[error(transparent)]
    NotEnoughFileDescriptors(#[from] crate::open_files::PspsOverTheLimit),

    /// The cohort's psps could not be opened as one cohort.
    #[error("opening the cohort of psps")]
    PspCohort {
        /// What the opener said.
        #[source]
        source: Box<RunError>,
    },

    /// `--reference` is not the reference the cohort's psps were walked against.
    ///
    /// **Refused before the census selection is rebuilt, and in words that blame the reference.**
    /// Left to the comparison of recorded settings, every census would be named as stale and the
    /// person told to regenerate — against this reference, which costs a quarter of an hour a
    /// sample at whole-genome scale and leaves every census refused again by the next fit with the
    /// right one.
    #[error(
        "{} is not the reference these psps were walked against; they name {walked_against}, so \
         run this fit again with that one, which regenerates nothing",
        path.display()
    )]
    WalkedAgainstAnotherReference {
        /// The FASTA this run was given.
        path: PathBuf,
        /// What the psps call the reference they were walked against — a file name and no
        /// directory, which is all a psp header holds.
        walked_against: String,
        /// The first psp that disagrees with it, and how.
        #[source]
        source: Box<RunError>,
    },

    /// The catalog this run reads is not the one the cohort's psps were walked with.
    ///
    /// **Refused before a segment is cut, for the reason a wrong reference is**: a census judged
    /// against a selection rebuilt from another catalog is named as stale, and regenerating it
    /// against that catalog fixes nothing. `difference` says which part of the catalog's header
    /// is not theirs.
    #[error(
        "the repeat catalog {} is not the one these psps were walked with: {difference}; run \
         this fit again with --catalog naming the one they were, which regenerates nothing",
        path.display()
    )]
    WalkedWithAnotherCatalog {
        /// The catalog this run read — the one `--catalog` named, or the one beside the reference.
        path: PathBuf,
        /// How it differs from the psps' own, as a clause.
        difference: String,
    },

    /// Some of the cohort's psps carry no census this build can fit from, or carry one recorded
    /// under settings this run does not use.
    ///
    /// **The message is the whole of what the user acts on**, so it is the error's own
    /// (`psp_census_pair.md` §4.3): a line a sample, and the command that rebuilds them.
    ///
    /// **Several lines, and no `#[source]`, where an error in this tree is usually one lowercase
    /// clause over a cause.** That is deliberate: this message is the product rather than a frame
    /// around a fault, and there is no underlying error to carry — the psps were read
    /// successfully and what they hold is the news.
    #[error("{report}")]
    CohortCannotBeFitted {
        /// The samples to regenerate, those whose psps would not read, and the command line.
        report: Box<CensusesToRegenerate>,
    },

    /// The cohort's censuses could not be read.
    #[error("reading the censuses in the psps")]
    Cohort {
        /// What the cohort said.
        #[source]
        source: Box<CensusCohortError>,
    },

    /// A census's misplacement sites could not be read.
    #[error("reading the misplacement fit's sites from the censuses")]
    MisplacementSites {
        /// What the census said.
        #[source]
        source: crate::parameter_estimation::joint::census::CensusError,
    },

    /// The cohort could not be fitted.
    #[error("fitting the cohort")]
    Fit {
        /// What the fit said.
        #[source]
        source: Box<CohortFitError>,
    },

    /// The ploidy or the inbreeding coefficient is not a value this run can use.
    #[error("{what} is not a value a run can be given: {value}")]
    NotAValue {
        /// Which flag.
        what: &'static str,
        /// What was typed.
        value: String,
    },

    /// A ploidy other than 2 was asked for. The fit models diploid genotypes only.
    ///
    /// **Refused before a psp is opened**, so the run does not read the whole cohort to find out.
    #[error(
        "--ploidy {ploidy}: estimate-parameters fits diploid samples only; \
         call at another ploidy with --defaults instead"
    )]
    NotDiploid {
        /// What was typed.
        ploidy: u8,
    },

    /// An option this command no longer has was given.
    ///
    /// **Refused rather than ignored**, so that a run cannot believe it chose something that no
    /// longer exists.
    #[error("{option} was removed: {why}; run again without it")]
    RemovedOption {
        /// The option, as typed.
        option: &'static str,
        /// Why it went, in a phrase.
        why: &'static str,
    },

    /// The output is already there and `--force` was not given.
    #[error("{} is already there; pass --force to replace it", path.display())]
    OutputAlreadyThere {
        /// The file that would be replaced.
        path: PathBuf,
    },

    /// The fit finished, and the parameters file it built is one a calling run would refuse to
    /// read, so no file was written.
    ///
    /// **A bug, not something the person typed.** The file is checked by the same validator a
    /// calling run applies before it scores with one, and the validator's refusal, which names
    /// the key and the class it sits on, is this error's source. Without the check the run would
    /// write the file and only the next run would refuse it — after the whole fit had been spent.
    #[error(
        "the parameters file this fit built would be refused by the run that reads it, so none \
         was written; this is a bug in this build, and the refusal that follows says where"
    )]
    RefusedByItsOwnReader {
        /// What the validator said.
        #[source]
        source: Box<ParametersFileError>,
    },

    /// The segments file is already there, and neither `--force` nor `--segments` with it was given.
    #[error(
        "{} is already there, the segments of an earlier run. If that run stopped before it wrote \
         its parameters, and the psps are the same, give --segments {} --force to use them instead \
         of looking again; or --force alone to look again and replace the file",
        path.display(),
        path.display()
    )]
    SegmentsAlreadyThere {
        /// The file that would be replaced.
        path: PathBuf,
    },

    /// Each sample's inbreeding along its genome could not be estimated.
    #[error(transparent)]
    InbreedingSegments(#[from] AutozygosityStepError),

    /// The segments could not be looked for.
    #[error(transparent)]
    Detection(#[from] DetectSegmentsCliError),

    /// The segments file could not be used.
    #[error(transparent)]
    Segments(#[from] SegmentsOfTheRunError),

    /// The parameters file or the segments file could not be written.
    #[error(transparent)]
    NotWritten(#[from] FileNotWritten),
}

/// Fit `--psp`'s cohort and write `--output`.
///
/// # Errors
///
/// See [`EstimateParametersCliError`]. The output path is judged before a census is opened, so a
/// run that cannot write its answer says so before spending the fit.
pub fn run_estimate_parameters(
    args: &EstimateParametersArgs,
) -> Result<(), EstimateParametersCliError> {
    if args.threads > 0 {
        // A pool already built means a second call in one process; the fit is the same at any
        // width, so that is not worth an error. The same line as the calling commands'.
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global();
    }
    // **Refused before the log opens**, so a run that would not write its answer leaves no log
    // claiming it ran; `fit_the_cohort` makes the same check for its other callers.
    refuse_results_already_there(args)?;
    let started = std::time::Instant::now();
    let log = args
        .log
        .clone()
        .unwrap_or_else(|| crate::cli::run_output::beside(&args.output, "pvc_call_parameters.log"));
    crate::cli::run_output::open_log(&log, args.force)?;
    say_what_this_run_does(args, &log)?;

    let FittedCohort {
        file,
        samples,
        psps,
        reference,
        segmentation,
        segments,
        tables_left_to_the_first_pass,
    } = fit_the_cohort(args)?;

    let segments_path = path_beside(&args.output);
    let walked = inbreeding_segments::WhatTheStepWalks {
        psps: &psps,
        reference: std::sync::Arc::clone(&reference),
        segmentation,
        duplicated: segments
            .as_ref()
            .map(SegmentsOfTheRun::duplicated)
            .unwrap_or_default(),
    };
    let file = if let Some(segments) = &segments {
        // **The segments are already beside the output.** The walk over the psps still fits the
        // misplacement tables of the samples too shallow for their own reads, where there are any.
        let mut file = if tables_left_to_the_first_pass {
            inbreeding_segments::fit_the_shallow_samples_tables(file, &args.output, walked)?
        } else {
            file
        };
        file.autozygosity = Some(Autozygosity {
            segments_file: Some(segments.digest().to_owned()),
            by_sample: Vec::new(),
        });
        a_file_the_next_run_can_read(file)?
    } else {
        // **Each sample's inbreeding along its genome, under the numbers just fitted**
        // (`local_autozygosity.md` §2, §6).
        let inbreeding_segments::EstimatedSegments {
            mut file,
            rows,
            samples,
        } = inbreeding_segments::estimate_the_segments(&file.to_toml(), &args.output, walked)?;
        let cohort = CohortInFile {
            duplications_looked_for: false,
            samples,
        };
        let text = text_of(psp_set_digest_of(&psps)?, &cohort, &reference.contig_list());
        file.autozygosity = Some(Autozygosity {
            segments_file: Some(digest_of(&text)),
            by_sample: rows,
        });
        let file = a_file_the_next_run_can_read(file)?;
        // **Before the parameters file**, which is never there without the segments it names.
        write_replacing(&segments_path, text.as_bytes())?;
        file
    };
    write_replacing(&args.output, file.to_toml().as_bytes())?;
    tracing::info!(
        "done: parameters of {samples} sample{} written to {}, and their segments to {}, in {}",
        if samples == 1 { "" } else { "s" },
        args.output.display(),
        segments_path.display(),
        crate::cli::run_output::elapsed_text(started.elapsed()),
    );
    tracing::info!("log: {}", log.display());
    Ok(())
}

/// **Refuse to replace the results of an earlier run** unless `--force` was given: the parameters
/// file, and the segments file beside it. One that a failed run left there may be the one `--segments`
/// names.
fn refuse_results_already_there(
    args: &EstimateParametersArgs,
) -> Result<(), EstimateParametersCliError> {
    if args.force {
        return Ok(());
    }
    if args.output.exists() {
        return Err(EstimateParametersCliError::OutputAlreadyThere {
            path: args.output.clone(),
        });
    }
    let path = path_beside(&args.output);
    let is_the_one_given = args.segments.as_deref().is_some_and(|given| {
        matches!(
            (given.canonicalize(), path.canonicalize()),
            (Ok(given), Ok(there)) if given == there
        )
    });
    if path.exists() && !is_the_one_given {
        return Err(EstimateParametersCliError::SegmentsAlreadyThere { path });
    }
    Ok(())
}

/// **The run's first words**: on the terminal, what it is doing and on how much; in the log, the
/// inputs by name (`doc/devel/ng/spec/command_line.md` §7.2, §7.3).
fn say_what_this_run_does(
    args: &EstimateParametersArgs,
    log: &std::path::Path,
) -> Result<(), EstimateParametersCliError> {
    let paths = psps_named_by(args)?;
    let threads = rayon::current_num_threads();
    tracing::info!(
        "pvc estimate-parameters: fitting parameters from {} psp file{}, {threads} thread{}",
        paths.len(),
        if paths.len() == 1 { "" } else { "s" },
        if threads == 1 { "" } else { "s" },
    );
    tracing::info!("log: {}", log.display());
    tracing::debug!("input: reference {}", args.reference.display());
    let catalog = run_ground::catalog_path_for(args.catalog.as_deref(), &args.reference);
    tracing::debug!("input: repeat catalogue {}", catalog.display());
    for psp in &paths {
        tracing::debug!("input: psp {}", psp.display());
    }
    tracing::debug!("output: {}", args.output.display());
    Ok(())
}

/// The SNP/indel fit's settings this run asked for: the defaults, at the run's ploidy, and with
/// contamination estimated for the samples `--sequencing-batches` lists, if it was given.
fn ordinary_position_config(
    ploidy: Ploidy,
    batches: Option<&DeclaredSampleBatches>,
) -> JointFitConfig {
    JointFitConfig {
        ploidy,
        contamination_batches: batches.map(DeclaredSampleBatches::for_the_fit),
        ..JointFitConfig::default()
    }
}

/// **The `--sequencing-batches` file's text**, read before any psp is opened so that a missing
/// file costs nothing; it is checked against the run's samples once they are known.
fn the_batches_files_text(
    args: &EstimateParametersArgs,
) -> Result<Option<(PathBuf, String)>, EstimateParametersCliError> {
    args.sequencing_batches
        .as_ref()
        .map(|path| {
            std::fs::read_to_string(path)
                .map(|text| (path.clone(), text))
                .map_err(|source| EstimateParametersCliError::SequencingBatches {
                    path: path.clone(),
                    why: format!("could not be read: {source}"),
                })
        })
        .transpose()
}

/// The repeat-tract fit's settings: production's, which no option changes.
fn repeat_tract_config() -> PenalisedFitConfig {
    PenalisedFitConfig::production()
}

/// **Refuse an option this command no longer has**, before anything is read.
fn refuse_removed_options(args: &EstimateParametersArgs) -> Result<(), EstimateParametersCliError> {
    if args.str_param_estimates_at_once.is_some() {
        return Err(EstimateParametersCliError::RemovedOption {
            option: "--str-param-estimates-at-once",
            why: "the repeat-tract fit now holds one class's table of read counts at a time, \
                  whatever the thread count, so there is no number to choose",
        });
    }
    if args.skip_contamination {
        return Err(EstimateParametersCliError::RemovedOption {
            option: "--skip-contamination",
            why: "contamination is estimated only for the samples --sequencing-batches lists, so \
                  without that option it is already skipped",
        });
    }
    Ok(())
}

/// Where a run takes its duplicated and inbred segments from, before its fits.
enum SegmentsFrom<'a> {
    /// They are looked for in the psps' summaries.
    ThePsps,
    /// The `--segments` file.
    AFile(&'a Path),
    /// Nobody looks for duplicated ones.
    Nowhere,
}

/// What the fits hand on: the parameters file as they leave it, and what the step that estimates
/// the inbreeding segments walks the psps with.
struct FittedCohort {
    /// The parameters file, without the inbreeding segments' section.
    file: ParametersFile,
    /// How many samples it was fitted from.
    samples: usize,
    /// The cohort's psps, every directory expanded.
    psps: Vec<PathBuf>,
    /// The reference, read with its checksums.
    reference: std::sync::Arc<ReferenceInfo>,
    /// The ground the psps were walked over, cut by their repeat criteria.
    segmentation: Segmentation,
    /// The segments found before the fits, for the samples in name order; `None` where duplicated
    /// ones were not looked for.
    segments: Option<SegmentsOfTheRun>,
    /// Whether a sample's misplacement table is fitted by the walk over the psps and not from its
    /// census.
    tables_left_to_the_first_pass: bool,
}

/// The fits alone, as a parameters file and its sample count — which is what lets a test read
/// the file rather than parse it back off disk.
#[cfg(test)]
fn fit_and_assemble(
    args: &EstimateParametersArgs,
) -> Result<(ParametersFile, usize), EstimateParametersCliError> {
    fit_the_cohort(args).map(|fitted| (fitted.file, fitted.samples))
}

/// **The segments and the fits**, with the writing of the parameters, and the inbreeding along the
/// genome of a run that looked for no duplicated segment, left to the caller. The segments found are
/// written to their file before the fits begin.
fn fit_the_cohort(
    args: &EstimateParametersArgs,
) -> Result<FittedCohort, EstimateParametersCliError> {
    refuse_removed_options(args)?;
    let ploidy =
        Ploidy::try_new(args.ploidy).map_err(|_| EstimateParametersCliError::NotAValue {
            what: "--ploidy",
            value: args.ploidy.to_string(),
        })?;
    if ploidy.get() != 2 {
        return Err(EstimateParametersCliError::NotDiploid {
            ploidy: ploidy.get(),
        });
    }
    let declared = match args.inbreeding {
        None => DeclaredInbreeding::nothing_said(),
        Some(coefficient) => DeclaredInbreeding::one_value_for_every_sample(
            InbreedingF::try_new(coefficient).map_err(|_| {
                EstimateParametersCliError::NotAValue {
                    what: "--inbreeding",
                    value: coefficient.to_string(),
                }
            })?,
        ),
    };
    // **Before a census is opened**, so a run that cannot write its answer does not spend a fit
    // finding out.
    refuse_results_already_there(args)?;
    let batches_file = the_batches_files_text(args)?;
    let psps = psps_named_by(args)?;
    let segments_from = if let Some(path) = &args.segments {
        SegmentsFrom::AFile(path)
    } else if args.no_duplicated_segments {
        tracing::info!(
            "duplicated segments: not looked for (--no-duplicated-segments); each sample's \
             inbreeding along its genome is estimated after the fits"
        );
        SegmentsFrom::Nowhere
    } else if psps.len() < FEWEST_SAMPLES {
        tracing::info!(
            "duplicated segments: not looked for: with fewer than {FEWEST_SAMPLES} samples a \
             duplication cannot be told from uneven depth, and calling leaves duplications to its \
             final filter; each sample's inbreeding along its genome is estimated after the fits"
        );
        SegmentsFrom::Nowhere
    } else {
        // Psps too old to be looked in are refused now, not once the reference has been read.
        open_the_summaries(&psps)?;
        SegmentsFrom::ThePsps
    };

    if !matches!(segments_from, SegmentsFrom::Nowhere) {
        inbreeding_segments::warn_of_variables_without_effect();
    }
    let OpenedCensuses {
        mut cohort,
        mut evidence,
        plan,
        segmentation,
        with_checksums,
    } = open_the_censuses(args)?;
    let contig_of = contig_id_of(&plan);
    let pooled = every_read_group_pooled(&evidence);
    let read_groups = read_groups_of(&evidence, cohort.paths());
    let reference = ReferenceDigest::of(&with_checksums).map_err(|source| {
        EstimateParametersCliError::CensusNotPlanned {
            source: Box::new(RunError::CensusNotPlanned {
                source: Box::new(source),
            }),
        }
    })?;
    let batches = batches_file
        .map(|(path, text)| {
            let samples: Vec<&str> = read_groups
                .read_groups_per_sample()
                .iter()
                .map(|sample| &*sample.sample)
                .collect();
            DeclaredSampleBatches::parse(&text, &samples)
                .map_err(|why| EstimateParametersCliError::SequencingBatches { path, why })
        })
        .transpose()?;
    if let Some(batches) = &batches {
        tracing::info!(
            "contamination: estimated for {} sample(s) in {} sequencing batch(es); the other \
             samples are taken as uncontaminated",
            batches.batch_of.len(),
            batches.names.len()
        );
    }
    let mut generic = ordinary_position_config(ploidy, batches.as_ref());
    // **Each sample's route to its misplacement table**, read from its psp's header by the same
    // function `estimate-parameters`' first pass reads it with. The deep samples' `E[1 − p]` is
    // measured inside the joint fit, where the census positions are already lent.
    let misplacement_shapes = cohort.misplacement_shapes();
    generic.reference_in_foreign_for = misplacement::deep_samples(&misplacement_shapes);
    generic.earlier_fit = args
        .start_from
        .as_deref()
        .map(|path| the_earlier_fit(path, &read_groups, &reference))
        .transpose()?;
    // **The segments, once nothing typed can stop the run any more**, and before the fits.
    let sample_names: Vec<String> = cohort.sample_names().map(str::to_owned).collect();
    let psps = cohort.paths().to_vec();
    let found = match segments_from {
        SegmentsFrom::Nowhere => None,
        SegmentsFrom::AFile(path) => {
            let text = std::fs::read_to_string(path).map_err(|source| {
                SegmentsOfTheRunError::Unreadable {
                    path: path.to_owned(),
                    source,
                }
            })?;
            Some((path.to_owned(), text))
        }
        SegmentsFrom::ThePsps => {
            // **The cohort is closed meanwhile**: the run was checked to be allowed one open file a
            // psp, and the search opens each psp again.
            drop(cohort);
            let text = segments_file_from(&mut open_the_summaries(&psps)?, &psps, &args.reference)?;
            cohort = OpenPspCohort::open(&psps)
                .map_err(|source| EstimateParametersCliError::PspCohort {
                    source: Box::new(source),
                })?
                .in_sample_name_order();
            Some((path_beside(&args.output), text))
        }
    };
    let segments = match found {
        None => None,
        Some((path, text)) => {
            let segments = SegmentsOfTheRun::of_text(
                &path,
                &text,
                &psps,
                &sample_names,
                &with_checksums.contig_list(),
            )?;
            if !segments.duplications_looked_for() {
                return Err(SegmentsOfTheRunError::NotLookedFor { path }.into());
            }
            let beside = path_beside(&args.output);
            write_replacing(&beside, text.as_bytes())?;
            tracing::info!(
                "segments: written to {0}. If this run stops before it ends, give --segments {0} \
                 --force to the next one, which then does not look for them again",
                beside.display()
            );
            segments.say_what_is_duplicated();
            leave_the_duplicated_segments_out(&mut evidence, &plan, &contig_of, &segments);
            Some(segments)
        }
    };
    let fit = fit_a_cohort(
        &mut evidence,
        &plan.loci,
        &contig_of,
        &pooled,
        &generic,
        &repeat_tract_config(),
    )
    .map_err(|source| EstimateParametersCliError::Fit {
        source: Box::new(source),
    })?;

    let samples = evidence.len();
    // **One list, resolved once, handed to both the run and the file.** The ladder is
    // `DeclaredInbreeding`'s: what the operator stated, else what this fit measured, else the
    // default — joined to the run's samples by name, and carrying which of the three it was.
    //
    // **Where the cohort splits into genetic groups, the fitted rung is each sample's coefficient
    // against its own groups' frequencies** (`cohort_groups_prior.md` §5): calling then builds its
    // prior from those groups, and the homozygote excess, measured against the pooled
    // frequencies, would count the deficit the groups explain a second time.
    let inbreeding = declared.of_each_sample_over(
        &read_groups,
        &fitted_inbreeding_with_groups(
            &fit.generic.hom_excess,
            fit.generic.genetic_groups.as_ref(),
            evidence.sample_names(),
        ),
    );
    let batching = batches.as_ref().map_or_else(
        || SequencingBatches::all_together(&read_groups),
        |batches| batches.for_the_run(&read_groups),
    );
    let parameters =
        parameters_from_the_fit(&fit, &evidence, &pooled, &inbreeding, ploidy, batching);
    let terms = evidence
        .terms()
        .expect("a cohort of one or more samples records terms")
        .clone();
    // **The deep read groups' tables, floors and foreign shares** (`read_stray.md` §3.3), from
    // the site sample each census keeps, each site first scored under the parameters just built
    // as the first pass would have scored it.
    let started = std::time::Instant::now();
    let misplacement = misplacement::section_from_the_census(
        &mut evidence,
        &cohort,
        &misplacement_shapes,
        &fit.generic,
        &parameters.view(),
    )
    .map_err(|source| EstimateParametersCliError::MisplacementSites { source })?;
    for line in
        misplacement::lines_for_what_was_not_fitted(&misplacement_shapes, misplacement.as_ref())
    {
        crate::parameter_estimation::progress::note(line);
    }
    if let Some(section) = &misplacement {
        crate::parameter_estimation::progress::note(format!(
            "misplacement: {} read group(s) of {} deep sample(s) fitted from the census in \
             {:.1} s",
            section.read_groups.len(),
            misplacement_shapes
                .iter()
                .filter(|sample| sample.route
                    == crate::parameter_estimation::misplacement_table::SampleRoute::OwnReads)
                .count(),
            started.elapsed().as_secs_f64()
        ));
    }
    let mut file = parameters_file_of(
        &parameters,
        &read_groups,
        &inbreeding,
        &reference,
        &terms,
        segmentation.inputs().repeat_tract_criteria(),
        &fit.generic,
        &fit.tracts_left_out,
    );
    file.misplacement = misplacement;
    let tables_left_to_the_first_pass = cohort.read_stray().is_ok_and(|model| {
        model == crate::read::misplacement::ReadStray::On
            && misplacement_shapes.iter().any(|sample| {
                sample.route
                    == crate::parameter_estimation::misplacement_table::SampleRoute::SettledSites
            })
    });
    Ok(FittedCohort {
        file: a_file_the_next_run_can_read(file)?,
        samples,
        psps,
        reference: with_checksums,
        segmentation,
        segments,
        tables_left_to_the_first_pass,
    })
}

/// **The SNP/indel fit's numbers from an earlier run's file, matched to this run** — what
/// `--start-from` hands the fit ([`EarlierFit`]).
///
/// A read group is matched on its sample, its `@RG ID` and its library together — the key a
/// calling run joins a file on, with the library added because a rate fitted under another
/// library's name is another library's — and a sample on its name. What does not match is left
/// out, and starts at the median of what did.
///
/// # Errors
///
/// [`EstimateParametersCliError::StartFrom`] for a file that cannot be read, is not a parameters
/// file this build reads, was fitted against another reference, or holds no `[snp_indel_fit]`
/// table — which a file written before format 10 does not.
fn the_earlier_fit(
    path: &Path,
    read_groups: &ReadGroups,
    reference: &ReferenceDigest,
) -> Result<EarlierFit, EstimateParametersCliError> {
    let refused = |why: String| EstimateParametersCliError::StartFrom {
        path: path.to_owned(),
        why,
    };
    let text = std::fs::read_to_string(path)
        .map_err(|source| refused(format!("could not be read: {source}")))?;
    let file = ParametersFile::from_toml(&text)
        .and_then(|file| file.validate().map(|()| file))
        .map_err(|source| {
            refused(format!(
                "is not a parameters file this build reads: {source}"
            ))
        })?;
    if !file.was_fitted_against(reference) {
        return Err(refused(
            "was fitted against another reference, whose positions are not this run's".to_owned(),
        ));
    }
    let Some(fit) = &file.snp_indel_fit else {
        return Err(refused(
            "holds no `[snp_indel_fit]` table, which a file written before format 10 does not; \
             run without --start-from"
                .to_owned(),
        ));
    };
    let lanes: BTreeMap<(&str, &str, &str), ReadGroupId> = read_groups
        .iter()
        .map(|(id, group)| ((&*group.sample, &*group.id, &*group.library.value), id))
        .collect();
    let this_runs: BTreeMap<u32, ReadGroupId> = file
        .fitted_from
        .read_groups
        .iter()
        .filter_map(|row| {
            let key = (
                row.sample.as_str(),
                row.declared_id.as_str(),
                row.library.as_str(),
            );
            Some((row.read_group, *lanes.get(&key)?))
        })
        .collect();
    Ok(EarlierFit {
        noisy_share: Some(fit.mismapped_share),
        density: Some(FrequencyDensity {
            p_invariant: fit.invariant_share,
            p_fixed_alt: fit.fixed_non_reference_share,
            a: fit.segregating_shape_a,
            b: fit.segregating_shape_b,
        }),
        duplicated: file
            .duplicated_positions
            .as_ref()
            .map(|duplicated| DuplicatedPositions {
                share: duplicated.duplicated_share.value,
                carrier_a: duplicated.carrier_shape_a.value,
                carrier_b: duplicated.carrier_shape_b.value,
            }),
        noise: fit
            .by_read_group
            .iter()
            .filter_map(|row| {
                Some((
                    *this_runs.get(&row.read_group)?,
                    SiteClassNoise {
                        clean: row.ordinary_error_rate,
                        noisy: row.mismapped_error_rate,
                    },
                ))
            })
            .collect(),
        hom_excess: fit
            .by_sample
            .iter()
            .map(|row| (row.sample.clone(), row.homozygote_excess))
            .collect(),
    })
}

/// **The file a fit built, refused here if a calling run would refuse it** — so the run stops
/// with the validator's message and writes nothing, rather than writing a file the next run
/// cannot use.
///
/// The writer checks some of what the validator checks on its own (a concentration with no F,
/// a concentration error with no F error), one assert at a time; this is the one call that
/// covers every mismatch between the two, including one a future fit introduces.
///
/// # Errors
///
/// [`EstimateParametersCliError::RefusedByItsOwnReader`], carrying the validator's refusal.
pub(crate) fn a_file_the_next_run_can_read(
    file: ParametersFile,
) -> Result<ParametersFile, EstimateParametersCliError> {
    file.validate()
        .map_err(|source| EstimateParametersCliError::RefusedByItsOwnReader {
            source: Box::new(source),
        })?;
    Ok(file)
}

/// **A cohort's psps opened as a cohort, their censuses read, judged against this run's settings
/// and assembled, and the reference and catalog they were walked against read and checked** —
/// everything `estimate-parameters` does before it fits.
pub struct OpenedCensuses {
    /// The psps, opened together and put in the order of their sample names.
    ///
    /// **Its read-group table is not the evidence's numbering**: within a sample it keeps the
    /// header's order, where the evidence's is by declared ID. The run's table is built from the
    /// evidence ([`read_groups_of`]); this one is for mapping a psp's own records.
    pub cohort: OpenPspCohort,
    /// Their censuses, as one cohort, samples in name order and each sample's read groups in
    /// the order of their declared IDs.
    pub evidence: CohortCensusEvidence,
    /// The selection rebuilt from the reference and catalog, and the run's contigs.
    pub plan: CensusPlan,
    /// The ground the psps were walked over, cut by their repeat-tract criteria.
    pub segmentation: Segmentation,
    /// The reference, read with its checksums.
    pub with_checksums: std::sync::Arc<ReferenceInfo>,
}

/// **Open a run's psps and their censuses**, refusing a cohort that cannot be fitted for any of the
/// reasons `estimate-parameters` names ([`OpenedCensuses`]).
///
/// # Errors
///
/// Every refusal `estimate-parameters` makes before its fit begins.
pub fn open_the_censuses(
    args: &EstimateParametersArgs,
) -> Result<OpenedCensuses, EstimateParametersCliError> {
    let paths = psps_named_by(args)?;
    // **The psps are opened as a cohort, by the opener every psp-taking command shares**: it
    // reads each header and refuses a set that was not walked as one — two files naming one
    // sample, or walked over different ground, or under a different catalog or different
    // repeat-tract criteria (`psp_census_pair.md` §6). No block is decoded by any of it.
    let mut cohort =
        OpenPspCohort::open(&paths).map_err(|source| EstimateParametersCliError::PspCohort {
            source: Box::new(source),
        })?;
    // **A cohort whose reads were not prepared alike is refused here too**, and what the files
    // record goes into the log (`run_streaming.md` §6.2): the fit is of the same reads the
    // calling run will be refused over.
    let written = cohort.how_the_files_were_written().map_err(|source| {
        EstimateParametersCliError::PspCohort {
            source: Box::new(source),
        }
    })?;
    crate::cli::psp_inputs::say_how_the_psps_were_written(&written);
    // **Every psp of the cohort is judged, and only then does the run stop** (spec §4.1, §4.3).
    // A cohort with three stale censuses is a message about three samples and not about the first
    // one: rebuilding one census is a quarter of an hour, so a refusal that named them one at a
    // time would cost that wait once a stale sample, in series, to learn a job that fits in one
    // message.
    //
    // **And before the reference is opened**, which is what makes it immediate: judging a psp is
    // one seek and ten bytes, where reading a human reference is minutes. The third cause a
    // census can be stale for — recorded under other settings than this run's — is the one this
    // cannot see, and it is caught below, once the reference has been read and the selection
    // rebuilt.
    if let Some(report) = CensusesToRegenerate::of(
        what_the_heads_say_about_every_census_in_a_cohort(&mut cohort),
        || the_command_that_rewrites(args),
    ) {
        return Err(EstimateParametersCliError::CohortCannotBeFitted {
            report: Box::new(report),
        });
    }
    // **One order for the cohort, whatever order its psps were typed in** (spec
    // `str_penalised_fit.md` §3; arch §2.4a): samples by the name in each psp's header here, and
    // read groups within a sample by their declared ID where the censuses are assembled, below.
    // The fit numbers samples and read groups in the order the cohort is held and sums in that
    // numbering, so a cohort held as typed fitted to a file that depended on the typing — on
    // tomato2, two orders of four psps gave inbreeding coefficients differing in the fourth
    // figure. The written file lists samples in name order, which `parameters_file.md` §6
    // allows: calling joins its rows by sample name and `@RG ID`.
    //
    // **After the head's report and not before**, so that report names stale psps in the order
    // they were typed. Nothing has been summed yet: every census is read below, in this order.
    let cohort = cohort.in_sample_name_order();
    // **The censuses come out of the psps' trailers**, read lazily: their headers and directories
    // now, a section when the fit asks for it (spec §5).
    //
    // **Each one apart, and not yet a cohort.** Assembling them compares the samples with each
    // other, and a refusal from that names two samples and nothing to do. Judged against this
    // run's own settings once the selection is rebuilt, below, every stale sample is named and so
    // is the fix.
    let setup = StageProgress::begin(format!(
        "reading the censuses of {} psp(s) and the reference",
        paths.len()
    ));
    let censuses = each_census_in_the_cohorts_psps(&cohort).map_err(|source| {
        EstimateParametersCliError::Cohort {
            source: Box::new(source),
        }
    })?;

    // **Read with an observer**, because the selection has to know where the reference is
    // sequence at all: a position inside a run of `N` has no base to compare a read against.
    let mut callable = UnambiguousRuns::default();
    let with_checksums = std::sync::Arc::new(
        read_reference_observing_or_creating_fai(
            args.reference.clone(),
            ReferenceCheck::VerifyAgainstIndex,
            &mut callable,
        )
        .map_err(|source| EstimateParametersCliError::Reference {
            path: args.reference.clone(),
            source,
        })?,
    );
    let unambiguous = callable
        .into_selectable()
        .map_err(|source| EstimateParametersCliError::CensusGround { source })?;
    // **The reference against the psps, before anything is built from it.** A selection rebuilt
    // from another reference differs from every census, and the comparison below would name each
    // one as stale with the fix *regenerate* — the wrong fix, since rebuilt against this reference
    // every census would be refused again by the next fit with the right one. The catalog is
    // opened after this for the same reason: a catalog built on the right reference would be
    // refused against a wrong one, blaming the one file that is correct.
    cohort
        .refuse_a_reference_it_was_not_walked_against(&with_checksums)
        .map_err(
            |source| EstimateParametersCliError::WalkedAgainstAnotherReference {
                path: args.reference.clone(),
                walked_against: cohort
                    .the_reference_the_psps_were_walked_against()
                    .to_string(),
                source: Box::new(source),
            },
        )?;

    // **The ground and what it is cut with come out of the cohort's psps**, not off this
    // command line (spec §6). The five flags that used to supply the criteria were values a
    // person had to retype from a walk that had already recorded them; they are gone, and there
    // is nothing here to type wrongly.
    //
    // **They are the first psp's, and what makes one psp enough is the cohort opener**: it
    // compares all three settings across every file and refuses a cohort that disagrees, naming
    // the two samples and the field (`OpenPspCohort::open`). Take that away and this line is the hazard spec §6
    // describes — a selection built from the first psp's settings that the rest cannot match.
    //
    // **And a census written under other criteria is still named**, below: its recorded settings
    // include the criteria its positions were chosen under, and they are compared with this
    // run's. The fit's own comparison of the positions kept catches a difference only where it
    // moves one of them — on tomato about 1 position in 400 is kept (spec §2) — so it is the
    // backstop and not the check.
    let analysed = cohort.analysed_regions().clone();
    // **Psps written with `--generic-path-only` read no catalog**, and neither does this run: its
    // census keeps ordinary sequence only, and its fit has no repeat tract to fit stutter from, so
    // the file it writes holds an empty stutter section (`command_line.md` §4.4.1).
    let (catalog, segmentation) =
        match run_ground::sorting_of_the_psps(cohort.segmentation_inputs()) {
            Some((setting, walked_with)) => {
                let criteria = walked_with.repeat_tract_criteria.clone();
                let catalog_path =
                    run_ground::catalog_path_for(args.catalog.as_deref(), &args.reference);
                let catalog =
                    run_ground::open_catalog(&catalog_path, &args.reference, &with_checksums)?;
                // **The catalog against the psps, before a segment is cut** (spec §6). Cut with the psps'
                // criteria, a catalog that is not theirs can fail as one too coarse to serve them — true, and
                // a message about the file's contents where the fault is which file was named.
                refuse_a_catalog_the_psps_were_not_walked_with(
                    &catalog_path,
                    catalog.header(),
                    &walked_with.catalog,
                )?;
                let segmentation = run_ground::segments_cut_from(
                    &catalog,
                    &catalog_path,
                    setting,
                    &criteria,
                    run_ground::CriteriaSource::ThePspHeaders,
                    &analysed,
                )?;
                (Some(catalog), segmentation)
            }
            None => {
                run_ground::refuse_a_catalog_the_psps_never_read(args.catalog.as_deref())?;
                (None, run_ground::segments_without_a_catalog(&analysed))
            }
        };
    let plan = CensusPlan::of_run(
        CensusSelection::SHIPPED,
        catalog.as_ref(),
        &analysed,
        &unambiguous,
        &with_checksums,
        segmentation.inputs().repeat_tract_criteria(),
    )
    .map_err(|source| EstimateParametersCliError::CensusNotPlanned {
        source: Box::new(source),
    })?;
    drop(catalog);

    // **Every census against the settings this run records under, and every stale one named**
    // (spec §4.1, §4.2's third row). The reference and the catalog were just proven to be the
    // psps' own, so a census that differs from the run differs from its own psp or was written by
    // a build that chooses positions differently — and regenerating is the fix for both.
    //
    // **After the reference is read, where the head's refusal comes before it**, because the run's
    // settings include a digest of the reference's bases and of the positions it keeps. So a
    // cohort with one psp carrying no census and another recorded under a different budget is
    // refused for the first alone, before the reference is opened — and that costs the person
    // nothing, because the command that refusal prints covers every psp given and
    // `regenerate-census` rebuilds both: its own skip rule is all three causes, the selection
    // included, since it rebuilds the selection anyway (spec §8).
    if let Some(report) = CensusesToRegenerate::of(
        what_the_run_says_about_every_census_in_a_cohort(
            &cohort,
            &censuses,
            &plan.recording_terms(),
        ),
        || the_command_that_rewrites(args),
    ) {
        return Err(EstimateParametersCliError::CohortCannotBeFitted {
            report: Box::new(report),
        });
    }
    // **What assembling can still refuse is damage**: every census now records this run's
    // settings, so two cannot disagree on them, and two psps declaring one read group were refused
    // when the cohort was opened, from their headers.
    //
    // **Each sample's read groups in the order of their declared IDs**, the second half of the
    // cohort's one order; assembling then numbers them run-wide in (sample, declared ID) order.
    let evidence = the_censuses_as_one_cohort(
        censuses
            .into_iter()
            .map(SampleCensusEvidence::with_read_groups_in_declared_id_order)
            .collect(),
    )
    .map_err(|source| EstimateParametersCliError::Cohort {
        source: Box::new(source),
    })?;
    // **The evidence's sample order is the cohort's**, because each census was read out of its
    // psp in the cohort's order. `read_groups_of` pairs the two by position. That pairing is
    // checked one sample at a time, in release builds, by
    // `what_the_run_says_about_every_census_in_a_cohort` above, and assembling keeps that order;
    // this assertion only repeats the check over the assembled evidence.
    debug_assert!(
        evidence.sample_names().eq(cohort.sample_names()),
        "each census names the sample of the psp it is the trailer of",
    );

    setup.always(|into| {
        format!(
            "censuses and reference read, {into}; {} sample(s) holding {} read group(s)",
            evidence.len(),
            evidence.read_groups().len()
        )
    });
    Ok(OpenedCensuses {
        cohort,
        evidence,
        plan,
        segmentation,
        with_checksums,
    })
}

/// Take each sample's kept positions and repeat tracts in its duplicated segments out of its
/// census, and say how many.
fn leave_the_duplicated_segments_out(
    evidence: &mut CohortCensusEvidence,
    plan: &CensusPlan,
    contig_of: &dyn Fn(&str) -> Option<ContigId>,
    segments: &SegmentsOfTheRun,
) {
    let places = KeptLociPlaces::of(&plan.loci, contig_of);
    let left_out: Vec<LeftOutLoci> = segments
        .duplicated_regions()
        .map(|regions| places.within(regions))
        .collect();
    let (positions, tracts) = left_out
        .iter()
        .map(LeftOutLoci::counts)
        .fold((0, 0), |sum, one| (sum.0 + one.0, sum.1 + one.1));
    tracing::info!(
        "segments: {positions} positions and {tracts} repeat tracts left out of the fits, over all \
         samples"
    );
    evidence.leave_out(left_out);
}

/// **The identifier the records use for a contig's name**, from the run's contig list.
pub fn contig_id_of(plan: &CensusPlan) -> impl Fn(&str) -> Option<ContigId> + use<> {
    let contig_ids = plan.contigs.ids_by_name();
    move |name: &str| contig_ids.id_of(name)
}

/// **The command that rebuilds this run's stale censuses, in the words it was given** — spec
/// §4.3's last line, written so it can be copied rather than reconstructed.
///
/// **The `--psp` arguments are the user's own, not the expanded list.** A run over a directory of
/// sixty psps typed one path, and a report that answered with sixty is a report nobody copies.
///
/// **`--reference` and `--catalog` come too, because rebuilding a census needs them**: the census
/// stores a repeat tract by its index within its stratum, so the selection has to be built again,
/// and that reads the reference and the catalog (spec §8). `--catalog` is left out when this run
/// was not given one, since the command finds the same file beside the reference the same way.
fn the_command_that_rewrites(args: &EstimateParametersArgs) -> String {
    use std::fmt::Write as _;

    let mut line = format!("pvc {THE_COMMAND_THAT_REWRITES_A_PSP}");
    let _ = write!(line, " --reference {}", as_typed(&args.reference));
    if let Some(catalog) = &args.catalog {
        let _ = write!(line, " --catalog {}", as_typed(catalog));
    }
    // **What this run cannot know is a placeholder a person fills in**: the alignment files and
    // the regions were the walk's, and a psp records the ground it covered but not the BED it
    // was handed.
    line.push_str(
        " --alignment <each sample's BAM or CRAM> --regions <the BED they were written over>",
    );
    let directory = match args.psps.as_slice() {
        [one] if one.is_dir() => as_typed(one),
        _ => "<the psps' directory>".to_owned(),
    };
    let _ = write!(line, " --output-dir {directory} --force");
    line
}

/// **Refuse a catalog the psps were not walked with**, saying how it differs from theirs (spec §6).
///
/// **The comparison is the catalog header's own**
/// ([`RepeatCatalogHeader::first_difference`]), so this command and `regenerate-census` name the
/// same difference in the same words; what is this command's is the sentence around it, which says
/// what to do. `call-from-psps` makes the same comparison through
/// [`SegmentationInputs::first_difference`](crate::run::SegmentationInputs::first_difference),
/// which names only *the repeat catalog* — enough for a run that will not proceed either way, and
/// not enough for a person deciding which of two files they hold.
///
/// **The digest clause cannot fire here**, and the assertion says why: this run's catalog was
/// checked against this run's reference as it opened, the psps' catalog was checked against the
/// walk's reference when the walk opened it, and the check above proved those two references are
/// one. What can still differ is the contig *table*, which also carries the FASTA's line
/// geometry — the same bases wrapped at another width.
fn refuse_a_catalog_the_psps_were_not_walked_with(
    path: &Path,
    given: &RepeatCatalogHeader,
    walked_with: &RepeatCatalogHeader,
) -> Result<(), EstimateParametersCliError> {
    debug_assert_eq!(
        given.reference_md5, walked_with.reference_md5,
        "each catalog was checked against the reference of the run that opened it, and those two \
         references were just proven to be one, so a difference here would mean one of those \
         three checks did not run",
    );
    match given.first_difference(walked_with) {
        None => Ok(()),
        Some(difference) => Err(EstimateParametersCliError::WalkedWithAnotherCatalog {
            path: path.to_path_buf(),
            difference,
        }),
    }
}

/// A path as it has to appear on a command line that will be pasted into a shell.
///
/// **Quoted when it holds a space**, because the whole value of that line is that it is copied,
/// and a directory called `tomato run 3` pasted bare is three arguments and a different meaning.
fn as_typed(path: &std::path::Path) -> String {
    let shown = path.display().to_string();
    match shown.contains(char::is_whitespace) {
        true => format!("'{shown}'"),
        false => shown,
    }
}

/// **The psps this run fits, with every directory expanded** — the rule every psp-taking command
/// shares ([`psps_named`]), with its refusals dressed in this command's words.
fn psps_named_by(
    args: &EstimateParametersArgs,
) -> Result<Vec<PathBuf>, EstimateParametersCliError> {
    let psps = psps_named(&args.psps).map_err(|refusal| match refusal {
        PspArgumentRefusal::Unlistable { path, source } => {
            EstimateParametersCliError::PspDirectory { path, source }
        }
        PspArgumentRefusal::Empty { path } => {
            EstimateParametersCliError::NoPspsInDirectory { path }
        }
    })?;
    // Every psp stays open for the run: refused now, not at "Too many open files" part-way.
    crate::open_files::refuse_more_psps_than_the_limit(
        psps.len(),
        crate::open_files::DescriptorLimit::of_this_process(),
    )?;
    Ok(psps)
}
