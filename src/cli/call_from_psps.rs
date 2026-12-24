//! `call-from-psps` — psp mode's calling stage at the command line.
//!
//! **The same cohort, the same parameters, the same VCF** (spec `run_streaming.md` §12.3). What
//! differs from `call-from-alignments` is where the evidence comes from: this command opens one
//! stored file per sample instead of one alignment file per sample, and every stage above the
//! observations — the merge, the candidate selection, the genotyping, the VCF — is the body
//! both modes drive. The numbers each run scores with come from one place too
//! ([`calling_run`]), because two copies of that decision would be two
//! places for the modes to drift apart while both kept running.
//!
//! # The ground is the files', and `--regions` may only choose whole regions of it
//!
//! A psp records the ground its walk covered, and a cohort whose files disagree about it is
//! refused rather than called over the ground they happen to share — so the analysed regions are
//! read from the headers (spec §5.3). **`--regions` cannot contradict them**: every base it asks
//! for must lie in that ground, and a run asking for any other is refused before anything is
//! called (`doc/devel/ng/impl_plan/call_from_psps_regions.md` §2), before the reference is read.
//! **It names whole regions as the psps were written over** (owner's decision, 2026-11-30): each
//! BED line must be exactly one region of that ground — one line of the BED `generate-psps` was
//! given, after overlapping and touching lines were merged, or a whole contig for psps written
//! without one — and a line that is part of one is refused. A cut inside a psp region is an edge
//! the run over all of them does not have — a repeat segment, a deletion or a phase set across it
//! would be split — and a whole region has none. `generate-psps --regions` and
//! `call-from-alignments --regions` stay free to name any intervals. The psps are walked from the
//! block that can hold the first wanted record
//! ([`PspSummarySource::over_part`](crate::run::psp_source::PspSummarySource::over_part)). The
//! hidden-duplication filter and refinement are fitted per run, so a per-chromosome job fits them
//! on its chromosome (owner's decision, 2026-11-27).
//!
//! # What this run can say about each sample, and what it cannot
//!
//! **A psp carries no count of what its walk kept or dropped.** Those tallies belong to the read
//! cursor of a walk that ran in another process, so where `call-from-alignments` reports each
//! sample's kept and dropped reads with the reasons, this reports what it *drew*: how many
//! stored loci it read out of each file and how deep they were, both measured as the records
//! went past. It also compares one thing nothing else compares — the read filters each walk
//! applied, which every psp records and the format never checks — and says so where the
//! cohort's files disagree (owner's ruling, 2026-09-04).

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Args;

mod autozygosity;
mod misplacement;
pub use autozygosity::{AutozygosityStepError, InbreedingSegments};
use thiserror::Error;

use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
use crate::calling::inference::summarise_condition::SummariseConditionLoop;
use crate::calling::likelihood::ssr_emission::StutterSubstitutionEmission;
use crate::cli::calling_run::{self, AdvancedCallingFlags, CallingFlags, CallingRunError};
use crate::cli::generate_psps::PSP_FILE_EXTENSION;
use crate::cli::psp_inputs::{PspArgumentRefusal, psps_named};
use crate::cli::run_ground::{self, GroundError};
use crate::cli::run_output::{self, LogFileError};
use crate::fasta::ContigList;
use crate::parameter_estimation::joint::loci::ReferenceDigest;
use crate::read::input::read_groups::ReadGroups;
use crate::read::input::reference::OpenReference;
use crate::reference_info::{
    ReferenceCheck, ReferenceInfoCache, ReferenceInfoError,
    read_reference_verifying_or_creating_fai,
};
use crate::region_typing::GenomeRegions;
use crate::run::explain::ExplainRegions;
use crate::run::paralog_filter::{self, CalledRecordSink, SpillingSink};
use crate::run::report::BoundsTheRunCalledUnder;
use crate::run::{OpenPspCohort, PspVariantCaller, RunError, StoredCohortInputs};
use crate::types::InbreedingF;
use crate::vcf::writer::{VcfWriteError, VcfWriter, is_standard_output};

#[cfg(test)]
mod tests;

#[cfg(test)]
/// What this subcommand is called on the command line.
pub const SUBCOMMAND: &str = "call-from-psps";

/// Call a cohort of stored psps and write a VCF.
///
/// **`--parameters` and `--defaults` are one group: at most one at parse time, and a run naming
/// neither is refused first thing in [`run_call_from_psps`]**, with a message that names
/// `estimate-parameters` (clap's own missing-argument message cannot). `call-from-alignments` no longer asks: without
/// `--parameters` it uses the built-in numbers (`doc/devel/ng/spec/command_line.md` §5.1).
#[derive(Debug, Args, Clone)]
#[command(group(
    clap::ArgGroup::new("where the numbers come from")
        .args(["parameters", "defaults"])
))]
pub struct CallFromPspsArgs {
    /// The reference FASTA the psps' samples were aligned to. A `.fai` index is built beside it
    /// if there is none.
    #[arg(long)]
    pub reference: PathBuf,

    /// The repeat catalogue the psps were written with. Defaults to
    /// `<reference>.repeats.parquet`.
    ///
    /// A catalogue other than the psps' is refused.
    #[arg(long)]
    pub catalog: Option<PathBuf>,

    /// A psp file, or a directory whose `.psp` files are all read. Repeat the option.
    ///
    /// The VCF's sample columns follow the order given; a directory's files are taken in name
    /// order.
    #[arg(long = "psp", required = true, num_args = 1..)]
    pub psps: Vec<PathBuf>,

    /// Where to write the VCF; `-` writes it to standard output, uncompressed. A name ending in
    /// `.vcf.gz` or `.vcf.bgz` is written compressed (bgzip); any other is plain text.
    ///
    /// A file appears whole or not at all: it is written as `<output>.tmp` and renamed when the
    /// last record is on disk. Standard output cannot be taken back: a run that fails part-way
    /// has sent part of a VCF, and its exit status says it failed.
    ///
    /// Required, except with `--inbreeding-segments estimate`, which writes no calls.
    #[arg(long)]
    pub output: Option<PathBuf>,

    /// A BED file of the regions to call, each one whole as the psps were written over. Without
    /// it, every region the psps cover.
    ///
    /// Whole regions only: each line must be exactly one region the psps were written over — a
    /// whole contig, `chr5 0 <length of chr5>`, for psps written without --regions, or one line of
    /// the BED given to generate-psps, overlapping and touching lines merged. A line that is part
    /// of such a region, or that reaches outside them, is refused before anything is called. Runs
    /// over separate regions, joined with `bcftools concat`, write each locus once.
    #[arg(long)]
    pub regions: Option<PathBuf>,

    /// A parameters file, as `pvc estimate-parameters` writes it for these psps.
    ///
    /// It is refused if it was fitted against another reference, or for other samples or read
    /// groups.
    #[arg(long)]
    pub parameters: Option<PathBuf>,

    /// Call with the numbers built into pvc instead of a parameters file.
    ///
    /// These double every base's reported error probability (Illumina qualities are taken to be
    /// optimistic by about a factor of two), and assume no contamination and no inbreeding. They
    /// use built-in repeat stutter rates.
    #[arg(long)]
    pub defaults: bool,

    /// What this run does about inbreeding segments. Give it only to call a cohort in several
    /// runs, for example one per chromosome.
    ///
    /// An inbreeding segment is a stretch of a sample's genome where its two chromosome copies
    /// are identical because both come from one recent ancestor. pvc finds each sample's
    /// segments from the whole cohort, and calls heterozygotes inside a segment as less likely
    /// than outside it.
    ///
    /// Without this option a run with `--parameters`, at ploidy 2, finds the segments and calls
    /// with them (`estimate-and-call`); with `--defaults`, or at another ploidy, it calls
    /// without them (`off`).
    ///
    /// To call a cohort in several runs that share one parameters file, run `estimate` once,
    /// over everything those runs will call, and then give `use` to each calling run. The
    /// segments are stored beside the parameters file, as
    /// `<parameters>.autozygosity_segments.tsv`, and `estimate` also writes its results into
    /// the parameters file itself. Only one run at a time may estimate with a parameters file.
    /// `use` refuses segments that were estimated with another parameters file or for other
    /// psps.
    #[arg(long, value_enum, value_name = "WHAT")]
    pub inbreeding_segments: Option<InbreedingSegments>,

    // The flags both calling commands share, in the order `--help` lists them.
    #[command(flatten)]
    pub calling: CallingFlags,

    /// A locus where any sample has a read group deeper than this is not called, for any sample.
    ///
    /// Such depth, far above a sample's usual coverage, is almost always a collapsed repeat:
    /// many copies of a sequence mapped onto one copy in the reference. A psp holding more
    /// reads of a read group at a position is also thinned to this many as it is read. The
    /// default, 1,000, is about three times the depth of a 300× sample.
    #[arg(
        long,
        default_value_t = crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        value_parser = clap::value_parser!(u32).range(1..),
        help_heading = "Advanced"
    )]
    pub max_depth: u32,

    // The advanced flags both calling commands share.
    #[command(flatten)]
    pub advanced: AdvancedCallingFlags,

    /// The most reads of one read group kept at one position. Defaults to `--max-depth`.
    ///
    /// A psp holding more is thinned to this as it is read: each allele keeps its share of the
    /// reads, chosen by a hash so neighbouring positions keep the same reads. At equal values a
    /// thinned position is always dropped by `--max-depth`.
    #[arg(
        long,
        value_parser = clap::value_parser!(u32).range(1..),
        help_heading = "Developer"
    )]
    pub max_reads_per_position: Option<u32>,

    /// How much reference one round of locus building covers, in bases. Chosen from the cohort
    /// size when not given; it trades memory for speed and changes no call.
    #[arg(long, help_heading = "Developer")]
    pub locus_builder_regions_len: Option<u32>,

    /// How much of the psps to read ahead into the operating system's file cache, in bytes. 0
    /// turns it off. Changes no call.
    ///
    /// On a spinning disk with thousands of psps, more is faster.
    #[arg(
        long,
        default_value_t = crate::run::psp_prefetch::DEFAULT_PSP_PREFETCH_BUDGET_BYTES,
        help_heading = "Developer"
    )]
    pub psp_prefetch_bytes: u64,

    /// Explain every decision at the loci overlapping a BED, written as a table: candidates,
    /// genotype likelihoods, GT, GQ, QUAL and its penalties, and the record's fate. Changes no
    /// call.
    #[arg(
        long,
        num_args = 2,
        value_names = ["REGIONS_BED", "OUTPUT_TSV"],
        help_heading = "Developer"
    )]
    pub explain_loci: Option<Vec<PathBuf>>,
}

impl CallFromPspsArgs {
    /// The read cap stored records are thinned to: `--max-reads-per-position` where it was given,
    /// and `--max-depth` otherwise (`doc/devel/ng/spec/command_line.md` §5.4).
    #[must_use]
    pub fn read_cap(&self) -> u32 {
        self.max_reads_per_position.unwrap_or(self.max_depth)
    }
}

/// Everything that can stop a run over stored files, rendered for a person at a terminal.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum CallFromPspsCliError {
    /// Neither `--parameters` nor `--defaults` was given.
    #[error(
        "call-from-psps needs --parameters or --defaults: estimate the parameters with `pvc estimate-parameters`, or call with the built-in values with --defaults"
    )]
    NoParameterSource,

    /// No `--output`, in a run that writes calls.
    #[error(
        "call-from-psps needs --output, the VCF to write: only a run with --inbreeding-segments estimate, which writes no calls, goes without it"
    )]
    NoOutput,

    /// The `--explain-loci` regions could not be read.
    #[error("reading the --explain-loci regions in {path}")]
    ExplainRegions {
        /// The BED.
        path: PathBuf,
        /// What the BED reader hit.
        #[source]
        source: crate::regions::BedError,
    },

    /// The `--explain-loci` explanation could not be written.
    #[error("writing the --explain-loci explanation to {path}")]
    ExplanationNotWritten {
        /// The TSV.
        path: PathBuf,
        /// What the write hit.
        #[source]
        source: std::io::Error,
    },

    /// The hidden-duplication filter's target is not a false-discovery rate.
    #[error("--hidden-dup-fdr is not a false-discovery rate")]
    ParalogTargetIsNotAFraction {
        /// What the type said was wrong with it.
        #[source]
        source: crate::run::paralog_filter::NotATargetFdr,
    },

    /// The hidden-duplication filter could not finish the run.
    #[error("the hidden-duplication filter could not finish this run")]
    ParalogFilter {
        /// What the filter said.
        #[source]
        source: crate::run::paralog_filter::ParalogFilterError,
    },

    /// The calls could not be written, or the records could not be parked for the filter.
    #[error("the calls could not be written to {}", path.display())]
    CallsNotWritten {
        /// Where they were going.
        path: PathBuf,
        /// What pass one said.
        #[source]
        source: crate::run::paralog_filter::PassOneError,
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

    /// The reference's FASTA could not be verified against its index.
    #[error("verifying the reference {} against its index", path.display())]
    ReferenceVerification {
        /// The FASTA.
        path: PathBuf,
        /// What the verification said.
        #[source]
        source: ReferenceInfoError,
    },

    /// A `--psp` naming a directory that could not be listed.
    #[error("the psps in {} could not be listed", path.display())]
    PspDirectory {
        /// The directory.
        path: PathBuf,
        /// What the filesystem said.
        #[source]
        source: std::io::Error,
    },

    /// A `--psp` naming a directory with no psp in it.
    ///
    /// **Refused rather than skipped**, because a directory typed by mistake and a directory
    /// whose walk has not finished look the same from here, and calling a cohort short of a
    /// sample is not something to do quietly.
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

    /// The ground or the catalog this run would call over could not be worked out.
    ///
    /// **Transparent**, so the sentence is the shared one every mode renders.
    #[error(transparent)]
    Ground(#[from] GroundError),

    /// A number, a path or a parameters file this run cannot call under.
    #[error(transparent)]
    Calling(#[from] CallingRunError),

    /// The output could not be created, written or renamed into place.
    #[error("the output {} could not be written", path.display())]
    Output {
        /// The VCF.
        path: PathBuf,
        /// What the writer said.
        #[source]
        source: VcfWriteError,
    },

    /// The VCF is already there, and the run was not asked to replace it.
    #[error(
        "{} is already there — give --force to replace it, or another --output",
        path.display()
    )]
    OutputAlreadyThere {
        /// The VCF.
        path: PathBuf,
    },

    /// The run's log could not be opened.
    #[error(transparent)]
    Log(#[from] LogFileError),

    /// The autozygosity step (`--inbreeding-segments`) was refused, or failed.
    #[error(transparent)]
    Autozygosity(#[from] AutozygosityStepError),
    /// The parameters file's `[misplacement]` section does not fit this run.
    #[error("the parameters file's [misplacement] section does not fit this run")]
    ReadStray {
        /// What did not fit.
        #[source]
        source: crate::calling::read_stray::ReadStrayParametersError,
    },
    /// The run itself was refused, or stopped.
    #[error("the run stopped")]
    Run {
        /// What stopped it.
        #[source]
        source: RunError,
    },
}

/// **Where the run's log goes when `--log` does not say**: `pvc_calls.log` beside the VCF. A run
/// that only estimates the inbreeding segments may have no VCF, and its log goes where its
/// results do, beside the parameters file, as `pvc_inbreeding_segments.log`.
fn default_log_of(args: &CallFromPspsArgs) -> PathBuf {
    match (&args.output, &args.parameters) {
        (Some(output), _) => run_output::beside(output, "pvc_calls.log"),
        (None, Some(parameters)) => run_output::beside(parameters, "pvc_inbreeding_segments.log"),
        (None, None) => PathBuf::from("pvc_inbreeding_segments.log"),
    }
}

/// **The psps this run calls, with every directory expanded** — the rule every psp-taking command
/// shares ([`psps_named`]), with its refusals dressed in this command's words.
fn psps_named_by(args: &CallFromPspsArgs) -> Result<Vec<PathBuf>, CallFromPspsCliError> {
    let psps = psps_named(&args.psps).map_err(|refusal| match refusal {
        PspArgumentRefusal::Unlistable { path, source } => {
            CallFromPspsCliError::PspDirectory { path, source }
        }
        PspArgumentRefusal::Empty { path } => CallFromPspsCliError::NoPspsInDirectory { path },
    })?;
    // Every psp stays open for the run: refused now, not at "Too many open files" part-way.
    crate::open_files::refuse_more_psps_than_the_limit(
        psps.len(),
        crate::open_files::DescriptorLimit::of_this_process(),
    )?;
    Ok(psps)
}

/// **The regions this run calls**: every region the psps cover, or the ones `--regions` names —
/// each one whole, as the psps were written over.
///
/// A `--regions` naming every region the psps cover is the same run as one without it.
///
/// # Errors
///
/// [`GroundError::Bed`] for a BED that will not read, [`GroundError::RegionsOutsideThePsps`] for
/// one reaching outside what the psps cover, and [`GroundError::PartOfAPspRegion`] for a line
/// that is part of a region the psps were written over.
fn ground_to_call(
    args: &CallFromPspsArgs,
    cohort: &OpenPspCohort,
) -> Result<GenomeRegions, CallFromPspsCliError> {
    let psps_ground = cohort.analysed_regions();
    let Some(bed) = args.regions.as_deref() else {
        return Ok(psps_ground.clone());
    };
    let first_psp = cohort
        .paths()
        .first()
        .expect("a cohort of no psps was refused when it was opened");
    Ok(run_ground::whole_psp_regions_inside_the_psps(
        bed,
        first_psp,
        &cohort.contig_table(),
        psps_ground,
    )?)
}

/// The shared tail's errors, as this command words them.
impl From<calling_run::RunTailError> for CallFromPspsCliError {
    fn from(error: calling_run::RunTailError) -> Self {
        match error {
            calling_run::RunTailError::CallsNotWritten { path, source } => {
                Self::CallsNotWritten { path, source }
            }
            calling_run::RunTailError::ParalogFilter { source } => Self::ParalogFilter { source },
            calling_run::RunTailError::ExplanationNotWritten { path, source } => {
                Self::ExplanationNotWritten { path, source }
            }
        }
    }
}

/// Call `--psp`'s cohort and write `--output`. Prints a summary when it finishes.
///
/// # Errors
///
/// Every way a run can be refused or can stop — see [`CallFromPspsCliError`]. **In order, and
/// all of it before a block is decoded**: the ploidy, the allele cap and the two output paths;
/// then the psps named, because the round width is chosen from how many there are; then that
/// width and the locus-span bound; then the cohort's checks of §6.2 across its files, as it is
/// opened; then `--regions` against the ground the psps were written over; then the reference;
/// then the rest of §6.2, every file against this run.
pub fn run_call_from_psps(args: &CallFromPspsArgs) -> Result<(), CallFromPspsCliError> {
    // **The autozygosity step runs by default wherever it can** — a parameters file and ploidy 2
    // (`doc/devel/ng/spec/local_autozygosity.md`). `--inbreeding-segments off`, or a run it cannot
    // serve by default, is the command as it was before the step existed.
    let without_segments = || {
        run_one_pass(
            args,
            Pass::Calling {
                with_segments: false,
                log_of_the_first_pass: None,
            },
        )
        .map(|_| ())
    };
    let choice = autozygosity::mode_asked_for(args.inbreeding_segments)?;
    // **Only a run that writes no calls may leave `--output` out**: asked here, not by the
    // parser, which cannot tell that run from the others.
    let writes_no_calls =
        choice == autozygosity::ModeChoice::Asked(autozygosity::AutozygosityMode::Estimate);
    if args.output.is_none() && !writes_no_calls {
        return Err(CallFromPspsCliError::NoOutput);
    }
    let mode = match choice {
        autozygosity::ModeChoice::Asked(mode) => mode,
        autozygosity::ModeChoice::Off => return without_segments(),
        autozygosity::ModeChoice::Default => match args.parameters.as_deref() {
            Some(parameters) if autozygosity::ploidy_of(parameters)? == 2 => {
                autozygosity::AutozygosityMode::EstimateAndCall
            }
            _ => return without_segments(),
        },
    };
    let parameters = args
        .parameters
        .clone()
        .ok_or(AutozygosityStepError::NeedsParametersFile)?;
    let mut log_of_the_first_pass = None;
    // Held until the calling pass has read the segments and the parameters file back.
    let _estimating = if mode.estimates() {
        Some(autozygosity::lock_for_estimating(&parameters)?)
    } else {
        None
    };
    if mode.estimates() {
        let emission = autozygosity::emission_path_beside(&parameters);
        let first = run_one_pass(
            args,
            Pass::First {
                emission: &emission,
                then_calls: mode.calls(),
            },
        )?
        .expect("the first pass returns its outcome");
        // **The misplacement tables go into the parameters file first**, so the calling pass
        // reads them with the rest (`read_stray.md` §3.3). The fingerprint leaves out the rows
        // the first pass wrote, and keeps the ones `estimate-parameters` wrote, which shaped the
        // segments.
        if let Some(section) = first.misplacement.clone() {
            for line in misplacement::report_lines(&section) {
                tracing::info!("{line}");
            }
            misplacement::write_into(&parameters, section)?;
        }
        let fingerprint = autozygosity::fingerprint_of(&parameters, &first.psps)?;
        let summary = autozygosity::fit_and_write(
            &emission,
            first.emission,
            &first.sample_names,
            &first.contig_names,
            &parameters,
            fingerprint,
        )?;
        // Kept for diagnosis where asked; otherwise it is scratch.
        if std::env::var_os("PVC_AUTOZYGOSITY_KEEP_EMISSIONS").is_none() {
            let _ = std::fs::remove_file(&emission);
        }
        tracing::info!(
            "autozygosity: first pass {:.1} s over {} loci, {} two-allele SNP loci scored, {} sites kept, \
             emission file {} bytes; fit {:.1} s in {} batch(es); {} segments, segments file {} \
             ({} bytes)",
            first.seconds,
            first.loci,
            first.scored,
            summary.emission.sites,
            summary.emission.bytes,
            summary.fit_seconds,
            summary.batches,
            summary.segments,
            summary.segments_path.display(),
            summary.segments_bytes,
        );
        tracing::info!("autozygosity: samples by outcome: {}", summary.outcomes);
        // Where the run calls, the calling pass names them as it reads the segments.
        if let Some(listing) = summary.untrustworthy
            && !mode.calls()
        {
            tracing::warn!("{listing}");
        }
        if !mode.calls() {
            tracing::info!(
                "done: the inbreeding segments of {} sample{} written to {}",
                first.sample_names.len(),
                if first.sample_names.len() == 1 {
                    ""
                } else {
                    "s"
                },
                summary.segments_path.display(),
            );
        }
        log_of_the_first_pass = Some(first.run_log);
    }
    if mode.calls() {
        run_one_pass(
            args,
            Pass::Calling {
                with_segments: true,
                log_of_the_first_pass: log_of_the_first_pass.as_ref(),
            },
        )?;
    }
    Ok(())
}

/// **Which pass a run of the command makes.**
///
/// **Both passes of one command write one log, the run's** (`--log`, or `pvc_calls.log` beside
/// the output): the first pass opens it and says what the run does, and the calling pass after it
/// writes into the same file rather than opening it again.
#[derive(Clone, Copy)]
enum Pass<'a> {
    /// The calls, with each sample's genome-wide coefficient, or its segments where
    /// `with_segments` (the segments file beside `--parameters`). `log_of_the_first_pass` is the
    /// run's log where the first pass of the same command opened it.
    Calling {
        with_segments: bool,
        log_of_the_first_pass: Option<&'a run_output::RunLog>,
    },
    /// The autozygosity step's first pass: every coefficient 0, no VCF, the biallelic SNP sites'
    /// likelihoods written to `emission`. `then_calls` where the command calls after it, so the
    /// output is judged before the pass rather than after it. Under the read-stray model the deep
    /// samples' reads are scored with the tables and foreign shares `estimate-parameters` fitted,
    /// and the shallow samples' with every table absent, which is where their tables are fitted.
    First {
        emission: &'a Path,
        then_calls: bool,
    },
}

/// What the first pass hands the fit.
struct FirstPassOutcome {
    emission: crate::calling::local_inbreeding::emission_file::EmissionFileStats,
    sample_names: Vec<String>,
    contig_names: Vec<String>,
    psps: Vec<PathBuf>,
    seconds: f64,
    /// The run's log, which the calling pass writes into after the step.
    run_log: run_output::RunLog,
    /// Loci the merge built, and of them the two-allele SNP loci scored.
    loci: u64,
    scored: u64,
    /// The misplacement fit's section, where the cohort was walked under the read-stray model.
    misplacement: Option<crate::calling::parameters_file::Misplacement>,
}

fn run_one_pass(
    args: &CallFromPspsArgs,
    pass: Pass<'_>,
) -> Result<Option<FirstPassOutcome>, CallFromPspsCliError> {
    // **A run that names no source for its numbers is refused before anything else**, and told
    // how to get either (`doc/devel/ng/spec/command_line.md` §5.1).
    if args.parameters.is_none() && !args.defaults {
        return Err(CallFromPspsCliError::NoParameterSource);
    }

    // **Everything a person typed is judged before a byte is read**, the same order the other
    // two commands use.
    if args.calling.threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(args.calling.threads)
            .build_global();
    }

    // **A target that is not a fraction is refused before anything else looks at it.** `clap`
    // parses any `f64`, so `7`, `inf` and `nan` all arrive here, and the type is what says which
    // of those is a false-discovery rate.
    let asked_for = paralog_filter::WhatTheOperatorAskedFor::from_the_flags(
        args.advanced.hidden_dup_fdr,
        args.advanced.hidden_dup_tag,
    )
    .map_err(|source| CallFromPspsCliError::ParalogTargetIsNotAFraction { source })?
    .map(|asked| asked.with_window(args.advanced.hidden_dup_window));

    let asked_ploidy = calling_run::ploidy_asked_for(args.calling.ploidy)?;
    let candidate_selection =
        calling_run::candidate_selection_for(args.advanced.max_generic_alleles)?;
    if let Some(output) = &args.output {
        calling_run::refuse_an_output_that_cannot_be_written(output)?;
    }
    calling_run::refuse_a_tmp_dir_that_is_not_a_directory(args.calling.tmp_dir.as_deref())?;
    let (first_pass, writes_the_output, reused_log) = match pass {
        Pass::First { then_calls, .. } => (true, then_calls, None),
        Pass::Calling {
            log_of_the_first_pass,
            ..
        } => (false, true, log_of_the_first_pass),
    };
    // **Judged before the first pass where the command calls after it**: refused after the step,
    // the run would have walked every psp for nothing. Not where the calling pass follows it, which
    // writes over nothing the first pass made.
    if let Some(output) = &args.output
        && writes_the_output
        && reused_log.is_none()
        && !is_standard_output(output)
        && output.exists()
        && !args.calling.force
    {
        return Err(CallFromPspsCliError::OutputAlreadyThere {
            path: output.clone(),
        });
    }
    let paths = psps_named_by(args)?;
    // **The round width comes from the cohort's size**, and the cohort is the psps — so this
    // waits for the directories to be expanded, where direct mode can count its `--alignment`
    // flags straight away.
    let merge_parameters = calling_run::merge_parameters_for(
        args.advanced.max_locus_span,
        args.locus_builder_regions_len,
        paths.len(),
        calling_run::ObservationsReadFrom::StoredFiles,
    )?;
    // **The log opens once the command line has been judged**, so a typing mistake leaves no log
    // behind, and before the reference is read, so everything that takes time is in it.
    let started = Instant::now();
    let log = args
        .calling
        .log
        .clone()
        .unwrap_or_else(|| default_log_of(args));
    let run_log = match reused_log {
        Some(opened) => opened.clone(),
        None => run_output::open_log(&log, args.calling.force)?,
    };

    // **The cohort is opened first, because the cohort is what says what ground there is** (spec
    // §5.3): the analysed regions come from the headers, and the files have already been forced to
    // agree about them. **Before the reference**, so that a `--regions` reaching outside that
    // ground is refused in seconds rather than after a whole-genome FASTA has been read: opening a
    // psp reads its footer, index and header and decodes no block, and needs nothing from the
    // reference — each file is compared with the reference when the caller is built.
    let cohort =
        OpenPspCohort::open(&paths).map_err(|source| CallFromPspsCliError::Run { source })?;
    // **What the files say of how they were written, and the refusal of a cohort whose reads
    // were not prepared alike** (`run_streaming.md` §6.2), before the reference is read. Said
    // once a command, not again by the calling pass that follows a first pass over the same
    // files.
    let written = cohort
        .how_the_files_were_written()
        .map_err(|source| CallFromPspsCliError::Run { source })?;
    if reused_log.is_none() {
        crate::cli::psp_inputs::say_how_the_psps_were_written(&written);
    }
    let analysed = ground_to_call(args, &cohort)?;
    // **What the psps cover, named once for the log and the report**: a job over one chromosome
    // of whole-genome psps says both what it called and what the files hold.
    let what_the_psps_cover = {
        let psps_ground = cohort.analysed_regions();
        format!(
            "{} ({})",
            crate::run::report::describe(psps_ground, &cohort.contig_table()),
            run_output::size_of_ground(psps_ground.iter().map(|region| region.len()).sum())
        )
    };
    let regions_asked_for = args.regions.as_ref().map(|bed| {
        format!(
            "the regions of {}; the psps cover {what_the_psps_cover}",
            bed.display()
        )
    });

    // **The FASTA is read to the end before the caller is built**: every file's contig table is
    // compared against the reference's per-contig checksums, and a reference whose verification
    // has not been joined carries none.
    let cache = std::sync::Arc::new(ReferenceInfoCache::new());
    let (info, verify) = read_reference_verifying_or_creating_fai(
        &cache,
        args.reference.clone(),
        ReferenceCheck::VerifyAgainstIndex,
    )
    .map_err(|source| CallFromPspsCliError::Reference {
        path: args.reference.clone(),
        source,
    })?;
    let with_checksums = match verify {
        Some(handle) => {
            handle
                .join()
                .map_err(|source| CallFromPspsCliError::ReferenceVerification {
                    path: args.reference.clone(),
                    source,
                })?
        }
        None => std::sync::Arc::clone(&info),
    };
    let contigs: ContigList = info.contig_list();
    // **Read before any work**, so a BED that will not read stops the run at once.
    let explain = match args.explain_loci.as_deref() {
        Some([bed, tsv]) => Some((
            ExplainRegions::from_bed_path(bed, &contigs).map_err(|source| {
                CallFromPspsCliError::ExplainRegions {
                    path: bed.clone(),
                    source,
                }
            })?,
            tsv.clone(),
        )),
        Some(_) => unreachable!("clap takes exactly two values for --explain-loci"),
        None => None,
    };
    let reference = OpenReference::new(info);

    // **What counts as a repeat is the psps' own**, recorded by the walk that wrote them: a run
    // over stored loci has to cut the genome the way that walk did, so it has no option that
    // could say otherwise (`doc/devel/ng/spec/command_line.md` §4.4).
    // **And so is whether there were repeats to sort at all**: psps written with
    // `--generic-path-only` read no catalog, and this run reads none either.
    let segmentation = match run_ground::sorting_of_the_psps(cohort.segmentation_inputs()) {
        Some((setting, walked_with)) => {
            let criteria = walked_with.repeat_tract_criteria.clone();
            let catalog_path =
                run_ground::catalog_path_for(args.catalog.as_deref(), &args.reference);
            run_ground::segments_cut_with(
                &catalog_path,
                &args.reference,
                setting,
                &criteria,
                run_ground::CriteriaSource::ThePspHeaders,
                &analysed,
                &with_checksums,
            )?
        }
        None => {
            run_ground::refuse_a_catalog_the_psps_never_read(args.catalog.as_deref())?;
            run_ground::segments_without_a_catalog(&analysed)
        }
    };
    let satellite_bases_on_the_generic_path = segmentation.satellite_bases_on_the_generic_path();
    // Said once a command: the calling pass after the first pass has said it already.
    if reused_log.is_none() {
        say_what_this_run_does(
            args,
            matches!(
                pass,
                Pass::First {
                    then_calls: false,
                    ..
                }
            ),
            &paths,
            cohort.read_groups(),
            &analysed,
            &what_the_psps_cover,
            &log,
        );
    }

    let mut numbers = calling_run::run_parameters(
        args.parameters.as_deref(),
        args.calling.ploidy,
        cohort.read_groups(),
        &with_checksums,
        asked_ploidy,
        segmentation.inputs().repeat_tract_criteria(),
    )?;
    // **Scored under the read-stray model where the psps were walked under it** (`read_stray.md`
    // §3.1, §3.3; `read_stray_floor_in_census.md` §5.1). On the first pass, the rows
    // `estimate-parameters` wrote: the deep samples' tables and foreign shares, so the segments
    // are fitted under them; the shallow samples' tables are absent, which is where the first pass
    // fits them. On the calling pass, every row. A file that lacks a deep sample's rows is
    // refused: it was written before `estimate-parameters` fitted them, or for other psps.
    let read_stray_on = cohort
        .read_stray()
        .map_err(|source| CallFromPspsCliError::Run { source })?
        == crate::read::misplacement::ReadStray::On;
    if read_stray_on {
        if let Some(format) = numbers.parameters_format {
            misplacement::refuse_a_file_without_the_deep_rows(
                format,
                numbers.misplacement.as_ref(),
                &cohort.misplacement_shapes(),
                cohort.sample_names(),
            )
            .map_err(|source| CallFromPspsCliError::ReadStray { source })?;
        }
        let read_groups = cohort.read_groups();
        let tables = match &numbers.misplacement {
            Some(section) => {
                let samples: Vec<(&str, &[crate::types::ReadGroupId])> = read_groups
                    .read_groups_per_sample()
                    .iter()
                    .map(|sample| (&*sample.sample, sample.read_groups.as_slice()))
                    .collect();
                let rows = match pass {
                    Pass::First { .. } => section.fitted_by_estimate_parameters(),
                    Pass::Calling { .. } => section.clone(),
                };
                crate::calling::read_stray::ReadStrayParameters::from_section(&rows, &samples)
                    .map_err(|source| CallFromPspsCliError::ReadStray { source })?
            }
            None => crate::calling::read_stray::ReadStrayParameters::absent(read_groups.len()),
        };
        numbers.parameters.set_read_stray(tables);
    }
    let ploidy = numbers.parameters.ploidy();
    // **Captured before the parameters move into the caller.** The filter reads one coefficient
    // a sample, in the run's sample order, and the caller consumes the parameters it lives on.
    let inbreeding_by_sample: Vec<InbreedingF> = numbers
        .parameters
        .inbreeding_coefficient_by_sample()
        .to_vec();
    // **The misplacement fit's plan**, on the first pass of a cohort walked under the read-stray
    // model (`read_stray.md` §3.3), built before the cohort moves into the caller.
    let misplacement_plan = (read_stray_on && matches!(pass, Pass::First { .. })).then(|| {
        misplacement::MisplacementPlan::of(
            &cohort,
            &inbreeding_by_sample,
            numbers
                .parameters
                .view()
                .contamination_by_read_group()
                .iter()
                .map(crate::calling::likelihood::ContaminationView::was_measured)
                .collect(),
            numbers
                .misplacement
                .as_ref()
                .map(crate::calling::parameters_file::Misplacement::fitted_by_estimate_parameters)
                .unwrap_or_default(),
        )
    });

    let digest = ReferenceDigest::of(&with_checksums)
        .map_err(|source| CallingRunError::ReferenceNotDigested { source })?;
    let parameters_file = numbers.parameters_file(
        cohort.read_groups(),
        &digest,
        segmentation.inputs().repeat_tract_criteria(),
    );
    // **The numbers go into the log before a read is decoded**, so a run that stops part-way has
    // already recorded what it was scoring with (`doc/devel/ng/spec/command_line.md` §7.3). Not
    // by the first pass, which scores every sample at coefficient 0: the block is the calls'
    // numbers, with the step's `[autozygosity]` section.
    if !first_pass {
        run_log.record_parameters(&parameters_file.to_toml());
    }

    let caller = PspVariantCaller::open(
        cohort,
        StoredCohortInputs {
            reference: &reference,
            reference_with_checksums: &with_checksums,
        },
        segmentation,
        numbers.parameters,
        calling_run::calling_loop_config_for_this_run()?,
        candidate_selection,
        merge_parameters,
    )
    .map_err(|source| CallFromPspsCliError::Run { source })?
    .with_psp_prefetch_budget(args.psp_prefetch_bytes)
    .with_max_reads_per_position(args.read_cap())
    .with_settings(crate::run::callers::CallingSettings {
        // **The read-end rule is the files', not this run's**: their reads were collected by
        // another run, and calling has to re-read an indel cut short the way that fits how
        // they were collected (`indel_read_end.md` §5, §6).
        read_end_rule: written.read_end_rule,
        ..calling_run::calling_settings(
            args.max_depth,
            explain.as_ref().map(|(regions, _)| regions),
            args.calling.min_site_quality,
            args.calling.low_base_quality_weight,
        )
    });
    let sample_names: Vec<String> = caller.sample_names().map(str::to_owned).collect();
    let contig_names: Vec<String> = contigs
        .entries
        .iter()
        .map(|entry| entry.name.clone())
        .collect();
    let caller = match pass {
        Pass::First { emission, .. } => {
            return first_pass_over(
                caller,
                emission,
                sample_names,
                contig_names,
                ploidy,
                paths,
                run_log,
                misplacement_plan,
            )
            .map(Some);
        }
        Pass::Calling {
            with_segments: true,
            ..
        } => {
            if ploidy.get() != 2 {
                return Err(AutozygosityStepError::NotDiploid {
                    ploidy: ploidy.get(),
                }
                .into());
            }
            let parameters = args
                .parameters
                .as_deref()
                .ok_or(AutozygosityStepError::NeedsParametersFile)?;
            let (segments, count) = autozygosity::read_segments_for_calling(
                parameters,
                &paths,
                &sample_names,
                &contig_names,
            )?;
            tracing::info!(
                "autozygosity: calling with {count} segments over {} samples",
                sample_names.len()
            );
            caller.with_local_inbreeding(segments)
        }
        Pass::Calling {
            with_segments: false,
            ..
        } => caller,
    };
    // The first pass returned above; what is left writes calls.
    let output: &Path = args
        .output
        .as_deref()
        .expect("a run that writes calls was refused without --output");

    let read_groups = caller.read_groups().clone();
    let metadata = calling_run::header_for(
        &log,
        args.parameters.as_deref(),
        &args.reference,
        &contigs,
        &with_checksums,
        caller.sample_names().map(str::to_owned).collect(),
    )?;
    let metadata = if args.calling.low_base_quality_weight > 0.0 {
        metadata.the_low_base_quality_test_ran()
    } else {
        metadata
    };
    let metadata =
        metadata.the_neighbour_evidence_decision(calling_run::neighbour_evidence_decision(
            args.advanced.refine_genotypes,
            &inbreeding_by_sample,
            ploidy,
            args.advanced.phase_min_path_agreement,
            calling_run::RefineWindowArgs {
                window_bytes: args.advanced.refine_window_bytes,
                window_floor: args.advanced.refine_window_floor,
                core_floor: args.advanced.refine_core_floor,
                margin_density: args.advanced.refine_margin_density,
                window_max: args.advanced.refine_window_max,
                core_max: args.advanced.refine_core_max,
            },
        ));
    // **Fragments are gathered only where the output will read them**, which the header just
    // settled: refinement, if the decision above runs it, or phase from reads alone at ploidy two.
    // Elsewhere — any other ploidy — gathering them would cost the calling threads, the ordered
    // thread and the spill, and change no byte of the file.
    let caller =
        caller.with_fragments_gathered(crate::vcf::writer_reads_fragments(&metadata, ploidy));
    // **The sink is where the filter's flag lands.** With the filter off, this hands each record
    // straight to the writer — the call the run made before the filter existed, which is what
    // makes `--hidden-dup-fdr 0` byte-identical by construction rather than by hope. With it on, the
    // records are parked and **the VCF is not opened at all**: no record's fate is known until
    // every record has been scored, so a file opened now would stand beside a run that has
    // decided nothing.
    // **The run's own scratch directory, made only where something will be parked in it**, and
    // removed when `scratch` is dropped — at the end of this function, on its success or on any
    // error that returns through it, unless the run failed with `--keep-tmp-on-error`: only the
    // last step, `the_run_succeeded`, counts as success.
    calling_run::warn_of_read_phase_without_the_duplication_filter(asked_for.is_some(), ploidy);
    let mut scratch = match asked_for {
        Some(_) => Some(calling_run::scratch_directory_for(
            output,
            args.calling.tmp_dir.as_deref(),
            calling_run::ScratchOnFailure::from_keep_flag(args.calling.keep_tmp_on_error),
        )?),
        None => None,
    };
    // **Refinement's memory, judged before calling starts**, so that a run likely not to fit is
    // warned of now, not after hours of calling; after the scratch directory is made, so that the
    // warning can name the command that resumes from it. It never stops the run.
    let metadata = calling_run::check_refinement_memory(
        metadata,
        scratch.as_ref().map(|scratch| scratch.path()),
    );
    let mut sink = if let Some(scratch) = &scratch {
        // The spill's lines are encoded against the same contigs the header names, taken from
        // the metadata itself rather than re-derived.
        CalledRecordSink::ParkedOnTheSpill(SpillingSink::in_directory(
            scratch.path(),
            metadata.contigs().to_vec(),
            ploidy,
        ))
    } else {
        CalledRecordSink::StraightToTheVcf(Box::new(
            VcfWriter::create(output, metadata.clone(), ploidy).map_err(|source| {
                CallFromPspsCliError::Output {
                    path: output.to_path_buf(),
                    source,
                }
            })?,
        ))
    };

    // **The record's spill entry is encoded on the pool**, a batch of records at a time — the
    // preparer is the sink's, taken once here — and the sink only appends it, in genome order.
    let preparer = sink.preparer();
    let (calling, stored) = caller
        .call_cohort_preparing_each_record(
            &SummariseConditionLoop::new(StutterSubstitutionEmission, MarginalizedDirichletPrior),
            &|record, window_coverage, fragments| {
                preparer.prepare(record, window_coverage, fragments)
            },
            &mut |prepared, _| sink.accept_prepared(prepared),
        )
        .map_err(|source| CallFromPspsCliError::Run { source })?;

    calling_run::finish_the_run::<CallFromPspsCliError>(
        sink,
        calling_run::CalledRun::Stored(calling, stored),
        &mut scratch,
        calling_run::RunTail {
            output,
            explain: explain.as_ref(),
            contigs: &contigs,
            sample_names: &sample_names,
            inbreeding_by_sample: &inbreeding_by_sample,
            asked_for,
            metadata,
            ploidy,
            read_groups: &read_groups,
            parameters_file: &parameters_file,
            analysed: &analysed,
            bounds: BoundsTheRunCalledUnder {
                max_cohort_locus_span: merge_parameters.max_cohort_locus_span.get(),
                max_candidate_alleles: candidate_selection.max_candidate_alleles.get(),
            },
            satellite_bases_on_the_generic_path,
            regions_asked_for,
            started,
            log: &log,
        },
    )
    .map(|()| None)
}

/// **The autozygosity step's first pass** (`local_autozygosity.md` §2): calling's own walk over
/// the psps with every sample's coefficient set to 0, writing each biallelic SNP site's
/// likelihoods to `emission` instead of a VCF.
#[allow(clippy::too_many_arguments)] // the walk's inputs, the run's log, and the misplacement fit's plan
fn first_pass_over(
    caller: PspVariantCaller,
    emission: &Path,
    sample_names: Vec<String>,
    contig_names: Vec<String>,
    ploidy: crate::types::Ploidy,
    psps: Vec<PathBuf>,
    run_log: run_output::RunLog,
    misplacement_plan: Option<misplacement::MisplacementPlan>,
) -> Result<FirstPassOutcome, CallFromPspsCliError> {
    use crate::calling::local_inbreeding::emission_file::EmissionFileWriter;
    use autozygosity::site_row_of;
    if ploidy.get() != 2 {
        return Err(AutozygosityStepError::NotDiploid {
            ploidy: ploidy.get(),
        }
        .into());
    }
    let started = Instant::now();
    let mut writer = EmissionFileWriter::create(emission, sample_names.len())
        .map_err(AutozygosityStepError::from)?;
    // **The writer's refusal is kept here and the walk told only that it stopped**: the walk's
    // error type is the run's, and the emission file's is the step's.
    let mut refused: Option<AutozygosityStepError> = None;
    let mut collector = misplacement_plan
        .as_ref()
        .map(misplacement::MisplacementPlan::collector);
    let walked =
        caller.walk_two_allele_snp_sites(&MarginalizedDirichletPrior, &mut |region, site| {
            if let Some(collector) = collector.as_mut() {
                collector.offer(&site);
            }
            match writer.push(site_row_of(region, &site)) {
                Ok(()) => Ok(()),
                Err(error) => {
                    refused = Some(error.into());
                    Err(crate::run::RunError::FirstPassStopped)
                }
            }
        });
    if let Some(error) = refused {
        return Err(error.into());
    }
    let counts = walked.map_err(|source| CallFromPspsCliError::Run { source })?;
    let stats = writer.finish().map_err(AutozygosityStepError::from)?;
    let misplacement = misplacement_plan.zip(collector).map(|(plan, collector)| {
        let outcomes = collector.finish(&plan.shapes, &plan.lowest_mapq);
        misplacement::section_of(&plan, &outcomes)
    });
    Ok(FirstPassOutcome {
        misplacement,
        emission: stats,
        sample_names,
        contig_names,
        psps,
        seconds: started.elapsed().as_secs_f64(),
        run_log,
        loci: counts.loci,
        scored: counts.scored,
    })
}

/// **The run's first words**: on the terminal, what it is doing and on how much; in the log, the
/// inputs by name (`doc/devel/ng/spec/command_line.md` §7.2, §7.3).
fn say_what_this_run_does(
    args: &CallFromPspsArgs,
    estimates_only: bool,
    psps: &[PathBuf],
    read_groups: &ReadGroups,
    analysed: &GenomeRegions,
    what_the_psps_cover: &str,
    log: &Path,
) {
    let samples: BTreeSet<&str> = read_groups
        .iter()
        .map(|(_, group)| &*group.sample)
        .collect();
    let bases: u64 = analysed.iter().map(|region| region.len()).sum();
    let threads = rayon::current_num_threads();
    tracing::info!(
        "pvc call-from-psps: {} {} sample{} from psp files over {}, {threads} thread{}",
        if estimates_only {
            "estimating the inbreeding segments of"
        } else {
            "calling"
        },
        samples.len(),
        if samples.len() == 1 { "" } else { "s" },
        run_output::size_of_ground(bases),
        if threads == 1 { "" } else { "s" },
    );
    tracing::info!("log: {}", log.display());

    tracing::debug!("input: reference {}", args.reference.display());
    let catalog = run_ground::catalog_path_for(args.catalog.as_deref(), &args.reference);
    tracing::debug!("input: repeat catalogue {}", catalog.display());
    for psp in psps {
        tracing::debug!("input: psp {}", psp.display());
    }
    for (_, group) in read_groups.iter() {
        tracing::debug!(
            "input: sample {}, read group {}, from {}",
            group.sample,
            group.id,
            group.file.display()
        );
    }
    if let Some(bed) = &args.regions {
        tracing::debug!("input: regions {}, {bases} bases", bed.display());
    }
    tracing::debug!("input: the psps cover {what_the_psps_cover}");
    tracing::debug!(
        "output: {}",
        match &args.output {
            Some(output) => calling_run::where_the_calls_went(output),
            None => "no calls; the inbreeding segments, beside the parameters file".to_owned(),
        }
    );
}
