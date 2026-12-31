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

mod misplacement;
use thiserror::Error;

use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
use crate::calling::inference::summarise_condition::SummariseConditionLoop;
use crate::calling::likelihood::ssr_emission::StutterSubstitutionEmission;
use crate::cli::calling_run::{self, AdvancedCallingFlags, CallingFlags, CallingRunError};
use crate::cli::generate_psps::PSP_FILE_EXTENSION;
use crate::cli::inbreeding_segments::{self, AutozygosityStepError};
use crate::cli::psp_inputs::{PspArgumentRefusal, psps_named};
use crate::cli::run_ground::{self, GroundError};
use crate::cli::run_output::{self, LogFileError};
use crate::cli::segments_of_the_run::{
    SegmentsOfTheRun, refuse_parameters_fitted_with_other_segments,
};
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
    #[arg(long)]
    pub output: PathBuf,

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

    /// Call without the inbreeding segments: each sample's genome-wide inbreeding coefficient
    /// at every position.
    ///
    /// An inbreeding segment is a stretch of a sample's genome where its two chromosome copies
    /// are identical because both come from one recent ancestor. `pvc estimate-parameters`
    /// finds each sample's segments and stores them beside the parameters file, as
    /// `<parameters>.autozygosity_segments.tsv`. A run with `--parameters`, at ploidy 2, calls
    /// with them: a heterozygote inside a segment is called as less likely than outside it. A
    /// run with `--defaults`, or at another ploidy, has none.
    ///
    /// A run is refused if the segments file is not beside the parameters file, or was
    /// estimated with another parameters file or for other psps.
    #[arg(long)]
    pub no_inbreeding_segments: bool,

    /// The segments file `pvc detect-segments` wrote for these psps.
    ///
    /// A sample gets `./.` in every record that touches a segment it carries duplicated, where its
    /// reads come from several copies, and adds nothing to those sites; the other samples are called
    /// there as anywhere. `--refine-genotypes` leaves those `./.` as they are.
    ///
    /// The hidden-duplication filter then also considers duplications at sites where the samples
    /// with one copy carry both alleles, unless the cohort was too small to look for segments.
    ///
    /// Each sample's inbreeding along the genome is taken from this file too, in place of the
    /// segments beside the parameters file, unless `--no-inbreeding-segments` is given. Only at
    /// ploidy 2.
    #[arg(long, value_name = "FILE")]
    pub segments: Option<PathBuf>,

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

    /// The inbreeding segments `estimate-parameters` stored could not be read, or do not fit
    /// this run.
    #[error(transparent)]
    Autozygosity(#[from] AutozygosityStepError),

    /// The `--segments` file could not be used.
    #[error(transparent)]
    Segments(#[from] crate::cli::segments_of_the_run::SegmentsOfTheRunError),

    /// Segments are looked for in diploid samples.
    #[error("--segments is for diploid samples, and this run is at ploidy {ploidy}; leave it out")]
    SegmentsAtAnotherPloidy {
        /// The run's.
        ploidy: u8,
    },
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
    let output: &Path = &args.output;
    calling_run::refuse_an_output_that_cannot_be_written(output)?;
    calling_run::refuse_a_tmp_dir_that_is_not_a_directory(args.calling.tmp_dir.as_deref())?;
    if !is_standard_output(output) && output.exists() && !args.calling.force {
        return Err(CallFromPspsCliError::OutputAlreadyThere {
            path: output.to_path_buf(),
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
        .unwrap_or_else(|| run_output::beside(output, "pvc_calls.log"));
    let run_log = run_output::open_log(&log, args.calling.force)?;

    // **The cohort is opened first, because the cohort is what says what ground there is** (spec
    // §5.3): the analysed regions come from the headers, and the files have already been forced to
    // agree about them. **Before the reference**, so that a `--regions` reaching outside that
    // ground is refused in seconds rather than after a whole-genome FASTA has been read: opening a
    // psp reads its footer, index and header and decodes no block, and needs nothing from the
    // reference — each file is compared with the reference when the caller is built.
    let cohort =
        OpenPspCohort::open(&paths).map_err(|source| CallFromPspsCliError::Run { source })?;
    // **What the files say of how they were written, and the refusal of a cohort whose reads
    // were not prepared alike** (`run_streaming.md` §6.2), before the reference is read.
    let written = cohort
        .how_the_files_were_written()
        .map_err(|source| CallFromPspsCliError::Run { source })?;
    crate::cli::psp_inputs::say_how_the_psps_were_written(&written);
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
    say_what_this_run_does(
        args,
        &paths,
        cohort.read_groups(),
        &analysed,
        &what_the_psps_cover,
        &log,
    );

    let mut numbers = calling_run::run_parameters(
        args.parameters.as_deref(),
        args.calling.ploidy,
        cohort.read_groups(),
        &with_checksums,
        asked_ploidy,
        segmentation.inputs().repeat_tract_criteria(),
    )?;
    // **Scored under the read-stray model where the psps were walked under it** (`read_stray.md`
    // §3.1, §3.3; `read_stray_floor_in_census.md` §5.1), with every row of the file's
    // `[misplacement]` section. A file that lacks a deep sample's rows is refused: it was written
    // before `estimate-parameters` fitted them, or for other psps.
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
                crate::calling::read_stray::ReadStrayParameters::from_section(section, &samples)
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
    let inbreeding_is_supplied: Vec<bool> = numbers
        .inbreeding_by_sample
        .iter()
        .map(|it| it.provenance == crate::parameter_estimation::Provenance::Supplied)
        .collect();
    let digest = ReferenceDigest::of(&with_checksums)
        .map_err(|source| CallingRunError::ReferenceNotDigested { source })?;
    let parameters_file = numbers.parameters_file(
        cohort.read_groups(),
        &digest,
        segmentation.inputs().repeat_tract_criteria(),
    );
    // **The numbers go into the log before a read is decoded**, so a run that stops part-way has
    // already recorded what it was scoring with (`doc/devel/ng/spec/command_line.md` §7.3).
    run_log.record_parameters(&parameters_file.to_toml());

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
    // **The read-end rule is the files', not this run's**, and the caller took it from them
    // when it was opened (`PspVariantCaller::open`; `indel_read_end.md` §5, §6): these
    // settings do not change it.
    .with_settings(calling_run::calling_settings(
        args.max_depth,
        explain.as_ref().map(|(regions, _)| regions),
        args.calling.min_site_quality,
        args.calling.low_base_quality_weight,
    ));
    let sample_names: Vec<String> = caller.sample_names().map(str::to_owned).collect();
    let contig_names: Vec<String> = contigs
        .entries
        .iter()
        .map(|entry| entry.name.clone())
        .collect();
    // **With the inbreeding segments `estimate-parameters` stored beside the parameters file**
    // (`doc/devel/ng/spec/local_autozygosity.md` §6), at ploidy 2. This run estimates none and
    // writes nothing there. A parameters file that does not say whether its segments were
    // estimated, and a segments file that is missing or does not match, are refused.
    let segments = match args.segments.as_deref() {
        None => None,
        Some(_) if ploidy.get() != 2 => {
            return Err(CallFromPspsCliError::SegmentsAtAnotherPloidy {
                ploidy: ploidy.get(),
            });
        }
        Some(path) => Some(SegmentsOfTheRun::read(
            path,
            &paths,
            &sample_names,
            &contigs,
        )?),
    };
    if let Some(parameters) = args.parameters.as_deref() {
        refuse_parameters_fitted_with_other_segments(parameters, segments.as_ref())?;
    }
    let asked_for = asked_for.map(|asked| {
        asked.with_the_carriers_left_out(
            segments
                .as_ref()
                .is_some_and(SegmentsOfTheRun::were_looked_for),
        )
    });
    let caller = match &segments {
        Some(segments) => caller.with_duplicated_segments(segments.duplicated()),
        None => caller,
    };
    let caller = match (args.parameters.as_deref(), &segments) {
        (_, Some(segments)) if !args.no_inbreeding_segments => {
            caller.with_local_inbreeding(segments.inbreeding(&inbreeding_is_supplied))
        }
        (Some(parameters), _) if ploidy.get() == 2 => {
            if args.no_inbreeding_segments {
                tracing::info!(
                    "inbreeding segments: not used ({}); every sample is called at its \
                     genome-wide coefficient",
                    inbreeding_segments::WITHOUT_SEGMENTS_FLAG
                );
                caller
            } else {
                match inbreeding_segments::segments_for_calling(
                    parameters,
                    &paths,
                    &sample_names,
                    &contig_names,
                )? {
                    Some(stored) => {
                        tracing::info!(
                            "inbreeding segments: {} of {} samples are called with their \
                             segments ({} segments), the others at their genome-wide \
                             coefficient; samples by outcome: {}",
                            stored.samples_with_segments.len(),
                            sample_names.len(),
                            stored.segment_count,
                            stored.outcomes,
                        );
                        if !stored.samples_with_segments.is_empty() {
                            tracing::debug!(
                                "inbreeding segments: called with segments: {}",
                                stored.samples_with_segments.join(", ")
                            );
                        }
                        caller.with_local_inbreeding(stored.segments)
                    }
                    None => {
                        tracing::info!(
                            "inbreeding segments: none were estimated for {}; every sample is \
                             called at its genome-wide coefficient",
                            parameters.display()
                        );
                        caller
                    }
                }
            }
        }
        _ => caller,
    };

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
    let decision = calling_run::neighbour_evidence_decision(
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
    );
    let decision = match &segments {
        Some(segments) => decision.with_duplicated_segments(segments.duplicated()),
        None => decision,
    };
    let metadata = metadata.the_neighbour_evidence_decision(decision);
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
}

/// **The run's first words**: on the terminal, what it is doing and on how much; in the log, the
/// inputs by name (`doc/devel/ng/spec/command_line.md` §7.2, §7.3).
fn say_what_this_run_does(
    args: &CallFromPspsArgs,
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
        "pvc call-from-psps: calling {} sample{} from psp files over {}, {threads} thread{}",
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
        calling_run::where_the_calls_went(&args.output)
    );
}
