//! `generate-psps` — psp mode's walk stage at the command line.
//!
//! **A psp is one sample's evidence, stored.** It holds what that sample's reads showed at
//! every position of the analysed ground — the alleles, their support, which reads carried
//! them — in the form the caller consumes, so that calling can happen later without touching
//! the alignment files again.
//!
//! **One sample, one walk, one file.** Each sample's alignment files are read once and its
//! observations stored as a psp; nothing is called and no cohort is assembled
//! (`doc/devel/ng/spec/run_streaming.md` §2, §5.2). What that buys is the reason the psp
//! exists: a sample can be added to a cohort later without re-walking the others, a failed
//! sample is one sample to re-run, and the alignments are decoded exactly once instead of
//! once per cohort they take part in.
//!
//! **The samples are walked one at a time, in the order given, each one finished before the
//! next is begun** (owner's rulings, 2026-09-03 and 2026-09-08). There is no concurrency knob
//! here and that is deliberate, for a reason that is not throughput: **a run that stops must
//! leave the samples it has already walked finished on disk.** A walk is hours, and what psp
//! mode promises is that a failure costs one sample rather than a cohort — which is only true
//! if the ones before it are written. Several in flight would turn one interrupted sample into
//! several, and would multiply the resident memory by the same number. It was built and
//! measured before being ruled out: four samples at once was 2.56× the throughput for 3.16× the
//! memory, on eight tomato accessions over 2 Mb.
//!
//! A cohort is therefore parallelised by running invocations — typically one sample each, on as
//! many machines or cores as there are. **Walking every sample at once belongs to direct mode
//! and only to direct mode**, which has no choice: a cohort locus needs the same stretch of
//! genome from every sample at the same time, so that mode must hold them all open and advance
//! them together. Nothing here needs that.
//!
//! **So the cores a walk uses have to be found inside one sample** — spec §11 question 8, and
//! the walk's only remaining axis.
//!
//! **One file a sample, and the walk is once** (`psp_census_pair.md` §3). Inside each psp, as
//! its closing payload, goes that sample's census — the much smaller object a parameters fit
//! reads, holding what the sample showed at a fixed set of positions chosen for the whole run.
//! It is built from the same single pass over the alignment files, because that is the promise
//! psp mode exists to keep: **a sample whose census were missing would have to be walked
//! again**, and a psp is not sealed until its census is in it.
//!
//! **The census's positions are the run's, not the sample's.** Which positions and which repeat
//! tracts are kept is a function of the seed, the reference, the analysed ground and the
//! catalog — none of them per-sample — so the selection is made once, before the first sample,
//! and every walk of the run is handed the same one
//! (`parameter_prepass_census_sites.md` §3). The numbers behind it are
//! [`CensusSelection::SHIPPED`]: about two million positions, five thousand tracts a stratum,
//! and a fixed seed. **The seed is a constant rather than a clock**, and that is what makes this
//! command's own advice — one invocation a sample — work at all: two invocations that seeded
//! differently would keep disjoint sets of positions, and their samples could not be pooled.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use clap::Args;
use thiserror::Error;

use crate::cli::provenance::{BUILD_COMMIT, current_command_line, rfc3339_now};
use crate::cli::run_ground::{self, GroundError};
use crate::fasta::ContigList;
use crate::locus_generation::LocusCounts;
use crate::locus_generation::pileup::PileupGeneratorConfig;
use crate::parameter_estimation::joint::loci::{SelectionError, UnambiguousRuns};
use crate::psp::{WriteStats, WriterProvenance};
use crate::read::ReadFilterConfig;
use crate::read::filtering::ReadFilterCounts;
use crate::read::input::read_groups::{
    ReadGroupError, ReadGroups, SampleReadGroups, build_read_groups,
};
use crate::read::input::reference::OpenReference;
use crate::reference_info::{
    ReferenceCheck, ReferenceInfoError, read_reference_observing_or_creating_fai,
};
use crate::region_typing::segment_criteria::{
    DEFAULT_MAX_PERIOD, DEFAULT_MIN_PERIOD, DEFAULT_MIN_PURITY, MinCopies,
};
use crate::region_typing::{DEFAULT_MAX_STR_BUNDLE_LEN, DEFAULT_MAX_STR_LEN};
use crate::repeat_catalog::RepeatCatalog;
use crate::run::report::{
    describe, left_out_as_too_wide_line, plural, read_filter_line, share_of,
    summed_over_read_groups, warning_that_the_filters_took_every_read,
};
use crate::run::{
    CensusPlan, CensusSelection, RunError, SampleObservationGatherer, SampleWalkInputs, WrittenPsp,
};
use crate::types::MAX_MOTIF_LEN;

#[cfg(test)]
mod tests;

/// **The extension every psp this command writes carries**, and the one `call-from-psps` looks
/// for when it is pointed at a directory.
///
/// One constant for both, for [`SUBCOMMAND`]'s reason: a reader that hunted for another
/// spelling would find no cohort in a directory full of them, and the failure would read as
/// *the walk wrote nothing*.
pub const PSP_FILE_EXTENSION: &str = "psp";

/// What this subcommand is called on the command line, and what every psp it writes records
/// as the subcommand that produced it.
///
/// **One constant for both**, because they must agree: a psp naming a subcommand nobody can
/// type is a dead end for whoever finds the file. `the_recorded_subcommand_is_the_one_a_person_types`
/// ties this to what clap derives from the enum variant.
pub const SUBCOMMAND: &str = "generate-psps";

/// Walk each sample's alignment files once and store its observations as a psp.
#[derive(Debug, Args)]
pub struct GeneratePspsArgs {
    /// The reference FASTA every alignment file was made against. A `.fai` index is built
    /// beside it if there is none.
    #[arg(long)]
    pub reference: PathBuf,

    /// The repeat catalogue. Defaults to `<reference>.repeats.parquet`, where
    /// `pvc repeat-catalog` writes it.
    ///
    /// A catalogue built on another reference is refused.
    #[arg(long)]
    pub catalog: Option<PathBuf>,

    /// A sample's BAM or CRAM file, indexed. Repeat the option, once per file.
    ///
    /// Samples are named by their files' `@RG SM` tag; files with the same `SM` are one sample
    /// and go into one psp. Several samples are written one after another, so a run stopped
    /// part-way keeps the samples it finished. To spread a cohort over cores or machines, run
    /// one command per sample.
    #[arg(long = "alignment", required = true, num_args = 1..)]
    pub alignments: Vec<PathBuf>,

    /// The directory to write the psps into, one `<sample>.psp` each. Created if it does not
    /// exist.
    #[arg(long)]
    pub output_dir: PathBuf,

    /// A BED file of the regions to store. Without it, the whole genome.
    ///
    /// Every psp records it, and a cohort whose psps were written over different regions is
    /// refused when it is fitted or called — so a cohort written by several commands needs the
    /// same `--regions` in each.
    #[arg(long)]
    pub regions: Option<PathBuf>,

    /// Replace psps already in `--output-dir`. Without it, a run refuses before reading
    /// anything.
    #[arg(long)]
    pub force: bool,

    /// The most reads of one read group stored at one position; a deeper position keeps this
    /// many.
    ///
    /// Such depth, far above a sample's usual coverage, is almost always a collapsed repeat, and
    /// `--max-depth` when calling drops the loci it reaches. The default, 1,000, is about three
    /// times the depth of a 300× sample. The reads kept are chosen by a hash of their names, so
    /// neighbouring positions keep the same reads.
    #[arg(
        long,
        default_value_t = crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
        value_parser = clap::value_parser!(u32).range(1..),
        help_heading = "Advanced"
    )]
    pub max_depth: u32,

    /// Call satellites with the SNP/indel model instead of leaving them uncalled. A satellite is
    /// a repeat longer than --max-str-len, or a cluster of repeats longer than
    /// --max-str-bundle-len.
    ///
    /// What this adds on satellites is mostly SNPs and short indels: the satellite's own length
    /// variation mostly stays uncalled, because reads that disagree about its length make loci
    /// wider than --max-locus-span (an option of the calling commands), which are not called.
    /// The calling run's report says how many satellite bases were handed over and how many loci
    /// were too wide.
    #[arg(long, help_heading = "Advanced")]
    pub call_satellites: bool,

    /// Call every repeat with the SNP/indel model, and read no repeat catalogue. Refused together
    /// with --catalog, --call-satellites and the settings of what counts as a repeat.
    ///
    /// This gives up the repeat model everywhere: repeat length variants are called as indels, and
    /// on satellites the length variation mostly stays uncalled, because reads that disagree about
    /// a long repeat's length make loci wider than --max-locus-span (an option of the calling
    /// commands), which are not called. For a reference with no catalogue, or a comparison with a
    /// caller that has no repeat model.
    #[arg(
        long,
        help_heading = "Advanced",
        conflicts_with_all = [
            "catalog",
            "min_copies",
            "min_period",
            "max_period",
            "max_str_len",
            "max_str_bundle_len",
            "min_purity",
        ]
    )]
    pub generic_path_only: bool,

    /// The fewest repeat-unit copies a stretch needs to be stored as a repeat: six
    /// comma-separated numbers, for repeat units of 1 to 6 bases.
    ///
    /// Below these, a stretch is ordinary sequence and is called as SNPs and indels. Every psp
    /// records these six settings, and the psp commands that follow use them.
    #[arg(
        long,
        value_parser = crate::cli::parsers::parse_min_copies,
        default_value = "8,6,6,6,5,4",
        help_heading = "What counts as a repeat"
    )]
    pub min_copies: MinCopies,

    /// The shortest repeat unit stored as a repeat, in bases. 1 includes homopolymers.
    #[arg(
        long,
        default_value_t = DEFAULT_MIN_PERIOD,
        value_parser = clap::value_parser!(u8).range(1..=MAX_MOTIF_LEN as i64),
        help_heading = "What counts as a repeat"
    )]
    pub min_period: u8,

    /// The longest repeat unit stored as a repeat, in bases. At most 6.
    #[arg(
        long,
        default_value_t = DEFAULT_MAX_PERIOD,
        value_parser = clap::value_parser!(u8).range(1..=MAX_MOTIF_LEN as i64),
        help_heading = "What counts as a repeat"
    )]
    pub max_period: u8,

    /// A repeat longer than this, in bases, is a satellite and nothing of it is stored.
    ///
    /// With 150 bp reads, a read spans a repeat plus a flank on each side only up to about
    /// 90 bp, so longer repeats cannot be genotyped from reads that cross them. At most 65,535.
    #[arg(
        long,
        default_value_t = DEFAULT_MAX_STR_LEN,
        value_parser = crate::cli::parsers::parse_max_str_len,
        help_heading = "What counts as a repeat"
    )]
    pub max_str_len: u64,

    /// An STR bundle — repeats within 15 bases of each other, called as one locus — longer
    /// than this, in bases, is a satellite. 0 makes every bundle one. At most 65,535.
    #[arg(
        long,
        default_value_t = DEFAULT_MAX_STR_BUNDLE_LEN,
        value_parser = crate::cli::parsers::parse_max_str_len,
        help_heading = "What counts as a repeat"
    )]
    pub max_str_bundle_len: u64,

    /// How much of a repeat must match a perfect run of its unit, from 0 to 1. Below this it is
    /// ordinary sequence.
    #[arg(
        long,
        default_value_t = DEFAULT_MIN_PURITY,
        value_parser = crate::cli::parsers::parse_min_purity,
        help_heading = "What counts as a repeat"
    )]
    pub min_purity: f32,
}

/// Everything that can stop a walk, rendered for a person at a terminal.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum GeneratePspsCliError {
    /// The run's log could not be opened.
    #[error(transparent)]
    Log(#[from] crate::cli::run_output::LogFileError),

    /// The reference could not be read.
    #[error("reading the reference {}", path.display())]
    Reference {
        /// The FASTA.
        path: PathBuf,
        /// What the reader said.
        #[source]
        source: ReferenceInfoError,
    },

    /// The ground this walk would cover could not be worked out.
    ///
    /// **Transparent**, so the sentence is the shared one every mode renders: these refusals
    /// are `call-from-alignments`' too, and the same mistake must not read differently
    /// depending on which command was typed.
    #[error(transparent)]
    Ground(#[from] GroundError),

    /// The alignment files' read groups could not be read.
    #[error("the read groups of this walk's alignment files could not be read")]
    ReadGroups {
        /// What the read said.
        #[source]
        source: ReadGroupError,
    },

    /// The directory the psp files would go in could not be made ready.
    #[error("the output directory {} could not be prepared", path.display())]
    OutputDir {
        /// The directory.
        path: PathBuf,
        /// What the filesystem said.
        #[source]
        source: std::io::Error,
    },

    /// A sample is named something that cannot be a file name of its own.
    ///
    /// **`@RG SM` is free header text**, and this command derives each psp's name from it, so
    /// a sample called `../elsewhere` would write outside `--output-dir` and one called
    /// `lane/1` would fail at the write after its whole walk had been decoded. Checked for
    /// every sample before the reference is read, because it costs nothing and the
    /// alternative is finding out at the end.
    #[error(
        "the sample name {sample:?}, read from an @RG SM tag, cannot be a file name; \
         a psp is written as <sample>.psp inside --output-dir"
    )]
    SampleNameNotAFileName {
        /// The name the alignment file declared.
        sample: String,
    },

    /// This run's census positions could not be chosen.
    ///
    /// **Refused before the first sample is walked**, because the selection is the run's and not
    /// the sample's: a run that discovered this at its third sample would have spent two walks.
    #[error("this run's census positions could not be chosen")]
    CensusNotPlanned {
        /// What the selection refused.
        #[source]
        source: RunError,
    },

    /// Where the reference is sequence at all could not be turned into a selection domain.
    #[error("the runs of unambiguous base in this reference could not be used")]
    CensusGround {
        /// What the domain refused.
        #[source]
        source: SelectionError,
    },

    /// The moment this run started could not be written down.
    ///
    /// **Not silently substituted**, because the timestamp is the one header field two
    /// otherwise identical runs legitimately differ in — the field spec §12.1's byte-identity
    /// oracle is written to exempt. A constant standing in for it would make two runs
    /// identical for the wrong reason. The two other places in this tree that build the same
    /// provenance refuse here too.
    #[error("this run's start time {stamp:?} is not a timestamp a psp header can carry")]
    Timestamp {
        /// What the clock formatted to.
        stamp: String,
    },

    /// A psp for this sample is already in the output directory.
    ///
    /// **Refused before anything is walked**, and never overwritten by accident: the file is
    /// a walk that already happened, and re-typing a command is not a reason to spend it.
    /// `--force` is how a person says they mean it.
    #[error(
        "{sample} already has a psp at {}; pass --force to walk it again and replace it",
        path.display()
    )]
    PspAlreadyThere {
        /// The individual whose psp is already there.
        sample: String,
        /// The file that would be replaced.
        path: PathBuf,
    },

    /// One sample's walk stopped, and that sample has no psp.
    ///
    /// **Names the sample and the file it would have been**, because the loop walks samples
    /// one at a time and the ones before this one finished: what a person needs to know is
    /// which sample to re-run. **The named path holds no partial file** — a walk writes
    /// beside it and renames only once the psp is whole — so a stopped re-walk leaves any
    /// earlier psp at that path untouched.
    #[error("walking {sample} into {} stopped", path.display())]
    Walk {
        /// The individual whose walk stopped.
        sample: String,
        /// The psp it would have been.
        path: PathBuf,
        /// What stopped it.
        #[source]
        source: RunError,
    },
}

/// What one sample's walk produced.
pub struct SampleWalkOutcome {
    /// The individual walked.
    pub sample: String,
    /// The psp now on disk.
    pub psp: PathBuf,
    /// What the store wrote: **loci**, blocks, bytes. `WriteStats::records` counts psp
    /// records, and one record is a locus with its observations inside it — so this is not a
    /// count of observations, which is several times larger.
    pub stats: WriteStats,
    /// What the walk met: segments dispatched, handled, and the two kinds of refused.
    pub counts: LocusCounts,
    /// How many bytes of the psp are its census, the front of its trailer.
    ///
    /// **There is no second file to name** (`psp_census_pair.md` §3): the census is written
    /// into the psp as it is sealed, so what a person wants to know about it is how much of
    /// the file it is, and the file is already named above.
    pub census_bytes: u64,
    /// How many bytes of the psp are its segment summary, the rest of its trailer
    /// (`segment_summary.md` §3).
    pub segment_summary_bytes: u64,
    /// **What the read filters did to this sample's reads over the whole walk**, summed over
    /// its read groups: reads kept, and reads dropped by each filter. A psp records none of
    /// this, so this command is the only one of the psp route that can say that the filters
    /// dropped every read of a sample, and why.
    pub read_filters: ReadFilterCounts,
    /// Times a read was left out because an indel of its own would have made a record too wide
    /// to walk. Said here and by no later command: a psp does not record it.
    pub reads_left_out_as_too_wide: u64,
}

/// **What the walk stage has to say about itself when it finishes.**
///
/// Held as a value rather than printed where it is computed, so that what a run says is
/// something a test can hold — `call-from-alignments` splits its own report the same way,
/// having found that the printing was the one part of it a mutation could change with the
/// suite still green.
pub struct WalkReport {
    /// The ground every sample was walked over, named as a person would name it —
    /// `chr1:1-100`, or how many intervals and the first and last of them.
    pub ground: String,
    /// How many bases of it were asked for.
    pub analysed_bases: u64,
    /// One entry per sample, in the order they were walked.
    pub samples: Vec<SampleWalkOutcome>,
}

impl SampleWalkOutcome {
    /// **The bases this walk was actually handed**, which is not always the bases asked for.
    ///
    /// A repeat tract is typed and walked whole even where a BED cuts one (spec §4.2), so the
    /// three parts can sum past the ask — measured in the sibling report's own review, a BED
    /// of 120 bases inside two tracts charged 240 and dividing by the 120 printed *200.0%*.
    /// Every share is of this sum, so the parts add to a hundred by construction.
    #[must_use]
    pub fn bases_walked(&self) -> u64 {
        self.counts.regions_handled_bp
            + self.counts.unhandled_not_implemented_bp
            + self.counts.unhandled_out_of_scope_bp
    }

    /// The one line that says what this sample's walk produced — **shared by the progress
    /// note printed as the sample finishes and by the report at the end**, so the two cannot
    /// come to say different things about one walk.
    #[must_use]
    pub fn line(&self) -> String {
        let counts = &self.counts;
        let walked = self.bases_walked();
        let mut line = String::new();
        let _ = write!(
            line,
            "{}: {} loci stored, {} bytes at {}, of which {} bytes are its census and {} its segment \
             summary",
            self.sample,
            self.stats.records,
            self.stats.bytes,
            self.psp.display(),
            self.census_bytes,
            self.segment_summary_bytes,
        );
        let _ = write!(
            line,
            "; spoke for {} of {} typed region{} ({} of {} bases walked, {})",
            counts.regions_handled,
            counts.regions_in,
            plural(counts.regions_in),
            counts.regions_handled_bp,
            walked,
            share_of(counts.regions_handled_bp, walked),
        );
        if counts.unhandled_not_implemented_bp > 0 {
            let _ = write!(
                line,
                "; not stored — clusters of repeats too close together to have clean flanks: {} bases ({})",
                counts.unhandled_not_implemented_bp,
                share_of(counts.unhandled_not_implemented_bp, walked),
            );
        }
        if counts.unhandled_out_of_scope_bp > 0 {
            let _ = write!(
                line,
                "; not stored — tandem arrays longer than this run types as callable: {} bases ({})",
                counts.unhandled_out_of_scope_bp,
                share_of(counts.unhandled_out_of_scope_bp, walked),
            );
        }
        line
    }
}

impl WalkReport {
    /// The lines a person reads at the end of a run.
    ///
    /// **Two things every line is about**: how much of the ground this walk could speak for,
    /// and how much it stored. A segment the walk met but has no generator for is *not*
    /// silence — it is analysed ground this build cannot yet describe, and a psp that omits
    /// it looks exactly like one where nothing was there. So what a sample could not cover is
    /// named by its two kinds rather than left to a subtraction, and every share is of the
    /// ground the walk was handed rather than of the ground asked for
    /// ([`SampleWalkOutcome::bases_walked`]).
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut lines = Vec::with_capacity(2 * self.samples.len() + 3);
        lines.push(format!(
            "walked {} sample{} over {} — {} bases asked for",
            self.samples.len(),
            plural(self.samples.len() as u64),
            self.ground,
            self.analysed_bases,
        ));
        for outcome in &self.samples {
            let walked = outcome.bases_walked();
            if walked != self.analysed_bases {
                lines.push(format!(
                    "  (a typed region is walked whole, so {} spoke for {walked} bases; its shares are of that)",
                    outcome.sample,
                ));
            }
            lines.push(format!("  {}", outcome.line()));
            lines.push(format!(
                "    {}: {}",
                outcome.sample,
                read_filter_line(&outcome.read_filters)
            ));
            lines.extend(
                left_out_as_too_wide_line(outcome.reads_left_out_as_too_wide)
                    .map(|line| format!("    {}: {line}", outcome.sample)),
            );
        }
        // **The census's share of the total, not a second total.** The run writes one file a
        // sample now, so the psp bytes are what it put on disk whole; what the census costs is
        // still worth saying, because it is what step 2 will read and the rest is not.
        lines.push(format!(
            "{} sample{}: {} bytes of psp, of which {} bytes are census and {} segment summaries",
            self.samples.len(),
            plural(self.samples.len() as u64),
            self.samples
                .iter()
                .map(|outcome| outcome.stats.bytes)
                .sum::<u64>(),
            self.samples
                .iter()
                .map(|outcome| outcome.census_bytes)
                .sum::<u64>(),
            self.samples
                .iter()
                .map(|outcome| outcome.segment_summary_bytes)
                .sum::<u64>(),
        ));
        lines
    }

    /// **The warning for the samples whose every read the read filters dropped**, or `None`
    /// where there is none. One line whatever the number of samples
    /// ([`warning_that_the_filters_took_every_read`]); each sample's counts are in
    /// [`lines`](Self::lines), which go to the log.
    #[must_use]
    pub fn warning_that_the_filters_took_every_read(&self) -> Option<String> {
        let by_sample: Vec<(&str, ReadFilterCounts)> = self
            .samples
            .iter()
            .map(|outcome| (outcome.sample.as_str(), outcome.read_filters.clone()))
            .collect();
        warning_that_the_filters_took_every_read(&by_sample, "the psp holds no evidence for")
    }
}

/// This command's flags, as the shared ground assembly asks for them.
fn ground_request(args: &GeneratePspsArgs) -> run_ground::GroundRequest<'_> {
    run_ground::GroundRequest {
        reference: &args.reference,
        catalog: args.catalog.as_deref(),
        regions: args.regions.as_deref(),
        routing: run_ground::RepeatRouting {
            min_copies: args.min_copies,
            min_period: args.min_period,
            max_period: args.max_period,
            max_str_len: args.max_str_len,
            max_str_bundle_len: args.max_str_bundle_len,
            min_purity: args.min_purity,
        },
        setting: crate::run::RepeatGroundSetting::from_options(
            args.call_satellites,
            args.generic_path_only,
        ),
    }
}

/// Walk every sample this command was given and write one psp each.
///
/// # Errors
///
/// In order, and all of it before a read is decoded: the output directory must be usable,
/// the run's own start time must be a timestamp a header can carry, the alignment files'
/// read groups must be readable and every sample they name must be a usable file name, the
/// reference must read and verify, and the ground and the catalog must answer. After that,
/// the first sample whose walk stops ends the run naming that sample — with every earlier
/// sample's psp finished on disk, and nothing left at the stopped sample's own path.
pub fn run_generate_psps(args: &GeneratePspsArgs) -> Result<(), GeneratePspsCliError> {
    let started = std::time::Instant::now();
    // **`--call-satellites` and `--generic-path-only` together are refused before anything is
    // read** (`command_line.md` §4.4.1).
    run_ground::setting_of_the_options(args.call_satellites, args.generic_path_only)?;
    let report = walk_every_sample(args)?;
    // **The report goes to the last sample's log, and its total to the terminal** — every
    // sample's own line was said as it finished, so the total is all the terminal still lacks.
    let lines = report.lines();
    for line in &lines {
        tracing::debug!("report: {line}");
    }
    // **A sample whose every read the filters dropped is a warning, on the terminal and in the
    // log**: its psp is well formed and holds nothing, and no later command can say why, because
    // a psp records no count of reads (review of 2026-12-25).
    if let Some(warning) = report.warning_that_the_filters_took_every_read() {
        tracing::warn!("{warning}");
    }
    if let Some(total) = lines.last() {
        tracing::info!(
            "done: {total}, in {}",
            crate::cli::run_output::elapsed_text(started.elapsed())
        );
    }
    Ok(())
}

/// The walk itself: every sample of this run, one at a time, and what each produced.
///
/// **Split from the printing** so what a run says about itself is a value a test can hold,
/// rather than something only a terminal ever sees — the same split
/// `call-from-alignments` makes, and for the reason its own note records: the report was the
/// one part of that command a mutation could change with the whole suite still green.
///
/// # Errors
///
/// As [`run_generate_psps`].
fn walk_every_sample(args: &GeneratePspsArgs) -> Result<WalkReport, GeneratePspsCliError> {
    // **Everything a person typed is judged before a byte is read**, the same order direct
    // mode uses: reading a reference and opening a cohort of CRAMs is minutes, and a path or
    // a number that was never going to work should cost none of them. So the output
    // directory and the run's own timestamp are settled here, at the door — direct mode
    // refuses its output before its reference read for exactly this reason.
    std::fs::create_dir_all(&args.output_dir).map_err(|source| {
        GeneratePspsCliError::OutputDir {
            path: args.output_dir.clone(),
            source,
        }
    })?;
    let provenance = provenance()?;

    // The read-group table is what says how many samples there are and what they are called,
    // and a name this command cannot turn into a file is refused here rather than at the
    // write, after that sample's reads have been decoded.
    let read_groups = build_read_groups(&args.alignments)
        .map_err(|source| GeneratePspsCliError::ReadGroups { source })?;
    for sample in read_groups.read_groups_per_sample() {
        let name = sample.sample.as_ref();
        refuse_a_sample_name_that_is_not_a_file_name(name)?;
        // **Every sample's psp is checked before any sample is walked**, so a cohort whose
        // second psp is already there does not lose its first sample's hours before saying so.
        let psp = psp_path_for(&args.output_dir, name);
        // `try_exists` rather than `exists`: the second answers "no" both when there is no
        // file and when this process cannot tell, and replacing a psp because its directory
        // was briefly unreadable is the failure this check exists to prevent.
        let already_there = psp
            .try_exists()
            .map_err(|source| GeneratePspsCliError::OutputDir {
                path: psp.clone(),
                source,
            })?;
        if !args.force && already_there {
            return Err(GeneratePspsCliError::PspAlreadyThere {
                sample: name.to_string(),
                path: psp,
            });
        }
    }

    // **Read on this thread, and observed** — where the reference is sequence at all is what
    // choosing census positions needs, since a position inside a run of `N` has no base to
    // compare a read against. It is the same single pass the background route makes, not an
    // extra one; what it gives up is overlapping that pass with opening the alignment files,
    // and what it buys is the mask, which no cached read can hand back (see the reader's own
    // note on why an observation cannot be cached).
    let mut callable = UnambiguousRuns::default();
    let info = Arc::new(
        read_reference_observing_or_creating_fai(
            args.reference.clone(),
            ReferenceCheck::VerifyAgainstIndex,
            &mut callable,
        )
        .map_err(|source| GeneratePspsCliError::Reference {
            path: args.reference.clone(),
            source,
        })?,
    );
    let unambiguous = callable
        .into_selectable()
        .map_err(|source| GeneratePspsCliError::CensusGround { source })?;
    // **One value, because this read was verified.** The background route hands back two views
    // of the reference — the cheap `.fai` one and the verified one — and every caller of it has
    // to join before comparing checksums; here the verification already happened.
    let with_checksums = Arc::clone(&info);
    let contigs: ContigList = info.contig_list();
    let reference = OpenReference::new(info);

    let ground = ground_request(args);
    let analysed = run_ground::analysed_regions(&ground, &contigs)?;
    // **One segmentation, shared by every sample's walk** — the same object each gatherer
    // holds a handle on, which is what makes "these psps were written over one ground" true
    // by construction rather than by comparison (spec §4.2).
    let segmentation = Arc::new(run_ground::segments_over(
        &ground,
        &analysed,
        &with_checksums,
    )?);
    // **Chosen once, before the first sample.** The selection is the run's — a pure function of
    // the seed, the reference, the analysed ground and the catalog — so a run that chose per
    // sample would be choosing the same set N times, and a run whose samples chose *differently*
    // could not be fitted at all. Refused here rather than at the third sample's walk.
    // **A walk that sorted no repeats (`--generic-path-only`) opens no catalog here either**: its
    // census keeps ordinary sequence only.
    let catalog = match segmentation.inputs().catalog() {
        None => None,
        Some(_) => Some(
            RepeatCatalog::open_checking_against_reference(&ground.catalog_path(), &with_checksums)
                .map_err(|source| {
                    GeneratePspsCliError::Ground(GroundError::Catalog {
                        path: ground.catalog_path(),
                        source,
                    })
                })?,
        ),
    };
    let census = CensusPlan::of_run(
        CensusSelection::SHIPPED,
        catalog.as_ref(),
        &analysed,
        &unambiguous,
        &with_checksums,
        segmentation.inputs().repeat_tract_criteria(),
    )
    .map_err(|source| GeneratePspsCliError::CensusNotPlanned { source })?;
    drop(catalog);

    // **The samples are walked one at a time, in the order given** (spec §5.2, §3.5). Nothing
    // here holds two samples' files open at once, which is the property psp mode exists for —
    // and each sample's psp and census are on disk before the next sample is opened, which is
    // what makes a stopped run cost one sample rather than however many were in flight.
    //
    // **This loop is deliberately not a parallel one.** It was made one on 2026-09-08 and
    // reverted the same day on the owner's ruling: four samples at once measured 2.56× the
    // throughput for 3.16× the resident memory on eight tomato accessions, and the throughput
    // is not what this stage is optimised for. Cores for the walk are to be found inside one
    // sample (spec §11 question 8), not across samples.
    let mut walked: Vec<SampleWalkOutcome> =
        Vec::with_capacity(read_groups.read_groups_per_sample().len());
    let how_many = read_groups.read_groups_per_sample().len();
    let ground_said = format!(
        "{} ({})",
        args.regions.as_ref().map_or_else(
            || "the whole genome".to_owned(),
            |bed| bed.display().to_string()
        ),
        crate::cli::run_output::size_of_ground(analysed.iter().map(|region| region.len()).sum())
    );
    tracing::info!(
        "pvc generate-psps: storing {how_many} sample{}' evidence over {ground_said}, one after \
         another",
        if how_many == 1 { "" } else { "s" },
    );
    for (index, sample) in read_groups.read_groups_per_sample().iter().enumerate() {
        let files = alignment_files_of(sample, &read_groups);
        let psp_path = psp_path_for(&args.output_dir, sample.sample.as_ref());
        // **A log of its own beside each psp**, `<sample>.psp.log`, because a cohort's samples
        // are usually written by separate commands at once and one shared log would interleave
        // them (`doc/devel/ng/spec/command_line.md` §7.3). **Always replaced**: an existing psp
        // was refused above unless `--force`, so a log here without its psp is a failed walk's,
        // and walking that sample again is this command's advertised repair.
        let mut log_name = psp_path.as_os_str().to_os_string();
        log_name.push(".log");
        // **The previous sample's log is closed first**, with how its sample ended: its psp is
        // on disk, or the loop would have returned. Opening the next log alone would leave every
        // log but the last without the line saying the run finished, so it would read as a run
        // that was killed. The last is closed by the binary, after the cohort's report.
        if index > 0 {
            crate::cli::run_output::close_log(0);
        }
        crate::cli::run_output::open_log(std::path::Path::new(&log_name), true)?;
        tracing::info!("sample {} of {how_many}: {}", index + 1, sample.sample);
        tracing::debug!("this sample's run stores {how_many} sample(s) over {ground_said}");
        for file in &files {
            tracing::debug!("input: alignments {}", file.display());
        }
        tracing::debug!("output: {}", psp_path.display());
        // **Written beside the psp and renamed once it is whole.** `PspWriter::create`
        // truncates what it finds, and this command's advertised repair is *re-run the one
        // sample that failed* — so writing straight to the final path would destroy a good
        // psp at the first byte and leave a refused stump if the re-walk stopped too. The
        // writer's own doc hands that choice to the caller ("write to a new path and rename
        // if that matters"); it matters here.
        // **Unique to this process**, because this command's own advice is to walk a cohort
        // by running one invocation per sample — and two invocations that named the same
        // sample would otherwise interleave into one scratch file and both rename it into
        // place. With a name of its own each writes its own file, and the rename is atomic,
        // so the loser replaces the winner's psp with an equally whole one instead of a
        // shredded one. It is not a lock: the existence check below is advisory, and two
        // invocations racing on one sample is still a thing not to do.
        let while_writing = psp_path.with_extension(format!("psp.{}.partial", std::process::id()));
        let walk = || -> Result<WrittenPsp, RunError> {
            let gatherer = SampleObservationGatherer::open(
                SampleWalkInputs {
                    alignments: &files,
                    reference: &reference,
                    read_filters: ReadFilterConfig::default(),
                    locus_generator_settings: PileupGeneratorConfig::with_max_reads_per_position(
                        args.max_depth,
                    ),
                },
                Arc::clone(&segmentation),
                provenance.clone(),
                Some(&census),
            )?;
            gatherer.write_psp_and_report(&while_writing)
        };
        let produced = match walk() {
            Ok(produced) => produced,
            Err(source) => {
                // The stump says nothing a reader wants and its name is not a psp's; leaving it
                // would put a file in the output directory no later run should ever open. **A
                // stump that will not delete is worth no second error**: the walk's own failure
                // is the one the caller has to act on, and a `.partial` left behind is refused
                // by every reader anyway.
                let _ = std::fs::remove_file(&while_writing);
                return Err(GeneratePspsCliError::Walk {
                    sample: sample.sample.to_string(),
                    path: psp_path,
                    source,
                });
            }
        };
        // **One rename, and nothing to order** (`psp_census_pair.md` §3.2). Until the census
        // moved into the psp this was two renames that could not be one, and the comment here
        // reasoned about which to do first and what a run dying between them left behind. With
        // one file that state does not exist.
        std::fs::rename(&while_writing, &psp_path).map_err(|source| {
            GeneratePspsCliError::OutputDir {
                path: psp_path.clone(),
                source,
            }
        })?;
        let WrittenPsp {
            stats,
            census_bytes,
            segment_summary_bytes,
            counts,
            read_filters,
            reads_left_out_as_too_wide,
        } = produced;
        let read_filters = summed_over_read_groups(&read_filters);
        // **In this sample's own log**, which is the one a person opens for this psp: the
        // cohort's report goes to the last sample's log only.
        tracing::debug!("reads: {}", read_filter_line(&read_filters));
        if let Some(line) = left_out_as_too_wide_line(reads_left_out_as_too_wide) {
            tracing::debug!("reads: {line}");
        }
        let outcome = SampleWalkOutcome {
            sample: sample.sample.to_string(),
            psp: psp_path,
            census_bytes,
            segment_summary_bytes,
            stats,
            counts,
            read_filters,
            reads_left_out_as_too_wide,
        };
        // **Said as each sample finishes, not only at the end**: a cohort of sixty is an hour
        // or more, and a command that says nothing until it is done cannot be told from a
        // hung one. **To stderr**, so a shell capturing the report gets the report and a
        // person watching gets the progress — and in the same words, because both come from
        // `SampleWalkOutcome::line`.
        tracing::info!("{}", outcome.line());
        walked.push(outcome);
    }
    Ok(WalkReport {
        ground: describe(&analysed, &contigs),
        analysed_bases: analysed.iter().map(|region| region.len()).sum(),
        samples: walked,
    })
}

/// Refuse a sample whose name cannot be the file name of its own psp.
///
/// **One normal path component and nothing else**: no separator, no `.` or `..`, not empty,
/// not a root or a prefix. `@RG SM` is free header text, so without this a sample could name
/// a path outside `--output-dir` or one that cannot be created at all.
fn refuse_a_sample_name_that_is_not_a_file_name(sample: &str) -> Result<(), GeneratePspsCliError> {
    let refused = || GeneratePspsCliError::SampleNameNotAFileName {
        sample: sample.to_string(),
    };
    let mut components = Path::new(sample).components();
    match (components.next(), components.next()) {
        (Some(std::path::Component::Normal(only)), None) if only == sample => Ok(()),
        _ => Err(refused()),
    }
}

/// The distinct alignment files this sample's read groups live in, in the order the table
/// holds them.
///
/// **Read from the sample's own read-group list**, which the table already grouped, rather
/// than re-scanning every read group and comparing sample names: the by-sample view exists
/// precisely so a caller does not have to do that.
///
/// **Distinct, because a file declaring several of one sample's read groups appears once per
/// group** and handing the same path twice to one walk would open it twice. The order is the
/// table's, which is the order the files were named on the command line — so the psp's own
/// read-group numbering follows what a person typed.
fn alignment_files_of(sample: &SampleReadGroups, read_groups: &ReadGroups) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = Vec::new();
    for id in &sample.read_groups {
        let file = read_groups.get(*id).file.as_ref();
        if !files.iter().any(|seen| seen == file) {
            files.push(file.to_path_buf());
        }
    }
    files
}

/// What only this command can know about the files it writes.
///
/// The gatherer fills in the rest — the input basenames from the files it actually opens, and
/// the read filters it applied — so what is stated here is the program, the subcommand, the
/// command line and the moment (spec §6.1). **The timestamp is the one field two otherwise
/// identical runs legitimately differ in**, which is why §12.1's byte-identity oracle is
/// written to exempt it.
fn provenance() -> Result<WriterProvenance, GeneratePspsCliError> {
    let stamp = rfc3339_now();
    let created = stamp.parse().map_err(|_| GeneratePspsCliError::Timestamp {
        stamp: stamp.clone(),
    })?;
    Ok(WriterProvenance {
        tool: "ng".to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        commit: Some(BUILD_COMMIT.to_string()),
        subcommand: SUBCOMMAND.to_string(),
        // Both overwritten by the gatherer from the files it opens.
        input_alignments: Vec::new(),
        input_reference: String::new(),
        command_line: current_command_line(),
        parameters: std::collections::BTreeMap::new(),
        created,
    })
}

/// Where this command writes `sample`'s psp, given the directory it was told to write into.
///
/// **One name, derived, not a flag**: a cohort of psps is opened by naming files, and a
/// per-sample output flag would let two samples be written to one path with nothing noticing.
#[must_use]
pub fn psp_path_for(output_dir: &Path, sample: &str) -> PathBuf {
    output_dir.join(format!("{sample}.{PSP_FILE_EXTENSION}"))
}
