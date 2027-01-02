//! psp mode's walk stage: one sample's observations, gathered into a psp.
//!
//! **The gatherer is the walk half of psp mode** (`doc/devel/ng/spec/run_streaming.md` §5.2;
//! `doc/devel/ng/arch/run_streaming.md` §3.3): one sample's alignment files in, that sample's
//! observations out, in genome order, ready to be written to a psp. It is the same machinery
//! direct mode walks — [`SampleLocusObservationsIterator`] over [`RunSegments`], the chain
//! [`AlignedFilesVariantCaller`](super::AlignedFilesVariantCaller) builds one of per sample —
//! wrapped the other way: direct mode's walker answers a merge one observation at a time,
//! where the gatherer is an [`Iterator`] a psp writer drains to the end.
//!
//! **One gatherer, one sample, serial within the sample** (spec §5.2). The walk stage is a
//! loop of these, one per sample, and a cohort is parallelised by running invocations — so
//! nothing here holds more than one sample's files, and the observations leave in the order
//! one deterministic walk produces them, which is what makes the written file reproducible
//! byte for byte (spec §12.1).
//!
//! **The gatherer builds the header, and it is the first production code that does.** Every
//! field a calling run will later check — the analysed regions and segmentation inputs, the
//! walk-local read-group table, the observation reach ceiling, the read filters as provenance
//! (spec §6.1) — is known at construction, before a record exists, so the header is built at
//! [`open`](SampleObservationGatherer::open) and a file whose header cannot be built is
//! refused before any walking starts.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::fasta::ContigList;
use crate::locus_generation::pileup::PileupGeneratorConfig;
use crate::locus_generation::ssr::DEFAULT_SSR_MAX_READS_PER_LOCUS;
use crate::locus_generation::{
    LocusCounts, SampleLocusObservations, SampleLocusObservationsIterator,
};
use crate::parameter_estimation::depth_bins::DepthBinEdges;
use crate::parameter_estimation::joint::census::{
    CensusWriter, DepthCap, DepthLadderDigest, NamedReadGroup, ReadCap, RecordingTerms,
    SampleCensusEvidence, SelectionTermsDigest,
};
use crate::parameter_estimation::joint::census_file::write_census;
use crate::parameter_estimation::joint::loci::{
    CatalogBuildSettings, CensusLoci, CensusLociDigester, ReferenceDigest, RegionSetDigest,
    SelectableRegions, SelectionError, SelectionTerms, select_kept_loci,
};
use crate::psp::{
    ContigIdentity, FORMAT_VERSION, Header, Manifest, PspWriter, ReadGroupIdentity,
    ReferenceIdentity, WriteStats, WriterProvenance,
};
use crate::read::ReadFilterConfig;
use crate::read::filtering::ReadFilterCounts;
use crate::read::input::read_groups::{ReadGroups, build_read_groups};
use crate::read::input::reference::OpenReference;
use crate::read::input::{IngestError, SampleReads};
use crate::reference_info::{ContigInfo, ReferenceInfo};
use crate::region_typing::GenomeRegions;
use crate::region_typing::RegionKind;
use crate::region_typing::packed::SpanList;
use crate::repeat_catalog::{GenomeSegments, ReadScope, RepeatCatalog, StrRepeatCriteria};
use crate::run::psp_writer_line::{PspTrailer, PspWriterLine};
use crate::types::{Bp, ContigId, GenomeRegion, Position, ReadGroupId};

use super::misplacement_sites::MisplacementSiteGatherer;
use super::read_filter_provenance::read_filter_parameters;
use super::read_preparation_provenance::ReadPreparation;
use super::recalibration::recalibrate_sample;
use super::walker::{WalkReference, run_generators};
use super::{RunError, RunSegments, Segmentation, WalkProgress};
use crate::segment_summary::SegmentSummaryGatherer;

/// What one sample's walk opens and how it filters — the per-sample counterpart of direct
/// mode's [`AlignmentInputs`](super::AlignmentInputs), minus everything that only exists at
/// cohort scope (the run-wide read-group table, the checksummed reference the assembly check
/// compares against — both stay with the command that loops the samples).
pub struct SampleWalkInputs<'a> {
    /// One sample's alignment files. **Every path must name the same sample**: the gatherer
    /// builds its read-group table over exactly these, so files naming two samples are
    /// refused ([`RunError::FilesNotFromOneSample`]).
    pub alignments: &'a [PathBuf],
    /// The reference the walk reads against. It must hold bases — a `.fai`-only reference
    /// is refused ([`RunError::ReferenceHasNoBases`]), exactly as for a calling run.
    pub reference: &'a OpenReference,
    /// Which reads the walk admits — recorded in the header's provenance, never compared
    /// (spec §6.1).
    pub read_filters: ReadFilterConfig,
    /// The five knobs the locus generator walks with. `max_record_span` is also the
    /// header's `observation_reach_ceiling_bp`: **the configured value, not a measured
    /// one** — it is a setting, known before the first record (spec §6.1;
    /// `psp_file_format.md` §3.1).
    pub locus_generator_settings: PileupGeneratorConfig,
}

/// One sample's observations in genome order, ready to become a psp (arch §3.3).
///
/// An [`Iterator`] over the sample's [`SampleLocusObservations`], plus the [`Header`] the
/// file they belong in will carry — built at [`open`](Self::open), before any record exists.
/// [`write_psp_and_report`](Self::write_psp_and_report) is the ordinary way to consume one: it drains the iterator
/// into a [`PspWriter`] record by record.
///
/// **Not `Clone`**, for the walker's reason: it owns one sample's open files and its
/// generators' accumulated state, and a second gatherer over one sample would decode the
/// same ground twice.
///
/// **The census is fed at the yield point** (arch §3.3, spec §5.2), where a locus is handed
/// over — so the alignment files are read exactly once and the psp comes back with its census
/// inside it. A gatherer opened without a [`CensusPlan`] feeds nothing and seals an empty
/// trailer, which is what every test that is about the psp alone wants.
pub struct SampleObservationGatherer {
    /// The header the sample's psp will carry — everything spec §6.1 asks for, fixed
    /// before the first record. The sample's name lives here (`header.sample`), not in a
    /// second field: one struct, one copy of the fact.
    header: Header,
    /// How far the walk has got — the second half of locating a failure (spec §9).
    reached: WalkProgress,
    /// **The census being accumulated, or nothing** — fed at the yield point below.
    census: Option<CensusWriter>,
    /// **The sites the sample offers its misplacement fit, or nothing**: gathered where the census
    /// is built and the walk runs under the read-stray model, fed the loci the psp stores, and
    /// attached to the census when it is finished (`read_stray.md` §3.3).
    misplacement_sites: Option<MisplacementSiteGatherer>,
    /// **The sample's segment summary being gathered, or nothing**: gathered wherever a census is,
    /// fed the loci the psp stores, and sealed behind the census (`segment_summary.md` §3).
    segment_summary: Option<SegmentSummaryGatherer>,
    /// The walk. When the run keeps a census, it also walks the flank bases beside each repeat
    /// ([`CensusPlan::str_flanks`]) for the census alone, and keeps their loci aside for
    /// [`feed_flanks_before`](Self::feed_flanks_before).
    loci: SampleLocusObservationsIterator<RunSegments>,
}

/// **What writing one sample's psp leaves to report.**
#[derive(Debug)]
pub struct WrittenPsp {
    /// What reached the file.
    pub stats: WriteStats,
    /// How many of its bytes are the sample's census.
    pub census_bytes: u64,
    /// How many of its bytes are the sample's segment summary.
    pub segment_summary_bytes: u64,
    /// The walk's final tally.
    pub counts: LocusCounts,
    /// **Why this sample's reads were dropped, per read group, over the whole walk.**
    /// `generate-psps` warns from it when the filters dropped every read of a sample.
    pub read_filters: Vec<(Option<ReadGroupId>, ReadFilterCounts)>,
    /// Times a read was left out because an indel of its own would have made a record too wide
    /// to walk ([`GeneratorSet::reads_left_out_as_too_wide`](crate::locus_generation::GeneratorSet::reads_left_out_as_too_wide)).
    pub reads_left_out_as_too_wide: u64,
}

/// **What a run needs to build the census inside each sample's psp**, shared by every sample of
/// the run.
///
/// **The selection is the run's and not the sample's**, which is why this is one value handed to
/// every gatherer rather than something each one computes. Which positions and which tracts are
/// kept is a function of the seed, the reference, the analysed regions and the catalog — none of
/// them per-sample — so two samples that selected separately would be selecting the same set
/// twice, and a run whose samples selected *differently* could not be fitted at all
/// (`parameter_prepass_census_sites.md` §3).
///
/// **Cheap to clone**: the loci and the contigs are behind handles, and the rest is a handful of
/// numbers and digests. `generate-psps` builds one and hands it to every sample's walk.
#[derive(Clone)]
pub struct CensusPlan {
    /// Which positions and which tracts this run keeps.
    pub loci: Arc<CensusLoci>,
    /// What the selection was made under — recorded in every census file, and what a later fit
    /// compares before pooling two samples.
    pub terms: SelectionTerms,
    /// The run's contigs, so that a tract named in the catalog becomes an id in the records.
    pub contigs: Arc<ContigList>,
    /// The most reads one repeat tract's evidence counts.
    pub read_cap: ReadCap,
    /// Where a position's reads stop being counted one by one and its allele counts are thinned
    /// proportionally.
    pub depth_cap: DepthCap,
    /// **The flank bases each STR locus is widened over for calling, which the census still counts
    /// as ordinary ground** (`fit_pass_count_regression_2026-12-03.md`).
    ///
    /// Calling reads a repeat through a window of up to
    /// [`STR_WINDOW_FLANK_BP`](crate::region_typing::STR_WINDOW_FLANK_BP) flank bases each side, so
    /// those bases are STR ground and the generic walk never writes them. The census chooses its
    /// ordinary positions from the ground as it is *before* that widening
    /// ([`select_kept_loci`]), because the bases beside a repeat are what anchors the SNP/indel
    /// fit's mismapped class; this list is the difference between the two, and the gatherer's walk
    /// walks it as ordinary ground for the census only, beside the repeat ground it walks for the
    /// psp. Sorted, not overlapping; empty for a run that read no catalog.
    pub str_flanks: Arc<SpanList>,
}

/// **What a run chooses about its census**, as a person or a command supplies it.
///
/// Two of the three numbers are settled by the design and carry their figure here; the third,
/// the seed, is what makes one run's selection a different set from another's.
#[derive(Debug, Clone, Copy)]
pub struct CensusSelection {
    /// **The run's selection seed.** Every sample of a cohort must use the same one: which
    /// positions are kept is `hash(contig, position, seed) < threshold`, so two invocations that
    /// seeded differently keep disjoint sets and their samples cannot be pooled
    /// (`parameter_prepass_census_sites.md` §3). It travels in the census file, so the
    /// disagreement is named at the fit rather than averaged over.
    pub seed: u64,
    /// **How many generic positions the run aims to keep.** A budget, not a threshold: the
    /// threshold is computed from it and how much ground there is.
    pub generic_target: u64,
    /// **How many repeat tracts a stratum keeps at most.**
    pub ssr_cap: usize,
}

impl CensusSelection {
    /// **About two million positions, five thousand tracts a stratum, and a fixed seed.**
    ///
    /// The two counts are the design's own figures rather than numbers chosen here:
    /// *"the knob is a number of positions, and about two million of them is the default"*
    /// (`parameter_prepass_census_sites.md` §5.1), sized to yield about ten thousand
    /// segregating sites; and five thousand tracts a stratum is where
    /// `parameter_prepass_joint_loci.md` §6's first question closed, measured on a tomato
    /// archive.
    ///
    /// # Why it is not larger, which was measured rather than assumed
    ///
    /// Two million is ample for every parameter the census is asked for, because each of them is
    /// an **average over positions** — an error rate, an allele-frequency curve, a slippage
    /// level. Tripling the budget to six million moved them by under 1%: the genotype prior's
    /// reference concentration by 0.15%, its alternative total by 0.85%, and the four read
    /// groups' error multipliers by at most 0.3%, on four tomato accessions over the 8 Mb
    /// benchmark (`doc/devel/reports/ng_census_inbreeding_budget_2026-09-11.md` §5).
    ///
    /// **The one quantity that would have needed more is no longer estimated here.** An
    /// inbreeding coefficient read off *which windows of the genome lie in a run of
    /// homozygosity* is a local quantity, so it depends on the positions a single window holds —
    /// 250 at this budget on a tomato genome, which carries a quarter of one heterozygote. That
    /// estimator has been removed (owner, 2026-09-11): the coefficient a caller reads is the
    /// per-sample departure from Hardy–Weinberg, which the cohort fit measures from these same
    /// two million positions because it too is an average over them.
    ///
    /// **The seed is a constant and not a clock**, which is what makes psp mode work at all: a
    /// cohort is walked by separate invocations, so a seed that differed between them would keep
    /// disjoint sets of positions and the samples could not be pooled. Two invocations agree
    /// here by construction rather than by somebody typing the same number twice.
    ///
    /// **⚠ Changing any of these makes every census written under the old value stale**, because
    /// they are among the settings a fit compares before it will pool two samples
    /// (`SelectionTerms`). `estimate-parameters` names each stale sample and the command that
    /// repairs it, which is `regenerate-census` — no re-walk of the reads.
    pub const SHIPPED: Self = Self {
        seed: 0x5EED_C0FF_EE15_0000,
        generic_target: 2_000_000,
        ssr_cap: 5_000,
    };
}

impl std::fmt::Debug for CensusPlan {
    /// **The sizes, not the sets.** A derived `Debug` would print every kept position — two
    /// million of them on a real run, in a message somebody is reading to find out which run
    /// this is.
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("CensusPlan")
            .field("generic_positions", &self.loci.generic().len())
            .field("ssr_loci", &self.loci.ssr_stratum_counts().total())
            .field("seed", &self.terms.seed)
            .finish_non_exhaustive()
    }
}

impl CensusPlan {
    /// **Choose this run's census positions and tracts, once, for every sample of it.**
    ///
    /// The selection is a pure function of the seed, the reference, the analysed regions and the
    /// catalog — none of them per-sample — which is why it is made here and shared rather than
    /// recomputed per walk (`parameter_prepass_census_sites.md` §3).
    ///
    /// **`unambiguous` is where the reference is sequence at all**, the runs of `A`, `C`, `G` and
    /// `T` collected while the FASTA was read. Generic positions are drawn from the analysed
    /// ground *intersected* with it: a position in a run of `N` has no reference base to compare
    /// a read against, and keeping one would put a permanent hole in every sample's records.
    ///
    /// # Errors
    ///
    /// [`RunError::CensusNotPlanned`] when the reference carries no digest to bind the selection
    /// to, when the analysed regions overlap, or when the catalog cannot serve the criteria this
    /// run routed under.
    ///
    /// **`catalog` and `criteria` are `None` together for a run that read no catalog**
    /// (`--generic-path-only`): its census samples ordinary sequence from the whole analysed
    /// ground and keeps no repeat tract (`select_kept_loci`).
    pub fn of_run(
        selection: CensusSelection,
        catalog: Option<&RepeatCatalog>,
        analysed: &GenomeRegions,
        unambiguous: &SelectableRegions,
        reference: &ReferenceInfo,
        criteria: Option<&StrRepeatCriteria>,
    ) -> Result<Self, RunError> {
        let planned = |source: SelectionError| RunError::CensusNotPlanned {
            source: Box::new(source),
        };
        let analysed = SelectableRegions::new(analysed.iter().collect()).map_err(planned)?;
        let terms = SelectionTerms {
            seed: selection.seed,
            reference: ReferenceDigest::of(reference).map_err(planned)?,
            analysed_regions: RegionSetDigest::of(&analysed),
            catalog_built_under: catalog.map(CatalogBuildSettings::of),
            ssr_criteria: criteria.cloned(),
            generic_target: selection.generic_target,
            ssr_cap: selection.ssr_cap,
        };
        let contig_names: Vec<String> = reference
            .contig_list()
            .entries
            .iter()
            .map(|entry| entry.name.clone())
            .collect();
        let loci = select_kept_loci(&terms, catalog, &contig_names, &analysed, unambiguous)
            .map_err(planned)?;
        let str_flanks = match (catalog, criteria) {
            (Some(catalog), Some(criteria)) => {
                str_window_flanks(catalog, criteria, &analysed).map_err(planned)?
            }
            _ => SpanList::default(),
        };
        Ok(Self {
            loci: Arc::new(loci),
            str_flanks: Arc::new(str_flanks),
            terms,
            contigs: Arc::new(reference.contig_list()),
            // **The tract read cap is the locus generator's own**, so the census counts the
            // reads the walk counted rather than a second number nobody set.
            read_cap: ReadCap(DEFAULT_SSR_MAX_READS_PER_LOCUS),
            depth_cap: DEPTH_CAP,
        })
    }

    /// **The census writer for one sample, ready to be fed loci.**
    ///
    /// **Both producers build their writer here**, so that a census built while the reads are
    /// walked and a census built afterwards from the stored psp cannot differ by a constructor
    /// argument. That is what makes comparing the two encodings byte for byte a statement about
    /// the psp — whether it carries everything a census needs — rather than a statement about
    /// whether two call sites were kept in step
    /// (`parameter_prepass_joint_records.md` §7.12).
    ///
    /// `declared` is the sample's own read groups — the identifier its census keys sections by,
    /// and who each one is — and `segmentation` is the ground its walk covered. **The names
    /// travel into the census** because a cohort of censuses is merged on them: every census
    /// numbers its groups from zero, since a walk sees one sample.
    ///
    /// **Every generic stretch is marked walked before a locus arrives.** Without the marking a
    /// position no read reached is indistinguishable from a region the run never opened, because
    /// the generic locus generator emits nothing where there is no read — measured on tomato
    /// SRR7279482 at 25×, 1 in 21 kept positions, every one of them data that would be reported
    /// as a defect (`census.rs`'s own note on `mark_walked`).
    ///
    /// **`reference` is what the count of misreads after runs reads the bases around each position
    /// through** (`str_context_error_fit.md` §3) — taken here, not attached by the caller, so a
    /// producer cannot build a census without that count.
    #[must_use]
    pub fn writer_for(
        &self,
        sample: String,
        declared: BTreeMap<ReadGroupId, NamedReadGroup>,
        segmentation: &Segmentation,
        reference: Box<dyn crate::ref_seq::RefSeq + Send>,
    ) -> CensusWriter {
        let contig_ids = self.contigs.ids_by_name();
        let contig_of = |name: &str| contig_ids.id_of(name);
        let mut writer = CensusWriter::new(
            sample,
            &self.loci,
            declared,
            &contig_of,
            self.terms.clone(),
            // **The census's own ladder, by name.** `DepthBinEdges::for_census` is the one
            // ladder a census is recorded on — exact depths to 124 and ten widening rungs
            // above — so it is called here rather than carried in the plan, where it would
            // read as a knob a run may set and is not.
            DepthBinEdges::for_census(),
            self.read_cap,
            self.depth_cap,
        );
        for region in segmentation.segments().generic_regions() {
            writer.mark_walked(region);
        }
        // The flanks the walk covers for the census alone ([`str_flanks`](Self::str_flanks)) are
        // walked too.
        for region in self.str_flanks.iter() {
            writer.mark_walked(region);
        }
        // **Satellites handed to the generic path are walked and called, and not counted**
        // (`--call-satellites` changes nothing in the fit, `command_line.md` §4.4.1).
        writer.leave_out(segmentation.satellites_on_the_generic_path());
        writer.count_misreads_after_runs(reference);
        writer
    }

    /// **The settings every census written under this plan records** — the twelve values of
    /// [`RecordingTerms`], without a census being written.
    ///
    /// **Built from what [`writer_for`](Self::writer_for) hands the writer**: the selection's
    /// terms, the census's own depth ladder, the two caps, the plan's per-stratum counts, and the
    /// kept positions digested in the order the writer holds them, straight from the selection.
    /// So a census this plan's writer finished records exactly these, and one that records
    /// anything else was written under something this plan is not.
    ///
    /// **What it is for: judging a census against the run before fitting it** (plan step C5 of
    /// `psp_census_pair.md`). Samples are compared with each other when a cohort is assembled;
    /// this is the other half, the one that can say which sample is the stale one.
    #[must_use]
    pub fn recording_terms(&self) -> RecordingTerms {
        let mut kept = CensusLociDigester::new();
        for (index, position) in self.loci.generic().iter().enumerate() {
            kept.observe(index, *position);
        }
        RecordingTerms {
            selection: SelectionTermsDigest::of(&self.terms),
            kept_loci: kept.finish(),
            ssr_stratum_counts: self.loci.ssr_stratum_counts().clone(),
            read_cap: self.read_cap,
            depth_ladder: DepthLadderDigest::of(&DepthBinEdges::for_census()),
            depth_cap: self.depth_cap,
        }
    }
}

/// The psp header parameter that records the per-read-group read cap a file was written under
/// (`--max-reads-per-position`). A file written before it existed has none; those were written
/// under a cap of 8,000 reads a sample.
pub const MAX_READS_PER_POSITION_KEY: &str = "max-reads-per-position";

/// **Where a position's reads stop being counted one by one**, and its allele counts are thinned
/// to that many proportionally.
///
/// **Not the depth ladder's top, and the two are separate knobs.** The depth code records what
/// the position held, all the way to the ladder's ceiling near 1,500; this is where the *reads*
/// stop being enumerated, and the fractions the alleles showed survive the thinning.
const DEPTH_CAP: DepthCap = DepthCap::new(124);

impl SampleObservationGatherer {
    /// Open one sample's files and fix the header its psp will carry.
    ///
    /// **Named `open` rather than `new` for the run's reason**: the sample's files are
    /// opened, validated and index-checked here, before a single read flows.
    ///
    /// The read-group table is built over exactly this sample's files, so its numbering
    /// starts at zero — the walk-local numbering the header records and the calling stage
    /// later merges run-wide (spec §6.1, §6.2).
    ///
    /// `provenance` is what only the caller can know — the tool, its version, the
    /// subcommand, the command line, when the run started. The gatherer overwrites what it
    /// knows better: the input basenames from the files it actually opens, and the read
    /// filters recorded as provenance parameters
    /// ([`read_filter_parameters`]).
    ///
    /// # Defaults
    ///
    /// The header's encoding manifest — block geometry and field list — is fixed to
    /// [`Manifest::as_this_build_writes_it`]; there is no knob here to change it. The
    /// chosen values are readable from [`header`](Self::header) before anything is
    /// written, and are recorded in the file itself, which is what drives every reader.
    ///
    /// # Errors
    ///
    /// An empty file list is [`RunError::NoAlignmentFiles`]; impossible generator settings
    /// are [`RunError::LocusGeneratorSettings`]; a reference holding no bases is
    /// [`RunError::ReferenceHasNoBases`]; files that cannot be read as one sample's —
    /// unreadable read-group headers, or two samples named — are
    /// [`RunError::FilesNotFromOneSample`]; and a sample whose files will not open is
    /// [`RunError::OpeningSample`], naming it.
    pub fn open(
        inputs: SampleWalkInputs<'_>,
        segmentation: Arc<Segmentation>,
        provenance: WriterProvenance,
        census_plan: Option<&CensusPlan>,
    ) -> Result<Self, RunError> {
        if inputs.alignments.is_empty() {
            return Err(RunError::NoAlignmentFiles);
        }
        // The same door-checks a calling run makes, for the same reason: a walk whose
        // settings are impossible or whose reference holds no bases is wrong at the door,
        // and a refusal at the first locus would arrive after the files were opened.
        inputs
            .locus_generator_settings
            .check()
            .map_err(|source| RunError::LocusGeneratorSettings { source })?;
        let walk_reference = WalkReference::of(inputs.reference)?;

        // One sample's table, built over exactly this sample's files. The classification —
        // one sample, none, or a mismatch listed per read group — is the table's own
        // (`ReadGroups::only_sample`), shared with `SampleReads::open_only_sample`; what
        // this call site keeps that one throws away is the table, which the header needs.
        let read_groups = build_read_groups(inputs.alignments).map_err(|source| {
            RunError::FilesNotFromOneSample {
                source: Box::new(IngestError::ReadGroups(source)),
            }
        })?;
        let only_sample = read_groups.only_sample().map_err(|source| match source {
            IngestError::NoFiles => RunError::NoAlignmentFiles,
            source => RunError::FilesNotFromOneSample {
                source: Box::new(source),
            },
        })?;
        let reads = SampleReads::open(
            only_sample,
            &read_groups,
            inputs.reference,
            inputs.read_filters,
        )
        .map_err(|source| RunError::OpeningSample {
            sample: only_sample.sample.to_string(),
            source: Box::new(source),
        })?;

        // **The first pass, before the walk and before the header**: the sample's tables have to
        // exist before its first read is charged, and the header records them
        // (`base_quality_recalibration.md` §3.1, §3.4).
        let recalibration = recalibrate_sample(
            reads.sample_name(),
            &reads,
            &read_groups.named(&only_sample.read_groups),
            segmentation.analysed_regions(),
            &walk_reference,
        )?;
        let header = header_for(
            &inputs,
            reads.sample_name().to_string(),
            &read_groups,
            &walk_reference,
            &segmentation,
            provenance,
            recalibration.record(),
        );
        let generators = run_generators(
            &walk_reference,
            inputs.locus_generator_settings,
            // The generators derive the tract generator's bundle radius from here — the
            // criteria the ground was actually cut with, the same rule as direct mode's
            // by construction.
            segmentation.inputs(),
            recalibration.quality_errors(),
        )?;
        // **Built before the walk**, with every generic stretch already marked walked —
        // `CensusPlan::writer_for` says why.
        let census = census_plan.map(|plan| {
            plan.writer_for(
                header.sample.clone(),
                read_groups
                    .iter()
                    .map(|(id, group)| {
                        (
                            id,
                            NamedReadGroup {
                                declared_id: group.id.to_string(),
                                library: group.library.value.to_string(),
                            },
                        )
                    })
                    .collect(),
                &segmentation,
                // The misread count's own accessor to the walk's reference.
                Box::new(walk_reference.accessor()),
            )
        });
        // **The census's walk over the STR flanks**: the flank bases are walked as ordinary
        // ground by the main walk's own generic generator, for the census alone
        // (`SampleLocusObservationsIterator::with_census_only_regions`), so the census sees there
        // what a generic walk would and the psp gets no record from them. One walk, one cursor:
        // the reads a flank shares with its neighbouring regions are decoded once.
        // **The misplacement fit's sites ride in the census** (`read_stray.md` §3.3), for every
        // sample whatever its depth: which samples are fitted from them is decided once, in
        // `estimate-parameters`. A walk without the read-stray model records no read classes, so
        // it gathers nothing and its census holds no such section.
        let misplacement_sites = (census.is_some()
            && header.read_stray == crate::read::misplacement::ReadStray::On)
            .then(|| MisplacementSiteGatherer::new(read_groups.iter().map(|(id, _)| id)));
        let segment_summary = census.is_some().then(SegmentSummaryGatherer::new);
        let census_only_regions = match census_plan {
            Some(plan) if census.is_some() && !plan.str_flanks.is_empty() => {
                Some(Arc::clone(&plan.str_flanks))
            }
            _ => None,
        };
        let mut loci = SampleLocusObservationsIterator::new(
            RunSegments::of(Arc::clone(&segmentation)),
            reads,
            generators,
        );
        if let Some(regions) = census_only_regions {
            loci = loci.with_census_only_regions(regions);
        }
        Ok(Self {
            header,
            reached: WalkProgress::NothingYet,
            census,
            misplacement_sites,
            segment_summary,
            loci,
        })
    }

    #[cfg(test)]
    /// The header the sample's psp will carry — fixed at [`open`](Self::open).
    #[must_use]
    pub fn header(&self) -> &Header {
        &self.header
    }

    #[cfg(test)]
    /// The individual this walk is of.
    #[must_use]
    pub fn sample_name(&self) -> &str {
        &self.header.sample
    }

    #[cfg(test)]
    /// How far this walk has got: `NothingYet` until the first observation is yielded, and
    /// the last base of the last one after that.
    #[must_use]
    pub fn reached(&self) -> WalkProgress {
        self.reached
    }

    #[cfg(test)]
    /// The walk's running tally — current at any point, final once the walk is spent.
    /// [`write_psp_and_report`](Self::write_psp_and_report) hands the final tally back, since it consumes the
    /// gatherer.
    #[must_use]
    pub fn counts(&self) -> &LocusCounts {
        self.loci.counts()
    }

    /// [`write_psp_and_report`](Self::write_psp_and_report), giving only the write totals and the
    /// walk's final tally.
    #[cfg(test)]
    pub fn write_psp(self, path: &Path) -> Result<(WriteStats, LocusCounts), RunError> {
        self.write_psp_and_report(path)
            .map(|written| (written.stats, written.counts))
    }

    /// Drain this walk into a psp at `path`: header, every observation as one record, then the
    /// seal — and **the seal carries this sample's census and segment summary as the file's trailer**
    /// (`psp_census_pair.md` §3.1), so one walk makes one file and there is no second path to
    /// name. A walk opened without a census plan seals an empty trailer, which is what every
    /// psp in this tree carried before. Returns everything a report of the walk needs
    /// ([`WrittenPsp`]): the walk is consumed here, and nothing can read it afterwards.
    ///
    /// This is spec §5.2's "psp writer consumes the gatherer", whole. The walk is serial and
    /// the records leave in genome order, so the file is the walk — which is what lets
    /// gathering the same sample twice produce the same bytes apart from the header's
    /// timestamp (spec §12.1).
    ///
    /// **⚠ An existing file at `path` is truncated** — [`PspWriter::create`]'s contract, so a
    /// caller that must not destroy a finished psp has to keep it out of the way itself.
    /// `generate-psps` writes each sample beside its psp and renames once the file is whole,
    /// which is what stops a stopped re-walk from destroying the psp it was replacing;
    /// refusing an overwrite outright is plan step C3's.
    ///
    /// # Errors
    ///
    /// A walk failure names the sample and how far it got ([`RunError::SourceFailed`]); a
    /// record the store refuses names its locus ([`RunError::RecordNotWritten`]); a file
    /// that cannot be created or sealed names its path ([`RunError::PspNotWritten`]). After
    /// any of these the file at `path` is not whole, and a reader will refuse it as
    /// interrupted rather than read it as complete (`psp_file_format.md` §10).
    ///
    /// A census that will not encode ([`RunError::CensusNotEncoded`]) fails before the seal, so
    /// it too leaves no readable psp.
    pub fn write_psp_and_report(mut self, path: &Path) -> Result<WrittenPsp, RunError> {
        let writer = PspWriter::create(path, self.header.clone()).map_err(|source| {
            RunError::PspNotWritten {
                path: path.to_path_buf(),
                source: Box::new(source),
            }
        })?;
        // **The writer runs on a thread of its own** — see [`PspWriterLine`]. The census above
        // has already read each locus, so the writer is the last thing that wants one and can
        // take it whole.
        let mut line = PspWriterLine::start(writer, path.to_path_buf());
        for observation in &mut self {
            // **The walk's own failure is raised here and the line is dropped**, which closes
            // its queue and joins its thread. Whatever the writer would have said about the
            // records already handed to it is discarded, because a walk that stopped has no
            // whole file to report on either way.
            line.push(observation?);
        }
        let counts = self.loci.counts().clone();
        // **The census is finished and encoded before the file is sealed, because it is the
        // file's trailer** (`psp_census_pair.md` §3.1). Before this change the order was the
        // other way round — seal, then write the census beside — and it had to be, because the
        // census named the psp's own header digest and that digest is only known once the file
        // is whole. Written into the psp there is nothing left to name, so the dependency is
        // gone and the census can go in.
        let sites = self
            .misplacement_sites
            .take()
            .map(MisplacementSiteGatherer::finish);
        let evidence = self
            .census
            .take()
            .map(CensusWriter::finish)
            .map(|evidence| match sites {
                Some(sites) => evidence.with_misplacement_sites(sites),
                None => evidence,
            });
        let trailer = match evidence.zip(self.segment_summary.take()) {
            Some((evidence, summary)) => PspTrailer::CensusAndSegmentSummary {
                census: Self::encoded_census(&evidence, &self.header.sample)?,
                segment_summary: summary.finish(),
            },
            None => PspTrailer::Nothing,
        };
        let (census_bytes, segment_summary_bytes) = match &trailer {
            PspTrailer::CensusAndSegmentSummary {
                census,
                segment_summary,
            } => (census.len() as u64, segment_summary.len() as u64),
            PspTrailer::Nothing => (0, 0),
        };
        let stats = line.finish(trailer)?;
        Ok(WrittenPsp {
            stats,
            census_bytes,
            segment_summary_bytes,
            counts,
            read_filters: self.loci.generators().read_filter_counts(),
            reads_left_out_as_too_wide: self.loci.generators().reads_left_out_as_too_wide(),
        })
    }

    /// **The sample's census, encoded for the psp's trailer.**
    ///
    /// **It names no psp, and cannot.** A census kept in a file of its own used to name the psp
    /// it was built from, so that a pair which had come apart could be caught; a census that *is*
    /// the psp's own trailer cannot come apart from it, so the census no longer names one
    /// (`psp_census_pair.md`).
    ///
    /// # Errors
    ///
    /// [`RunError::CensusNotEncoded`], naming the sample rather than a file, because no file is
    /// involved: nothing has been written when this fails, and the psp is not sealed after it.
    ///
    /// **No test covers that branch and none can.** A `Vec<u8>` as an `io::Write` never returns
    /// an error, so the failure exists to keep `write_census`'s signature honest rather than to
    /// be raised — which is why it is carried rather than unwrapped.
    fn encoded_census(evidence: &SampleCensusEvidence, sample: &str) -> Result<Vec<u8>, RunError> {
        let mut bytes = Vec::new();
        write_census(evidence, &mut bytes).map_err(|source| RunError::CensusNotEncoded {
            sample: sample.to_string(),
            source: Box::new(source),
        })?;
        Ok(bytes)
    }
}

/// The header spec §6.1 asks for, assembled from what `open` established. Split out so
/// `open`'s own body stays the control flow — which checks refuse, in what order.
fn header_for(
    inputs: &SampleWalkInputs<'_>,
    sample: String,
    read_groups: &ReadGroups,
    walk_reference: &WalkReference,
    segmentation: &Segmentation,
    mut provenance: WriterProvenance,
    base_quality_recalibration: crate::psp::RecalibrationRecord,
) -> Header {
    // The FASTA's basename is the printable identity the header wants — never the
    // directory, which would leak the producer's layout (spec §6.1). The path comes from
    // the walk reference, whose construction already refused a reference without one.
    let reference_basename = walk_reference
        .fasta_path()
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .expect("WalkReference::of accepted this reference, so its FASTA path names a file");
    provenance.input_alignments = inputs
        .alignments
        .iter()
        .map(|path| {
            path.file_name()
                .expect("a path that opened as an alignment file has a final component")
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    provenance.input_reference = reference_basename.clone();
    provenance.record_parameters(read_filter_parameters(&inputs.read_filters));
    // **How the reads were prepared**, by the values in force and not by which switches were
    // set, so that a file written under an earlier default says so.
    provenance.record_parameters(
        ReadPreparation::in_force(&inputs.locus_generator_settings).parameters(),
    );
    // **The read cap the file was written under**, so a run reading it can tell whether its own
    // cap is tighter and has to be applied again as the records are decoded.
    provenance.record_parameters([(
        MAX_READS_PER_POSITION_KEY.to_string(),
        crate::psp::ParameterValue::Integer(i64::from(
            inputs.locus_generator_settings.max_reads_per_position,
        )),
    )]);

    // Exhaustive destructures of the *source* types, so a field added to either must be
    // dispositioned here — recorded, or discarded by name — rather than silently skipped
    // by the only production code that builds psp headers.
    let ReferenceInfo {
        md5,
        contigs,
        fasta_path: _,
    } = inputs.reference.info();
    Header {
        format_version: FORMAT_VERSION,
        sample,
        reference: ReferenceIdentity {
            name: reference_basename,
            md5: *md5,
        },
        contigs: contigs
            .iter()
            .map(|contig| {
                // The `.fai` geometry stays out of the header deliberately
                // (`ReferenceIdentity`'s doc): it does not survive a round trip and would
                // leak the producer's file layout.
                let ContigInfo {
                    name,
                    length,
                    md5,
                    offset: _,
                    line_bases: _,
                    line_width: _,
                } = contig;
                ContigIdentity {
                    name: name.clone(),
                    length: *length,
                    md5: *md5,
                }
            })
            .collect(),
        read_groups: read_groups
            .iter()
            .map(|(walk_local_id, group)| ReadGroupIdentity {
                id: group.id.to_string(),
                library: group.library.value.to_string(),
                walk_local_id,
            })
            .collect(),
        observation_reach_ceiling_bp: Bp(u64::from(
            inputs.locus_generator_settings.max_record_span,
        )),
        read_stray: crate::read::misplacement::ReadStray::from_environment(),
        writer: provenance,
        segmentation_inputs: segmentation.inputs().clone(),
        base_quality_recalibration,
        manifest: Manifest::as_this_build_writes_it(),
    }
}

/// The sample's name and how far it has got — not its reads. A derived `Debug` would print
/// every open file and every generator's accumulated state.
impl std::fmt::Debug for SampleObservationGatherer {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // No `..`: a new field must be added here, printed or withheld by name.
        let Self {
            header,
            reached,
            census,
            misplacement_sites: _,
            segment_summary: _,
            loci: _,
        } = self;
        formatter
            .debug_struct("SampleObservationGatherer")
            .field("sample", &header.sample)
            .field("reached", reached)
            .field("census", &census.is_some())
            .finish_non_exhaustive()
    }
}

impl Iterator for SampleObservationGatherer {
    type Item = Result<SampleLocusObservations, RunError>;

    /// The next observation this sample has, or `None` once its ground is walked.
    ///
    /// The same failure shape as direct mode's walker, because the two are one machinery:
    /// an error names the sample and where the walk had reached (spec §9), and exhaustion
    /// is final — the wrapped iterator latches on both.
    fn next(&mut self) -> Option<Self::Item> {
        let Some(next) = self.loci.next() else {
            // **The flanks after the last ordinary locus** reach the census before the walk says
            // it is done, since the census is finished as soon as it does.
            self.feed_flanks_before(None);
            return None;
        };
        match next {
            Ok(observation) => {
                // The flank loci that come before this one, so both walks move through the files
                // together.
                let at = (observation.region.contig, observation.region.start);
                self.feed_flanks_before(Some(at));
                // `reach_position` rather than `region.end`, for the walker's reason: the
                // crate keeps the reach rule in one place.
                self.reached = WalkProgress::After(observation.reach_position());
                // **The census is fed here, at the yield point, and not by the psp writer**
                // (arch §3.3, spec §5.2). Feeding it from the writer would make the census a
                // function of what was *stored* rather than of what the walk *saw*, and would
                // leave a consumer that iterates a gatherer without writing a psp — which the
                // suite does — building no census at all. This is also what makes spec §2's
                // promise true: the alignment files are read once, and what the walk saw is
                // what the psp's trailer holds.
                if let Some(census) = self.census.as_mut() {
                    census.add_locus(&observation);
                }
                // **Offered here and not in the census writer**, which is also fed the flank
                // bases walked for it alone: those are repeat-tract ground to calling, and the
                // first pass never scores them.
                if let Some(sites) = self.misplacement_sites.as_mut() {
                    sites.offer(&observation);
                }
                // **Here for the same reason**: a flank base's reads are in its repeat's record,
                // which gives the depth there, and counting them twice would double it.
                if let Some(summary) = self.segment_summary.as_mut() {
                    summary.offer(&observation);
                }
                Some(Ok(observation))
            }
            Err(source) => Some(Err(self.failed(source))),
        }
    }
}

impl SampleObservationGatherer {
    /// The walk's failure, naming the sample and how far it had got.
    fn failed(&self, source: crate::locus_generation::LocusGenerationError) -> RunError {
        RunError::SourceFailed {
            sample: self.header.sample.clone(),
            reached: self.reached,
            source: Box::new(source),
        }
    }

    /// **Hand the census every flank locus that starts before `until`** (all of them when `None`).
    ///
    /// The census reads these as it reads the walk's own generic loci; nothing else sees them.
    /// The walk has already walked every flank that can start before a locus it yields
    /// ([`SampleLocusObservationsIterator::with_census_only_regions`]), so the census is handed
    /// the two kinds of locus in start order, flanks first where they tie with nothing earlier.
    fn feed_flanks_before(&mut self, until: Option<(ContigId, Position)>) {
        let Some(census) = self.census.as_mut() else {
            return;
        };
        while let Some(locus) = self.loci.next_census_only_locus_before(until) {
            census.add_locus(&locus);
        }
    }
}

/// **The flank bases calling widens STR loci over**: the ordinary ground of `analysed` as it is
/// before that widening, less the ordinary ground after it ([`CensusPlan::str_flanks`]).
fn str_window_flanks(
    catalog: &RepeatCatalog,
    criteria: &StrRepeatCriteria,
    analysed: &SelectableRegions,
) -> Result<SpanList, SelectionError> {
    let generic = |segments: GenomeSegments<'_>| -> Result<SpanList, SelectionError> {
        let mut spans = SpanList::default();
        for segment in segments {
            let segment = segment.map_err(SelectionError::Catalog)?;
            if segment.kind == RegionKind::Generic {
                spans.push(segment.region);
            }
        }
        spans.sort();
        Ok(spans)
    };
    let scope = ReadScope::Regions(analysed.spans());
    let before = generic(
        catalog
            .genome_segments_unwidened(criteria, scope)
            .map_err(SelectionError::Catalog)?,
    )?;
    let after = generic(
        catalog
            .genome_segments(criteria, scope)
            .map_err(SelectionError::Catalog)?,
    )?;
    Ok(subtract_spans(&before, &after))
}

/// The parts of `from` that no span of `taken` covers; both sorted and each free of overlaps.
fn subtract_spans(from: &SpanList, taken: &SpanList) -> SpanList {
    let mut out = SpanList::default();
    let mut first = 0;
    for span in from.iter() {
        while taken
            .get(first)
            .is_some_and(|cut| (cut.contig, cut.end) < (span.contig, span.start))
        {
            first += 1;
        }
        let mut start = span.start.get();
        for cut in taken
            .iter_from(first)
            .take_while(|cut| (cut.contig, cut.start) <= (span.contig, span.end))
        {
            if cut.contig != span.contig {
                continue;
            }
            if cut.start.get() > start {
                out.push(GenomeRegion {
                    contig: span.contig,
                    start: Position(start),
                    end: Position(cut.start.get() - 1),
                });
            }
            start = start.max(cut.end.get() + 1);
        }
        if start <= span.end.get() {
            out.push(GenomeRegion {
                contig: span.contig,
                start: Position(start),
                end: span.end,
            });
        }
    }
    out.give_back_spare_memory();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error_render::format_error_chain;
    use crate::psp::{ParameterValue, PspReader, ZSTD_COMPRESSION_LEVEL};
    use crate::read::input::test_fixtures::{
        FixtureReadGroup, fixture_reference, header_with_read_groups, matching_contigs, named_bam,
        read_named_with_length_in_read_group,
    };
    use crate::region_typing::{GenomeRegions, RegionKind, TypedRegion};
    use crate::regions::ContigBounds;
    use crate::run::test_fixtures::{build_segmentation, index, unusual_read_filters};
    use crate::types::{ContigId, GenomeRegion, Position, ReadGroupId};
    use noodles_sam::alignment::RecordBuf;
    use noodles_sam::alignment::record::MappingQuality;
    use tempfile::TempDir;

    /// **The flanks are the ordinary ground before widening less the ground after it**: a repeat
    /// widened on both sides leaves two flanks, one widened on one side leaves one, a stretch
    /// on another contig is kept whole, and nothing is invented where the two agree.
    #[test]
    fn the_flanks_are_what_widening_took_from_the_ordinary_ground() {
        let span = |contig: u32, start: u64, end: u64| GenomeRegion {
            contig: ContigId(contig),
            start: Position(start),
            end: Position(end),
        };
        // Before: ground 1..=100 and 121..=200 around a repeat at 101..=120, and 1..=50 on
        // contig 1. After: the repeat widened to 95..=126 on contig 0, and not at all on contig 1.
        let list = |spans: &[GenomeRegion]| spans.iter().copied().collect::<SpanList>();
        let before = [span(0, 1, 100), span(0, 121, 200), span(1, 1, 50)];
        let after = [span(0, 1, 94), span(0, 127, 200), span(1, 1, 50)];
        assert_eq!(
            subtract_spans(&list(&before), &list(&after)),
            list(&[span(0, 95, 100), span(0, 121, 126)])
        );
        // Widened on one side only, and a stretch the widening split in two.
        let after = [span(0, 1, 100), span(0, 127, 150), span(0, 160, 200)];
        assert_eq!(
            subtract_spans(&list(&before[..2]), &list(&after)),
            list(&[span(0, 121, 126), span(0, 151, 159)])
        );
        // What is left of the ground is one base at its end, or all but that base.
        for (after, flank) in [
            (span(0, 1, 99), span(0, 100, 100)),
            (span(0, 100, 100), span(0, 1, 99)),
        ] {
            assert_eq!(
                subtract_spans(&list(&before[..1]), &list(&[after])),
                list(&[flank])
            );
        }
        assert!(subtract_spans(&list(&before), &list(&before)).is_empty());
    }

    /// The two fixture contigs, as the fixture reference declares them.
    fn fixture_bounds() -> [ContigBounds<'static>; 2] {
        [
            ContigBounds {
                name: "chr1",
                length: 100,
            },
            ContigBounds {
                name: "chr2",
                length: 200,
            },
        ]
    }

    /// A whole-contig generic segment.
    fn generic_segment(contig: u32, length: u64) -> TypedRegion {
        TypedRegion {
            region: GenomeRegion {
                contig: ContigId(contig),
                start: Position(1),
                end: Position(length),
            },
            kind: RegionKind::Generic,
        }
    }

    /// One generic segment per fixture contig — the whole of the fixture reference's ground,
    /// so every read the BAM fixtures place is on the walk.
    fn segmentation() -> Arc<Segmentation> {
        build_segmentation(
            vec![generic_segment(0, 100), generic_segment(1, 200)],
            GenomeRegions::whole_contigs(&fixture_bounds()),
        )
    }

    /// What only the caller knows, with one parameter of its own — so a test can see the
    /// gatherer *add* to the map rather than replace it — and a fixed timestamp, because a
    /// gatherer stamps nothing itself.
    pub(super) use crate::run::test_fixtures::walk_provenance as provenance;

    // -----------------------------------------------------------------
    // Settings that are NOT their type's default — a gatherer that dropped what it was
    // given, walking with the shipped constants while recording the configured ones (or
    // the reverse), must be visible. The fixture is built to discriminate BOTH sides:
    // `the_fixture_tells_applied_settings_from_the_defaults` proves it can.
    // -----------------------------------------------------------------

    fn unusual_locus_generator_settings() -> PileupGeneratorConfig {
        PileupGeneratorConfig {
            max_record_span: 4_321,
            // Two, against the fixture's three stacked reads — what makes an applied
            // default-substitution visible in the walk's output, not only in the header.
            max_reads_per_position: 2,
            ..PileupGeneratorConfig::default()
        }
    }

    /// A read the two filter policies disagree about: MAPQ 30 sits between the default
    /// floor (20) and `unusual_read_filters`' 37.
    fn read_at_mapq_30(qname: &str, start: usize, read_group_id: &str) -> RecordBuf {
        let mut record = read_named_with_length_in_read_group(qname, 0, start, 30, read_group_id);
        *record.mapping_quality_mut() = MappingQuality::new(30);
        record
    }

    /// An indexed BAM whose one read group carries `sample` and `library`, with reads the
    /// walk yields — including three stacked at one position (the depth cap's prey) and one
    /// at MAPQ 30 (the filter floor's) so applied settings are visible in the output.
    fn bam_with_library(sample: &str, library: &str, file_name: &str) -> (TempDir, PathBuf) {
        let stem = file_name.split('.').next().unwrap_or(file_name);
        let records = vec![
            read_named_with_length_in_read_group(&format!("{stem}-r0"), 0, 5, 30, "rg1"),
            read_named_with_length_in_read_group(&format!("{stem}-r1"), 0, 12, 30, "rg1"),
            read_named_with_length_in_read_group(&format!("{stem}-s0"), 0, 50, 30, "rg1"),
            read_named_with_length_in_read_group(&format!("{stem}-s1"), 0, 50, 30, "rg1"),
            read_named_with_length_in_read_group(&format!("{stem}-s2"), 0, 50, 30, "rg1"),
            read_at_mapq_30(&format!("{stem}-low"), 55, "rg1"),
        ];
        bam_in_read_group(sample, library, "rg1", file_name, records)
    }

    /// The same shape under a different `@RG ID` — so a two-file sample's table has two rows.
    fn second_bam_with_library(sample: &str, library: &str, file_name: &str) -> (TempDir, PathBuf) {
        let stem = file_name.split('.').next().unwrap_or(file_name);
        let records = vec![read_named_with_length_in_read_group(
            &format!("{stem}-r0"),
            0,
            40,
            30,
            "rg2",
        )];
        bam_in_read_group(sample, library, "rg2", file_name, records)
    }

    /// One read on each contig, so a failure can land after progress.
    fn bam_with_reads_on_both_contigs(sample: &str, file_name: &str) -> (TempDir, PathBuf) {
        let stem = file_name.split('.').next().unwrap_or(file_name);
        let records = vec![
            read_named_with_length_in_read_group(&format!("{stem}-c1"), 0, 5, 30, "rg1"),
            read_named_with_length_in_read_group(&format!("{stem}-c2"), 1, 10, 30, "rg1"),
        ];
        bam_in_read_group(sample, "libA", "rg1", file_name, records)
    }

    fn bam_in_read_group(
        sample: &str,
        library: &str,
        read_group_id: &str,
        file_name: &str,
        records: Vec<RecordBuf>,
    ) -> (TempDir, PathBuf) {
        let sam_header = header_with_read_groups(
            Some("coordinate"),
            &matching_contigs(),
            &[FixtureReadGroup {
                id: read_group_id,
                sample: Some(sample),
                library: Some(library),
                platform: None,
            }],
        );
        let (dir, path) = named_bam(&sam_header, &records, file_name);
        index(&path);
        (dir, path)
    }

    /// A gatherer over `segmentation` at the unusual settings — **the one place those
    /// settings are spelled**, so the "every setting differs from its default" discipline
    /// cannot drift between the tests that rely on it.
    fn open_gatherer_over(
        alignments: &[PathBuf],
        reference: &OpenReference,
        segmentation: Arc<Segmentation>,
    ) -> Result<SampleObservationGatherer, RunError> {
        SampleObservationGatherer::open(
            SampleWalkInputs {
                alignments,
                reference,
                read_filters: unusual_read_filters(),
                locus_generator_settings: unusual_locus_generator_settings(),
            },
            segmentation,
            provenance(),
            None,
        )
    }

    /// The same, over the module's shared two-contig ground.
    fn open_gatherer(
        alignments: &[PathBuf],
        reference: &OpenReference,
    ) -> Result<SampleObservationGatherer, RunError> {
        open_gatherer_over(alignments, reference, segmentation())
    }

    /// A fixture walk through the bare chain direct mode builds — the oracle a gatherer's
    /// yield is compared against, over whatever ground and settings the caller names.
    fn direct_walk(
        paths: &[PathBuf],
        reference: &OpenReference,
        segmentation: Arc<Segmentation>,
        read_filters: ReadFilterConfig,
        settings: PileupGeneratorConfig,
    ) -> Vec<SampleLocusObservations> {
        direct_walk_charged(
            paths,
            reference,
            segmentation,
            read_filters,
            settings,
            Arc::default(),
        )
    }

    /// [`direct_walk`], each read charged by its read group's table in `quality_errors`.
    fn direct_walk_charged(
        paths: &[PathBuf],
        reference: &OpenReference,
        segmentation: Arc<Segmentation>,
        read_filters: ReadFilterConfig,
        settings: PileupGeneratorConfig,
        quality_errors: Arc<crate::read::quality_errors::SampleQualityErrors>,
    ) -> Vec<SampleLocusObservations> {
        let reads =
            SampleReads::open_only_sample(paths, reference, read_filters).expect("the direct open");
        let generators = run_generators(
            &WalkReference::of(reference).expect("bases"),
            settings,
            segmentation.inputs(),
            quality_errors,
        )
        .expect("generators");
        SampleLocusObservationsIterator::new(RunSegments::of(segmentation), reads, generators)
            .collect::<Result<_, _>>()
            .expect("a clean walk")
    }

    /// **The header holds what spec §6.1 asks for, from the values actually given** — every
    /// asserted setting differs from its default, so a gatherer that recorded the shipped
    /// constants instead fails here.
    #[test]
    fn open_fixes_the_header_a_calling_run_will_check() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let (_b_dir, bam_b) = second_bam_with_library("NA12878", "libB", "b.bam");

        let gatherer = open_gatherer(&[bam_a, bam_b], &reference).expect("one sample's files open");
        let header = gatherer.header();

        assert_eq!(gatherer.sample_name(), "NA12878");
        assert_eq!(header.sample, "NA12878");

        // The walk-local read-group table: numbered from zero, in file order, each row's
        // library the one its file declared.
        assert_eq!(
            header.read_groups,
            vec![
                ReadGroupIdentity {
                    id: "rg1".to_string(),
                    library: "libA".to_string(),
                    walk_local_id: ReadGroupId(0),
                },
                ReadGroupIdentity {
                    id: "rg2".to_string(),
                    library: "libB".to_string(),
                    walk_local_id: ReadGroupId(1),
                },
            ],
        );

        // The reach ceiling is the CONFIGURED cap — a setting, not a measurement, and not
        // the default.
        assert_eq!(header.observation_reach_ceiling_bp, Bp(4_321));
        assert_ne!(
            unusual_locus_generator_settings().max_record_span,
            PileupGeneratorConfig::default().max_record_span,
            "the fixture must differ from the default, or this test proves nothing",
        );

        // The segmentation's own record, whole.
        assert_eq!(&header.segmentation_inputs, segmentation().inputs());

        // The reference as the run opened it: basename + whole-assembly digest, one contig
        // row per `.fai` entry with its own digest.
        let info = reference.info();
        let reference_basename = info
            .fasta_path
            .as_deref()
            .and_then(Path::file_name)
            .and_then(|name| name.to_str());
        assert!(info.md5.is_some(), "the digested fixture carries an md5");
        assert_eq!(header.reference.md5, info.md5);
        assert_eq!(Some(header.reference.name.as_str()), reference_basename);
        assert_eq!(header.contigs.len(), info.contigs.len());
        for (identity, contig) in header.contigs.iter().zip(&info.contigs) {
            assert_eq!(identity.name, contig.name);
            assert_eq!(identity.length, contig.length);
            assert_eq!(identity.md5, contig.md5);
        }

        // Provenance: the caller's fields survive, the gatherer's own are overwritten from
        // what it opened, and the read filters land beside the caller's parameters.
        assert_eq!(header.writer.subcommand, "generate-psps");
        assert_eq!(header.writer.input_alignments, vec!["a.bam", "b.bam"]);
        assert_eq!(
            Some(header.writer.input_reference.as_str()),
            reference_basename,
        );
        assert_eq!(
            header.writer.parameters.get("depth-cap"),
            Some(&ParameterValue::Integer(300)),
            "the caller's own parameter survives the read-filter recording",
        );
        assert_eq!(
            header.writer.parameters.get("read-filter-min-mapq"),
            Some(&ParameterValue::Integer(37)),
            "the applied filter is recorded, not the default",
        );

        assert_eq!(header.format_version, crate::psp::FORMAT_VERSION);
        assert_eq!(header.manifest, Manifest::as_this_build_writes_it());
    }

    /// **The tables a walk is given reach its reads.** The same fixture walked with no tables and
    /// with a table that doubles every error for its read group: no observation is charged less,
    /// and the walk as a whole is charged more. Which site charges what is tested in the pileup;
    /// this is the wiring from `run_generators` to the reads.
    #[test]
    fn the_tables_given_to_a_walk_reach_its_reads() {
        use crate::read::quality_errors::{RecalibrationTable, SampleQualityErrors};
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let paths = vec![bam_a];
        let walk = |tables| {
            direct_walk_charged(
                &paths,
                &reference,
                segmentation(),
                ReadFilterConfig::default(),
                PileupGeneratorConfig::default(),
                tables,
            )
        };
        let stated = walk(Arc::default());
        let doubled = walk(Arc::new(SampleQualityErrors::from_tables([(
            crate::types::ReadGroupId(0),
            RecalibrationTable::scaled_identity(2.0),
        )])));
        assert_eq!(stated.len(), doubled.len());
        let step = 1.0 / crate::types::SummedLogError::STEPS_PER_NAT as f64;
        let mut added = 0.0;
        for (stated, doubled) in stated.iter().zip(&doubled) {
            assert_eq!(stated.observations.len(), doubled.observations.len());
            for (s, d) in stated.observations.iter().zip(&doubled.observations) {
                assert_eq!(s.bases, d.bases);
                let more = d.q_sum.nats() - s.q_sum.nats();
                assert!(more >= -step, "{s:?} against {d:?}");
                added += more;
            }
        }
        assert!(added > std::f64::consts::LN_2 - step, "{added}");
    }

    /// **The fixture can tell applied settings from the defaults** — the guard that makes
    /// the parity test below able to see a gatherer walking with shipped constants while
    /// recording the configured ones. Each dimension is varied alone: if either
    /// `assert_ne!` fails, the fixture went blind on that axis and the parity test proves
    /// nothing about it.
    #[test]
    fn the_fixture_tells_applied_settings_from_the_defaults() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let paths = vec![bam_a];

        let unusual = direct_walk(
            &paths,
            &reference,
            segmentation(),
            unusual_read_filters(),
            unusual_locus_generator_settings(),
        );
        let default_filters = direct_walk(
            &paths,
            &reference,
            segmentation(),
            ReadFilterConfig::default(),
            unusual_locus_generator_settings(),
        );
        let default_generator = direct_walk(
            &paths,
            &reference,
            segmentation(),
            unusual_read_filters(),
            PileupGeneratorConfig::default(),
        );

        assert_ne!(
            unusual, default_filters,
            "the MAPQ-30 read must separate the two filter policies",
        );
        assert_ne!(
            unusual, default_generator,
            "the three stacked reads must separate the two depth caps",
        );
    }

    /// **The gatherer is the direct walk** — the same fixture through the bare iterator chain
    /// direct mode builds gives the same observations, in the same order. With the guard
    /// above, this is also the applied-settings pin: a gatherer that walked with defaults
    /// would differ from this oracle.
    #[test]
    fn the_gatherer_yields_what_the_direct_walk_yields() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let paths = vec![bam_a];

        let mut gatherer = open_gatherer(&paths, &reference).expect("opens");
        let gathered: Vec<SampleLocusObservations> = gatherer
            .by_ref()
            .collect::<Result<_, _>>()
            .expect("a clean walk");

        // The spent walk's tally is final and consistent with what was yielded.
        assert_eq!(gatherer.counts().loci_emitted, gathered.len() as u64);
        assert_eq!(
            gatherer.counts().regions_in,
            2,
            "the fixture segmentation has two segments",
        );

        let walked = direct_walk(
            &paths,
            &reference,
            segmentation(),
            unusual_read_filters(),
            unusual_locus_generator_settings(),
        );
        assert!(
            !walked.is_empty(),
            "the fixture must yield observations, or this test compares two empty walks",
        );
        assert_eq!(gathered, walked);
    }

    /// `reached()` moves to `After` the last observation's reach — the success half of the
    /// progress contract a failure report depends on (spec §9).
    #[test]
    fn reached_advances_to_the_last_observations_reach() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let mut gatherer = open_gatherer(&[bam_a], &reference).expect("opens");

        assert_eq!(gatherer.reached(), WalkProgress::NothingYet);
        let first = gatherer
            .next()
            .expect("the fixture yields")
            .expect("a clean first draw");
        assert_eq!(
            gatherer.reached(),
            WalkProgress::After(first.reach_position()),
        );
    }

    /// A mid-walk failure names the sample and how far the walk had got — not "no
    /// observations yet" (spec §9). The FASTA is opened lazily per contig, so deleting it
    /// after chr1's draws makes chr2's fetch the failure.
    #[test]
    fn a_midwalk_failure_names_the_sample_and_its_progress() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_bam_dir, bam) = bam_with_reads_on_both_contigs("NA12878", "both.bam");
        let mut gatherer = open_gatherer(&[bam], &reference).expect("opens");

        let first = gatherer
            .next()
            .expect("chr1 yields")
            .expect("a clean first draw");
        let fasta = reference
            .info()
            .fasta_path
            .clone()
            .expect("the digested fixture has bases");
        std::fs::remove_file(&fasta).expect("remove the fixture FASTA");

        // chr1's window is already resident, so its remaining observations still come out
        // cleanly; the failure lands at chr2's fetch. The error's progress must be the LAST
        // clean observation's reach, whichever that turns out to be.
        let mut last_reach = first.reach_position();
        let error = loop {
            match gatherer
                .next()
                .expect("the walk must end in chr2's failure, not exhaustion")
            {
                Ok(observation) => last_reach = observation.reach_position(),
                Err(error) => break error,
            }
        };
        match error {
            RunError::SourceFailed {
                sample, reached, ..
            } => {
                assert_eq!(sample, "NA12878");
                assert_eq!(reached, WalkProgress::After(last_reach));
            }
            other => panic!("expected SourceFailed, got {other:?}"),
        }
    }

    /// **The file is the walk** (smoke at the fixture scale — B2 is the full oracle): what
    /// `write_psp` puts on disk reads back record for record as the walk streamed, under the
    /// header the gatherer fixed plus the one parameter the store adds at `create`.
    #[test]
    fn write_psp_round_trips_the_walk() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let paths = vec![bam_a];
        let psp_dir = TempDir::new().expect("a scratch dir");
        let psp_path = psp_dir.path().join("NA12878.psp");

        let (stats, counts) = open_gatherer(&paths, &reference)
            .expect("opens")
            .write_psp(&psp_path)
            .expect("the walk writes");

        let expected: Vec<SampleLocusObservations> = open_gatherer(&paths, &reference)
            .expect("opens again")
            .collect::<Result<_, _>>()
            .expect("a clean walk");
        assert!(
            !expected.is_empty(),
            "the fixture must yield observations, or this test proves an empty file",
        );
        assert_eq!(stats.records, expected.len() as u64);
        assert_eq!(
            counts.loci_emitted, stats.records,
            "the tally handed back is the walk's: one locus emitted per record written",
        );

        let mut reader = PspReader::open(&psp_path).expect("a finished psp opens");
        let mut expected_header = open_gatherer(&paths, &reference)
            .expect("opens again")
            .header()
            .clone();
        expected_header.writer.parameters.insert(
            "zstd-compression-level".to_string(),
            ParameterValue::Integer(i64::from(ZSTD_COMPRESSION_LEVEL)),
        );
        assert_eq!(reader.header(), &expected_header);

        let read_back: Vec<SampleLocusObservations> = reader
            .records()
            .expect("the walk starts")
            .map(|streamed| {
                streamed
                    .expect("a clean read")
                    .record
                    .expect("records() builds every body")
            })
            .collect();
        assert_eq!(read_back, expected);
    }

    /// **Gathering the same sample twice gives byte-identical files** (spec §12.1) — the
    /// walk is serial and deterministic and nothing in the gatherer reads a clock, so the
    /// file is a pure function of its inputs. The timestamp §12.1 exempts is the caller's
    /// to supply; with the fixture's fixed one, identity holds over the *whole* file,
    /// timestamp included — a stronger check than the exemption needs.
    #[test]
    fn gathering_the_same_sample_twice_gives_identical_bytes() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let paths = vec![bam_a];
        let psp_dir = TempDir::new().expect("a scratch dir");

        let first_psp = psp_dir.path().join("first.psp");
        let second_psp = psp_dir.path().join("second.psp");
        let (first_stats, _) = open_gatherer(&paths, &reference)
            .expect("opens")
            .write_psp(&first_psp)
            .expect("the first gather writes");
        let (second_stats, _) = open_gatherer(&paths, &reference)
            .expect("opens again")
            .write_psp(&second_psp)
            .expect("the second gather writes");

        assert!(
            first_stats.records > 0,
            "the fixture must yield records, or identical empty files prove nothing",
        );
        assert_eq!(first_stats.records, second_stats.records);
        let first_bytes = std::fs::read(&first_psp).expect("read the first file");
        let second_bytes = std::fs::read(&second_psp).expect("read the second file");
        assert_eq!(
            first_bytes, second_bytes,
            "two gathers of one sample must be the same bytes",
        );

        // **And the timestamp is the caller's**, which is what makes the comparison above
        // mean anything: a gatherer that stamped its own clock instead would pass it
        // whenever two gathers land in the same second, and produce irreproducible files
        // the moment they straddle one.
        let reader = PspReader::open(&first_psp).expect("the first file opens");
        assert_eq!(
            reader.header().writer.created,
            provenance().created,
            "the file must carry the caller's timestamp, not one the gatherer minted",
        );
    }

    /// A walk that fails mid-file must surface the failure, not seal the psp: a swallowed
    /// error here would leave a footer-complete file every reader accepts, holding none of
    /// the sample's records — the one failure shape the format cannot catch after the fact.
    #[test]
    fn write_psp_propagates_a_walk_failure() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let gatherer = open_gatherer(&[bam_a], &reference).expect("opens");
        // The FASTA is opened lazily per contig, so deleting it now fails the first draw.
        let fasta = reference
            .info()
            .fasta_path
            .clone()
            .expect("the digested fixture has bases");
        std::fs::remove_file(&fasta).expect("remove the fixture FASTA");

        let psp_dir = TempDir::new().expect("a scratch dir");
        let psp_path = psp_dir.path().join("NA12878.psp");
        let result = gatherer.write_psp(&psp_path);
        assert!(
            matches!(result, Err(RunError::SourceFailed { .. })),
            "{result:?}",
        );
        assert!(
            PspReader::open(&psp_path).is_err(),
            "the interrupted file must not read back as whole",
        );
    }

    /// A psp path that cannot be created is refused with the path named.
    #[test]
    fn write_psp_names_the_path_when_the_file_cannot_be_created() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let dir = TempDir::new().expect("scratch");
        let unwritable = dir.path().join("missing").join("NA12878.psp");

        let error = open_gatherer(&[bam_a], &reference)
            .expect("opens")
            .write_psp(&unwritable)
            .expect_err("a missing parent directory refuses the create");
        match error {
            RunError::PspNotWritten { path, .. } => assert_eq!(path, unwritable),
            other => panic!("expected PspNotWritten, got {other:?}"),
        }
    }

    /// One walk, one sample: files naming two samples are refused, and the refusal pairs
    /// **each file with the sample it claims** — the pairing, not just the names, is what
    /// lets an operator pick the stray file out of a hand-assembled list.
    #[test]
    fn files_naming_two_samples_are_refused() {
        let (_reference_dir, reference) = fixture_reference(true);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let (_b_dir, bam_b) = second_bam_with_library("NA12891", "libB", "b.bam");

        let error = open_gatherer(&[bam_a.clone(), bam_b.clone()], &reference)
            .expect_err("two samples' files must not open as one walk");

        assert!(
            matches!(error, RunError::FilesNotFromOneSample { .. }),
            "{error:?}"
        );
        let rendered = format_error_chain(&error);
        assert!(
            rendered.contains(&format!("'{}' names 'NA12878'", bam_a.display())),
            "{rendered}",
        );
        assert!(
            rendered.contains(&format!("'{}' names 'NA12891'", bam_b.display())),
            "{rendered}",
        );
    }

    /// The other route into the same refusal: files whose read-group headers cannot be read
    /// at all — here, a path that does not exist.
    #[test]
    fn open_refuses_files_whose_headers_cannot_be_read() {
        let (_reference_dir, reference) = fixture_reference(true);
        let missing = PathBuf::from("/no/such/place/ghost.bam");

        let error = open_gatherer(std::slice::from_ref(&missing), &reference)
            .expect_err("an unreadable file cannot establish a sample");
        assert!(
            matches!(error, RunError::FilesNotFromOneSample { .. }),
            "{error:?}"
        );
        let rendered = format_error_chain(&error);
        assert!(rendered.contains("ghost.bam"), "{rendered}");
    }

    /// A sample whose headers read fine but whose files will not open — a missing index the
    /// walk was told not to build — is refused naming the sample.
    #[test]
    fn open_names_the_sample_when_a_file_will_not_open() {
        let (_reference_dir, reference) = fixture_reference(true);
        let stem_reads = vec![read_named_with_length_in_read_group(
            "u-r0", 0, 5, 30, "rg1",
        )];
        let sam_header = header_with_read_groups(
            Some("coordinate"),
            &matching_contigs(),
            &[FixtureReadGroup {
                id: "rg1",
                sample: Some("NA12878"),
                library: Some("libA"),
                platform: None,
            }],
        );
        let (_dir, unindexed) = named_bam(&sam_header, &stem_reads, "unindexed.bam");

        let error = open_gatherer(&[unindexed], &reference)
            .expect_err("a missing index the walk may not build refuses the open");
        match error {
            RunError::OpeningSample { sample, .. } => assert_eq!(sample, "NA12878"),
            other => panic!("expected OpeningSample, got {other:?}"),
        }
    }

    /// **Analysed-but-empty ground round-trips** (spec §12.9): a walk over ground with no
    /// reads writes a psp with zero records, and the file still knows what ground was
    /// analysed — which is what lets a reader tell "analysed, nothing there" from "never
    /// looked", the distinction the header's analysed regions exist for.
    #[test]
    fn analysed_but_empty_ground_round_trips() {
        let (_reference_dir, reference) = fixture_reference(true);
        // Every read the fixture BAM holds is on chr1; the analysed ground is chr2 alone.
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let analysed = GenomeRegions::from_normalized_spans(
            vec![crate::regions::Region {
                chrom_id: 1,
                start: 1,
                end: 200,
            }],
            &fixture_bounds(),
        )
        .expect("one whole-contig span is normalized");
        let chr2_only_ground = build_segmentation(vec![generic_segment(1, 200)], analysed.clone());

        let psp_dir = TempDir::new().expect("a scratch dir");
        let psp_path = psp_dir.path().join("NA12878.psp");
        let (stats, counts) =
            open_gatherer_over(std::slice::from_ref(&bam_a), &reference, chr2_only_ground)
                .expect("opens")
                .write_psp(&psp_path)
                .expect("an empty walk still writes a whole file");

        assert_eq!(stats.records, 0);
        assert_eq!(counts.regions_in, 1, "chr2's one segment was dispatched");
        assert_eq!(
            counts.regions_handled, 1,
            "and it was genuinely handed to a generator rather than skipped for holding \
             no reads — the psp is byte-identical either way, so only the tally can tell \
             \"analysed, nothing there\" from \"never looked\"",
        );
        assert_eq!(counts.loci_emitted, 0);

        let mut reader = PspReader::open(&psp_path).expect("an empty psp is whole, not refused");
        assert_eq!(
            reader.header().segmentation_inputs.analysed_regions,
            analysed,
            "the file records the ground that was analysed and found empty",
        );
        assert_eq!(
            reader
                .records()
                .expect("the walk over no blocks starts")
                .count(),
            0,
        );
    }

    /// **Ground with a repeat tract in it gathers and round-trips** — the segmentation
    /// routes a tract segment to the tract generator, and whatever the walk yields over it,
    /// the file reads back equal to the walk. The guard asserts tract-kind records are
    /// actually in the stream, so this cannot silently degrade into a generic-only test.
    ///
    /// **Limitation: the fixture reference is a homopolymer**, so this round trip cannot see
    /// a store defect that is left/right-symmetric — a flank swap, a byte reversal — because
    /// the tract's two flanks are identical bytes here (measured: a mutant swapping them on
    /// write passed this test). That class is pinned where the sequence differs:
    /// `psp::record`'s `every_locus_kind_round_trips` uses asymmetric flanks.
    #[test]
    fn tract_bearing_ground_round_trips_the_walk() {
        use crate::locus_generation::LocusKind;
        use crate::region_typing::segment_criteria::SsrSegment;
        use crate::types::Motif;

        let (_reference_dir, reference) = fixture_reference(true);
        // Reads crossing the declared tract at 41-52: one anchored before it, one over it,
        // one after — the middle read is what gives the tract generator its evidence.
        let records = vec![
            read_named_with_length_in_read_group("t-r0", 0, 10, 30, "rg1"),
            read_named_with_length_in_read_group("t-r1", 0, 35, 30, "rg1"),
            read_named_with_length_in_read_group("t-r2", 0, 60, 30, "rg1"),
        ];
        let (_bam_dir, bam) = bam_in_read_group("NA12878", "libA", "rg1", "tract.bam", records);

        let chr1 = |start: u64, end: u64| GenomeRegion {
            contig: ContigId(0),
            start: Position(start),
            end: Position(end),
        };
        let segments = vec![
            TypedRegion {
                region: chr1(1, 40),
                kind: RegionKind::Generic,
            },
            TypedRegion {
                region: chr1(41, 52),
                kind: RegionKind::SsrSegment(
                    SsrSegment::new("chr1".into(), 41, 52, Motif::new(b"AT").unwrap(), 1.0)
                        .expect("a twelve-base AT tract inside the contig"),
                ),
            },
            TypedRegion {
                region: chr1(53, 100),
                kind: RegionKind::Generic,
            },
        ];
        let tract_ground = build_segmentation(
            segments,
            GenomeRegions::whole_contigs(&fixture_bounds()[..1]),
        );
        let open_over_tract_ground = || {
            open_gatherer_over(
                std::slice::from_ref(&bam),
                &reference,
                Arc::clone(&tract_ground),
            )
            .expect("opens")
        };

        let psp_dir = TempDir::new().expect("a scratch dir");
        let psp_path = psp_dir.path().join("NA12878.psp");
        let (stats, _counts) = open_over_tract_ground()
            .write_psp(&psp_path)
            .expect("the tract walk writes");

        let walked: Vec<SampleLocusObservations> = open_over_tract_ground()
            .collect::<Result<_, _>>()
            .expect("a clean walk");
        assert!(
            walked
                .iter()
                .any(|observation| matches!(observation.kind, LocusKind::Ssr(_))),
            "the tract must put tract-kind records on the walk, or this fixture is \
             generic-only and proves nothing about the tract path",
        );
        assert_eq!(stats.records, walked.len() as u64);

        // **And over tract ground too, the gatherer is the bare chain** — the equality the
        // real-data oracle's in-memory side rests on, which until now was pinned only over
        // generic segments.
        assert_eq!(
            walked,
            direct_walk(
                std::slice::from_ref(&bam),
                &reference,
                Arc::clone(&tract_ground),
                unusual_read_filters(),
                unusual_locus_generator_settings(),
            ),
        );

        let read_back: Vec<SampleLocusObservations> = PspReader::open(&psp_path)
            .expect("a finished psp opens")
            .records()
            .expect("the walk starts")
            .map(|streamed| {
                streamed
                    .expect("a clean read")
                    .record
                    .expect("records() builds every body")
            })
            .collect();
        assert_eq!(read_back, walked);
    }

    #[test]
    fn an_empty_file_list_is_refused() {
        let (_reference_dir, reference) = fixture_reference(true);
        let error = open_gatherer(&[], &reference).expect_err("no files, no walk");
        assert!(matches!(error, RunError::NoAlignmentFiles), "{error:?}");
    }

    /// A `.fai`-only reference holds no bases, and a walk cannot fetch loci from geometry.
    #[test]
    fn a_reference_without_bases_is_refused() {
        let (_reference_dir, reference) = fixture_reference(false);
        let (_a_dir, bam_a) = bam_with_library("NA12878", "libA", "a.bam");
        let error = open_gatherer(&[bam_a], &reference)
            .expect_err("a bases-less reference must refuse the walk");
        assert!(matches!(error, RunError::ReferenceHasNoBases), "{error:?}");
    }
}

#[cfg(test)]
mod census_tests {
    //! **The census inside the psp** (`psp_census_pair.md` §3.1): fed at the yield point, then
    //! encoded and handed to the seal, so a walk produces one file.
    //!
    //! **These use the binary namespace's on-disk cohort fixture**, which is the only one in the
    //! tree that builds a real catalog file — and a real catalog is what the selection needs.
    //! The alternative was a fourth copy of the reference-and-catalog builder.

    use super::*;
    use crate::cli::test_fixtures::{ACohortOnDisk, a_cohort_on_disk};
    use crate::parameter_estimation::joint::census::DepthCode;
    use crate::parameter_estimation::joint::census_file::decode_census;
    use crate::psp::PspReader;
    use crate::run::test_fixtures::gatherer_over;

    /// The fixture cohort, its ground, and a census plan over it.
    fn a_cohort_with_a_census_plan() -> (ACohortOnDisk, Arc<Segmentation>, CensusPlan) {
        let cohort = a_cohort_on_disk();
        let (segmentation, plan) =
            crate::run::test_fixtures::a_census_plan_over(&cohort.reference, &cohort.catalog);
        (cohort, segmentation, plan)
    }

    /// **The fit can read a psp's census out of the trailer without reading the psp**
    /// (`psp_census_pair.md` §5) — opened at the trailer's offset, and each section seeked to
    /// inside the psp when it is asked for.
    ///
    /// **This is the shape a cohort too large to hold is opened with**, and the reason the reader
    /// takes an offset rather than the trailer's bytes: a thousand samples' trailers read whole
    /// would be thirty gigabytes. What it costs here is asserted rather than described — the
    /// bytes one section's read touches, against the whole psp.
    #[test]
    fn the_census_in_a_psp_reads_lazily_out_of_its_trailer() {
        use crate::parameter_estimation::joint::census::ByteExtent;
        use crate::parameter_estimation::joint::census_file::{
            bytes_read, open_census_within, reset_bytes_read,
        };

        let (cohort, segmentation, plan) = a_cohort_with_a_census_plan();
        let psp = cohort.directory.path().join("zeta.psp");
        let _ = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            Some(&plan),
        )
        .write_psp(&psp)
        .expect("the walk writes its psp");

        let footer = *PspReader::open(&psp).expect("the psp opens").footer();
        let mut lazily = open_census_within(
            &psp,
            ByteExtent::new(footer.trailer_offset, footer.trailer_bytes),
        )
        .expect("the trailer is a census this build reads");

        // The resident read of the same bytes is the oracle: two readers, one census.
        let trailer = PspReader::open(&psp)
            .expect("the psp opens")
            .trailer()
            .expect("its trailer reads");
        let mut wholly = decode_census(&trailer)
            .expect("the trailer is a census this build reads")
            .census;

        assert_eq!(lazily.sample, wholly.sample);
        assert_eq!(lazily.terms, wholly.terms, "the terms are read at the door");
        let groups = wholly.read_groups();
        assert_eq!(
            lazily
                .with_generic(&groups, |sections| sections
                    .iter()
                    .map(|it| (*it).clone())
                    .collect::<Vec<_>>())
                .expect("the psp reads"),
            wholly
                .with_generic(&groups, |sections| sections
                    .iter()
                    .map(|it| (*it).clone())
                    .collect::<Vec<_>>())
                .expect("a resident census has no file to fail on"),
            "every ordinary-position section, read out of the psp",
        );

        reset_bytes_read();
        let _ = lazily
            .with_generic(&groups[..1], |sections| sections[0].depth().len())
            .expect("the psp reads");
        let one_section = bytes_read();
        let whole_psp = std::fs::metadata(&psp).expect("the psp is on disk").len();
        assert!(
            one_section > 0 && one_section < footer.trailer_bytes,
            "one section is part of the trailer and not all of it: {one_section} of {} bytes",
            footer.trailer_bytes,
        );
        assert!(
            one_section < whole_psp,
            "and a small part of the psp: {one_section} of {whole_psp} bytes",
        );
    }

    /// **A walk with no census plan seals its psp with an empty trailer** — which is what every
    /// psp in this tree carried before the census moved in, and what says the file is whole
    /// rather than that something failed to be written.
    #[test]
    fn a_walk_with_no_census_plan_leaves_the_trailer_empty() {
        let (cohort, segmentation, _) = a_cohort_with_a_census_plan();
        let psp = cohort.directory.path().join("zeta.psp");

        let _ = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            None,
        )
        .write_psp(&psp)
        .expect("the walk writes its psp");

        assert!(
            PspReader::open(&psp)
                .expect("the psp opens")
                .trailer()
                .expect("the trailer reads")
                .is_empty(),
            "nothing built a census, so there is nothing in the trailer",
        );
    }

    /// **A walk that fails with a census in hand still leaves no readable psp.**
    ///
    /// `write_psp_propagates_a_walk_failure` says the same thing, but it opens its gatherer
    /// *without* a census plan, so the encoding step this change adds is not on its failing
    /// path. What must not happen is a psp sealed from a half-fed census: it would read back
    /// whole, carry a census of the part of the genome that was reached, and say nothing about
    /// the rest — and a parameters fit would score a cohort against it without complaint.
    ///
    /// The reference is deleted after the gatherer is open, because bases are drawn per contig
    /// as the walk reaches them.
    #[test]
    fn a_walk_that_fails_with_a_census_plan_leaves_no_readable_psp() {
        let (cohort, segmentation, plan) = a_cohort_with_a_census_plan();
        let psp = cohort.directory.path().join("zeta.psp");
        let gatherer = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            Some(&plan),
        );
        std::fs::remove_file(&cohort.reference).expect("the fixture reference is removed");

        let refused = gatherer
            .write_psp(&psp)
            .expect_err("the reference is gone, so the walk cannot draw its bases");
        assert!(
            matches!(refused, RunError::SourceFailed { .. }),
            "the walk's own failure is what is reported, and got: {refused:?}",
        );
        assert!(
            PspReader::open(&psp).is_err(),
            "a walk that stopped leaves no psp a reader accepts, census plan or not",
        );
    }

    /// **A walk opened without a plan writes no census**, which is what every test about the psp
    /// alone wants — and what a run that has not asked for one must do.
    #[test]
    fn a_walk_with_no_census_plan_writes_no_census() {
        let (cohort, segmentation, _plan) = a_cohort_with_a_census_plan();
        let psp = cohort.directory.path().join("zeta.psp");

        let _ = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            None,
        )
        .write_psp(&psp)
        .expect("the walk writes its psp");

        assert!(psp.is_file());
        assert!(
            !cohort.directory.path().join("zeta.census").exists(),
            "nothing asked for a census, so none was written",
        );
    }

    /// **The census is fed by the walk, not by the psp writer** — so what it holds is what the
    /// sample showed, and a sample that showed nothing over the ground is told apart from ground
    /// nobody walked.
    ///
    /// `zeta` carries three reads and `alpha` none, over the same ground, and both censuses
    /// cover the same positions because the selection is the run's. **What is compared is how
    /// many kept positions have a read at them, and not the two files' bytes.** Comparing bytes
    /// was what this test did until step A2, and it proved less than it looked: every census
    /// carries its own sample's name, so two censuses that both recorded nothing at all would
    /// still differ.
    #[test]
    fn what_the_census_holds_is_what_the_sample_showed() {
        let (cohort, segmentation, plan) = a_cohort_with_a_census_plan();
        let mut with_reads = Vec::new();
        for (which, sample) in ["zeta", "alpha"].iter().enumerate() {
            let psp = cohort.directory.path().join(format!("{sample}.psp"));
            let _ = gatherer_over(
                &cohort.alignments[which],
                &cohort.reference,
                &segmentation,
                Some(&plan),
            )
            .write_psp(&psp)
            .expect("the walk writes its psp");
            with_reads.push(kept_positions_with_a_read(&psp));
        }

        assert!(
            with_reads[0] > 0,
            "zeta carries three reads, so its census has to have a read at some kept position",
        );
        assert_eq!(
            with_reads[1], 0,
            "alpha carries no reads, so no kept position of its census can have one — and the \
             two samples' censuses would then be telling the same story about different data",
        );
    }

    /// How many of a psp's kept ordinary positions have at least one read at them, read out of
    /// the census in its trailer.
    fn kept_positions_with_a_read(psp: &Path) -> usize {
        let trailer = PspReader::open(psp)
            .expect("the psp opens")
            .trailer()
            .expect("the trailer reads");
        let mut census = decode_census(&trailer)
            .expect("the trailer is a census")
            .census;
        let groups = census.read_groups();
        census
            .with_generic(&groups, |sections| {
                sections
                    .iter()
                    .map(|section| {
                        let depth = section.depth();
                        (0..depth.len())
                            .filter(|at| {
                                matches!(depth.get(*at), DepthCode::Binned(bin) if bin.get() > 0)
                            })
                            .count()
                    })
                    .sum::<usize>()
            })
            .expect("a decoded census is resident")
    }

    /// The sites in a psp's census, by its own read-group id, read out of its trailer.
    fn misplacement_sites_in(
        psp: &Path,
    ) -> BTreeMap<ReadGroupId, crate::parameter_estimation::misplacement_table::SampledSites> {
        use crate::parameter_estimation::joint::census::CohortCensusEvidence;
        let trailer = PspReader::open(psp)
            .expect("the psp opens")
            .trailer()
            .expect("the trailer reads");
        let census = decode_census(&trailer)
            .expect("the trailer is a census")
            .census;
        // One sample: its groups keep their own numbers under the run-wide numbering.
        let mut cohort = CohortCensusEvidence::new(vec![census]).expect("one sample is a cohort");
        cohort
            .with_misplacement_sites(0..1, |samples| {
                samples[0]
                    .iter()
                    .map(|(group, sites)| (*group, (*sites).clone()))
                    .collect()
            })
            .expect("a decoded census is resident")
    }

    /// **The census keeps the sites of the loci the psp stores, and of no flank walked for the
    /// census alone**: what a gatherer offered the walk's yielded loci keeps is what the trailer
    /// holds.
    ///
    /// **It does not discriminate as far as it might.** The fixture's flanks are walked (asserted
    /// below) but none of them is a site — its sequencing errors never put two reads of one base
    /// at a flank position — so a gatherer that were also offered the flanks would pass too. What
    /// keeps them out is that the gatherer is offered loci only at the yield point.
    #[test]
    fn the_misplacement_sites_are_the_psps_loci_and_not_the_census_flanks() {
        use crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk;
        use crate::run::misplacement_sites::MisplacementSiteGatherer;

        let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
        let (segmentation, plan) =
            crate::run::test_fixtures::a_census_plan_over(&cohort.reference, &cohort.catalog);
        assert!(
            !plan.str_flanks.is_empty(),
            "the fixture has flanks to leave out"
        );
        let psp = cohort.directory.path().join("one.psp");
        let _ = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            Some(&plan),
        )
        .write_psp(&psp)
        .expect("the walk writes its psp");
        let held = misplacement_sites_in(&psp);

        let mut walk = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            Some(&plan),
        );
        let groups: Vec<ReadGroupId> = walk
            .header
            .read_groups
            .iter()
            .map(|group| group.walk_local_id)
            .collect();
        assert_eq!(groups.len(), 2, "the first sample declares two read groups");
        // The walk's own loci, drawn past the gatherer so that its flanks stay queued.
        let mut stored = MisplacementSiteGatherer::new(groups.iter().copied());
        for locus in walk.loci.by_ref() {
            stored.offer(&locus.expect("the walk reads"));
        }
        let mut flank_loci = 0;
        while walk.loci.next_census_only_locus_before(None).is_some() {
            flank_loci += 1;
        }
        let stored = stored.finish();
        assert_eq!(held, stored);
        assert!(
            stored.values().any(|sites| !sites.is_empty()),
            "the walk's loci hold a site, or this compares two empty samples"
        );
        assert!(
            flank_loci > 0,
            "the walk covered flanks for the census alone"
        );
    }

    /// **Every site the first pass offers a one-sample run is in the census's sample, with the
    /// same reads and the same error to the bit** (`read_stray_floor_in_census.md` §3.6): the
    /// first pass reads the psp's records back through calling's merge and selection, the census
    /// was gathered from the walk. The census may hold more: the sites the first pass's frequency
    /// test drops.
    #[test]
    fn every_site_the_first_pass_offers_is_in_the_census() {
        use crate::calling::allele_candidates::CandidateSelectionConfig;
        use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
        use crate::calling::inference::CallingLoopConfig;
        use crate::calling::parameters_file::DeclaredInbreeding;
        use crate::calling::read_stray::ReadStrayParameters;
        use crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk;
        use crate::parameter_estimation::misplacement_table::{
            ClassReads, SampledSites, sites_of_a_sample,
        };
        use crate::reference_info::{
            ReferenceCheck, ReferenceInfoCache, read_reference_verifying_or_creating_fai,
        };
        use crate::run::{MergeParameters, OpenPspCohort, PspVariantCaller, StoredCohortInputs};
        use crate::types::Ploidy;

        let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
        let (segmentation, plan) =
            crate::run::test_fixtures::a_census_plan_over(&cohort.reference, &cohort.catalog);
        let psp = cohort.directory.path().join("one.psp");
        let _ = gatherer_over(
            &cohort.alignments[0],
            &cohort.reference,
            &segmentation,
            Some(&plan),
        )
        .write_psp(&psp)
        .expect("the walk writes its psp");
        drop(segmentation);
        let held = misplacement_sites_in(&psp);

        let psps = OpenPspCohort::open(&[psp]).expect("the psp opens as a cohort");
        let remap = psps.read_group_remap(0).expect("one sample").to_vec();
        let mut parameters = crate::calling::run_parameters::RunParameters::of_defaults(
            psps.read_groups(),
            Ploidy::try_new(2).expect("a diploid"),
            &DeclaredInbreeding::nothing_said(),
        );
        parameters.set_read_stray(ReadStrayParameters::absent(psps.read_groups().len()));
        let cache = Arc::new(ReferenceInfoCache::new());
        let (info, verify) = read_reference_verifying_or_creating_fai(
            &cache,
            cohort.reference.clone(),
            ReferenceCheck::VerifyAgainstIndex,
        )
        .expect("the reference reads");
        let with_checksums = match verify {
            Some(handle) => handle.join().expect("the reference verifies"),
            None => Arc::clone(&info),
        };
        let reference = OpenReference::new(info);
        let (segmentation, _) =
            crate::run::test_fixtures::a_census_plan_over(&cohort.reference, &cohort.catalog);
        let segmentation = Arc::try_unwrap(segmentation).unwrap_or_else(|_| {
            panic!("nothing else holds the segmentation a fresh plan was built with")
        });
        let mut offered: Vec<Vec<(ReadGroupId, ClassReads)>> = Vec::new();
        PspVariantCaller::open(
            psps,
            StoredCohortInputs {
                reference: &reference,
                reference_with_checksums: &with_checksums,
            },
            segmentation,
            parameters,
            CallingLoopConfig::default(),
            CandidateSelectionConfig::default(),
            MergeParameters::DEFAULT,
        )
        .expect("the caller opens")
        .walk_two_allele_snp_sites(&MarginalizedDirichletPrior, &mut |_, site| {
            offered.push(site.class_reads[0].clone());
            Ok(())
        })
        .expect("the first pass walks");
        assert!(
            !offered.is_empty(),
            "the fixture's variant reaches the first pass"
        );

        /// A site as compared: each entry's read group, class, reads and error bits.
        type Site = Vec<(usize, usize, u32, u32, u64)>;
        let of_each: Vec<&SampledSites> = held.values().collect();
        let mut kept: Vec<Site> = sites_of_a_sample(&of_each)
            .expect("one walk wrote every read group")
            .iter()
            .map(|site| {
                site.reads
                    .iter()
                    .map(|(at, r)| {
                        let error = r.error.to_bits();
                        (*at, r.class, r.reference, r.alternative, error)
                    })
                    .collect()
            })
            .collect();
        let mut over_both = 0;
        for reads in offered {
            let mut site: Site = reads
                .iter()
                .map(|(group, r)| {
                    let own = remap
                        .iter()
                        .position(|run_wide| run_wide == group)
                        .expect("the sample's own group");
                    let error = r.error.to_bits();
                    (own, r.class, r.reference, r.alternative, error)
                })
                .collect();
            site.sort_unstable();
            let at = kept
                .iter()
                .position(|held| *held == site)
                .unwrap_or_else(|| panic!("the site {site:?} is not in the census"));
            over_both +=
                usize::from(site.iter().any(|e| e.0 == 0) && site.iter().any(|e| e.0 == 1));
            kept.remove(at);
        }
        assert!(over_both > 0, "a site holds reads of both read groups");
    }

    /// **After `estimate-parameters`' site test, the census's sites are the sites the first pass
    /// offers a one-sample run** (`read_stray_floor_in_census.md` §5.11): the first pass walks the
    /// psp through calling's merge, selection and frequency test
    /// (`PspVariantCaller::walk_two_allele_snp_sites`, which hands on only the sites
    /// `carries_the_alternative` keeps); the census was gathered from the walk without that test
    /// and is then scored by [`CensusSiteScorer`] under the same parameters. The two sets of sites
    /// are equal, each site's reads and error to the bit.
    ///
    /// **The fixture gives the test something to drop**: at seven positions some of the second
    /// sample's 20 reads show one wrong base, from 2 reads at Q10 to 5 at Q20, besides the
    /// sample's one heterozygous site, three positions where all 20 reads show another base (the
    /// homozygous sites the read group's typical error is read at) and the fixture's scattered
    /// errors. The census keeps 11 sites; the first pass offers 6, dropping the five whose
    /// alternative reads its frequency loop puts under half a copy. Without the scorer the census
    /// holds more sites than the first pass offers, which the test asserts too. **Scored at each
    /// class's mean error rather than split back**, three of those five are kept (5 reads at Q10,
    /// 4 at Q15, 3 at Q20, each among reads at Q35): the split is what makes the two agree.
    ///
    /// [`CensusSiteScorer`]: crate::calling::census_site_copies::CensusSiteScorer
    #[test]
    fn the_census_sites_the_site_test_keeps_are_the_first_pass_s() {
        use crate::calling::allele_candidates::CandidateSelectionConfig;
        use crate::calling::census_site_copies::{
            CensusSiteScorer, ReadGroupAtSites, typical_read_errors,
        };
        use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
        use crate::calling::inference::CallingLoopConfig;
        use crate::calling::parameters_file::DeclaredInbreeding;
        use crate::calling::read_stray::ReadStrayParameters;
        use crate::calling::run_parameters::RunParameters;
        use crate::cli::test_fixtures::{
            LowQualityError, a_varying_cohort_with_low_quality_errors_on_disk,
        };
        use crate::parameter_estimation::misplacement_table::{
            FitSite, MapqSpan, sites_of_a_sample,
        };
        use crate::reference_info::{
            ReferenceCheck, ReferenceInfoCache, read_reference_verifying_or_creating_fai,
        };
        use crate::run::{MergeParameters, OpenPspCohort, PspVariantCaller, StoredCohortInputs};
        use crate::types::Ploidy;

        /// A site's class reads as compared: class, reference, alternative, error bits.
        type Site = Vec<(usize, u32, u32, u64)>;
        fn site_of(reads: &[crate::parameter_estimation::misplacement_table::ClassReads]) -> Site {
            reads
                .iter()
                .map(|r| (r.class, r.reference, r.alternative, r.error.to_bits()))
                .collect()
        }

        let error = |position, reads, quality| LowQualityError {
            position,
            reads,
            quality,
        };
        let cohort = a_varying_cohort_with_low_quality_errors_on_disk(&[
            error(340, 2, 10),
            error(360, 3, 10),
            error(380, 5, 10),
            error(400, 3, 35),
            error(420, 5, 20),
            error(440, 4, 15),
            error(480, 3, 20),
            error(330, 20, 35),
            error(350, 20, 35),
            error(370, 20, 35),
        ]);
        let (segmentation, plan) =
            crate::run::test_fixtures::a_census_plan_over(&cohort.reference, &cohort.catalog);
        let psp = cohort.directory.path().join("two.psp");
        let _ = gatherer_over(
            &cohort.alignments[1],
            &cohort.reference,
            &segmentation,
            Some(&plan),
        )
        .write_psp(&psp)
        .expect("the walk writes its psp");
        drop(segmentation);
        let held = misplacement_sites_in(&psp);

        let psps = OpenPspCohort::open(&[psp]).expect("the psp opens as a cohort");
        let remap = psps.read_group_remap(0).expect("one sample").to_vec();
        assert_eq!(remap.len(), 1, "the second sample has one read group");
        let defaults = || {
            RunParameters::of_defaults(
                psps.read_groups(),
                Ploidy::try_new(2).expect("a diploid"),
                &DeclaredInbreeding::nothing_said(),
            )
        };
        let scoring = defaults();
        let mut parameters = defaults();
        parameters.set_read_stray(ReadStrayParameters::absent(psps.read_groups().len()));
        let cache = Arc::new(ReferenceInfoCache::new());
        let (info, verify) = read_reference_verifying_or_creating_fai(
            &cache,
            cohort.reference.clone(),
            ReferenceCheck::VerifyAgainstIndex,
        )
        .expect("the reference reads");
        let with_checksums = match verify {
            Some(handle) => handle.join().expect("the reference verifies"),
            None => Arc::clone(&info),
        };
        let reference = OpenReference::new(info);
        let (segmentation, _) =
            crate::run::test_fixtures::a_census_plan_over(&cohort.reference, &cohort.catalog);
        let segmentation = Arc::try_unwrap(segmentation).unwrap_or_else(|_| {
            panic!("nothing else holds the segmentation a fresh plan was built with")
        });
        let mut offered: Vec<Site> = Vec::new();
        PspVariantCaller::open(
            psps,
            StoredCohortInputs {
                reference: &reference,
                reference_with_checksums: &with_checksums,
            },
            segmentation,
            parameters,
            CallingLoopConfig::default(),
            CandidateSelectionConfig::default(),
            MergeParameters::DEFAULT,
        )
        .expect("the caller opens")
        .walk_two_allele_snp_sites(&MarginalizedDirichletPrior, &mut |_, site| {
            assert!(
                site.carries_the_alternative(),
                "the walk hands on kept sites only"
            );
            let reads: Vec<_> = site.class_reads[0].iter().map(|(_, r)| *r).collect();
            offered.push(site_of(&reads));
            Ok(())
        })
        .expect("the first pass walks");

        let run_wide = remap[0];
        let own = ReadGroupId(0);
        let sites = sites_of_a_sample(&[&held[&own]]).expect("one read group");
        let class_reads = |site: &FitSite| site.reads.iter().map(|(_, r)| *r).collect::<Vec<_>>();
        let census: Vec<Site> = sites
            .iter()
            .map(|site| site_of(&class_reads(site)))
            .collect();
        let mut scorer = CensusSiteScorer::new(&scoring.view(), &[run_wide]);
        let at_sites = [ReadGroupAtSites {
            mapqs: MapqSpan::up_to(60),
            typical_error: typical_read_errors(&sites, 1)[0],
        }];
        let mut kept: Vec<Site> = sites
            .iter()
            .filter(|site| scorer.carries_the_alternative(site, &at_sites))
            .map(|site| site_of(&class_reads(site)))
            .collect();
        assert!(
            census.len() > offered.len(),
            "the census holds {} sites and the first pass offers {}: the fixture gives the site \
             test nothing to drop",
            census.len(),
            offered.len()
        );
        kept.sort();
        offered.sort();
        assert_eq!(kept, offered);
        assert!(
            kept.iter().any(|site| site
                .iter()
                .map(|(_, _, alternative, _)| alternative)
                .sum::<u32>()
                >= 8),
            "the sample's heterozygous site is kept"
        );
    }
}
