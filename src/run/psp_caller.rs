//! psp mode's calling stage: a cohort of stored samples, opened and checked before a block is
//! decoded.
//!
//! **The other half of spec §2's bargain.** The walk stage
//! ([`gatherer`](super::gatherer)) reads a sample's alignment files once and stores what it
//! saw; this is what reads a cohort of those files back and calls them. Everything between —
//! the merge, the genotyping, the records — is the body direct mode drives
//! ([`call_cohort_from_sources_handing_each_record_over`]),
//! and the only thing that differs is where an observation comes from (spec §3.1).
//!
//! **Opening is two moves, not one, because the run's ground comes out of the files.** A
//! calling run over alignment files is told what to analyse and then opens its samples; a run
//! over psps learns from the files what ground they cover (spec §5.3), and may be told to call a
//! part of it (`call-from-psps --regions`) but never more. So:
//!
//! 1. [`OpenPspCohort::open`] opens every file, reads every header, and settles what the
//!    cohort *is*: the settings they agree on — the catalog, the repeat-tract criteria and the
//!    ground (`psp_census_pair.md` §6) — one run-wide read-group numbering, and the refusals
//!    that need nothing but the headers (spec §6.2's cohort checks).
//! 2. Its caller builds the run's segmentation over that ground — through the same
//!    `run_ground::segments_over` both other subcommands use, which is what makes the check in
//!    move 3 mean anything.
//! 3. [`PspVariantCaller::open`] runs the refusals that compare each file *against the run*.
//!
//! **The split is what keeps the ground assembled in one place.** Building the segmentation
//! inside move 1 would mean a second copy of that assembly inside `run`, where the first
//! copy — the one `call-from-alignments` and `generate-psps` share — lives a layer up, in the
//! command module. Reaching down for it from here would compile; what it would break is the
//! direction the dependencies run in, a pipeline stage calling the commands that drive it. Two
//! copies is exactly the drift psp mode's whole compatibility check exists to catch, so the
//! run object takes the segmentation as an argument, as direct mode's does.
//!
//! **No block is decoded by any of this.** Opening a psp reads its footer, its index and its
//! header and touches no block ([`PspReader::open`]), which is what lets a cohort of thousands
//! be opened and refused before any of it is spent.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;

use super::read_filter_provenance::READ_FILTER_PROVENANCE_PREFIX;
use crate::calling::inference::LocusGenotyper;
use crate::calling::inference::RunnableCallingLoopConfig;
use crate::calling::run_parameters::RunParameters;
use crate::psp::{ContigIdentity, Header, ParameterValue, PspReader};
use crate::read::input::read_groups::{
    NameOrigin, NameWithOrigin, ReadGroup, ReadGroups, SampleReadGroups,
};
use crate::read::input::reference::OpenReference;
use crate::read_phase::fragments::RecordFragments;
use crate::reference_info::ReferenceInfo;
use crate::region_typing::GenomeRegions;
use crate::run::edge_deletion_gathering::{EdgeDeletionGathering, EdgeDeletionGatheringCounts};
use crate::run::fragment_keeper::{FragmentKeeper, KeptRecord};
use crate::run::side_pool::SidePool;
use crate::segment_detection::file::DuplicatedSegments;
use crate::types::{Bp, GenomePosition, ReadGroupId};
use crate::vcf::VcfRecord;
use crate::window_coverage::{SampleHistogram, WindowCoverage};

use crate::calling::allele_candidates::CandidateSelectionConfig;

use super::callers::{
    CallingSettings, CohortCallingInputs, CohortCallingOutcome, CohortCallingTallies,
    DESCRIPTORS_A_RUN_NEEDS_BESIDES_ITS_ALIGNMENT_FILES, MergeParameters,
    call_cohort_from_sources_handing_each_record_over, call_cohort_from_sources_in_rounds,
    reference_path_to_name, refuse_a_catalog_built_on_another_reference,
    refuse_a_split_cohort_that_is_not_diploid, refuse_parameters_assembled_for_another_cohort,
    refuse_two_references_that_are_not_one,
};
use super::cohort_merge::observation_cache::{MergeReference, ObservationCache};
use super::psp_prefetch::{DEFAULT_PSP_PREFETCH_BUDGET_BYTES, PspPrefetch};
use super::psp_source::{PspSummarySource, StoredSampleTallies};
use super::walker::WalkReference;
use super::{RunError, Segmentation, SegmentationInputs};

/// **One sample's route to its misplacement table, and its read groups' shapes**
/// ([`OpenPspCohort::misplacement_shapes`]).
#[derive(Debug, Clone, PartialEq)]
pub struct SampleMisplacementShape {
    pub route: crate::parameter_estimation::misplacement_table::SampleRoute,
    /// Each read group's run-wide id in this cohort and its shape, in its psp header's order: entry
    /// `i` is the read group the parameters file names by index `i`.
    pub read_groups: Vec<(ReadGroupId, crate::read::read_class::ReadGroupShape)>,
    /// **The lowest MAPQ the sample's walk admitted** (`read-filter-min-mapq` in its psp's
    /// header): no read of the sample is below it, so the bands of ten its tables are fitted by
    /// start there
    /// ([`MapqSpan`](crate::parameter_estimation::misplacement_table::MapqSpan)). 0 where the
    /// walk dropped no read for its MAPQ, or its header does not say.
    pub lowest_mapq: u8,
}

impl SampleMisplacementShape {
    /// The mapping qualities the reads of the sample's read group `index` (its place in the psp
    /// header) span: from the lowest the walk admitted to the read group's top.
    #[must_use]
    pub fn mapqs_of(
        &self,
        index: usize,
    ) -> crate::parameter_estimation::misplacement_table::MapqSpan {
        crate::parameter_estimation::misplacement_table::MapqSpan {
            lowest: self.lowest_mapq,
            top: self.read_groups[index].1.top_mapq,
        }
    }
}

/// Every psp of a cohort, open, with what its headers agree on.
///
/// **What this settles is what the cohort is**, before anything is built over it: which
/// individuals are in it and in what order, the ground they were all walked over, one run-wide
/// read-group numbering that the files' walk-local numberings merge into, and the widest span
/// any observation in any of them can have.
///
/// **It holds the open readers**, so the files are opened once for the run rather than once to
/// be checked and again to be read. What it does not hold is anything a block would have to be
/// decoded to learn.
#[derive(Debug)]
pub struct OpenPspCohort {
    /// One per sample, **in the run's sample order**, which every per-sample list is indexed by:
    /// the order the paths were given to [`open`](Self::open), unless
    /// [`in_sample_name_order`](Self::in_sample_name_order) put them in sample-name order.
    psps: Vec<PspReader>,
    /// Where each came from, kept beside the readers because a refusal names the file and a
    /// [`PspReader`] does not hand its path out.
    paths: Vec<PathBuf>,
    /// The settings every file agrees it was walked under — the catalog, the repeat-tract
    /// criteria and the ground. **Taken from the first file and then required of the rest**
    /// (spec §6.2; `psp_census_pair.md` §6).
    ///
    /// **The whole record and not only its ground, because a command that reads its settings out
    /// of the files needs the other two.** `estimate-parameters` rebuilds the run's selection of
    /// loci with the criteria the walk cut its ground under, and a selection built under any
    /// others is one the cohort's censuses cannot match.
    segmentation_inputs: SegmentationInputs,
    /// Every read group of every sample, numbered run-wide. **This is also the remap** from each
    /// sample's own read-group numbers into the run's: a sample's run-wide identifiers are pushed
    /// in its file's header order, which is its walk-local numbering.
    read_groups: ReadGroups,
    /// The widest reference span any observation in any of these files can have — the maximum
    /// over the files' own ceilings, which is what a cohort reader must size for.
    observation_reach_ceiling: Bp,
}

impl OpenPspCohort {
    /// Open every psp, read every header, and refuse a cohort that cannot be called as one.
    ///
    /// **The order of `psps` is the run's sample order** and reaches the VCF's sample columns,
    /// so it is the caller's to fix and this preserves it.
    ///
    /// # Errors
    ///
    /// [`RunError::NoPsps`] for an empty list; [`RunError::NotEnoughFileDescriptorsForPsps`]
    /// for a cohort this process may not hold open; [`RunError::PspNotRead`] naming the file
    /// for one that will not open — including a walk that was interrupted, which the cause says;
    /// [`RunError::SampleAppearsTwice`] for two files naming one individual;
    /// [`RunError::AnalysedRegionsDiffer`] for two walked over different ground;
    /// [`RunError::CohortWalkedUnderDifferentSettings`] for two walked under different catalogs
    /// or different repeat-tract criteria; and [`RunError::PspReadGroupsCannotBeMerged`] for a
    /// table that cannot be renumbered.
    pub fn open(paths: &[PathBuf]) -> Result<Self, RunError> {
        // `current` is the soft limit — what this process may open now.
        let limit = rustix::process::getrlimit(rustix::process::Resource::Nofile).current;
        Self::open_within_a_descriptor_limit(paths, limit)
    }

    /// The same, with the descriptor limit passed in.
    ///
    /// **Split from the syscall so that the refusal's *place* has a test and not only its
    /// message.** The limit a machine reports is far above any cohort a test can build, so a
    /// check that read it inline could be moved below the open loop — or deleted — with
    /// nothing failing, and where it sits is the whole point of it (spec §7.1a).
    pub(crate) fn open_within_a_descriptor_limit(
        paths: &[PathBuf],
        limit: Option<u64>,
    ) -> Result<Self, RunError> {
        if paths.is_empty() {
            return Err(RunError::NoPsps);
        }
        // **Before the first `open(2)`, not after the last.** A cohort of thousands would
        // otherwise meet the operating system's own limit part-way through and report it
        // against whichever file happened to be next — an innocent path, and a message saying
        // nothing about the limit or how many samples the run has (spec §7.1a).
        refuse_if_more_descriptors_are_needed_than_allowed_for_psps(paths.len(), limit)?;

        let mut psps = Vec::with_capacity(paths.len());
        for path in paths {
            let psp = PspReader::open(path).map_err(|source| RunError::PspNotRead {
                path: path.clone(),
                source: Box::new(source),
            })?;
            psps.push(psp);
        }

        let headers: Vec<&Header> = psps.iter().map(PspReader::header).collect();
        refuse_a_sample_named_twice(&headers, paths)?;
        let segmentation_inputs = the_settings_every_file_agrees_on(&headers)?;
        let read_groups = merge_the_read_group_tables(&headers, paths)?;
        // **The maximum, not the first file's**: a cohort reader sizes for the widest
        // observation it can meet, and the files were written by separate invocations that may
        // have been given different caps.
        let observation_reach_ceiling = headers
            .iter()
            .map(|header| header.observation_reach_ceiling_bp)
            .max()
            .expect("the empty cohort was refused above");

        Ok(Self {
            psps,
            paths: paths.to_vec(),
            segmentation_inputs,
            read_groups,
            observation_reach_ceiling,
        })
    }

    /// **The same cohort with its samples in the order of the sample names in their headers**,
    /// and its read groups numbered afresh in that order.
    ///
    /// [`open`](Self::open) keeps the order the paths were given, because a calling run's VCF
    /// columns follow it. A parameter fit must not depend on that order: it sums over samples in
    /// it, and floating-point sums taken in another order differ in their last digits
    /// (arch `str_penalised_fit.md` §2.4a). So `estimate-parameters` calls this, and
    /// `call-from-psps` does not.
    ///
    /// **Names are compared byte by byte**, so the order does not depend on the machine's locale.
    /// No two samples share a name: `open` refused that. **Within a sample, read groups keep the
    /// file's header order**, which is what `read_group_remap` relies
    /// on; the census evidence orders them by declared ID on its own
    /// ([`SampleCensusEvidence::with_read_groups_in_declared_id_order`](crate::parameter_estimation::joint::census::SampleCensusEvidence::with_read_groups_in_declared_id_order)).
    #[must_use]
    pub fn in_sample_name_order(self) -> Self {
        let Self {
            psps,
            paths,
            segmentation_inputs,
            read_groups: _,
            observation_reach_ceiling,
        } = self;
        let mut both: Vec<(PspReader, PathBuf)> = psps.into_iter().zip(paths).collect();
        both.sort_by(|(one, _), (other, _)| one.header().sample.cmp(&other.header().sample));
        let (psps, paths): (Vec<PspReader>, Vec<PathBuf>) = both.into_iter().unzip();
        let headers: Vec<&Header> = psps.iter().map(PspReader::header).collect();
        // Every check this makes is about one file or about the set, and the set merged when
        // the cohort was opened.
        let read_groups = merge_the_read_group_tables(&headers, &paths)
            .expect("the same read-group tables merged in another order when the cohort opened");
        Self {
            psps,
            paths,
            segmentation_inputs,
            read_groups,
            observation_reach_ceiling,
        }
    }

    /// How many samples this cohort holds.
    #[must_use]
    pub fn sample_count(&self) -> usize {
        self.psps.len()
    }

    /// Each psp's header, in the run's sample order.
    pub fn headers(&self) -> impl Iterator<Item = &crate::psp::Header> {
        self.psps.iter().map(PspReader::header)
    }

    /// The individuals, in the run's sample order.
    pub fn sample_names(&self) -> impl Iterator<Item = &str> {
        self.psps.iter().map(|psp| psp.header().sample.as_str())
    }

    /// **The ground this run analyses** — read out of the files rather than asked for (spec
    /// §5.3), and the same in every one of them because a cohort that disagreed was refused.
    #[must_use]
    pub fn analysed_regions(&self) -> &GenomeRegions {
        &self.segmentation_inputs.analysed_regions
    }

    /// **The settings the cohort was walked under**: the catalog, the repeat-tract criteria and
    /// the ground, as every file of it agrees they were.
    ///
    /// **What a command that takes its settings from the files reads.** The fit rebuilds the
    /// run's selection of loci with these criteria rather than with flags of its own
    /// (`psp_census_pair.md` §6), which is what makes the selection the one the cohort's censuses
    /// were written against.
    #[must_use]
    pub fn segmentation_inputs(&self) -> &SegmentationInputs {
        &self.segmentation_inputs
    }

    /// Every read group of every sample, numbered run-wide.
    #[must_use]
    pub fn read_groups(&self) -> &ReadGroups {
        &self.read_groups
    }

    /// **Each sample's route to its misplacement table and each read group's shape**
    /// (`read_stray.md` §3.3), in the run's sample order: the route from the psp's mean depth
    /// and the cohort's size, each read group's top MAPQ, fragment bound and pairing from its
    /// recalibration row, [`ReadGroupShape::FALLBACK`](crate::read::read_class::ReadGroupShape)
    /// where it has none.
    ///
    /// **The one place a sample is judged deep**: `estimate-parameters`, which fits the deep
    /// samples' tables, and `estimate-parameters`' first pass, which fits the rest, both read it, so
    /// the two cannot disagree about which samples are which.
    #[must_use]
    pub fn misplacement_shapes(&self) -> Vec<SampleMisplacementShape> {
        use crate::parameter_estimation::misplacement_table::SampleRoute;
        use crate::read::read_class::ReadGroupShape;
        let samples = self.sample_count();
        self.headers()
            .zip(self.read_groups.read_groups_per_sample())
            .map(|(header, own)| {
                let recalibration = &header.base_quality_recalibration;
                let mut read_groups: Vec<(ReadGroupId, ReadGroupShape)> = own
                    .read_groups
                    .iter()
                    .map(|&read_group| (read_group, ReadGroupShape::FALLBACK))
                    .collect();
                for row in &recalibration.read_groups {
                    if let Some(slot) = read_groups.get_mut(row.walk_local_id.get() as usize) {
                        slot.1 = row.shape;
                    }
                }
                SampleMisplacementShape {
                    route: SampleRoute::of(recalibration.mean_depth, samples),
                    read_groups,
                    lowest_mapq: lowest_mapq_admitted(header),
                }
            })
            .collect()
    }

    /// **The misplacement model every psp was walked under**, which decides how calling scores
    /// their reads (`read_stray.md` §3.4).
    ///
    /// # Errors
    ///
    /// [`RunError::MixedReadStray`] where the files disagree.
    pub fn read_stray(&self) -> Result<crate::read::misplacement::ReadStray, RunError> {
        use crate::read::misplacement::ReadStray;
        let on: Vec<&Path> = self
            .psps
            .iter()
            .zip(&self.paths)
            .filter(|(psp, _)| psp.header().read_stray == ReadStray::On)
            .map(|(_, path)| path.as_path())
            .collect();
        let off: Vec<&Path> = self
            .psps
            .iter()
            .zip(&self.paths)
            .filter(|(psp, _)| psp.header().read_stray == ReadStray::Off)
            .map(|(_, path)| path.as_path())
            .collect();
        match (on.first(), off.first()) {
            (Some(an_on), Some(an_off)) => Err(RunError::MixedReadStray {
                on: on.len(),
                off: off.len(),
                an_on: an_on.display().to_string(),
                an_off: an_off.display().to_string(),
            }),
            (Some(_), None) => Ok(ReadStray::On),
            _ => Ok(ReadStray::Off),
        }
    }

    /// **What the files record of how they were written**: the build, the read-preparation
    /// settings, and the read-end rule calling is to use (`run_streaming.md` §6.1, §6.2), for
    /// the command to put in its log.
    ///
    /// # Errors
    ///
    /// [`RunError::ReadPreparation`] where the files' reads were not prepared alike.
    pub fn how_the_files_were_written(
        &self,
    ) -> Result<super::read_preparation_provenance::WhatThePspFilesRecord, RunError> {
        use super::read_preparation_provenance::{ReadPreparation, what_the_psp_files_record};
        let in_force = ReadPreparation::in_force(
            &crate::locus_generation::pileup::PileupGeneratorConfig::default(),
        )
        .parameters();
        Ok(what_the_psp_files_record(
            self.paths.iter().map(PathBuf::as_path).zip(self.headers()),
            &in_force,
        )?)
    }

    #[cfg(test)]
    /// The widest reference span an observation in this cohort can have — what the merge sizes
    /// its cache for (`cohort_merge.md` §13).
    #[must_use]
    pub fn observation_reach_ceiling(&self) -> Bp {
        self.observation_reach_ceiling
    }

    /// The file each sample was read from, in the run's sample order.
    #[must_use]
    pub fn paths(&self) -> &[PathBuf] {
        &self.paths
    }

    /// **The contigs the psps' coordinates are written against** — names and lengths, in the
    /// order a span's contig index counts — as the first psp's header records them.
    ///
    /// **What a run resolves a BED against before it has read the reference.** Every psp's table
    /// is compared with the reference's before a block is decoded
    /// ([`PspVariantCaller::open`]), so a contig name means the same here as there, and a table
    /// that differed between two psps would be refused at that comparison.
    #[must_use]
    pub fn contig_table(&self) -> crate::fasta::ContigList {
        let first = self
            .psps
            .first()
            .expect("a cohort of no psps was refused when it was opened");
        crate::fasta::ContigList {
            entries: first
                .header()
                .contigs
                .iter()
                .map(|contig: &ContigIdentity| crate::fasta::ContigEntry {
                    name: contig.name.clone(),
                    length: contig.length,
                    md5: contig.md5,
                })
                .collect(),
        }
    }

    /// **Refuse a reference these psps were not walked against**, naming the first file that
    /// disagrees with it and how.
    ///
    /// The comparison [`PspVariantCaller::open`] makes for every file of a calling run (spec
    /// §6.2), for a command that builds no calling run. `estimate-parameters` reads its reference
    /// to rebuild the census selection, and a selection rebuilt from another reference is refused
    /// further on in words that cannot say the reference was the fault — as a census recorded
    /// under other settings, whose fix is to regenerate, which against the wrong reference costs a
    /// quarter of an hour a sample and is refused again by the next fit
    /// (`psp_census_pair.md` plan step C5).
    ///
    /// **The first psp answers for the cohort, and the loop is there anyway.** Every psp of an
    /// opened cohort was walked against one assembly: [`open`](Self::open) requires them to agree
    /// on the repeat catalog, and a catalog's header carries the whole-reference digest and the
    /// contig table it was built on
    /// ([`RepeatCatalogHeader`](crate::repeat_catalog::RepeatCatalogHeader)). So this
    /// comparison cannot come out differently for the second psp than for the first — while that
    /// holds through two other checks, and one comparison a sample is what it costs to stop
    /// depending on it.
    ///
    /// # Errors
    ///
    /// [`RunError::PspAgainstAnotherReference`] for the first psp, in the run's sample order,
    /// whose header is not this reference's.
    pub fn refuse_a_reference_it_was_not_walked_against(
        &self,
        reference: &ReferenceInfo,
    ) -> Result<(), RunError> {
        self.psps
            .iter()
            .try_for_each(|psp| refuse_a_file_against_another_reference(psp.header(), reference))
    }

    /// **What the psps call the reference they were walked against** — the FASTA's basename, as
    /// their headers record it ([`ReferenceIdentity`](crate::psp::ReferenceIdentity)).
    ///
    /// **What it is for: a refusal that tells someone to run again with another reference has to
    /// say which.** The header holds no directory, so this names a file to look for rather than a
    /// path to type.
    ///
    /// **The first psp's, which answers for the cohort** for the reason
    /// [`refuse_a_reference_it_was_not_walked_against`](Self::refuse_a_reference_it_was_not_walked_against)
    /// gives — one assembly across the cohort. What can still differ between two psps is what each
    /// walk *called* its copy of that assembly, and either name sends a person to the same bases.
    #[must_use]
    pub fn the_reference_the_psps_were_walked_against(&self) -> &str {
        self.psps
            .first()
            .expect("a cohort of no psps was refused when it was opened")
            .header()
            .reference
            .name
            .as_str()
    }

    /// Every sample's open psp beside the file it was read from, in the run's sample order.
    ///
    /// **What a check that has to read past the header uses.** Opening a cohort reads each
    /// file's header, index and footer and nothing else; a question whose answer is further
    /// into the file — what the trailer holds, and so what the sample's census is
    /// ([`census_freshness`](super::census_freshness)) — needs the reader itself, and needs it
    /// mutably, because a [`PspReader`] seeks the one descriptor it holds.
    ///
    /// **The path is handed out beside the reader because a reader does not carry one**, and
    /// what a user acts on is the file: an individual's name does not say which of their files
    /// it came out of, and a psp's name is whatever the walk was told to write.
    pub(crate) fn each_psp_with_its_path(
        &mut self,
    ) -> impl Iterator<Item = (&Path, &mut PspReader)> {
        // **The zip would truncate rather than complain**, and what it would drop is one
        // sample's whole row in whatever the caller is building — a psp judged for its census,
        // say, silently absent from the report. `open` fills both from one list, so this is an
        // invariant and not a check.
        debug_assert_eq!(
            self.paths.len(),
            self.psps.len(),
            "one path a psp, as `open` built them",
        );
        // Two fields of one struct, borrowed one way each — which the compiler allows here and
        // would not through two accessors.
        self.paths
            .iter()
            .map(PathBuf::as_path)
            .zip(self.psps.iter_mut())
    }

    /// The same, for a caller that asks each psp only what opening it already read.
    ///
    /// **A psp's header and its footer are in hand the moment the file is open**, so a question
    /// answered from either — where the sample's census is, say
    /// ([`census_cohort`](super::census_cohort)) — needs no seek and no mutable reader. The
    /// seeking sibling is [`each_psp_with_its_path`](Self::each_psp_with_its_path), and taking
    /// the weaker borrow is what lets a cohort be read while something else holds it.
    pub(crate) fn each_psp_with_its_path_read_only(
        &self,
    ) -> impl Iterator<Item = (&Path, &PspReader)> {
        debug_assert_eq!(
            self.paths.len(),
            self.psps.len(),
            "one path a psp, as `open` built them",
        );
        self.paths
            .iter()
            .map(PathBuf::as_path)
            .zip(self.psps.iter())
    }

    #[cfg(test)]
    /// One sample's map from the numbers its own walk gave its read groups to the numbers this
    /// run gives them, by the sample's position in the run's order.
    ///
    /// **The merged table is already the map, and keeping a second copy would be the hazard
    /// [`ReadGroups::of_merged_tables`] panics about** — a third per-sample vector that could
    /// disagree with the other two and put one sample's reads under another's calibration. It
    /// is the map because two rules meet: the run-wide identifiers of one sample's groups are
    /// pushed in the file's own header order, and a psp's header order *is* its walk-local
    /// numbering — entry `i` carries number `i`, which the format checks on both sides
    /// ([`ReadGroupIdentity`](crate::psp::ReadGroupIdentity)).
    #[must_use]
    pub fn read_group_remap(&self, sample: usize) -> Option<&[ReadGroupId]> {
        self.read_groups
            .read_groups_per_sample()
            .get(sample)
            .map(|sample| sample.read_groups.as_slice())
    }
}

/// The reference a stored cohort is called against, in the two forms a run holds it.
///
/// **Two views of one genome, and both are needed.** The first is what the run opened for
/// reading bases — a record with an empty allele is padded from it. The second is the same
/// reference once its per-contig checksums are known, which is what every psp's contig table
/// is compared against; only the caller can supply it, because a `.fai`-only reference and one
/// whose FASTA has not been read are the same value and a run must report which it got rather
/// than infer it. [`AlignmentInputs`](super::AlignmentInputs) carries the same pair for the
/// same reasons.
pub struct StoredCohortInputs<'a> {
    /// What the run opened for reading bases.
    pub reference: &'a OpenReference,
    /// The same reference once its per-contig checksums are known.
    pub reference_with_checksums: &'a ReferenceInfo,
}

/// psp mode's calling stage (spec §5.3).
///
/// Holds every sample's psp open for the whole run — **357 kB an open file on a human
/// reference and 7 kB on tomato, measured** (spec §7.2), almost all of it the reference's
/// contig list — plus the shared read-only state a call needs. A cursor walking a file costs
/// 123 kB more, and this stage holds none: the sources the calling loop draws through are
/// built where the walk starts.
/// The observations come out of the files; everything above them is the body direct mode drives.
#[derive(Debug)]
pub struct PspVariantCaller {
    cohort: OpenPspCohort,
    segmentation: Arc<Segmentation>,
    parameters: RunParameters,
    /// **Checked at `open` and spent at
    /// [`call_cohort_preparing_each_record`](Self::call_cohort_preparing_each_record).**
    /// These four are what the calling loop is handed, and they are settled at `open` for the
    /// reason every other refusal is: a run whose reference cannot serve a padding base should
    /// be told before a block is decoded rather than at its first locus.
    ///
    walk_reference: WalkReference,
    calling_loop_config: RunnableCallingLoopConfig,
    candidate_selection: CandidateSelectionConfig,
    merge_parameters: MergeParameters,
    /// How much page cache the calling may fill reading the psps ahead of the merge
    /// ([`PspPrefetch`]); zero reads nothing ahead.
    psp_prefetch_budget_bytes: u64,
    /// The most reads of one read group a position keeps (`--max-reads-per-position`). A psp
    /// written under a looser cap is thinned to it as its records are decoded
    /// ([`read_cap`](super::psp_source::read_cap)).
    max_reads_per_position: u32,
    /// The run's own settings: the depth ceiling, the loci to explain, the site-quality floor,
    /// the low-base-quality weight and whether fragments are gathered.
    settings: CallingSettings,
    /// Each sample's duplicated segments, in the run's order; empty for a run without segments.
    duplicated: Vec<Arc<DuplicatedSegments>>,
}

impl PspVariantCaller {
    /// Check an opened cohort against the run it is about to be called by, and keep it.
    ///
    /// **Every refusal here compares one file with the run**, where
    /// [`OpenPspCohort::open`]'s compare the files with each other.
    ///
    /// **`segmentation` must have been built over [`OpenPspCohort::analysed_regions`] or over
    /// part of it**, and that is checked for every file: the setting, catalog and criteria must
    /// be the file's ([`RunError::SegmentationInputsDiffer`]), and every base of the run's
    /// regions must lie in the file's ([`RunError::RegionsOutsideThePsp`]). A run over part of
    /// the files walks each from the block holding its first region and drops what lies before
    /// the merge's position ([`PspSummarySource::over_part`]). What is genuinely unchecked is
    /// narrower: nothing compares the segmentation's *segments* against the ground its own record
    /// claims, only the record.
    ///
    /// # Errors
    ///
    /// [`RunError::ParametersAreForAnotherCohort`] when the parameters were assembled for a
    /// different cohort; [`RunError::ReferenceHasNoBases`] or
    /// [`RunError::ReferenceIndexUnreadable`] for a reference a record cannot be padded from;
    /// [`RunError::ReferenceCheckedAgainstAnotherGenome`] when the two views of the reference
    /// are not one genome; [`RunError::PspAgainstAnotherReference`] for a file whose contig
    /// table is not this run's; [`RunError::SegmentationInputsDiffer`] for one walked under
    /// a different catalog or different repeat-tract criteria; and
    /// [`RunError::RegionsOutsideThePsp`] for a run whose regions reach outside a file's;
    /// [`RunError::ReadPreparation`] for files whose reads were not prepared alike.
    pub fn open(
        cohort: OpenPspCohort,
        reference: StoredCohortInputs<'_>,
        segmentation: Segmentation,
        parameters: RunParameters,
        calling_loop_config: RunnableCallingLoopConfig,
        candidate_selection: CandidateSelectionConfig,
        merge_parameters: MergeParameters,
    ) -> Result<Self, RunError> {
        let StoredCohortInputs {
            reference,
            reference_with_checksums,
        } = reference;
        // **A count, where spec §6.2 asks for a match by name.** It cannot be made here:
        // `RunParameters` is assembled per sample by position and carries no names at all, so
        // the by-name match belongs where the parameters *file* is read against this cohort's
        // sample list — `ParametersFile::to_run_parameters_for`, which the subcommand calls
        // (plan step F1). What is left for a run to catch is parameters assembled for one
        // cohort handed to a caller opened over another, which is what this counts.
        refuse_parameters_assembled_for_another_cohort(&parameters, cohort.read_groups())?;
        // **The read-end rule is the files', and it is read here and not left to the caller.**
        // The files' reads were collected by another process, perhaps under another rule, and
        // calling re-reads an indel cut short by the rule they were collected under
        // (`indel_read_end.md` §5, §6). This is also where a cohort whose reads were not
        // prepared alike is refused for a caller that did not ask first.
        let read_end_rule = cohort.how_the_files_were_written()?.read_end_rule;
        refuse_a_split_cohort_that_is_not_diploid(&parameters, &calling_loop_config)?;
        refuse_two_references_that_are_not_one(reference.info(), reference_with_checksums)?;
        // **The reference is opened for reading bases here**, with direct mode's own refusal:
        // a record with an empty allele is padded from it, so a `.fai` alone cannot call.
        let walk_reference = WalkReference::of(reference)?;

        // **Direct mode's own catalog check, which psp mode needs for the same reason and had
        // no counterpart for.** The catalog's coordinates are where the repeat tracts are and
        // every segment this run loops over is drawn from it, so a catalog built on another
        // build of the assembly puts every tract at the wrong position — silently, and
        // genome-wide.
        let reference_path = reference_path_to_name(reference.info(), reference_with_checksums);
        refuse_a_catalog_built_on_another_reference(
            &segmentation,
            reference_with_checksums,
            reference_path,
        )?;

        for psp in &cohort.psps {
            let header = psp.header();
            refuse_a_file_against_another_reference(header, reference_with_checksums)?;
            if let Some(field) = header
                .segmentation_inputs
                .first_difference_in_how_repeats_were_sorted(segmentation.inputs())
            {
                return Err(RunError::SegmentationInputsDiffer {
                    sample: header.sample.clone(),
                    field,
                });
            }
            // **The run may call part of what the file covers, and nothing outside it**
            // (`call-from-psps --regions`).
            if let Some(first) = segmentation
                .inputs()
                .analysed_regions
                .parts_outside(&header.segmentation_inputs.analysed_regions)
                .first()
            {
                return Err(RunError::RegionsOutsideThePsp {
                    sample: header.sample.clone(),
                    first: format!(
                        "contig {} {}-{}",
                        first.contig.get(),
                        first.start.get(),
                        first.end.get()
                    ),
                });
            }
        }

        Ok(Self {
            cohort,
            segmentation: Arc::new(segmentation),
            walk_reference,
            parameters,
            calling_loop_config,
            candidate_selection,
            merge_parameters,
            duplicated: Vec::new(),
            psp_prefetch_budget_bytes: DEFAULT_PSP_PREFETCH_BUDGET_BYTES,
            max_reads_per_position: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
            settings: CallingSettings {
                read_end_rule,
                ..CallingSettings::default()
            },
        })
    }

    /// **The same caller, calling each sample with its coefficient along its genome**: the
    /// windowed inbreeding's segments (`doc/devel/ng/spec/local_autozygosity.md`).
    ///
    /// # Panics
    ///
    /// When the segments cover a different number of samples than the run has.
    #[must_use]
    pub fn with_local_inbreeding(
        mut self,
        source: crate::calling::local_inbreeding::LocalInbreeding,
    ) -> Self {
        self.parameters.set_local_inbreeding(source);
        self
    }

    /// **The same caller, taking each sample as without reads in its duplicated segments**: it gets
    /// `./.` there and adds nothing to the site's allele frequencies, quality or filters.
    ///
    /// # Panics
    ///
    /// When there is not one entry for each of the run's samples.
    #[must_use]
    pub fn with_duplicated_segments(mut self, duplicated: Vec<DuplicatedSegments>) -> Self {
        assert_eq!(
            duplicated.len(),
            self.sample_names().count(),
            "one list of duplicated segments for each sample of the run"
        );
        self.duplicated = duplicated.into_iter().map(Arc::new).collect();
        self
    }

    /// **The same caller, configured with `settings`** — direct mode's
    /// [`with_settings`](super::callers::AlignedFilesVariantCaller::with_settings).
    ///
    /// **All of `settings` but its read-end rule**, which stays the one the files record
    /// ([`open`](Self::open)): `CallingSettings::default()` holds this process's own rule, so a
    /// caller that set one field and took the rest from the default would otherwise call the
    /// files by the environment it happens to run in.
    #[must_use]
    pub fn with_settings(mut self, settings: CallingSettings) -> Self {
        self.settings = CallingSettings {
            read_end_rule: self.settings.read_end_rule,
            ..settings
        };
        self
    }

    /// **The same caller, gathering fragments only if `gathered`** — direct mode's
    /// [`with_fragments_gathered`](super::callers::AlignedFilesVariantCaller::with_fragments_gathered),
    /// which says why it is set apart. Pass
    /// [`writer_reads_fragments`](crate::vcf::writer_reads_fragments) of the header the output is
    /// written under.
    #[must_use]
    pub fn with_fragments_gathered(mut self, gathered: bool) -> Self {
        self.settings.gathers_fragments = gathered;
        self
    }

    /// The same caller, keeping at most `reads` reads of one read group at a position: a psp
    /// written under a looser cap is thinned to it as its records are decoded
    /// ([`read_cap`](super::psp_source::read_cap)).
    #[must_use]
    pub fn with_max_reads_per_position(mut self, reads: u32) -> Self {
        self.max_reads_per_position = reads;
        self
    }

    /// The same caller, reading the psps ahead of the merge into at most about `bytes` of page
    /// cache — zero turns it off. **The records do not depend on it**; see [`PspPrefetch`].
    #[must_use]
    pub fn with_psp_prefetch_budget(mut self, bytes: u64) -> Self {
        self.psp_prefetch_budget_bytes = bytes;
        self
    }

    #[cfg(test)]
    /// How many samples this run calls.
    #[must_use]
    pub fn sample_count(&self) -> usize {
        self.cohort.sample_count()
    }

    /// The sample names, in the run's sample order.
    pub fn sample_names(&self) -> impl Iterator<Item = &str> {
        self.cohort.sample_names()
    }

    /// Every read group of every sample, numbered run-wide.
    #[must_use]
    pub fn read_groups(&self) -> &ReadGroups {
        self.cohort.read_groups()
    }

    #[cfg(test)]
    /// The ground this run analyses, and the record of what it was computed from.
    #[must_use]
    pub fn segmentation(&self) -> &Segmentation {
        &self.segmentation
    }

    #[cfg(test)]
    /// **Call this cohort and hand every record over as it is finished, keeping none** — the
    /// same body direct mode drives, over sources that decode rather than walk (spec §3.1).
    ///
    /// What this adds to
    /// [`call_cohort_from_sources_handing_each_record_over`]
    /// is psp mode's one end: a source per open file, each carrying the map from its own
    /// walk-local read groups into this run's numbering. Everything after that — the merge, the
    /// genotyping, the records — cannot tell it is reading files rather than walking them.
    ///
    /// **What it says about each sample is what it measured, not what the walk saw.** A walker
    /// carries the regions it handled, its generators' counts and its read filters' drops; a
    /// psp source carries none of that, because the walk happened in another process and what
    /// it counted is in that file's provenance rather than in its records. So the second half
    /// of the return is [`StoredCohortTallies`]: how many stored loci this run drew out of each
    /// file and how deep they were, both counted as the records went past, beside the read
    /// filters that file's header records (owner's ruling, 2026-09-04).
    ///
    /// # Errors
    ///
    /// Everything the calling loop returns: the first sample whose file fails to decode
    /// ([`RunError::SourceFailed`], naming it), the first record `hand_over` refuses, and a
    /// padding base the reference will not serve.
    pub fn call_cohort_handing_each_record_over<S, G, E>(
        self,
        genotyper: &G,
        hand_over: &mut impl FnMut(&VcfRecord, &[WindowCoverage], RecordFragments) -> Result<(), E>,
    ) -> Result<(CohortCallingTallies, StoredCohortTallies), RunError>
    where
        G: LocusGenotyper<S> + Sync,
        S: Default + Send,
        E: std::error::Error + Send + Sync + 'static,
    {
        self.call_cohort_preparing_each_record(
            genotyper,
            &|record, _, fragments| Ok((record, fragments)),
            &mut |(record, fragments): (VcfRecord, RecordFragments), windows| {
                hand_over(&record, windows, fragments)
            },
        )
    }

    /// **The autozygosity step's first pass** (`doc/devel/ng/spec/local_autozygosity.md` §2): the
    /// cohort's psps read through calling's merge, and every two-allele SNP site's genotype
    /// likelihoods and frequency at `F = 0` handed to `on_site` in genome order. Nothing else is
    /// scored, and nothing is written.
    ///
    /// # Errors
    ///
    /// A psp that will not read, a reference that will not read beside a locus, and the first
    /// refusal of `on_site`.
    pub(crate) fn walk_two_allele_snp_sites(
        self,
        prior: &(dyn crate::calling::genotype_prior::GenotypePriorModel + Sync),
        on_site: &mut impl FnMut(
            crate::types::GenomeRegion,
            crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods,
        ) -> Result<(), RunError>,
    ) -> Result<super::callers::TwoAlleleWalkCounts, RunError> {
        let Self {
            cohort,
            segmentation,
            walk_reference,
            parameters,
            calling_loop_config,
            candidate_selection,
            merge_parameters,
            psp_prefetch_budget_bytes,
            max_reads_per_position,
            settings,
            duplicated,
        } = self;
        let padding_reference = walk_reference.accessor();
        let reference_for_the_merge = walk_reference.accessor();
        let contigs = walk_reference.contigs();
        let OpenPspCohort {
            mut psps,
            paths,
            read_groups,
            segmentation_inputs: as_walked,
            observation_reach_ceiling,
        } = cohort;
        let first_wanted = (segmentation.inputs().analysed_regions != as_walked.analysed_regions)
            .then(|| {
                segmentation
                    .inputs()
                    .analysed_regions
                    .iter()
                    .next()
                    .map(|first| GenomePosition {
                        contig: first.contig,
                        position: first.start,
                    })
            })
            .flatten();
        let measured_over = first_wanted.map(|_| segmentation.inputs().analysed_regions.clone());
        let prefetch = PspPrefetch::start(&psps, &paths, psp_prefetch_budget_bytes);
        let mut sources = Vec::with_capacity(psps.len());
        for (at, (psp, sample)) in psps
            .iter_mut()
            .zip(read_groups.read_groups_per_sample())
            .enumerate()
        {
            assert_eq!(
                psp.header().sample.as_str(),
                &*sample.sample,
                "the psp for {} was paired with {}'s read groups. This is a defect in ng rather \
                 than anything about the data.",
                psp.header().sample,
                sample.sample,
            );
            let read_cap =
                super::psp_source::read_cap::needs_thinning(psp.header(), max_reads_per_position)
                    .then_some(max_reads_per_position);
            let source = match first_wanted {
                Some(first_wanted) => PspSummarySource::over_part(
                    psp,
                    &sample.read_groups,
                    first_wanted,
                    observation_reach_ceiling,
                )?,
                None => PspSummarySource::over(psp, &sample.read_groups)?,
            };
            sources.push(
                source
                    .with_read_cap(read_cap)
                    .with_depth_ceiling(Some(settings.depth_ceiling))
                    .without_the_duplicated(duplicated.get(at).cloned()),
            );
        }
        let inputs = CohortCallingInputs {
            segmentation: segmentation.as_ref(),
            merge_parameters,
            parameters: &parameters,
            calling_loop_config: &calling_loop_config,
            candidate_selection: &candidate_selection,
            padding_reference,
            contigs: &contigs,
            settings: &settings,
        };
        super::callers::walk_two_allele_snp_sites(
            cache_over(
                sources,
                Box::new(reference_for_the_merge),
                prefetch,
                measured_over.as_ref(),
                &duplicated,
            ),
            inputs,
            prior,
            on_site,
        )
    }

    /// `call_cohort_handing_each_record_over`, with
    /// each record **got ready by `prepare` on the pool, a batch of [`PREPARED_A_BATCH`] at a
    /// time,** and then taken by `hand_over` on the calling thread, in genome order, beside every
    /// sample's window.
    ///
    /// What `prepare` does is whatever of the output's work needs no file — the record's VCF line,
    /// or its spill entry with the hidden-duplication filter on — so that the one thread writing in
    /// genome order does not do it while the others wait. It cannot run where the locus was
    /// called, because a record is final only once the edge-deletion gathering and the fragment
    /// keeper, which need the records in genome order, have released it.
    ///
    /// # Errors
    ///
    /// As `call_cohort_handing_each_record_over`,
    /// and the first record `prepare` refuses.
    pub fn call_cohort_preparing_each_record<S, G, P, E>(
        self,
        genotyper: &G,
        prepare: &(impl Fn(VcfRecord, &[WindowCoverage], RecordFragments) -> Result<P, E> + Sync),
        hand_over: &mut impl FnMut(P, &[WindowCoverage]) -> Result<(), E>,
    ) -> Result<(CohortCallingTallies, StoredCohortTallies), RunError>
    where
        G: LocusGenotyper<S> + Sync,
        S: Default + Send,
        P: Send,
        E: std::error::Error + Send + Sync + 'static,
    {
        let Self {
            cohort,
            segmentation,
            walk_reference,
            parameters,
            calling_loop_config,
            candidate_selection,
            merge_parameters,
            psp_prefetch_budget_bytes,
            max_reads_per_position,
            settings,
            duplicated,
        } = self;
        // **One accessor for the whole run, never shared** — it walks forward with the merge
        // and releases what it has passed, exactly as direct mode's does.
        let padding_reference = walk_reference.accessor();
        // **A second accessor, for the merge's own reading** — the padding one is read at the
        // record and this one at the cover, and one accessor serving both would have two
        // callers sliding a single window in two directions (`spec/window_coverage.md` §3.2).
        let reference_for_the_merge = walk_reference.accessor();
        let contigs = walk_reference.contigs();
        // **Destructured rather than reached through accessors**, so that the readers can be
        // borrowed mutably while the table they are renumbered through is borrowed by the
        // same expression: they are separate fields, and only a destructuring says so.
        let OpenPspCohort {
            mut psps,
            paths,
            read_groups,
            segmentation_inputs: as_walked,
            observation_reach_ceiling,
        } = cohort;
        // **A run over part of what the files cover starts each walk at its first region** and
        // drops what lies before the merge's position; a run over all of it walks every record,
        // exactly as before `--regions` existed.
        let first_wanted = (segmentation.inputs().analysed_regions != as_walked.analysed_regions)
            .then(|| {
                segmentation
                    .inputs()
                    .analysed_regions
                    .iter()
                    .next()
                    .map(|first| GenomePosition {
                        contig: first.contig,
                        position: first.start,
                    })
            })
            .flatten();
        // **And measures window coverage over its own regions only**, so that the records the
        // walk draws past them — the next psp region's, the next contig's — change neither a
        // window nor the coverage model the hidden-duplication filter fits.
        let measured_over = first_wanted.map(|_| segmentation.inputs().analysed_regions.clone());
        // **Started before the sources borrow the readers**, because it copies what it needs
        // out of their block indexes. It lives in the cache's cover hook and stops when the
        // cache is dropped, at the end of the calling pass.
        let prefetch = PspPrefetch::start(&psps, &paths, psp_prefetch_budget_bytes);
        let mut sources = Vec::with_capacity(psps.len());
        for (at, (psp, sample)) in psps
            .iter_mut()
            .zip(read_groups.read_groups_per_sample())
            .enumerate()
        {
            // **The one place two per-sample lists are walked together**, and a mis-pairing
            // here would hand one sample's records another sample's read-group numbers —
            // scored against another individual's calibration, with every number in range and
            // nothing failing. Both lists were built in one pass at `open`, in the order the
            // paths were given, so this cannot fire on any data; it fires on an edit.
            assert_eq!(
                psp.header().sample.as_str(),
                &*sample.sample,
                "the psp for {} was paired with {}'s read groups, so one sample's records \
                 would be scored against another's calibration. This is a defect in ng rather \
                 than anything about the data.",
                psp.header().sample,
                sample.sample,
            );
            // **The summary source, not the building one** — every body kept and none decoded
            // until a locus survives, which at about one position in a hundred is the whole of
            // what psp mode's deferred build buys (`spec/cohort_merge_psp_path.md` §3.1).
            //
            // **Thinned only if the file was written under a looser read cap than this run's**,
            // which is every psp written before the cap was recorded in the header.
            let read_cap =
                super::psp_source::read_cap::needs_thinning(psp.header(), max_reads_per_position)
                    .then_some(max_reads_per_position);
            let source = match first_wanted {
                Some(first_wanted) => PspSummarySource::over_part(
                    psp,
                    &sample.read_groups,
                    first_wanted,
                    observation_reach_ceiling,
                )?,
                None => PspSummarySource::over(psp, &sample.read_groups)?,
            };
            sources.push(
                source
                    .with_read_cap(read_cap)
                    .with_depth_ceiling(Some(settings.depth_ceiling))
                    .without_the_duplicated(duplicated.get(at).cloned()),
            );
        }

        let inputs = CohortCallingInputs {
            segmentation: segmentation.as_ref(),
            merge_parameters,
            parameters: &parameters,
            calling_loop_config: &calling_loop_config,
            candidate_selection: &candidate_selection,
            padding_reference,
            contigs: &contigs,
            settings: &settings,
        };
        let CohortCallingOutcome {
            calling,
            sources,
            window_coverage_histograms,
            // **Which driver, decided by the one number that says how much ground a round holds.**
            // At one region in flight the two are the same arrangement — a region built, its loci
            // called and written, then the next covered — so the streaming driver is used rather
            // than a round of one, which spares it the round's fold and its per-round buffers. At
            // more than one the regions of a round are built and genotyped on the pool and the
            // records fold back in genome order. **The VCF is the same either way**, which is what
            // `the_round_driver_writes_what_the_streaming_driver_writes` holds them to.
        } = {
            // **Every finished record passes the chain both modes share** ([`RecordRelease`]): the
            // gathering of the calls, which reconciles an STR record widened over a flank with the
            // generic records it overlaps, then the fragment keeper, then `prepare`, then
            // `hand_over`. So the drivers hand records over unprepared.
            //
            // **Here in batches, prepared on the pool.** Preparing — the VCF line and, with the
            // filter on, the spill entry — needs the record alone, so it need not wait its turn on
            // this thread: at 2,176 tomato samples it cost 1.7 ms a record here, with most of the
            // pool idle. The keeper takes [`KEPT_A_BATCH`] records at a time and the preparation
            // [`PREPARED_A_BATCH`], both on threads of their own ([`hand_over_pool`]) so their
            // tasks do not queue behind the region builds the merge's pool is running. The records
            // are handed over in the order they were released, so the output is what preparing
            // one at a time gave.
            let hand_over_pool = hand_over_pool(rayon::current_num_threads());
            let mut release = RecordRelease::new(
                settings.gathers_fragments,
                ReleaseBatching::Batched {
                    pool: &hand_over_pool,
                    kept_a_batch: KEPT_A_BATCH,
                    prepared_a_batch: PREPARED_A_BATCH,
                },
                prepare,
                hand_over,
            );
            let pass_through = |record: VcfRecord, windows: &[WindowCoverage]| {
                Ok::<_, std::convert::Infallible>((record, windows.to_vec()))
            };
            let mut gather = |(record, windows): (VcfRecord, Vec<WindowCoverage>),
                              _: &[WindowCoverage]| {
                release.accept(record, windows)
            };
            let outcome = if merge_parameters
                .cohort_locus_builder_regions_in_flight
                .get()
                > 1
            {
                call_cohort_from_sources_in_rounds(
                    cache_over(
                        sources,
                        Box::new(reference_for_the_merge),
                        prefetch,
                        measured_over.as_ref(),
                        &duplicated,
                    ),
                    inputs,
                    genotyper,
                    &pass_through,
                    &mut gather,
                )?
            } else {
                call_cohort_from_sources_handing_each_record_over(
                    cache_over(
                        sources,
                        Box::new(reference_for_the_merge),
                        prefetch,
                        measured_over.as_ref(),
                        &duplicated,
                    ),
                    inputs,
                    genotyper,
                    &pass_through,
                    &mut gather,
                )?
            };
            let gathering = release.finish()?;
            let mut outcome = outcome;
            outcome.calling.after_gathering(gathering);
            outcome
        };
        // **The sources come back so that a mode can turn them into per-sample facts**, and
        // this is psp mode doing it: each spent source carries what it drew, which is the only
        // per-sample measurement a run over stored files makes.
        //
        // **Counted first and the readers read second**, because the sources borrow the readers
        // for as long as they live: the headers are out of reach until the borrow ends.
        let read: Vec<WhatOneSourceRead> = sources
            .iter()
            .map(|source| WhatOneSourceRead {
                sample: source.sample_name().to_owned(),
                read: source.read(),
            })
            .collect();
        drop(sources);
        // **The two lists are paired by position and the pairing is asserted**, exactly as the
        // source-building loop above asserts its own. A mis-pairing here does not crash and does
        // not go out of range: it puts one sample's loci count and depth in the run report under
        // another sample's name, with every number in range and nothing failing. The names are
        // the check because they are the one field both sides carry.
        assert_eq!(
            read.len(),
            psps.len(),
            "{} psps came back with {} sets of counts, so the run report would put one sample's \
             depth under another sample's name. This is a defect in ng rather than anything \
             about the data.",
            psps.len(),
            read.len(),
        );
        // **The histograms are a third list paired by position**, and the two above are asserted
        // for the reason this one is: a mis-pairing does not crash and does not go out of range.
        // What it puts under the wrong sample's name here is the number the hidden-duplication
        // filter divides a locus's depth by, so it is a wrong copy number for two samples rather
        // than a wrong line in a report.
        assert_eq!(
            window_coverage_histograms.len(),
            psps.len(),
            "{} psps came back with {} coverage histograms. This is a defect in ng rather than \
             anything about the data.",
            psps.len(),
            window_coverage_histograms.len(),
        );
        let stored = StoredCohortTallies {
            window_coverage_histograms,
            per_sample: psps
                .iter()
                .zip(read)
                .map(|(psp, read)| {
                    assert_eq!(
                        psp.header().sample.as_str(),
                        read.sample.as_str(),
                        "the counts from {}'s source were paired with {}'s file. This is a \
                         defect in ng rather than anything about the data.",
                        read.sample,
                        psp.header().sample,
                    );
                    StoredSample {
                        sample_name: psp.header().sample.clone(),
                        read: read.read,
                        read_filters_the_walk_applied: StoredSample::read_filters_of(psp.header()),
                        recalibration: super::recalibration::SampleRecalibrationReport::of_header(
                            psp.header(),
                        ),
                    }
                })
                .collect(),
        };
        Ok((calling, stored))
    }
}

/// **What a run over stored files knows about each of its samples** — psp mode's answer to
/// direct mode's [`CohortWalkTallies`](super::callers::CohortWalkTallies), and a shorter one.
///
/// **The two are not the same fields with different values; they are different facts.** A
/// walker carries what its walk saw — the ground it handled, its generators' counts, its read
/// filters' drops — and a psp source carries none of it, because the walk happened in another
/// process and what it counted is in that file's provenance rather than in its records. So
/// this holds what the *calling* run measured for itself as it decoded, plus the one thing the
/// header does carry and nothing compares: the read filters that walk applied.
#[derive(Debug, Default)]
pub struct StoredCohortTallies {
    /// One per sample, in the run's sample order — which is the order the psps were given.
    pub per_sample: Vec<StoredSample>,
    /// **Each sample's coverage-by-GC histogram**, or the reason it has none —
    /// **one entry per entry of [`per_sample`](Self::per_sample), at the same index**
    /// (`doc/devel/ng/spec/window_coverage.md` §3.5). Direct mode carries the same list on
    /// [`WrittenCohort`](super::callers::WrittenCohort), and the two modes produce the same
    /// values.
    ///
    /// **The type does not enforce the pairing and the run asserts it**, because a slipped one
    /// stays in range and puts one sample's yardstick under another's name — and this yardstick
    /// is what the hidden-duplication filter divides a locus's depth by, so the cost is a wrong
    /// copy number rather than a wrong line in a report.
    ///
    /// **A list here rather than a field on [`StoredSample`]**, because a `StoredSample` is built
    /// per file as the psps are paired back with what they gave, and the histograms come out of
    /// the cache in one piece at the end of the pass. Nothing reads them yet; the
    /// hidden-duplication filter is their consumer.
    pub window_coverage_histograms: Vec<SampleHistogram>,
}

/// **What one spent source read, carrying the name of the sample it read it for.**
///
/// The name travels with the counts so that pairing them back against the open files is a check
/// rather than an assumption — see the assertion at the pairing.
struct WhatOneSourceRead {
    /// The individual whose source this was, as the source itself names it.
    sample: String,
    /// What it drew.
    read: StoredSampleTallies,
}

/// **What one stored file gave this run, and what its walk was configured with.**
#[derive(Debug)]
pub struct StoredSample {
    /// The individual, by the name its own psp header carries.
    pub sample_name: String,
    /// What this run drew out of the file, counted as it decoded.
    pub read: StoredSampleTallies,
    /// **The read filters the walk that wrote this file applied**, as its header records them
    /// (spec §6.1) — recorded there, and compared by nothing in the format.
    ///
    /// **The run report is the only thing that looks**, and it prints a line only where the
    /// cohort's files disagree: a psp records these so a census can be told from a census built
    /// from different reads, and a cohort assembled from files walked under different filters
    /// would otherwise call without a word about it.
    pub read_filters_the_walk_applied: BTreeMap<String, ParameterValue>,
    /// **The base-quality recalibration the walk that wrote this file applied**, as its header
    /// records it (`base_quality_recalibration.md` §3.4), for the run report.
    pub recalibration: super::recalibration::SampleRecalibrationReport,
}

impl StoredSample {
    /// The read filters a psp's header recorded, and nothing else out of its provenance.
    ///
    /// **Every key the filters spell with their own prefix, not a fixed list.** The fixed list
    /// exists — `run::read_filter_provenance::READ_FILTER_PROVENANCE_KEYS`, built for tests
    /// only, which the filters' own tests hold every key against — and taking it would drop a
    /// key a *later* ng recorded and this build does not know, so two files written months apart
    /// under different policies would compare equal on the difference that matters. Matching the
    /// prefix keeps the unknown key in the comparison, where it shows up as a setting one file
    /// records and the other does not, which is the truth.
    fn read_filters_of(header: &Header) -> BTreeMap<String, ParameterValue> {
        header
            .writer
            .parameters
            .iter()
            .filter(|(key, _)| key.starts_with(READ_FILTER_PROVENANCE_PREFIX))
            .map(|(key, value)| (key.clone(), value.clone()))
            .collect()
    }
}

/// **The lowest MAPQ a psp's walk admitted**, from the read filters its header records: the
/// `read-filter-min-mapq` key, an integer where the filter was on. 0 where it was off, where the
/// key is missing, or where its value is no MAPQ, each of which bounds nothing.
fn lowest_mapq_admitted(header: &Header) -> u8 {
    match header.writer.parameters.get("read-filter-min-mapq") {
        Some(ParameterValue::Integer(lowest)) => u8::try_from(*lowest).unwrap_or(0),
        _ => 0,
    }
}

/// Refuse a cohort holding one individual twice (spec §6.2).
///
/// **A linear scan and not a map**, for `group_by_sample`'s reason: it keeps the refusal
/// naming the *first* pair in the order the files were given, which is the order a person
/// typed them in, and a cohort is small enough that the scan costs nothing beside opening the
/// files.
fn refuse_a_sample_named_twice(headers: &[&Header], paths: &[PathBuf]) -> Result<(), RunError> {
    for (later, header) in headers.iter().enumerate() {
        if let Some(earlier) = headers[..later]
            .iter()
            .position(|seen| seen.sample == header.sample)
        {
            return Err(RunError::SampleAppearsTwice {
                sample: header.sample.clone(),
                first: paths[earlier].clone(),
                second: paths[later].clone(),
            });
        }
    }
    Ok(())
}

/// The settings the cohort was walked under, or the refusal naming the first two files that
/// disagree (spec §6.2; `psp_census_pair.md` §6).
///
/// **Three settings are compared and not one.** The catalog and the repeat-tract criteria decide
/// where every segment ends and therefore which loci exist at all, so two psps typed under
/// different criteria hold records that are not about the same places.
///
/// **This opener compared the ground alone until `psp_census_pair.md` §6, and that is not the
/// same as saying nothing checked the other two.** [`PspVariantCaller::open`] compares every
/// file's catalog and criteria against **the run's** segmentation, so `call-from-psps` already
/// refused a cohort like this — naming one sample and the run rather than the pair, and only
/// because a calling run has a segmentation to compare against. What has none is a command that
/// takes its settings *out of* the files: a fit that read the criteria from the first psp's
/// header and never asked the rest would build a selection the other samples' censuses cannot
/// match, and learn it twenty seconds later from a digest, reported as *another selection*.
///
/// **The first file's settings are the run's**, and every other file is required to match them.
/// That makes each refusal name a pair rather than describe a set, which is what a person can act
/// on — and it is why [`RunError::AnalysedRegionsDiffer`]'s two fields are named for their roles
/// rather than symmetrically.
///
/// **The ground keeps its own refusal**, because it is the one that says what to do about it: a
/// sample has no records over ground it never walked, and that absence reads exactly like *no
/// variant here*, so the fix is to re-walk one of the two or to call each over the ground it has.
/// A catalog or criteria disagreement has a different fix and says so.
fn the_settings_every_file_agrees_on(headers: &[&Header]) -> Result<SegmentationInputs, RunError> {
    let first = headers.first().expect("the empty cohort was refused above");
    let settings = &first.segmentation_inputs;
    for header in &headers[1..] {
        let Some(field) = settings.first_difference(&header.segmentation_inputs) else {
            continue;
        };
        return Err(match field {
            SegmentationInputs::ANALYSED_REGIONS => RunError::AnalysedRegionsDiffer {
                left: first.sample.clone(),
                right: header.sample.clone(),
            },
            field => RunError::CohortWalkedUnderDifferentSettings {
                left: first.sample.clone(),
                right: header.sample.clone(),
                field,
            },
        });
    }
    Ok(settings.clone())
}

/// Refuse a file written against a different reference from the run's (spec §6.2).
///
/// **Two things are compared and they fail differently.** The contig *table* — names, lengths
/// and order — is what every record's coordinates are written against, so a file whose table
/// is not the run's has every observation on the wrong chromosome. The per-contig checksums are
/// compared only where both sides carry one: a psp written from a `.fai`-only reference has
/// none, and an absent digest is a check that could not be made rather than one that passed.
pub(crate) fn refuse_a_file_against_another_reference(
    header: &Header,
    reference: &ReferenceInfo,
) -> Result<(), RunError> {
    let refuse = |difference: String| RunError::PspAgainstAnotherReference {
        sample: header.sample.clone(),
        difference,
    };
    // **The whole-assembly digest first, because it is the one comparison that is exact.** It
    // is what the header's `reference` field exists for, and where both sides carry one it
    // settles the question before any contig is walked; a `.fai`-only read on either side
    // carries none, and an absent digest is a check that could not be made.
    if let (Some(stored), Some(run)) = (header.reference.md5, reference.md5)
        && stored != run
    {
        return Err(refuse(format!(
            "it was walked against the assembly whose checksum is {} and this run's reference \
             is {}",
            crate::reference_info::format_md5_hex(stored),
            crate::reference_info::format_md5_hex(run),
        )));
    }
    if header.contigs.len() != reference.contigs.len() {
        return Err(refuse(format!(
            "the psp describes {} contigs and this run's reference {}",
            header.contigs.len(),
            reference.contigs.len(),
        )));
    }
    for (at, (stored, run)) in header.contigs.iter().zip(&reference.contigs).enumerate() {
        let ContigIdentity {
            name,
            length,
            md5: stored_md5,
        } = stored;
        if *name != run.name {
            return Err(refuse(format!(
                "contig {at} is '{name}' in the psp and '{}' in this run's reference",
                run.name,
            )));
        }
        if *length != run.length {
            return Err(refuse(format!(
                "contig '{name}' is {length} bases in the psp and {} in this run's reference",
                run.length,
            )));
        }
        if let (Some(stored_md5), Some(run_md5)) = (stored_md5, run.md5)
            && *stored_md5 != run_md5
        {
            return Err(refuse(format!(
                "contig '{name}' has checksum {} in the psp and {} in this run's reference",
                crate::reference_info::format_md5_hex(*stored_md5),
                crate::reference_info::format_md5_hex(run_md5),
            )));
        }
    }
    Ok(())
}

/// Build the run-wide read-group table out of the cohort's walk-local ones, and the map from
/// each file's numbering into it (spec §6.2).
///
/// **Merged, never compared.** Every psp numbers its own read groups from zero, so every
/// sample's first group is identifier 0 in its own file; that collision is the normal case and
/// the whole reason the table is recorded. The run's numbering is *first file first, header
/// order within a file*, which is `build_read_groups`' rule for alignment files — so a cohort
/// walked and a cohort stored produce the same numbering from the same sample order, which is
/// what spec §12.3's mode-equivalence oracle needs — it compares the two modes' VCF bytes, and
/// a read group's number reaches the file.
///
/// **What a psp cannot carry, and what is done about it.** A `ReadGroup` records where its
/// library name came from and which experiment it belongs to; the header records the `@RG ID`,
/// the library and the walk-local number, and no more (spec §6.1). So the library is taken as
/// **declared** — it is the file's own tag, verbatim, which is exactly what `Declared` means at
/// this layer — and the experiment falls back to the library, which is the same fallback
/// `read_groups` applies to a file that declares no experiment. The platform is dropped: it is
/// carried for reports and nothing keys on it.
fn merge_the_read_group_tables(
    headers: &[&Header],
    paths: &[PathBuf],
) -> Result<ReadGroups, RunError> {
    let mut groups: Vec<ReadGroup> = Vec::new();
    let mut per_sample: Vec<SampleReadGroups> = Vec::new();
    // **An `@RG ID` is unique across the whole cohort, not merely within a file** (the owner's
    // ruling of 2026-09-04). A walked run refuses a repeat where the alignment files are opened
    // (`read_groups::reject_duplicate_read_group_ids`), so this is the same rule held over the
    // stored path: a cohort of psps must be refusable for what a cohort of alignment files is
    // refused for, or psp mode accepts what direct mode turns down.
    let mut ids_already_seen: BTreeMap<&str, &str> = BTreeMap::new();

    for (header, path) in headers.iter().zip(paths) {
        refuse_a_table_that_cannot_be_renumbered(header)?;
        for stored in &header.read_groups {
            if let Some(first) = ids_already_seen.insert(stored.id.as_str(), &header.sample) {
                return Err(RunError::PspReadGroupsCannotBeMerged {
                    sample: header.sample.clone(),
                    problem: format!(
                        "it names the @RG ID '{}', which sample '{first}' names too; a read \
                         group's id has to be unique across every file of one run",
                        stored.id
                    ),
                });
            }
        }
        let file: Arc<Path> = Arc::from(path.as_path());
        let mut mine = Vec::with_capacity(header.read_groups.len());
        for stored in &header.read_groups {
            let id =
                ReadGroupId(u32::try_from(groups.len()).expect("a read-group table fits in u32"));
            groups.push(ReadGroup {
                file: Arc::clone(&file),
                id: stored.id.clone().into_boxed_str(),
                sample: header.sample.clone().into_boxed_str(),
                // **`Synthesized`, and it is the weaker of the two claims on purpose.** A psp
                // records the library the walk *resolved* — `@RG LB`, or the name the walk
                // invented when the file declared none — and not which of the two it was (spec
                // §6.1). The field exists to tell "the file's" from "ours", and `run_report`
                // states the rule: *a synthesized name reported as a declared one is a claim
                // about the run that nobody made*. So this says the thing that cannot be
                // false; recording the origin in the header would let it say the true one.
                library: NameWithOrigin {
                    value: stored.library.clone().into_boxed_str(),
                    origin: NameOrigin::Synthesized,
                },
                // **Always synthesized, which is direct mode's own rule**: the origin
                // describes *this* name, and the experiment is the library copied because
                // nothing reads an experiment tag yet — we chose to call it that, the file
                // did not (`read_groups.rs`, `into_read_group`).
                experiment: NameWithOrigin {
                    value: stored.library.clone().into_boxed_str(),
                    origin: NameOrigin::Synthesized,
                },
                platform: None,
            });
            mine.push(id);
        }
        per_sample.push(SampleReadGroups {
            sample: header.sample.clone().into_boxed_str(),
            read_groups: mine,
        });
    }

    Ok(ReadGroups::of_merged_tables(groups, per_sample))
}

/// Refuse a psp's read-group table that cannot be renumbered (spec §6.2).
///
/// **One way it cannot be: a sample with no table at all**, because then nothing says which
/// group a record's reads came from and no renumbering can be invented.
///
/// **The other way it cannot be: two entries sharing an `@RG ID`** — spec §6.2's second clause,
/// and the owner's ruling of 2026-09-04.
///
/// **⚠ Nothing here needs the ids to differ, and they are checked anyway.** A psp's read groups
/// are identified by the walk-local *number*, which is an entry's own position, checked on both
/// sides ([`ReadGroupIdentity`](crate::psp::ReadGroupIdentity)); nothing in the merge reads
/// the id. The format's own validator says as much and declares such a file well-formed
/// (`psp/header.rs`), because a psp holds one sample rather than one alignment file, and a
/// sample sequenced across several files *could* carry two entries with one id.
///
/// **It is refused because in practice it is a mistake, not a shape anyone means.** A run that
/// walks alignment files refuses it before writing anything
/// (`read_groups::reject_duplicate_read_group_ids`), so no psp this build writes can carry one;
/// a psp that does was written by a build before that rule, or by hand, and the likeliest cause
/// is the same file walked twice into one sample. Catching it here means a stored cohort is held
/// to what a walked cohort is held to, rather than only the walk being checked.
fn refuse_a_table_that_cannot_be_renumbered(header: &Header) -> Result<(), RunError> {
    if header.read_groups.is_empty() {
        return Err(RunError::PspReadGroupsCannotBeMerged {
            sample: header.sample.clone(),
            problem: "it names no read groups at all, so nothing says which group a record's \
                      reads came from"
                .to_string(),
        });
    }
    let mut seen: std::collections::HashSet<&str> = std::collections::HashSet::new();
    for group in &header.read_groups {
        if !seen.insert(group.id.as_str()) {
            return Err(RunError::PspReadGroupsCannotBeMerged {
                sample: header.sample.clone(),
                problem: format!(
                    "it names two read groups with the @RG ID '{}', and one sample's read \
                     groups have to be told apart by their ids; the file was written before \
                     that rule, or from alignment files that were walked twice",
                    group.id
                ),
            });
        }
    }
    Ok(())
}

/// Refuse a cohort this process may not hold open (spec §7.1a).
///
/// **The arithmetic is written out because the message asks an operator to act on it**: an open
/// psp costs one descriptor, held for the whole run (`PspReader` keeps one `File` and opens
/// nothing else), against a BAM's two — its own reader, and the reference reader its cursor
/// mints for the mismatch filter — or a CRAM's three, whose decode reads the reference through a
/// reader of its own.
///
/// `None` means the platform reports no limit at all, and then there is nothing to refuse
/// against.
fn refuse_if_more_descriptors_are_needed_than_allowed_for_psps(
    samples: usize,
    limit: Option<u64>,
) -> Result<(), RunError> {
    let needed = samples as u64 + DESCRIPTORS_A_RUN_NEEDS_BESIDES_ITS_ALIGNMENT_FILES;
    let Some(limit) = limit else {
        return Ok(());
    };
    if needed > limit {
        return Err(RunError::NotEnoughFileDescriptorsForPsps {
            samples,
            allowance: DESCRIPTORS_A_RUN_NEEDS_BESIDES_ITS_ALIGNMENT_FILES,
            needed,
            limit,
        });
    }
    Ok(())
}

/// **How many released records are prepared together on the pool.** Enough that a batch splits
/// into work for every thread — at 2,176 samples a record took 1.7 ms to prepare, so 256 of them
/// are about 440 ms of work — and few enough that a batch of the largest records stays small
/// beside the round it overlaps: about 50 MB at 213 kB a record before compression.
const PREPARED_A_BATCH: usize = 256;

/// **How many gathered records the fragment keeper takes in at once**
/// ([`FragmentKeeper::accept_batch`](crate::run::fragment_keeper::FragmentKeeper::accept_batch)).
/// Each batch goes to the pool once, where one record at a time went up to three times a record
/// and waited each time behind the region builds the pool was running: at 2,176 tomato samples
/// that wait was most of the keeper's 73 s over 300 kb. A batch of 64 is a few tens of
/// milliseconds of work there, and few enough records held back to be small beside a round.
const KEPT_A_BATCH: usize = 64;

/// **Prepare every record of `batch` on the pool**, each with its windows back beside it, in the
/// batch's order. Each record's preparation depends on that record alone, so the results are the
/// ones preparing them one at a time gives.
fn prepare_on_the_pool<P, E>(
    batch: Vec<KeptRecord<Vec<WindowCoverage>>>,
    prepare: &(impl Fn(VcfRecord, &[WindowCoverage], RecordFragments) -> Result<P, E> + Sync),
) -> Vec<Result<(P, Vec<WindowCoverage>), E>>
where
    P: Send,
    E: Send,
{
    batch
        .into_par_iter()
        .map(|(record, windows, fragments)| {
            prepare(record, &windows, fragments).map(|ready| (ready, windows))
        })
        .collect()
}

/// **Prepare the waiting records on the pool and hand them over in order**, leaving `waiting`
/// empty; the first refusal, of `prepare` or `hand_over`, stops the handing over there and is
/// named at the locus of the record refused.
fn prepare_and_hand_over<P, E>(
    waiting: &mut Vec<KeptRecord<Vec<WindowCoverage>>>,
    pool: &SidePool,
    prepare: &(impl Fn(VcfRecord, &[WindowCoverage], RecordFragments) -> Result<P, E> + Sync),
    hand_over: &mut impl FnMut(P, &[WindowCoverage]) -> Result<(), E>,
) -> Result<(), RunError>
where
    P: Send,
    E: std::error::Error + Send + Sync + 'static,
{
    let batch = std::mem::take(waiting);
    let loci: Vec<_> = batch.iter().map(|(record, ..)| record.region()).collect();
    let prepared = pool.run(|| prepare_on_the_pool(batch, prepare));
    for (locus, prepared) in loci.into_iter().zip(prepared) {
        prepared
            .and_then(|(ready, windows)| hand_over(ready, &windows))
            .map_err(|source| RunError::RecordNotWritten {
                locus,
                source: Box::new(source),
            })?;
    }
    Ok(())
}

/// **Threads of their own for the hand-over's parallel work** — the fragment keeper taking records
/// in and records being prepared — beside the pool the merge builds and calls regions on.
///
/// **Why not the merge's pool.** The hand-over runs on the calling thread while the next round's
/// regions are built, and it splits its work into small tasks. On the shared pool those tasks
/// queue behind region builds of several seconds each, and the calling thread waits for them; at
/// 2,176 tomato samples over 300 kb that wait made the hand-over longer than the rounds, so it set
/// the pace of calling. On threads of their own the tasks start at once.
///
/// **Its size**: [`hand_over_threads`] of the run's workers, **in addition to them**. The
/// hand-over threads are idle most of the time — they work in bursts while the calling thread
/// waits for them — so taking them out of the merge's pool would cost the merge their share all
/// the time to save it in bursts. Measured at 2,176 samples over 300 kb: 48 merge threads and 8
/// hand-over threads called it in 58 s, 44 + 4 in 64 s, 40 + 8 in 63 s.
///
/// None — the hand-over then shares the merge's pool, as it did before — when
/// [`hand_over_threads`] gives none or the threads cannot be started.
fn hand_over_pool(workers: usize) -> SidePool {
    SidePool::of(hand_over_threads(workers), "pvc-hand-over")
}

/// **How many hand-over threads a run of `workers` merge threads gets**: one for every six, at most
/// eight, and none below [`FEWEST_WORKERS_FOR_A_HAND_OVER_POOL`].
///
/// Below that the hand-over stays on the shared pool, as it did before. Eight at 48 workers is the
/// point measured; 16 there was slower than 8 (81 s against 76 s over 300 kb at 2,176 samples,
/// before the keeper took records in batches). The other points of the rule are not measured.
fn hand_over_threads(workers: usize) -> usize {
    if workers < FEWEST_WORKERS_FOR_A_HAND_OVER_POOL {
        return 0;
    }
    (workers / 6).clamp(1, 8)
}

/// The fewest merge threads a run has before the hand-over gets threads of its own.
const FEWEST_WORKERS_FOR_A_HAND_OVER_POOL: usize = 12;

// ============================================================================================
// The record hand-over chain, shared by both modes
// ============================================================================================

/// **How a [`RecordRelease`] takes its records through the keeper and the preparation**: one at
/// a time on the calling thread, as direct mode does, or in batches on a side pool, as psp mode
/// does. The records, their order and their fragments are the same either way.
pub(crate) enum ReleaseBatching<'p> {
    /// Each record released by the gathering goes through the keeper at once, and each record the
    /// keeper releases is prepared and handed over at once, on the calling thread.
    OneAtATime,
    /// The keeper takes `kept_a_batch` gathered records at a time on `pool`, and the released
    /// records are prepared `prepared_a_batch` at a time on `pool` and handed over in order.
    Batched {
        pool: &'p SidePool,
        kept_a_batch: usize,
        prepared_a_batch: usize,
    },
}

/// **The chain every finished record passes between the calling driver and the output**: the
/// gathering of the calls (`str_edge_deletion_alleles.md` §6), then the fragment keeper (read
/// phase spec §2.4), then `prepare`, then `hand_over`, in genome order. Both modes build one; they
/// differ only in [`ReleaseBatching`].
///
/// **A refusal is named at the record refused.** The gathering holds a record for up to 256
/// bases and the keeper until reads move [`READ_REACH`](crate::read_phase::fragments::READ_REACH)
/// past it, so the record `hand_over` refuses is usually not the locus the driver just called.
/// Each error leaves as [`RunError::RecordNotWritten`] naming the refused record's own locus.
pub(crate) struct RecordRelease<'a, Prepare, HandOver> {
    gathering: EdgeDeletionGathering,
    keeper: FragmentKeeper<Vec<WindowCoverage>>,
    /// Released by the gathering, waiting for the keeper (batched only).
    gathered: Vec<(VcfRecord, Vec<WindowCoverage>)>,
    /// Released by the keeper, waiting to be prepared and handed over.
    kept: Vec<KeptRecord<Vec<WindowCoverage>>>,
    batching: ReleaseBatching<'a>,
    prepare: &'a Prepare,
    hand_over: &'a mut HandOver,
}

impl<'a, Prepare, HandOver, P, E> RecordRelease<'a, Prepare, HandOver>
where
    Prepare: Fn(VcfRecord, &[WindowCoverage], RecordFragments) -> Result<P, E> + Sync,
    HandOver: FnMut(P, &[WindowCoverage]) -> Result<(), E>,
    P: Send,
    E: std::error::Error + Send + Sync + 'static,
{
    /// A chain whose keeper keeps fragments only if `gathers_fragments`
    /// ([`FragmentKeeper::for_a_run`]).
    pub(crate) fn new(
        gathers_fragments: bool,
        batching: ReleaseBatching<'a>,
        prepare: &'a Prepare,
        hand_over: &'a mut HandOver,
    ) -> Self {
        Self {
            gathering: EdgeDeletionGathering::default(),
            keeper: FragmentKeeper::for_a_run(gathers_fragments),
            gathered: Vec::new(),
            kept: Vec::new(),
            batching,
            prepare,
            hand_over,
        }
    }

    /// **Take one finished record**, handing over whatever it releases.
    ///
    /// # Errors
    ///
    /// The first record `prepare` or `hand_over` refuses, as [`RunError::RecordNotWritten`] at
    /// that record's locus.
    pub(crate) fn accept(
        &mut self,
        record: VcfRecord,
        windows: Vec<WindowCoverage>,
    ) -> Result<(), RunError> {
        match self.batching {
            ReleaseBatching::OneAtATime => {
                for (record, windows) in self.gathering.accept(record, windows) {
                    self.keeper.accept(record, windows, &mut self.kept);
                    Self::hand_over_in_order(self.kept.drain(..), self.prepare, self.hand_over)?;
                }
            }
            ReleaseBatching::Batched {
                pool,
                kept_a_batch,
                prepared_a_batch,
            } => {
                self.gathered.extend(self.gathering.accept(record, windows));
                if self.gathered.len() >= kept_a_batch {
                    let batch = std::mem::take(&mut self.gathered);
                    let (keeper, kept) = (&mut self.keeper, &mut self.kept);
                    pool.run(|| keeper.accept_batch(batch, kept));
                }
                if self.kept.len() >= prepared_a_batch {
                    prepare_and_hand_over(&mut self.kept, pool, self.prepare, self.hand_over)?;
                }
            }
        }
        Ok(())
    }

    /// **Release everything still held and hand it over**, in the order it was released: what
    /// waited to be prepared first, then what the keeper had not taken, then what the gathering
    /// still held. Logs the keeper's counts where it keeps fragments, and returns the gathering's.
    ///
    /// # Errors
    ///
    /// As [`Self::accept`].
    pub(crate) fn finish(mut self) -> Result<EdgeDeletionGatheringCounts, RunError> {
        let mut released = std::mem::take(&mut self.kept);
        let mut gathered = std::mem::take(&mut self.gathered);
        gathered.extend(self.gathering.finish());
        self.keeper.accept_batch(gathered, &mut released);
        self.keeper.finish(&mut released);
        if self.keeper.keeps_fragments() {
            crate::run::fragment_keeper::log_counts(self.keeper.counts());
        }
        match self.batching {
            ReleaseBatching::OneAtATime => {
                Self::hand_over_in_order(released.into_iter(), self.prepare, self.hand_over)?;
            }
            ReleaseBatching::Batched {
                prepared_a_batch, ..
            } => {
                let mut released = released.into_iter();
                loop {
                    let batch: Vec<_> = released.by_ref().take(prepared_a_batch).collect();
                    if batch.is_empty() {
                        break;
                    }
                    let loci: Vec<_> = batch.iter().map(|(record, ..)| record.region()).collect();
                    let prepared = prepare_on_the_pool(batch, self.prepare);
                    for (locus, prepared) in loci.into_iter().zip(prepared) {
                        prepared
                            .and_then(|(ready, windows)| (self.hand_over)(ready, &windows))
                            .map_err(|source| RunError::RecordNotWritten {
                                locus,
                                source: Box::new(source),
                            })?;
                    }
                }
            }
        }
        Ok(self.gathering.counts())
    }

    /// Prepare and hand over each of `records` on this thread, in order.
    fn hand_over_in_order(
        records: impl Iterator<Item = KeptRecord<Vec<WindowCoverage>>>,
        prepare: &Prepare,
        hand_over: &mut HandOver,
    ) -> Result<(), RunError> {
        for (record, windows, fragments) in records {
            let locus = record.region();
            prepare(record, &windows, fragments)
                .and_then(|ready| hand_over(ready, &windows))
                .map_err(|source| RunError::RecordNotWritten {
                    locus,
                    source: Box::new(source),
                })?;
        }
        Ok(())
    }
}

/// The merge's cache over `sources`, telling `prefetch` where every cover begins when there is
/// one. **The prefetch moves into the hook**, so it stops when the calling pass drops the cache.
/// With `measured_over`, the cache measures window coverage only over records overlapping it.
/// `duplicated` is each sample's duplicated segments, or empty.
fn cache_over<'a>(
    sources: Vec<PspSummarySource<'a>>,
    reference: Box<dyn MergeReference + Send + Sync>,
    prefetch: Option<PspPrefetch>,
    measured_over: Option<&GenomeRegions>,
    duplicated: &[Arc<DuplicatedSegments>],
) -> ObservationCache<PspSummarySource<'a>> {
    let cache = ObservationCache::over(sources, reference).leaving_out(duplicated);
    let cache = match measured_over {
        Some(ground) => cache.measuring_coverage_only_over(ground),
        None => cache,
    };
    match prefetch {
        Some(prefetch) => cache.telling_each_cover_to(Box::new(move |at| prefetch.merge_is_at(at))),
        None => cache,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
    use crate::calling::inference::summarise_condition::SummariseConditionLoop;
    use crate::calling::likelihood::ssr_emission::StutterSubstitutionEmission;
    use crate::calling::parameters_file::DeclaredInbreeding;
    use crate::locus_generation::{SampleLocusObservations, SequenceObservation};
    use crate::psp::writer::tests_support::a_header;
    use crate::psp::writer::tests_support::a_record;
    use crate::psp::{PspWriter, ReadGroupIdentity};
    use crate::read::input::test_fixtures::{fixture_reference, fixture_reference_from_its_index};
    use crate::region_typing::segment_criteria::MinCopies;
    use crate::region_typing::{GenomeRegions, RegionKind, TypedRegion};
    use crate::regions::{ContigBounds, Region};
    use crate::run::RepeatGround;
    use crate::run::test_fixtures::{
        build_segmentation_under, catalog_header, catalog_header_built_on,
    };
    use crate::types::{ContigId, GenomeRegion, Ploidy, Position};
    use tempfile::TempDir;

    /// The two contigs every fixture here shares — the same table
    /// [`fixture_reference_from_its_index`] builds, so a psp written over these and a run
    /// opened over that reference agree by construction and a test that wants them to disagree
    /// has to say so.
    fn fixture_contigs() -> Vec<ContigIdentity> {
        crate::read::input::test_fixtures::FIXTURE_CONTIGS
            .iter()
            .map(|(name, length)| ContigIdentity {
                name: (*name).to_string(),
                length: *length as u64,
                md5: None,
            })
            .collect()
    }

    fn bounds() -> Vec<ContigBounds<'static>> {
        crate::read::input::test_fixtures::FIXTURE_CONTIGS
            .iter()
            .map(|(name, length)| ContigBounds {
                name,
                length: *length as u32,
            })
            .collect()
    }

    /// One span on each contig, or a narrower one when `narrow` — the two grounds a
    /// disagreeing cohort is built from.
    fn ground(narrow: bool) -> GenomeRegions {
        let end = if narrow { 40 } else { 80 };
        GenomeRegions::from_normalized_spans(
            vec![
                Region {
                    chrom_id: 0,
                    start: 10,
                    end,
                },
                Region {
                    chrom_id: 1,
                    start: 10,
                    end: 150,
                },
            ],
            &bounds(),
        )
        .expect("the fixture's spans are normalized")
    }

    /// A run over `ground`, cut into one segment per contig, under the fixture catalog.
    fn a_segmentation(over: GenomeRegions) -> Arc<Segmentation> {
        a_segmentation_under(over, catalog_header())
    }

    /// The same, with the catalog named — for the tests that are about the catalog's identity
    /// or that need it to agree with a reference whose digests are real.
    fn a_segmentation_under(
        over: GenomeRegions,
        catalog: crate::repeat_catalog::RepeatCatalogHeader,
    ) -> Arc<Segmentation> {
        build_segmentation_under(
            vec![
                TypedRegion {
                    region: GenomeRegion {
                        contig: ContigId(0),
                        start: Position(10),
                        end: Position(40),
                    },
                    kind: RegionKind::Generic,
                },
                TypedRegion {
                    region: GenomeRegion {
                        contig: ContigId(1),
                        start: Position(10),
                        end: Position(150),
                    },
                    kind: RegionKind::Generic,
                },
            ],
            over,
            catalog,
        )
    }

    /// **The way a real run scores a locus**: the repeat-tract emission model and the genotype
    /// prior this caller ships, so a test here calls what a run would rather than a stub that
    /// would pass whatever the wiring did to the evidence. The same fixture `callers.rs` names.
    fn the_shipped_genotyper()
    -> SummariseConditionLoop<StutterSubstitutionEmission, MarginalizedDirichletPrior> {
        SummariseConditionLoop::new(StutterSubstitutionEmission, MarginalizedDirichletPrior)
    }

    /// One record showing something other than the reference at `start`, with enough support to
    /// clear the keep rule's floor of two reads.
    fn a_variant_at(start: u64) -> SampleLocusObservations {
        let mut record = a_record(0, start, 1);
        // `a_record` gives the observation the reference's own bases; one different base is
        // what makes it evidence of anything.
        record.observations[0].bases = Box::from(&b"T"[..]);
        record.reference_bases = Box::from(&b"A"[..]);
        record
    }

    /// One sample's psp: the fixture contig table, the run's own segmentation inputs, and no
    /// records at all — **E1 decodes no block, so an empty file exercises everything it does.**
    fn a_psp(
        dir: &TempDir,
        sample: &str,
        segmentation: &Segmentation,
        edit: impl FnOnce(&mut Header),
    ) -> PathBuf {
        let mut header = a_header(1_000);
        header.sample = sample.to_string();
        header.contigs = fixture_contigs();
        header.segmentation_inputs = segmentation.inputs().clone();
        // **Each sample's lanes are named after it**, because an `@RG ID` is unique across the
        // whole cohort (the owner's ruling of 2026-09-04) and every psp here is a *different*
        // sample. The shared header fixture names them all alike, which is one sample's shape,
        // not a cohort's.
        for lane in &mut header.read_groups {
            lane.id = format!("{sample}-{}", lane.id);
        }
        edit(&mut header);
        // An edit that changed the read groups leaves the recalibration one row a read group.
        if header.base_quality_recalibration.read_groups.len() != header.read_groups.len() {
            header.base_quality_recalibration =
                crate::psp::RecalibrationRecord::stated_for_tests(header.read_groups.len());
        }
        let path = dir.path().join(format!("{sample}.psp"));
        let writer = PspWriter::create(&path, header).expect("the header writes");
        let _ = writer.finish(b"").expect("the file seals");
        path
    }

    /// The same, holding `records`.
    fn a_psp_holding(
        dir: &TempDir,
        sample: &str,
        segmentation: &Segmentation,
        records: &[SampleLocusObservations],
    ) -> PathBuf {
        let mut header = a_header(1_000);
        header.sample = sample.to_string();
        header.contigs = fixture_contigs();
        header.segmentation_inputs = segmentation.inputs().clone();
        // Named after the sample, for the reason `a_psp` gives: an `@RG ID` is unique across
        // the whole cohort, and each psp here is a different sample.
        for lane in &mut header.read_groups {
            lane.id = format!("{sample}-{}", lane.id);
        }
        let path = dir.path().join(format!("{sample}.psp"));
        let mut writer = PspWriter::create(&path, header).expect("the header writes");
        for record in records {
            writer.push(record).expect("the fixtures are in order");
        }
        let _ = writer.finish(b"").expect("the file seals");
        path
    }

    /// The ordinary two-sample cohort, agreeing about everything.
    fn a_cohort() -> (TempDir, Arc<Segmentation>, Vec<PathBuf>) {
        a_cohort_whose_second_file(|_| {})
    }

    /// The same cohort with `edit` applied to the **second** file's header.
    ///
    /// **Second and not first, and that is the point of the helper.** A refusal provoked on a
    /// one-file cohort, or on the first file of two, cannot tell a loop over every psp from one
    /// that checks the first and stops — and a mistake confined to a later file (one accession
    /// re-walked against another build) is the ordinary shape of the fault at 63 samples or at
    /// 3,000. Measured: with every per-file refusal pinned on a one-file cohort, a mutant that
    /// checked only `psps[0]` passed all 490 tests of `run`.
    fn a_cohort_whose_second_file(
        edit: impl FnOnce(&mut Header),
    ) -> (TempDir, Arc<Segmentation>, Vec<PathBuf>) {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, |_| {}),
            a_psp(&dir, "beta", &segmentation, edit),
        ];
        (dir, segmentation, paths)
    }

    /// Parameters assembled for exactly the cohort a table describes.
    fn parameters_for(read_groups: &ReadGroups) -> RunParameters {
        RunParameters::of_defaults(
            read_groups,
            Ploidy::try_new(2).expect("a diploid"),
            &DeclaredInbreeding::nothing_said(),
        )
    }

    fn open_the_caller(
        cohort: OpenPspCohort,
        reference: &OpenReference,
        segmentation: Segmentation,
        parameters: RunParameters,
    ) -> Result<PspVariantCaller, RunError> {
        open_the_caller_merging(
            cohort,
            reference,
            segmentation,
            parameters,
            MergeParameters::DEFAULT,
        )
    }

    /// The same, under the given merge parameters rather than the shipped ones.
    fn open_the_caller_merging(
        cohort: OpenPspCohort,
        reference: &OpenReference,
        segmentation: Segmentation,
        parameters: RunParameters,
        merge_parameters: MergeParameters,
    ) -> Result<PspVariantCaller, RunError> {
        open_the_caller_merging_under(
            cohort,
            reference,
            segmentation,
            parameters,
            merge_parameters,
            RunnableCallingLoopConfig::default(),
        )
    }

    /// The same, under the given calling-loop settings too.
    fn open_the_caller_merging_under(
        cohort: OpenPspCohort,
        reference: &OpenReference,
        segmentation: Segmentation,
        parameters: RunParameters,
        merge_parameters: MergeParameters,
        calling_loop: RunnableCallingLoopConfig,
    ) -> Result<PspVariantCaller, RunError> {
        PspVariantCaller::open(
            cohort,
            StoredCohortInputs {
                reference,
                reference_with_checksums: reference.info(),
            },
            segmentation,
            parameters,
            calling_loop,
            CandidateSelectionConfig::default(),
            merge_parameters,
        )
    }

    /// **The frequency loop at every locus**, for the tests below whose two samples' three
    /// reads at a variant carry almost no information (each read favours the alternative
    /// homozygote over the reference one by about 1.5 times). The exact posterior rightly calls
    /// such a site homozygous reference in both samples, so it writes no record; the loop calls
    /// it variant through its echo. These tests are about what a written record carries, not
    /// about whether it is called, so they need the records the loop writes.
    fn the_loop_at_every_locus() -> RunnableCallingLoopConfig {
        crate::calling::inference::CallingLoopConfig {
            exact_posterior_at_two_allele_sites: false,
            minor_alleles_together_at_multi_allele_sites: false,
            ..crate::calling::inference::CallingLoopConfig::DEFAULT
        }
        .validate()
        .expect("the shipped settings with the loop everywhere")
    }

    // -----------------------------------------------------------------
    // What the headers settle (spec §6.2's cohort checks)
    // -----------------------------------------------------------------

    /// **The run's ground comes out of the files** (spec §5.3), and the run-wide read-group
    /// numbering out of their tables.
    #[test]
    fn a_cohort_of_agreeing_psps_opens_and_says_what_it_is() {
        let (_dir, segmentation, paths) = a_cohort();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");

        assert_eq!(cohort.sample_count(), 2);
        assert_eq!(
            cohort.sample_names().collect::<Vec<_>>(),
            vec!["alpha", "beta"],
            "the run's sample order is the order the paths were given",
        );
        assert_eq!(
            cohort.analysed_regions(),
            &segmentation.inputs().analysed_regions,
            "the ground is read out of the headers, not asked for",
        );
        assert_eq!(cohort.paths(), paths.as_slice());
    }

    /// **Every psp numbers its read groups from zero, so the run must renumber them.** Both
    /// files here carry the same two walk-local numbers; a run that did not renumber would put
    /// beta's reads under alpha's calibration.
    #[test]
    fn the_read_group_tables_merge_into_one_run_wide_numbering() {
        let (_dir, _segmentation, paths) = a_cohort();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");

        assert_eq!(cohort.read_groups().len(), 4, "two read groups a sample");
        assert_eq!(
            cohort.read_group_remap(0),
            Some([ReadGroupId(0), ReadGroupId(1)].as_slice()),
            "the first file's groups keep their numbers",
        );
        assert_eq!(
            cohort.read_group_remap(1),
            Some([ReadGroupId(2), ReadGroupId(3)].as_slice()),
            "the second file's start where the first's ended, which is what renumbering means",
        );

        // **Which entry got which number, not only how many.** Both of a sample's groups carry
        // the same sample name, so a merge that walked a file's table backwards would still
        // hand back `[0, 1]` — and every observation would then land on the wrong read group's
        // calibration with nothing failing.
        let ids: Vec<&str> = cohort
            .read_groups()
            .iter()
            .map(|(_, group)| &*group.id)
            .collect();
        assert_eq!(
            ids,
            vec![
                "alpha-SRR7279481",
                "alpha-SRR7279481.L2",
                "beta-SRR7279481",
                "beta-SRR7279481.L2"
            ],
            "first file first, header order within a file — `build_read_groups`' own rule",
        );
        assert_eq!(
            &*cohort
                .read_groups()
                .get(cohort.read_group_remap(1).expect("the second sample")[1])
                .library
                .value,
            "tomato-pe-2",
            "the remap's entry `i` is the run number of that file's walk-local group `i`",
        );

        let per_sample = cohort.read_groups().read_groups_per_sample();
        assert_eq!(per_sample.len(), 2);
        assert_eq!(&*per_sample[0].sample, "alpha");
        assert_eq!(&*per_sample[1].sample, "beta");
        for (id, group) in cohort.read_groups().iter() {
            let sample = if id.get() < 2 { "alpha" } else { "beta" };
            assert_eq!(&*group.sample, sample, "read group {id:?}");
        }
    }

    /// **The maximum, not the first file's**: the files are written by separate invocations,
    /// which may have been given different caps, and a cohort reader must size for the widest.
    #[test]
    fn the_reach_ceiling_is_the_widest_any_file_declares() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, |header| {
                header.observation_reach_ceiling_bp = Bp(300);
            }),
            a_psp(&dir, "beta", &segmentation, |header| {
                header.observation_reach_ceiling_bp = Bp(1_200);
            }),
        ];
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        assert_eq!(cohort.observation_reach_ceiling(), Bp(1_200));
    }

    #[test]
    fn a_run_given_no_psps_is_refused() {
        assert!(matches!(OpenPspCohort::open(&[]), Err(RunError::NoPsps)));
    }

    /// **An interrupted walk is refused as interrupted, not read as a short sample** (spec §9).
    /// The file has no name to be reported under — the sample lives in the header, which comes
    /// after the footer that is missing — so the refusal names the path.
    #[test]
    fn a_psp_whose_walk_was_interrupted_is_refused_naming_the_file() {
        let (_dir, _segmentation, paths) = a_cohort();
        let whole = std::fs::read(&paths[1]).expect("the file reads");
        std::fs::write(&paths[1], &whole[..whole.len() - 8]).expect("the truncated copy writes");

        let refused = OpenPspCohort::open(&paths).expect_err("a file with no footer is refused");
        let RunError::PspNotRead { path, source } = refused else {
            panic!("a file that will not read must name itself: {refused:?}");
        };
        assert_eq!(path, paths[1]);
        assert!(
            source.to_string().contains("the writer did not finish"),
            "the cause tells an interrupted walk from a damaged file: {source}",
        );
    }

    /// **A cohort holds each individual once** — two files for one sample would weight every
    /// allele frequency by it.
    #[test]
    fn two_psps_naming_one_sample_are_refused_naming_both_files() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let first = a_psp(&dir, "alpha", &segmentation, |_| {});
        let again = dir.path().join("alpha-again.psp");
        std::fs::copy(&first, &again).expect("the second copy writes");
        let paths = vec![first.clone(), again.clone()];

        let refused = OpenPspCohort::open(&paths).expect_err("one individual, two files");
        let RunError::SampleAppearsTwice {
            sample,
            first: named_first,
            second,
        } = refused
        else {
            panic!("the duplicate must be named: {refused:?}");
        };
        assert_eq!(sample, "alpha");
        assert_eq!(named_first, first);
        assert_eq!(second, again);
    }

    /// **The one cohort mismatch that would give a wrong answer rather than a missing one.**
    /// A sample has no records over ground it never walked, and that absence reads exactly like
    /// *no variant here*.
    #[test]
    fn two_psps_walked_over_different_ground_are_refused_naming_both_samples() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let wide = a_segmentation(ground(false));
        let narrow = a_segmentation(ground(true));
        let paths = vec![
            a_psp(&dir, "alpha", &wide, |_| {}),
            a_psp(&dir, "beta", &narrow, |_| {}),
        ];

        let refused = OpenPspCohort::open(&paths).expect_err("two grounds, one cohort");
        let RunError::AnalysedRegionsDiffer { left, right } = refused else {
            panic!("both samples must be named: {refused:?}");
        };
        assert_eq!((left.as_str(), right.as_str()), ("alpha", "beta"));
    }

    /// **A cohort walked under different repeat-tract criteria is refused, and the refusal names
    /// the field** (`psp_census_pair.md` §6).
    ///
    /// **Why it is not pedantry:** the criteria decide where a segment ends, so a stretch that is
    /// one repeat-tract locus in the first sample is ordinary sequence in the second. The two
    /// files then hold records about different places, and everything downstream — a parameters
    /// fit rebuilding a selection over them, a calling run scoring them together — compares
    /// evidence that was never gathered the same way. **The opener compared the analysed regions
    /// and nothing else** until this; a calling run's own check against its segmentation
    /// (`PspVariantCaller::open`) caught the pair, but only for a command that has a segmentation
    /// of its own to compare against.
    ///
    /// **The disagreement is put on the second file**, so a check that examined only the first
    /// psp would find nothing, return `Ok`, and fail this test at its `expect_err`.
    #[test]
    fn two_psps_walked_under_different_repeat_criteria_are_refused_naming_the_field() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let mine = a_segmentation(ground(false));
        let mut other_criteria = mine.inputs().clone();
        // A tract of five copies is a repeat tract to one walk and ordinary sequence to the
        // other, which is the difference that matters and the plan's own example.
        crate::psp::segmentation_section::sorting_of(&mut other_criteria)
            .repeat_tract_criteria
            .classification
            .min_copies = MinCopies::uniform(5);
        let paths = vec![
            a_psp(&dir, "alpha", &mine, |_| {}),
            a_psp(&dir, "beta", &mine, |header| {
                header.segmentation_inputs = other_criteria;
            }),
        ];

        let refused = OpenPspCohort::open(&paths).expect_err("two typings, one cohort");
        let RunError::CohortWalkedUnderDifferentSettings { left, right, field } = refused else {
            panic!("both samples and the field must be named: {refused:?}");
        };
        assert_eq!((left.as_str(), right.as_str()), ("alpha", "beta"));
        assert_eq!(field, "set of repeat-tract criteria");
    }

    /// **A cohort mixing psps written with and without `--call-satellites` is refused**, naming
    /// the setting (`command_line.md` §4.4.1): one sample's satellites hold generic loci and the
    /// other's hold none, so the two do not describe the same loci. Everything else about the two
    /// walks agrees, so only the setting can be what is named.
    #[test]
    fn two_psps_written_under_different_settings_for_repeat_ground_are_refused() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let mine = a_segmentation(ground(false));
        let mut calling_satellites = mine.inputs().clone();
        let RepeatGround::StrPaths(sorting) = calling_satellites.repeat_ground.clone() else {
            panic!("the fixture walks under the default setting");
        };
        calling_satellites.repeat_ground = RepeatGround::CallSatellites(sorting);
        let paths = vec![
            a_psp(&dir, "alpha", &mine, |_| {}),
            a_psp(&dir, "beta", &mine, |header| {
                header.segmentation_inputs = calling_satellites;
            }),
        ];

        let refused = OpenPspCohort::open(&paths).expect_err("two settings, one cohort");
        let RunError::CohortWalkedUnderDifferentSettings { left, right, field } = refused else {
            panic!("both samples and the field must be named: {refused:?}");
        };
        assert_eq!((left.as_str(), right.as_str()), ("alpha", "beta"));
        assert_eq!(field, "setting for repeat ground");
    }

    /// **A cohort walked against different catalogs is refused too**, and the catalog is what the
    /// refusal names. Which field is named when two of them differ is
    /// [`SegmentationInputs::first_difference`]'s order, and its own tests are where that order
    /// is pinned.
    #[test]
    fn two_psps_walked_against_different_catalogs_are_refused_naming_the_catalog() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let mine = a_segmentation(ground(false));
        let other = a_segmentation_under(ground(false), catalog_header_built_on([9; 16]));
        let paths = vec![
            a_psp(&dir, "alpha", &mine, |_| {}),
            a_psp(&dir, "beta", &other, |_| {}),
        ];

        let refused = OpenPspCohort::open(&paths).expect_err("two catalogs, one cohort");
        let RunError::CohortWalkedUnderDifferentSettings { left, right, field } = refused else {
            panic!("both samples and the field must be named: {refused:?}");
        };
        assert_eq!((left.as_str(), right.as_str()), ("alpha", "beta"));
        assert_eq!(field, "repeat catalog");
    }

    /// **Two files disagreeing about both the ground and the catalog are refused about the
    /// catalog**, which is the one a person has to fix first: under a different catalog the two
    /// files are not even about the same assembly, so *these were walked over different ground*
    /// would be a true sentence about the wrong problem.
    ///
    /// The precedence comes from [`SegmentationInputs::first_difference`], and this is the
    /// opener's own copy of that contract — the two refusals it routes between are different
    /// error variants, so which one comes out is this function's behaviour and not only that
    /// one's.
    #[test]
    fn two_psps_disagreeing_about_the_ground_and_the_catalog_are_refused_about_the_catalog() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let mine = a_segmentation(ground(false));
        let narrower_and_another_catalog =
            a_segmentation_under(ground(true), catalog_header_built_on([9; 16]));
        let paths = vec![
            a_psp(&dir, "alpha", &mine, |_| {}),
            a_psp(&dir, "beta", &narrower_and_another_catalog, |_| {}),
        ];

        let refused = OpenPspCohort::open(&paths).expect_err("two grounds and two catalogs");
        let RunError::CohortWalkedUnderDifferentSettings { field, .. } = refused else {
            panic!("the catalog outranks the ground: {refused:?}");
        };
        assert_eq!(field, "repeat catalog");
    }

    /// A table with nothing in it cannot say which group a record's reads came from.
    ///
    /// **Provoked at the function rather than through a file, because no file this store wrote
    /// can carry such a table**: `PspWriter::create` refuses the header outright — *"is empty;
    /// a sample's reads come from at least one read group"*. The check stands for a file
    /// written by something that is not this store, and this is how a check whose input this
    /// build cannot produce is still pinned.
    #[test]
    fn a_table_naming_no_read_groups_cannot_be_renumbered() {
        let mut header = a_header(1_000);
        header.sample = "alpha".to_string();
        header.read_groups.clear();

        let refused = refuse_a_table_that_cannot_be_renumbered(&header)
            .expect_err("an empty table cannot be merged");
        let RunError::PspReadGroupsCannotBeMerged { sample, problem } = refused else {
            panic!("the sample must be named: {refused:?}");
        };
        assert_eq!(sample, "alpha");
        assert!(problem.contains("no read groups"), "{problem}");
    }

    /// **A sample whose table names one `@RG ID` twice is refused** — spec §6.2's second
    /// clause, and the owner's ruling of 2026-09-04.
    ///
    /// **⚠ Nothing in the merge needs the ids to differ.** A psp identifies a read group by its
    /// walk-local number, which is the entry's position, so these two lanes would stay apart on
    /// their own and the format's own validator declares the file well-formed. It is refused
    /// because it is a mistake rather than a shape anyone means — a walked run refuses it before
    /// writing anything, so a psp that carries one was written by an older build or from files
    /// walked twice into a sample.
    #[test]
    fn a_sample_whose_table_names_one_read_group_id_twice_is_refused() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let paths = vec![a_psp(&dir, "alpha", &segmentation, |header| {
            header.read_groups = vec![
                ReadGroupIdentity {
                    id: "L1".to_string(),
                    library: "lib-a".to_string(),
                    walk_local_id: ReadGroupId(0),
                },
                ReadGroupIdentity {
                    id: "L1".to_string(),
                    library: "lib-b".to_string(),
                    walk_local_id: ReadGroupId(1),
                },
            ];
        })];

        let refused = OpenPspCohort::open(&paths).expect_err("one sample, one id, twice");
        let RunError::PspReadGroupsCannotBeMerged { sample, problem } = refused else {
            panic!("the sample must be named: {refused:?}");
        };
        assert_eq!(sample, "alpha");
        assert!(problem.contains("'L1'"), "the id is named: {problem}");
    }

    /// **Two *different* stored samples naming one `@RG ID` are refused too** — the owner's
    /// ruling of 2026-09-04, widened to the whole cohort the same day.
    ///
    /// Nothing merges when the collision is across samples: identity in the run is the sample
    /// together with the id, and a psp's own read groups are identified by their walk-local
    /// number besides. It is refused because a run whose lanes cannot be told apart by the name
    /// they carry is one whose provenance nobody can follow afterwards — and because a walked
    /// cohort is refused for exactly this, so a stored cohort that accepted it would let psp
    /// mode call what direct mode turns down.
    #[test]
    fn two_stored_samples_naming_one_read_group_id_are_refused() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let one_lane = |id: &'static str| {
            move |header: &mut Header| {
                header.read_groups = vec![ReadGroupIdentity {
                    id: id.to_string(),
                    library: format!("lib-{id}"),
                    walk_local_id: ReadGroupId(0),
                }];
            }
        };
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, one_lane("L1")),
            a_psp(&dir, "beta", &segmentation, one_lane("L1")),
        ];

        let refused = OpenPspCohort::open(&paths).expect_err("two samples, one id");
        let RunError::PspReadGroupsCannotBeMerged { sample, problem } = refused else {
            panic!("the sample must be named: {refused:?}");
        };
        assert_eq!(sample, "beta", "the sample the collision was found at");
        assert!(
            problem.contains("'L1'") && problem.contains("alpha"),
            "the id and the other sample are both named: {problem}"
        );
    }

    /// **And two samples with distinct ids are a cohort**, which is the ordinary case the
    /// refusal above must not touch.
    #[test]
    fn two_stored_samples_with_distinct_read_group_ids_call() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let one_lane = |id: &'static str| {
            move |header: &mut Header| {
                header.read_groups = vec![ReadGroupIdentity {
                    id: id.to_string(),
                    library: format!("lib-{id}"),
                    walk_local_id: ReadGroupId(0),
                }];
            }
        };
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, one_lane("L1")),
            a_psp(&dir, "beta", &segmentation, one_lane("L2")),
        ];

        let cohort = OpenPspCohort::open(&paths).expect("distinct ids are an ordinary cohort");
        assert_eq!(cohort.read_groups().len(), 2);
    }

    /// **And two lanes with different ids are a cohort**, which is what a sample sequenced
    /// across several files looks like once its files name their read groups apart.
    #[test]
    fn a_sample_walked_across_two_files_with_distinct_read_group_ids_calls() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let paths = vec![a_psp(&dir, "alpha", &segmentation, |header| {
            header.read_groups = vec![
                ReadGroupIdentity {
                    id: "L1".to_string(),
                    library: "lib-a".to_string(),
                    walk_local_id: ReadGroupId(0),
                },
                ReadGroupIdentity {
                    id: "L2".to_string(),
                    library: "lib-b".to_string(),
                    walk_local_id: ReadGroupId(1),
                },
            ];
        })];

        let cohort = OpenPspCohort::open(&paths).expect("two lanes of one sample are a cohort");
        assert_eq!(cohort.read_groups().len(), 2);
        let libraries: Vec<&str> = cohort
            .read_groups()
            .iter()
            .map(|(_, group)| &*group.library.value)
            .collect();
        assert_eq!(
            libraries,
            vec!["lib-a", "lib-b"],
            "the two lanes stay apart, which is what the walk-local number keeps",
        );
    }

    /// **One sample is a cohort**, and it is the end of the range this caller commits to.
    #[test]
    fn a_cohort_of_one_sample_opens_and_calls() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let paths = vec![a_psp(&dir, "alpha", &segmentation, |_| {})];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("one file is a cohort");
        assert_eq!(cohort.sample_count(), 1);
        let parameters = parameters_for(cohort.read_groups());

        let caller = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect("one sample matches the run");
        assert_eq!(caller.sample_names().collect::<Vec<_>>(), vec!["alpha"]);
    }

    /// **The refusal spec §7.1a asks for by name**, and it has to fire before the first file is
    /// opened: a cohort of thousands otherwise meets the operating system's limit part-way
    /// through and blames whichever psp happened to be next.
    ///
    /// **Split from the syscall so the message has a reader.** The limit a machine reports is
    /// far above any cohort a test can build.
    #[test]
    fn a_cohort_this_process_could_not_hold_open_is_refused_naming_the_limit() {
        let refused = refuse_if_more_descriptors_are_needed_than_allowed_for_psps(3_000, Some(256))
            .expect_err("3,000 psps do not fit in 256 descriptors");
        let RunError::NotEnoughFileDescriptorsForPsps {
            samples,
            allowance,
            needed,
            limit,
        } = refused
        else {
            panic!("the limit and the count must be named: {refused:?}");
        };
        assert_eq!((samples, limit), (3_000, 256));
        assert_eq!(
            needed,
            3_000 + allowance,
            "one descriptor a psp, plus what the run needs besides them",
        );
        assert!(
            refuse_if_more_descriptors_are_needed_than_allowed_for_psps(3_000, None).is_ok(),
            "a platform that reports no limit has nothing to refuse against",
        );
        assert!(
            refuse_if_more_descriptors_are_needed_than_allowed_for_psps(64, Some(4_096)).is_ok(),
            "an ordinary cohort is not refused",
        );
    }

    /// **The refusal fires before the first file is opened**, which is the whole of what it
    /// buys — the paths here do not exist, so a run that opened first would come back
    /// [`RunError::PspNotRead`] naming one of them.
    #[test]
    fn the_descriptor_refusal_comes_before_any_psp_is_opened() {
        let paths: Vec<PathBuf> = (0..8)
            .map(|at| PathBuf::from(format!("/nowhere/{at}.psp")))
            .collect();
        let refused = OpenPspCohort::open_within_a_descriptor_limit(&paths, Some(4))
            .expect_err("eight psps do not fit in four descriptors");
        assert!(
            matches!(refused, RunError::NotEnoughFileDescriptorsForPsps { .. }),
            "the descriptors are refused before the paths are touched: {refused:?}",
        );
    }

    /// **The two views of the reference must be one genome**, because every comparison
    /// downstream walks them in step — a run checked against one reference and opened against
    /// another would pair a psp's chromosome with something else's.
    #[test]
    fn a_run_checked_against_another_genome_is_refused() {
        let (_dir, _segmentation, paths) = a_cohort();
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let mut elsewhere = reference.info().clone();
        elsewhere.contigs[1].name = "chrX".to_string();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let parameters = parameters_for(cohort.read_groups());

        let refused = PspVariantCaller::open(
            cohort,
            StoredCohortInputs {
                reference: &reference,
                reference_with_checksums: &elsewhere,
            },
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
            RunnableCallingLoopConfig::default(),
            CandidateSelectionConfig::default(),
            MergeParameters::DEFAULT,
        )
        .expect_err("the two references are not one genome");
        let RunError::ReferenceCheckedAgainstAnotherGenome { difference } = refused else {
            panic!("the difference must be named: {refused:?}");
        };
        assert!(difference.contains("chrX"), "{difference}");
    }

    // -----------------------------------------------------------------
    // What the run checks each file against (spec §6.2's file-against-run checks)
    // -----------------------------------------------------------------

    #[test]
    fn a_checked_cohort_opens_as_a_caller() {
        let (_dir, segmentation, paths) = a_cohort();
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let parameters = parameters_for(cohort.read_groups());
        let over = a_segmentation(ground(false));

        let caller = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(over).expect("one handle"),
            parameters,
        )
        .expect("the cohort matches the run");

        assert_eq!(caller.sample_count(), 2);
        assert_eq!(
            caller.sample_names().collect::<Vec<_>>(),
            vec!["alpha", "beta"]
        );
        assert_eq!(
            caller.segmentation().inputs(),
            segmentation.inputs(),
            "the run loops over the segmentation it was handed",
        );
    }

    /// **A run over part of what the files cover opens** (`call-from-psps --regions`), and one
    /// reaching outside it is refused naming the sample — the caller's own check, behind the
    /// command's.
    #[test]
    fn a_run_over_part_of_the_files_opens_and_one_reaching_outside_is_refused() {
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let dir = tempfile::tempdir().expect("a temporary directory");
        let narrow = a_segmentation(ground(true));
        let paths = vec![
            a_psp(&dir, "alpha", &narrow, |_| {}),
            a_psp(&dir, "beta", &narrow, |_| {}),
        ];

        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let parameters = parameters_for(cohort.read_groups());
        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect_err("the run reaches past what the files cover");
        assert!(
            matches!(&refused, RunError::RegionsOutsideThePsp { sample, .. } if sample == "alpha"),
            "got {refused:?}"
        );

        let (_dir, _, wide_paths) = a_cohort();
        let cohort = OpenPspCohort::open(&wide_paths).expect("the two files agree");
        let parameters = parameters_for(cohort.read_groups());
        open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(true))).expect("one handle"),
            parameters,
        )
        .expect("a run over part of what the files cover opens");
    }

    /// **The independence the calling loop rests on is what this protects.** Under a different
    /// catalog a stored repeat-tract observation can straddle a calling segment's edge, and
    /// *no observation crosses a segment's edge* stops being true.
    ///
    /// **Both files carry the other catalog, where this test used to give it to the second
    /// alone.** Since `psp_census_pair.md` §6 the opener refuses a cohort whose files disagree
    /// with *each other*, so a cohort that reaches the caller at all already agrees — which is
    /// what makes this check the one it is, a comparison of the files against **the run**. That
    /// a per-file check reaches every file and not only the first is still pinned, by
    /// `a_psp_written_against_another_contig_table_is_refused_naming_the_contig`, whose subject
    /// is the contig table and is not part of the settings the opener now forces equal.
    #[test]
    fn a_cohort_walked_under_another_catalog_than_the_runs_is_refused_naming_the_field() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let theirs = a_segmentation_under(ground(false), catalog_header_built_on([9; 16]));
        let paths = vec![
            a_psp(&dir, "alpha", &theirs, |_| {}),
            a_psp(&dir, "beta", &theirs, |_| {}),
        ];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree with each other");
        let parameters = parameters_for(cohort.read_groups());

        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect_err("the catalog differs from the run's");
        let RunError::SegmentationInputsDiffer { sample, field } = refused else {
            panic!("the field must be named: {refused:?}");
        };
        assert_eq!((sample.as_str(), field), ("alpha", "repeat catalog"));
    }

    /// **Every record is written against the contig table its header carries**, in that order,
    /// so a file whose table is not the run's puts every observation on the wrong chromosome.
    #[test]
    fn a_psp_written_against_another_contig_table_is_refused_naming_the_contig() {
        for (what, edit, expected) in [
            (
                "a contig count",
                // **Appended rather than removed**: the header's own consistency check refuses
                // analysed regions that index a contig the file does not declare, so a shorter
                // table cannot be written beside this ground.
                Box::new(|header: &mut Header| {
                    header.contigs.push(ContigIdentity {
                        name: "chr3".to_string(),
                        length: 300,
                        md5: None,
                    });
                }) as Box<dyn FnOnce(&mut Header)>,
                "describes 3 contigs",
            ),
            (
                "a contig name",
                Box::new(|header: &mut Header| {
                    header.contigs[1].name = "chrX".to_string();
                }),
                "contig 1 is 'chrX'",
            ),
            (
                "a contig length",
                Box::new(|header: &mut Header| {
                    header.contigs[1].length = 999;
                }),
                "is 999 bases in the psp",
            ),
        ] {
            let (_dir, _segmentation, paths) = a_cohort_whose_second_file(edit);
            let (_reference_dir, reference) = fixture_reference_from_its_index();
            let cohort = OpenPspCohort::open(&paths).expect("the two files agree about the ground");
            let parameters = parameters_for(cohort.read_groups());

            let refused = open_the_caller(
                cohort,
                &reference,
                Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
                parameters,
            )
            .expect_err("the contig table differs");
            let RunError::PspAgainstAnotherReference { sample, difference } = refused else {
                panic!("{what}: the difference must be named: {refused:?}");
            };
            assert_eq!(sample, "beta", "{what}: the check reaches the second file");
            assert!(difference.contains(expected), "{what}: {difference}");
        }
    }

    /// **An absent digest is a check that could not be made, not one that passed**, so the
    /// comparison happens only where both sides carry one — which needs the reference read
    /// from its FASTA rather than from its index.
    #[test]
    fn a_psp_written_against_other_bases_is_refused_naming_the_checksum() {
        let (_reference_dir, reference) = fixture_reference(true);
        let real = reference.info().contigs[1]
            .md5
            .expect("the fasta arm carries digests");
        // The catalog has to claim this reference, or the catalog check refuses first.
        let catalog = catalog_header_built_on(reference.info().md5.expect("a whole-genome digest"));
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation_under(ground(false), catalog.clone());
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, |header| {
                header.reference.md5 = reference.info().md5;
                header.contigs[0].md5 = reference.info().contigs[0].md5;
                header.contigs[1].md5 = reference.info().contigs[1].md5;
            }),
            // The assembly digest agrees, so the per-contig comparison is what has to catch
            // this — which is the case that arises when two builds share a whole-genome
            // digest's worth of ground and differ inside one chromosome.
            a_psp(&dir, "beta", &segmentation, |header| {
                header.reference.md5 = reference.info().md5;
                header.contigs[0].md5 = reference.info().contigs[0].md5;
                header.contigs[1].md5 = Some([0xab; 16]);
            }),
        ];
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree about the ground");
        let parameters = parameters_for(cohort.read_groups());

        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation_under(ground(false), catalog)).expect("one handle"),
            parameters,
        )
        .expect_err("the bases differ");
        let RunError::PspAgainstAnotherReference { sample, difference } = refused else {
            panic!("the checksum must be named: {refused:?}");
        };
        assert_eq!(sample, "beta", "the check reaches the second file");
        assert!(
            difference.contains("has checksum")
                && difference.contains(&crate::reference_info::format_md5_hex(real)),
            "the refusal names both checksums: {difference}",
        );
    }

    /// **The header's `reference` field is what this check exists for**, and it is the one
    /// comparison that is exact: a whole-assembly digest either matches or it does not, where
    /// contig names and lengths agree across builds of one assembly.
    #[test]
    fn a_psp_walked_against_another_assembly_is_refused_naming_both_digests() {
        let (_reference_dir, reference) = fixture_reference(true);
        let catalog = catalog_header_built_on(reference.info().md5.expect("a whole-genome digest"));
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation_under(ground(false), catalog.clone());
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, |header| {
                header.reference.md5 = reference.info().md5;
            }),
            a_psp(&dir, "beta", &segmentation, |header| {
                header.reference.md5 = Some([0xcd; 16]);
            }),
        ];
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree about the ground");
        let parameters = parameters_for(cohort.read_groups());

        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation_under(ground(false), catalog)).expect("one handle"),
            parameters,
        )
        .expect_err("the assemblies differ");
        let RunError::PspAgainstAnotherReference { sample, difference } = refused else {
            panic!("the assembly must be named: {refused:?}");
        };
        assert_eq!(sample, "beta");
        assert!(
            difference.contains("walked against the assembly") && difference.contains("cdcdcdcd"),
            "the refusal names the assembly the file was walked against: {difference}",
        );
    }

    /// **Direct mode's own refusal, which psp mode needs for the same reason.** A catalog built
    /// on another build of the assembly puts every repeat tract at the wrong position, and
    /// every segment this run loops over is drawn from it.
    #[test]
    fn a_catalog_built_on_another_reference_is_refused() {
        let (_reference_dir, reference) = fixture_reference(true);
        let dir = tempfile::tempdir().expect("a temporary directory");
        // The fixture catalog claims `[7; 16]`, which is not this reference's digest.
        let segmentation = a_segmentation(ground(false));
        let paths = vec![a_psp(&dir, "alpha", &segmentation, |header| {
            header.reference.md5 = reference.info().md5;
            header.contigs[0].md5 = reference.info().contigs[0].md5;
            header.contigs[1].md5 = reference.info().contigs[1].md5;
        })];
        let cohort = OpenPspCohort::open(&paths).expect("one file agrees with itself");
        let parameters = parameters_for(cohort.read_groups());

        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect_err("the catalog was built on something else");
        assert!(
            matches!(refused, RunError::CatalogIsForAnotherReference { .. }),
            "{refused:?}",
        );
    }

    /// The parameters carry no sample names, so what a run can catch is a count — the same
    /// check direct mode makes, on a table this run built from the headers.
    #[test]
    fn parameters_assembled_for_another_cohort_are_refused() {
        let (_dir, _segmentation, paths) = a_cohort();
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        // Parameters for the first sample alone.
        let one = OpenPspCohort::open(&paths[..1]).expect("one file agrees with itself");
        let parameters = parameters_for(one.read_groups());

        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect_err("the parameters are for one sample and the run has two");
        let RunError::ParametersAreForAnotherCohort {
            counted,
            in_the_parameters,
            in_the_run,
        } = refused
        else {
            panic!("the counts must be named: {refused:?}");
        };
        assert_eq!(counted, "the number of samples");
        assert_eq!((in_the_parameters, in_the_run), (1, 2));
    }

    /// **The cohort calls, through the same body direct mode drives.**
    ///
    /// Both samples show the same two variants, so the merge builds two cohort loci and each is
    /// genotyped where it is built. What this pins is the join — stored records in, VCF records
    /// out, in genome order — not the genotypes, which are the calling loop's own tests' and
    /// which spec §12.3's mode-equivalence oracle compares against direct mode's at F2.
    #[test]
    fn a_cohort_of_stored_samples_calls_and_hands_its_records_over() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        // **The two samples hold different numbers of loci, and that is what makes the
        // per-sample tallies testable.** Two files holding the same records look identical
        // under every permutation of the pairing between spent sources and open files, so a
        // fixture built that way cannot tell a report that names each sample's own counts from
        // one that swaps them.
        let both = vec![a_variant_at(20), a_variant_at(30)];
        let paths = vec![
            a_psp_holding(&dir, "alpha", &segmentation, &both),
            a_psp_holding(&dir, "beta", &segmentation, &both[..1]),
        ];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let parameters = parameters_for(cohort.read_groups());
        let caller = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect("the cohort matches the run");

        let mut handed: Vec<GenomeRegion> = Vec::new();
        let (tallies, stored) = caller
            .call_cohort_handing_each_record_over(
                &the_shipped_genotyper(),
                &mut |record: &VcfRecord, _window_coverage: &[WindowCoverage], _fragments| {
                    handed.push(record.region());
                    Ok::<(), std::io::Error>(())
                },
            )
            .expect("a cohort of two stored samples calls");

        // **What the run drew, per sample, is measured and not copied from the file** — the
        // one per-sample fact psp mode has (owner's ruling, 2026-09-04). Named beside the
        // count, because the count alone is satisfied by a report that gives each sample the
        // other's: alpha stored two loci and beta one, so a swapped pairing reads (1, 2).
        assert_eq!(
            stored
                .per_sample
                .iter()
                .map(|sample| (sample.sample_name.as_str(), sample.read.loci_read))
                .collect::<Vec<_>>(),
            vec![("alpha", 2), ("beta", 1)],
            "each sample's own count, under its own name: {stored:?}",
        );
        for sample in &stored.per_sample {
            assert!(
                sample
                    .read
                    .mean_reads_a_locus()
                    .is_some_and(|depth| depth > 0.0),
                "a file that gave loci gives a depth: {sample:?}",
            );
        }

        assert_eq!(
            tallies.records_written as usize,
            handed.len(),
            "the count and the records handed over are one fact",
        );
        assert_eq!(
            tallies.loci_called(),
            tallies.records_written
                + tallies.loci_called_but_not_written
                + tallies.loci_below_minimum_site_quality,
        );
        assert!(
            tallies.loci_called() >= 2,
            "both variants were built and called: {tallies:?}",
        );
        assert!(
            handed.windows(2).all(|pair| pair[0].start <= pair[1].start),
            "records leave in genome order: {handed:?}",
        );
    }

    /// **A psp whose stored read list disagrees with its read count is refused as damage,
    /// naming the sample, the record and the file, and the run does not panic.**
    ///
    /// Sample alpha's record at 22 has an observation showing three reads and naming none,
    /// while read 7 and read 9 are live there — a file the walk never writes, made here by
    /// handing the writer that record. Beta's deletion over 20–24 chains alpha's two records
    /// into one locus, which is where the cohort merge needs every read named. Until the psp
    /// reader checked the lists it stores, this decoded cleanly and the run aborted on the
    /// merge's release assertion, "carries 3 reads and no chain id".
    #[test]
    fn a_psp_whose_stored_read_list_disagrees_with_its_count_is_refused_not_a_panic() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let showing = |bases: &[u8], ids: &[u64], reads: u32| SequenceObservation {
            bases: Box::from(bases),
            num_obs: reads,
            num_fwd: 0,
            placed_left: 0,
            chain_ids: ids.to_vec(),
            ..a_record(0, 20, 1).observations[0].clone()
        };
        let mut first = a_record(0, 20, 1);
        first.observations = vec![showing(b"T", &[7, 9], 2)];
        let mut damaged = a_record(0, 22, 1);
        damaged.observations = vec![showing(b"T", &[7, 9], 2), showing(b"C", &[], 3)];
        let mut deletion = a_record(0, 20, 5);
        let anchor = deletion.reference_bases[..1].to_vec();
        deletion.observations = vec![showing(&anchor, &[1, 2], 2)];
        let paths = vec![
            a_psp_holding(&dir, "alpha", &segmentation, &[first, damaged]),
            a_psp_holding(&dir, "beta", &segmentation, &[deletion]),
        ];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the two files' headers agree");
        let parameters = parameters_for(cohort.read_groups());
        let caller = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect("the cohort matches the run");

        let refused = caller
            .call_cohort_handing_each_record_over(
                &the_shipped_genotyper(),
                &mut |_: &VcfRecord, _: &[WindowCoverage], _| Ok::<(), std::io::Error>(()),
            )
            .expect_err("a damaged psp is refused");
        let chain = std::iter::successors(
            Some(&refused as &(dyn std::error::Error + 'static)),
            |error| error.source(),
        )
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(": ");
        // **The sample, the record's position and the file's path.** The merge builds a body
        // from bytes its source holds rather than through the reader's walk, so the path comes
        // from the source, which kept it when it opened the file.
        assert!(
            chain.starts_with("sample alpha:") && chain.contains("contig 0 position 22"),
            "names the sample and where: {chain}"
        );
        assert!(
            chain.contains(&paths[0].display().to_string()),
            "names the damaged file: {chain}"
        );
        assert!(
            chain.contains("observation 1 stores a list of 0 reads and shows 3"),
            "names the observation and what disagrees: {chain}"
        );
    }

    /// **A caller over psp files calls by the read-end rule the files record, whatever settings
    /// it is given.** These files record no settings, so they are taken as written under
    /// `one-base` (`run_streaming.md` §6.2), which is not what a process without
    /// `PVC_INDEL_READ_END` set collects its own reads under. Before 2026-12-25 the caller
    /// started from this process's rule, and kept it unless the command set the files' by hand.
    #[test]
    fn the_caller_takes_the_read_end_rule_from_its_files() {
        use crate::read::indel_read_end::IndelReadEndSetting;
        let (_dir, _segmentation, paths) = a_cohort();
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let of_the_files = cohort
            .how_the_files_were_written()
            .expect("prepared alike")
            .read_end_rule;
        assert_eq!(of_the_files, IndelReadEndSetting::OneBaseAtCalling);
        let parameters = parameters_for(cohort.read_groups());
        let caller = open_the_caller_merging_under(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
            MergeParameters::DEFAULT,
            the_loop_at_every_locus(),
        )
        .expect("the cohort matches the run");
        assert_eq!(caller.settings.read_end_rule, of_the_files);

        // Settings built from the default carry this process's rule; the caller keeps the
        // files' and takes the rest.
        let given = CallingSettings {
            min_site_quality: crate::types::Phred::ZERO,
            read_end_rule: IndelReadEndSetting::ReadsOnly,
            ..CallingSettings::default()
        };
        let caller = caller.with_settings(given);
        assert_eq!(caller.settings.read_end_rule, of_the_files);
        assert_eq!(caller.settings.min_site_quality, crate::types::Phred::ZERO);
    }

    /// **Each sample's lowest admitted MAPQ is the one its own psp records**
    /// (`read-filter-min-mapq`), and 0 for a psp that records none, which bounds nothing. The
    /// second file records 7, a value no default has. (Added by the review of the tests of
    /// 2026-12-25: the one test of this compared a walk under the default filter with the
    /// default, 20, so the built-in constant passed for the psp's own value.)
    #[test]
    fn the_lowest_mapq_admitted_is_each_psps_own() {
        let (_dir, _segmentation, paths) = a_cohort_whose_second_file(|header| {
            header.writer.record_parameters([(
                "read-filter-min-mapq".to_owned(),
                ParameterValue::Integer(7),
            )]);
        });
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let lowest: Vec<u8> = cohort
            .misplacement_shapes()
            .iter()
            .map(|shape| shape.lowest_mapq)
            .collect();
        assert_eq!(lowest, [0, 7]);
    }

    /// **A caller is not opened over files whose reads were prepared under different
    /// settings** (`run_streaming.md` §6.2), also by code that did not ask the cohort first:
    /// `pvc call-from-psps` asks before it opens the caller, and a caller opened another way
    /// has only this refusal. The second file records a shift-check reach of 60 bases and the
    /// first one of 500.
    #[test]
    fn a_caller_is_not_opened_over_files_prepared_under_different_settings() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let recording_a_reach_of = |reach: i64| {
            move |header: &mut Header| {
                header.writer.record_parameters([(
                    "read-preparation-shift-check-reach-bp".to_owned(),
                    ParameterValue::Integer(reach),
                )]);
            }
        };
        let paths = vec![
            a_psp(&dir, "alpha", &segmentation, recording_a_reach_of(500)),
            a_psp(&dir, "beta", &segmentation, recording_a_reach_of(60)),
        ];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let cohort = OpenPspCohort::open(&paths).expect("the headers agree on the cohort");
        let parameters = parameters_for(cohort.read_groups());
        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .err()
        .expect("a cohort prepared under two settings");
        assert!(matches!(refused, RunError::ReadPreparation(_)), "{refused}");
        let said = refused.to_string();
        assert!(
            said.contains("read-preparation-shift-check-reach-bp is 500")
                && said.contains("and 60"),
            "{said}"
        );
    }

    /// **A run told its output reads no fragments hands over the records a gathering run does,
    /// each with no fragments; a run told it does hands them over with the reads that link them**
    /// (read phase spec §2.4) — direct mode's
    /// `a_run_that_gathers_no_fragments_hands_over_the_same_records_with_none`, through the
    /// stored files.
    ///
    /// Both samples store the same three reads at their two variants, 20 and 30, so a gathering
    /// run finds a fragment for each read of each sample at both. What the hidden-duplication
    /// filter's spill parks is exactly what is handed over, so this is also what reaches the spill.
    #[test]
    fn a_run_that_gathers_no_fragments_hands_over_the_same_records_with_none() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let read_by_the_same_three = |start| {
            let mut record = a_variant_at(start);
            record.observations[0].chain_ids = vec![0, 1, 2];
            record
        };
        let both = vec![read_by_the_same_three(20), read_by_the_same_three(30)];
        let paths = vec![
            a_psp_holding(&dir, "alpha", &segmentation, &both),
            a_psp_holding(&dir, "beta", &segmentation, &both),
        ];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let handed_over = |gathered: bool| {
            let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
            let parameters = parameters_for(cohort.read_groups());
            let caller = open_the_caller_merging_under(
                cohort,
                &reference,
                Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
                parameters,
                MergeParameters::DEFAULT,
                the_loop_at_every_locus(),
            )
            .expect("the cohort matches the run")
            // Three reads a sample are too few to pass the shipped site-quality gate, and
            // this is about what a written record carries beside it.
            .with_settings(CallingSettings {
                min_site_quality: crate::types::Phred::ZERO,
                ..CallingSettings::default()
            })
            .with_fragments_gathered(gathered);
            let mut handed = Vec::new();
            caller
                .call_cohort_handing_each_record_over(
                    &the_shipped_genotyper(),
                    &mut |record: &VcfRecord, _window_coverage: &[WindowCoverage], fragments| {
                        handed.push((record.clone(), fragments));
                        Ok::<(), std::io::Error>(())
                    },
                )
                .expect("a cohort of two stored samples calls");
            handed
        };

        let gathered = handed_over(true);
        let not_gathered = handed_over(false);

        assert_eq!(gathered.len(), 2, "the two variants: {gathered:?}");
        for (record, fragments) in &gathered {
            assert_eq!(
                fragments.len(),
                6,
                "three reads in each of two samples link {:?} to the other record",
                record.region()
            );
        }
        assert!(
            not_gathered
                .iter()
                .all(|(_, fragments)| fragments.is_empty()),
            "a run that gathers none hands over none"
        );
        let records = |handed: &[(VcfRecord, RecordFragments)]| -> Vec<VcfRecord> {
            handed.iter().map(|(record, _)| record.clone()).collect()
        };
        assert_eq!(
            records(&not_gathered),
            records(&gathered),
            "the records themselves are the same either way"
        );
    }

    /// **The round driver writes what the streaming driver writes.** Psp mode picks its driver
    /// by how many building regions are in flight: one takes the streaming driver, more take
    /// the round driver, which builds and genotypes a round's regions on the pool and folds the
    /// records back in genome order. The output must not depend on which was taken.
    ///
    /// Nothing else holds the two together on every machine. The mode-equivalence test compares
    /// direct mode with psp mode, and psp mode takes the round driver only when the test pool
    /// has more than one thread; on a one-core machine both sides take the streaming driver.
    /// Here the choice is made by the merge parameters alone, so both drivers run wherever the
    /// test does.
    ///
    /// The regions are ten bases wide, so the variants below fall in many regions over both
    /// fixture contigs, some of them next to a region boundary, and a round of four holds
    /// several regions with variants and some without. The site-quality floor is zero so that
    /// every locus built is written, and with fragments gathered so the read links compared
    /// span regions and rounds.
    #[test]
    fn the_round_driver_writes_what_the_streaming_driver_writes() {
        use crate::run::cohort_merge::{
            CohortLocusBuilderRegionsInFlight, CohortLocusBuilderRegionsLen,
        };

        let dir = tempfile::tempdir().expect("a temporary directory");
        let segmentation = a_segmentation(ground(false));
        let variant_on = |contig: u32, start: u64| {
            let mut record = a_record(contig, start, 1);
            record.observations[0].bases = Box::from(&b"T"[..]);
            record.reference_bases = Box::from(&b"A"[..]);
            record.observations[0].chain_ids = vec![0, 1, 2];
            record
        };
        // Inside the run's typed ground (contig 0 from 10 to 40, contig 1 from 10 to 150), with
        // 20 and 21 on either side of a region boundary. Both samples show every variant: one
        // seen in a single sample's three reads is not written under these fixtures, and the
        // comparison needs records to compare.
        let both: Vec<_> = [
            (0, 12),
            (0, 13),
            (0, 20),
            (0, 21),
            (0, 31),
            (0, 38),
            (1, 15),
            (1, 40),
            (1, 60),
            (1, 120),
        ]
        .into_iter()
        .map(|(contig, start)| variant_on(contig, start))
        .collect();
        let paths = vec![
            a_psp_holding(&dir, "alpha", &segmentation, &both),
            a_psp_holding(&dir, "beta", &segmentation, &both),
        ];
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let written_with = |regions_in_flight: usize| {
            let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
            let parameters = parameters_for(cohort.read_groups());
            let merge_parameters = MergeParameters {
                cohort_locus_builder_regions_len: CohortLocusBuilderRegionsLen(
                    std::num::NonZeroU32::new(10).expect("non-zero"),
                ),
                cohort_locus_builder_regions_in_flight: CohortLocusBuilderRegionsInFlight(
                    std::num::NonZeroUsize::new(regions_in_flight).expect("non-zero"),
                ),
                ..MergeParameters::DEFAULT
            };
            let caller = open_the_caller_merging_under(
                cohort,
                &reference,
                Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
                parameters,
                merge_parameters,
                the_loop_at_every_locus(),
            )
            .expect("the cohort matches the run")
            .with_settings(CallingSettings {
                min_site_quality: crate::types::Phred::ZERO,
                ..CallingSettings::default()
            })
            .with_fragments_gathered(true);
            let mut handed = Vec::new();
            let (tallies, _stored) = caller
                .call_cohort_handing_each_record_over(
                    &the_shipped_genotyper(),
                    &mut |record: &VcfRecord, window_coverage: &[WindowCoverage], fragments| {
                        // `WindowCoverage` has no `PartialEq` (its floats are compared bitwise
                        // only where a run is compared with a run), so its printed form is
                        // what is compared.
                        handed.push((record.clone(), format!("{window_coverage:?}"), fragments));
                        Ok::<(), std::io::Error>(())
                    },
                )
                .expect("a cohort of two stored samples calls");
            (handed, format!("{tallies:?}"))
        };

        let (streamed, streamed_tallies) = written_with(1);
        let (in_rounds, in_rounds_tallies) = written_with(4);

        assert!(
            streamed.len() == 10,
            "every one of the ten variant positions is written, so the comparison compares \
             something: {} records",
            streamed.len(),
        );
        assert!(
            streamed
                .iter()
                .all(|(_, _, fragments)| !fragments.is_empty()),
            "the same three reads at every variant link each record to the others",
        );
        assert_eq!(
            in_rounds, streamed,
            "the round driver hands over what the streaming driver does, in the same order",
        );
        assert_eq!(in_rounds_tallies, streamed_tallies, "and counts the same");
    }

    /// **A `.fai` holds no bases**, and a record with an empty allele is padded from the
    /// reference — so a run that could not write such a record is refused at the door rather
    /// than at the locus that needs one.
    #[test]
    fn a_reference_that_holds_no_bases_is_refused() {
        let (_dir, _segmentation, paths) = a_cohort();
        let (_reference_dir, reference) = fixture_reference(false);
        let cohort = OpenPspCohort::open(&paths).expect("the two files agree");
        let parameters = parameters_for(cohort.read_groups());

        let refused = open_the_caller(
            cohort,
            &reference,
            Arc::try_unwrap(a_segmentation(ground(false))).expect("one handle"),
            parameters,
        )
        .expect_err("a .fai cannot serve a padding base");
        assert!(
            matches!(refused, RunError::ReferenceHasNoBases),
            "{refused:?}"
        );
    }
}
