//! **The autozygosity step's first pass over a cohort** (`doc/devel/ng/spec/local_autozygosity.md`
//! §2): calling's merge and candidate selection, then, at every two-allele SNP locus only, each
//! sample's genotype likelihoods and the cohort's frequency at `F = 0`
//! ([`two_allele_site_likelihoods`]). Repeat tracts, indels and multi-allelic loci are passed over
//! before any evidence is shaped; no genotype is called and no record is built.

use crate::calling::genotype_prior::GenotypePriorModel;
use crate::calling::inference::summarise_condition::two_allele_site_likelihoods;
use crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods;

use super::{
    CohortCallingInputs, CohortObservation, GenomeRegion, LocusKind, LocusReads, LocusWorker,
    ObservationCache, ObservationSource, RunError, reference_beside_locus,
    reread_spellings_cut_short, select_generic, shape_generic_locus, split_the_inputs,
};

/// What the walk passed over and kept, for the log.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct TwoAlleleWalkCounts {
    /// Loci the merge built.
    pub loci: u64,
    /// Two-allele SNP loci whose likelihoods were computed.
    pub scored: u64,
    /// Of those, the sites handed on: the cohort carries the alternative allele.
    pub kept: u64,
}

/// One locus as the walk saw it.
enum LocusSeen {
    /// Not a two-allele SNP locus, or no sample can be called there.
    PassedOver,
    /// Scored; handed on only where the cohort carries the alternative.
    Scored(GenomeRegion, TwoAlleleSiteLikelihoods),
    /// The reference beside the locus could not be read.
    Failed(RunError),
}

/// **Walk the cohort and hand every two-allele SNP site's likelihoods to `on_site`, in genome
/// order.** Regions are built and scored on the pool, as the round driver builds them, and
/// handed over on this thread.
///
/// # Errors
///
/// The merge's own, a reference that cannot be read beside a locus, and the first refusal of
/// `on_site`.
pub(crate) fn walk_two_allele_snp_sites<Source>(
    mut cache: ObservationCache<Source>,
    inputs: CohortCallingInputs<'_>,
    prior: &(dyn GenotypePriorModel + Sync),
    by_groups: bool,
    on_site: &mut impl FnMut(GenomeRegion, TwoAlleleSiteLikelihoods) -> Result<(), RunError>,
) -> Result<TwoAlleleWalkCounts, RunError>
where
    Source: ObservationSource<Error = RunError> + Send + Sync,
{
    let (context, ground) = split_the_inputs(inputs, &(), &mut cache);
    let context = &context;
    let make_scratch = || LocusWorker::<()>::new(context.run_sample_count);
    let score_locus = |worker: &mut LocusWorker<()>,
                       observation: CohortObservation,
                       _reads: &LocusReads<'_, '_>| {
        // **A locus wider than one base cannot hold two one-base alleles**, so it is passed over
        // before its spellings are read: repeat tracts, indels and multi-base haplotypes.
        if !matches!(observation.kind, LocusKind::Generic) || observation.region.len() != 1 {
            return LocusSeen::PassedOver;
        }
        let region = observation.region;
        let mut observation = observation;
        if let Err(source) = reread_spellings_cut_short(
            &context.padding_reference,
            &mut observation,
            &mut worker.beside_scratch,
        ) {
            return LocusSeen::Failed(RunError::ReferenceBesideLocusUnreadable {
                locus: region,
                source,
            });
        }
        let reference_beside = match reference_beside_locus(
            &context.padding_reference,
            &observation,
            &mut worker.beside_scratch,
        ) {
            Ok(beside) => beside,
            Err(source) => {
                return LocusSeen::Failed(RunError::ReferenceBesideLocusUnreadable {
                    locus: region,
                    source,
                });
            }
        };
        let selection = select_generic(
            &observation,
            context.candidate_selection,
            worker.scratch.candidate_selection_mut(),
        );
        let alleles = selection.alleles();
        if alleles.len() != 2 || alleles.iter().any(|allele| allele.len() != 1) {
            return LocusSeen::PassedOver;
        }
        let mut views = Vec::new();
        let evidence = shape_generic_locus(
            &mut worker.shaping,
            &observation,
            &selection,
            context.run_sample_count,
            reference_beside,
            &mut views,
        );
        if evidence.callable_sample_count() == 0 {
            return LocusSeen::PassedOver;
        }
        let site = two_allele_site_likelihoods(
            &evidence,
            &context.frozen,
            selection.alleles(),
            prior,
            context.calling_loop_config,
            &mut worker.scratch,
            by_groups,
        );
        // **The misplacement fit's reads**, where the run scores under the read-stray model
        // (`read_stray.md` §3.3).
        let mut site = site;
        if context.frozen.read_stray().is_some()
            && let crate::calling::LocusEvidence::Generic { per_sample, .. } = &evidence
        {
            site.class_reads = per_sample
                .iter()
                .map(|view| {
                    crate::calling::misplacement_collector::class_reads_of(&view.evidence)
                })
                .collect();
        }
        LocusSeen::Scored(region, site)
    };
    let mut counts = TwoAlleleWalkCounts::default();
    let mut stopped: Option<RunError> = None;
    let mut take = |seen: LocusSeen| {
        counts.loci += 1;
        if stopped.is_some() {
            return;
        }
        match seen {
            LocusSeen::PassedOver => {}
            LocusSeen::Failed(error) => stopped = Some(error),
            LocusSeen::Scored(region, site) => {
                counts.scored += 1;
                if site.carries_the_alternative() {
                    counts.kept += 1;
                    if let Err(error) = on_site(region, site) {
                        stopped = Some(error);
                    }
                }
            }
        }
    };
    let mut refused = Vec::new();
    let merged = crate::run::cohort_merge::stream::merge_and_call_streaming(
        ground.segmentation.analysed_regions(),
        &mut cache,
        ground.merge_parameters.cohort_locus_builder_regions_len,
        ground
            .merge_parameters
            .cohort_locus_builder_regions_in_flight,
        ground.merge_parameters.max_cohort_locus_span,
        ground.merge_parameters.min_alt_reads,
        make_scratch,
        score_locus,
        &mut take,
        &mut refused,
    );
    if let Some(stopped) = stopped {
        return Err(stopped);
    }
    let displaced = merged?;
    assert_eq!(
        displaced, 0,
        "{displaced} locus/loci were built on ground an earlier locus already owned. This is a \
         defect in ng rather than anything about the data."
    );
    Ok(counts)
}
