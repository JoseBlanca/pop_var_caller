//! **The sites one sample offers its misplacement fit, gathered as its psp is written**
//! (`doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §3; `read_stray.md` §3.3).
//!
//! A deep sample's misplacement table, floor and foreign share are fitted from a bounded sample of
//! its two-allele SNP sites. This gathers that sample from the walk, one sample at a time, so that
//! each psp's census carries it and `estimate-parameters` fits it before `call-from-psps`'s first
//! pass runs, which then scores the sample with what was fitted. (Until 2026-12-17 the first pass
//! gathered the sample from the cohort's sites and fitted it itself.)
//!
//! # Which sites
//!
//! `generate-psps` sees one sample and has no fitted error model, so a locus is a site where the
//! first pass of a run of this sample alone would find two one-base alleles, less the first
//! pass's frequency test:
//!
//! 1. an ordinary (not repeat-tract) locus one base long;
//! 2. among the non-reference sequences its complete reads show, **exactly one** reaches calling's
//!    admission bar for the sample (`max(2, ⌈10 % of its compared reads⌉)`,
//!    [`DEFAULT_MIN_ALLELE_SUPPORT`]), and that one is a single base;
//! 3. its reads showing the reference base count as reference and those showing that base as
//!    alternative, per read group and class
//!    ([`add_class_reads`], the function the first pass forms them with).
//!
//! # One set of sites a sample
//!
//! **The sites are chosen for the sample, and every read group keeps its reads at each of them**
//! (2027-01-02, psp format 1.9). The fit decides a site's genotype from all the sample's reads and
//! counts each read group's misplaced reads apart, so it has to know which reads were at one site.
//! Each site has a number, the same in every read group's section of the census. Until then each
//! read group kept a set of its own without the positions, and a read group with two reads at a
//! heterozygote was judged on those two
//! (`doc/devel/reports/reviews/sample_over_several_read_groups_2027-01-02.md`).
//!
//! The sites are kept to a bound by [`SiteSample`], keyed by a hash of the position. The bound is
//! the sample's, so a sample in many read groups takes no more sites than a sample in one.

use std::collections::BTreeMap;

use crate::calling::allele_candidates::DEFAULT_MIN_ALLELE_SUPPORT;
use crate::locus_generation::{LocusKind, ReadWitness, SampleLocusObservations};
use crate::parameter_estimation::misplacement_table::{
    ClassReads, FitSite, SampledSites, SitePrior, SiteSample, add_class_reads,
};
use crate::types::ReadGroupId;

/// **The sites one sample offers its own-reads misplacement fit, gathered as its psp is written.**
///
/// Offered every locus the walk yields for the psp, and nothing else: the flank bases the census
/// alone is fed beside each repeat tract are calling's repeat-tract ground, which the first pass
/// never scores.
#[derive(Debug)]
pub struct MisplacementSiteGatherer {
    /// The declared read groups, in increasing id.
    read_groups: Vec<ReadGroupId>,
    /// The sample's sites, each with every read group's reads.
    sampled: SiteSample,
    /// The locus's reads by read group and class, refilled at every site.
    reads: Vec<(ReadGroupId, ClassReads)>,
    /// The locus's complete observations of the two alleles: whether alternative, and its index.
    shown: Vec<(bool, ReadGroupId, usize)>,
}

impl MisplacementSiteGatherer {
    /// A gatherer for a sample whose read groups are `read_groups`, under the identifiers its own
    /// census keys sections by.
    #[must_use]
    pub fn new(read_groups: impl IntoIterator<Item = ReadGroupId>) -> Self {
        let mut read_groups: Vec<ReadGroupId> = read_groups.into_iter().collect();
        read_groups.sort_unstable();
        read_groups.dedup();
        Self {
            read_groups,
            sampled: SiteSample::default(),
            reads: Vec::new(),
            shown: Vec::new(),
        }
    }

    /// **Offer one locus as the walk yields it.** Anything but a two-allele one-base site is
    /// passed over; at a site, the reads of every read group are offered together to the sample of
    /// sites.
    pub fn offer(&mut self, locus: &SampleLocusObservations) {
        if !self.reads_at(locus) {
            return;
        }
        let key = crate::splitmix::splitmix64(
            (u64::from(locus.region.contig.get()) << 40) ^ locus.region.start.get(),
        );
        let reads: Vec<(usize, ClassReads)> = self
            .reads
            .iter()
            .filter_map(|(group, reads)| {
                let at = self.read_groups.binary_search(group).ok()?;
                Some((at, *reads))
            })
            .collect();
        if reads.is_empty() {
            return;
        }
        self.sampled.offer(
            key,
            FitSite {
                prior: SitePrior::Shared,
                reads,
                weight: 1.0,
            },
        );
    }

    /// **Fill `self.reads` with the locus's reads by read group and class**, sorted by read group
    /// and class, and say whether the locus is a site (module documentation, steps 1 and 2).
    ///
    /// The observations are added reference first, then alternative, each by read group: the
    /// order calling's evidence lists them in, so a class's mean error is summed in the same order
    /// and comes out the same to the bit.
    fn reads_at(&mut self, locus: &SampleLocusObservations) -> bool {
        self.reads.clear();
        self.shown.clear();
        if !matches!(locus.kind, LocusKind::Generic)
            || locus.region.len() != 1
            || locus.reference_bases.len() != 1
        {
            return false;
        }
        let complete = || {
            locus
                .observations
                .iter()
                .filter(|o| o.read_witness == ReadWitness::Complete && o.num_obs > 0)
        };
        let compared: u32 = complete().fold(0, |sum, o| sum.saturating_add(o.num_obs));
        // Each non-reference sequence's reads, pooled over read groups; a locus's sequences are
        // few, so a list is searched rather than a map kept.
        let mut admitted: Option<&[u8]> = None;
        let mut checked: Vec<&[u8]> = Vec::new();
        for observation in complete() {
            let bases = &*observation.bases;
            if bases == &*locus.reference_bases || checked.contains(&bases) {
                continue;
            }
            checked.push(bases);
            let pooled = complete()
                .filter(|o| &*o.bases == bases)
                .fold(0u32, |sum, o| sum.saturating_add(o.num_obs));
            if DEFAULT_MIN_ALLELE_SUPPORT.reached_by(pooled, compared) {
                if admitted.is_some() {
                    return false;
                }
                admitted = Some(bases);
            }
        }
        let Some(alternative) = admitted.filter(|bases| bases.len() == 1) else {
            return false;
        };
        for (at, observation) in locus.observations.iter().enumerate() {
            if observation.read_witness != ReadWitness::Complete || observation.num_obs == 0 {
                continue;
            }
            if *observation.bases == *locus.reference_bases {
                self.shown.push((false, observation.read_group, at));
            } else if *observation.bases == *alternative {
                self.shown.push((true, observation.read_group, at));
            }
        }
        self.shown
            .sort_by_key(|(alternative, group, _)| (*alternative, *group));
        for &(is_alternative, group, at) in &self.shown {
            let observation = &locus.observations[at];
            add_class_reads(
                &mut self.reads,
                is_alternative,
                group,
                observation.num_obs,
                observation.q_sum.nats(),
                &observation.classes,
            );
        }
        self.reads
            .sort_by_key(|(group, reads)| (group.get(), reads.class));
        !self.reads.is_empty()
    }

    /// **Each read group's reads at the sample's sites**, keyed by the sample's own read-group id:
    /// one entry for every read group the gatherer was made for.
    #[must_use]
    pub fn finish(self) -> BTreeMap<ReadGroupId, SampledSites> {
        let of_each = self.sampled.finish(self.read_groups.len());
        self.read_groups.into_iter().zip(of_each).collect()
    }
}

#[cfg(test)]
mod tests;
