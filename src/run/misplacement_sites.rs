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
//!    ([`add_class_reads`](crate::parameter_estimation::misplacement_table::add_class_reads), the
//!    function the first pass forms them with).
//!
//! Each read group's sites are kept to a bound by the first pass's own [`SiteSample`], keyed by
//! the first pass's own hash of the position, so a site both routes see is kept or dropped by
//! both.

use std::collections::BTreeMap;

use crate::calling::allele_candidates::DEFAULT_MIN_ALLELE_SUPPORT;
use crate::locus_generation::{LocusKind, ReadWitness, SampleLocusObservations};
use crate::parameter_estimation::misplacement_table::{
    ClassReads, FitSite, SampledSites, SitePrior, SiteSample, add_class_reads,
};
use crate::types::ReadGroupId;

/// **Research aid, not a feature**: with `PVC_MISPLACEMENT_SITES=<path>` set, every site a sample
/// offers its own-reads fit is appended to that file before any sampling, one line a read class:
/// contig index, position as the walk gives it, read group (the sample's own id), class, reference
/// reads, alternative reads, base error. A site's lines are written together; samples walked in
/// parallel share the file. Unset, nothing is written.
fn dump_offered_site(
    contig: u32,
    position: u64,
    read_group: u32,
    reads: &[(ReadGroupId, ClassReads)],
) {
    use std::io::Write as _;
    use std::sync::{Mutex, OnceLock};
    static FILE: OnceLock<Option<Mutex<std::fs::File>>> = OnceLock::new();
    let file = FILE.get_or_init(|| {
        let path = std::env::var_os("PVC_MISPLACEMENT_SITES")?;
        match std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
        {
            Ok(file) => Some(Mutex::new(file)),
            Err(error) => {
                tracing::warn!("PVC_MISPLACEMENT_SITES: {error}");
                None
            }
        }
    });
    let Some(file) = file else {
        return;
    };
    let mut text = String::new();
    for (_, r) in reads {
        text.push_str(&format!(
            "{contig}\t{position}\t{read_group}\t{}\t{}\t{}\t{:e}\n",
            r.class, r.reference, r.alternative, r.error
        ));
    }
    if let Ok(mut file) = file.lock() {
        let _ = file.write_all(text.as_bytes());
    }
}

/// **The sites one sample offers its own-reads misplacement fit, gathered as its psp is written.**
///
/// Offered every locus the walk yields for the psp, and nothing else: the flank bases the census
/// alone is fed beside each repeat tract are calling's repeat-tract ground, which the first pass
/// never scores.
#[derive(Debug)]
pub struct MisplacementSiteGatherer {
    /// Each declared read group, in increasing id, with its sample of sites.
    sampled: Vec<(ReadGroupId, SiteSample)>,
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
        let mut sampled: Vec<(ReadGroupId, SiteSample)> = read_groups
            .into_iter()
            .map(|group| (group, SiteSample::default()))
            .collect();
        sampled.sort_by_key(|(group, _)| *group);
        sampled.dedup_by_key(|(group, _)| *group);
        Self {
            sampled,
            reads: Vec::new(),
            shown: Vec::new(),
        }
    }

    /// **Offer one locus as the walk yields it.** Anything but a two-allele one-base site is
    /// passed over; at a site, each read group with reads of a class offers its reads to its
    /// sample of sites.
    pub fn offer(&mut self, locus: &SampleLocusObservations) {
        if !self.reads_at(locus) {
            return;
        }
        let key = crate::splitmix::splitmix64(
            (u64::from(locus.region.contig.get()) << 40) ^ locus.region.start.get(),
        );
        let mut start = 0;
        while start < self.reads.len() {
            let group = self.reads[start].0;
            let end = start
                + self.reads[start..]
                    .iter()
                    .take_while(|(of, _)| *of == group)
                    .count();
            if let Ok(at) = self.sampled.binary_search_by_key(&group, |(of, _)| *of) {
                dump_offered_site(
                    locus.region.contig.get(),
                    locus.region.start.get(),
                    group.get(),
                    &self.reads[start..end],
                );
                self.sampled[at].1.offer(
                    key,
                    FitSite {
                        prior: SitePrior::Shared,
                        reads: self.reads[start..end].iter().map(|(_, r)| *r).collect(),
                        weight: 1.0,
                    },
                );
            }
            start = end;
        }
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

    /// **Each read group's sites**, keyed by the sample's own read-group id: one entry for every
    /// read group the gatherer was made for, an empty sample where a group offered no site.
    #[must_use]
    pub fn finish(self) -> BTreeMap<ReadGroupId, SampledSites> {
        self.sampled
            .into_iter()
            .map(|(group, sample)| (group, sample.finish()))
            .collect()
    }
}

#[cfg(test)]
mod tests;
