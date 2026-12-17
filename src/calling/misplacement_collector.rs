//! **What `call-from-psps`'s first pass gathers for the misplacement fit, and the fit at its end**
//! (`doc/devel/ng/spec/read_stray.md` §3.3): the tables of the shallow samples of a cohort, fitted
//! at the sites the rest of each sample's group settles. The deep samples' tables are fitted
//! earlier, by `estimate-parameters` from each psp's census
//! (`doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §4), and the first pass scores with
//! them. The fit itself is [`misplacement_table`](crate::parameter_estimation::misplacement_table)'s;
//! this is the part that reads calling's sites and evidence.

use crate::float;
use crate::parameter_estimation::misplacement_table::{
    ClassReads, MisplacementTable, ReadGroupFit, SampleRoute, SettledTally, add_class_reads,
    group_prior, table_of,
};
use crate::types::ReadGroupId;

/// **One sample's reads at a two-allele SNP site, by read group and class** (spec §3.3): the
/// reference and alternative reads of each class, with the classes' geometric-mean base error.
/// Allele 0 is the reference. Observations whose reads carry no classes (a psp walked without the
/// read-stray model) give nothing. Sorted by read group, then class.
#[must_use]
pub fn class_reads_of(
    evidence: &crate::calling::likelihood::GenericSampleEvidence<'_>,
) -> Vec<(ReadGroupId, ClassReads)> {
    let mut out: Vec<(ReadGroupId, ClassReads)> = Vec::new();
    for observation in evidence.supported {
        let allele = observation.allele.get();
        if allele > 1 || observation.num_reads == 0 {
            continue;
        }
        let Some(split) = evidence.classes_of(observation) else {
            continue;
        };
        add_class_reads(
            &mut out,
            allele == 1,
            observation.read_group,
            observation.num_reads,
            observation.q_sum,
            split,
        );
    }
    out.sort_by_key(|(group, reads)| (group.get(), reads.class));
    out
}

/// **What the first pass gathers for the shallow samples' misplacement fit, and the fit at its
/// end** (spec §3.3). One collector a run; each site is offered once, in the walk's order. A deep
/// sample (route [`SampleRoute::OwnReads`]) is offered nothing and given no outcome: its table
/// was fitted by `estimate-parameters`.
#[derive(Debug)]
pub struct FirstPassCollector {
    routes: Vec<SampleRoute>,
    inbreeding: Vec<f64>,
    /// Each sample's shares in the run's genetic groups, where the first pass compares each sample
    /// with its groups; empty otherwise, and the settled prior is the pooled one.
    group_shares: Vec<Vec<f64>>,
    sample_of_read_group: Vec<usize>,
    tallies: Vec<Option<SettledTally>>,
}

/// **One shallow read group's outcome**: the route its sample took, the sites the fit read, and
/// its table where it has a floor. A shallow sample takes no foreign share (spec §10 Q4).
#[derive(Debug, Clone, PartialEq)]
pub struct ReadGroupOutcome {
    pub read_group: ReadGroupId,
    pub sample: usize,
    pub route: SampleRoute,
    pub sites: u64,
    /// `None` where the route fits nothing, or the fit left the top class too thin for a floor.
    pub table: Option<MisplacementTable>,
}

impl FirstPassCollector {
    /// A collector for a run of `routes.len()` samples, with each sample's inbreeding coefficient,
    /// its genetic-group shares (empty where not used) and the sample of each read group.
    ///
    /// # Panics
    ///
    /// When the per-sample lists disagree in length, or a read group names a sample past them.
    #[must_use]
    pub fn new(
        routes: Vec<SampleRoute>,
        inbreeding: Vec<f64>,
        group_shares: Vec<Vec<f64>>,
        sample_of_read_group: Vec<usize>,
    ) -> Self {
        let samples = routes.len();
        assert_eq!(inbreeding.len(), samples, "one coefficient a sample");
        assert!(
            group_shares.is_empty() || group_shares.len() == samples,
            "group shares for every sample or none"
        );
        assert!(
            sample_of_read_group.iter().all(|&sample| sample < samples),
            "a read group names a sample past the run's {samples}"
        );
        let tallies = sample_of_read_group
            .iter()
            .map(|&sample| {
                (routes[sample] == SampleRoute::SettledSites).then(SettledTally::default)
            })
            .collect();
        Self {
            routes,
            inbreeding,
            group_shares,
            sample_of_read_group,
            tallies,
        }
    }

    /// Offer one site. `site.class_reads[sample]` is the sample's reads by read group and class
    /// ([`class_reads_of`]). Only shallow cohort samples (route [`SampleRoute::SettledSites`])
    /// take anything from it.
    pub fn offer(
        &mut self,
        site: &crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods,
    ) {
        use crate::calling::local_inbreeding::model::{
            frequency_without_sample_from_groups_unbounded, frequency_without_sample_unbounded,
        };
        if site.copies_scored <= 0.0 {
            return;
        }
        let pooled = site.alternative_copies / site.copies_scored;
        let samples_scored = site.copies_scored / 2.0;
        for (sample, log_likelihoods) in site.log_likelihoods.iter().enumerate() {
            if self.routes[sample] != SampleRoute::SettledSites {
                continue;
            }
            let Some(log_likelihoods) = log_likelihoods else {
                continue;
            };
            let Some(reads) = site
                .class_reads
                .get(sample)
                .filter(|reads| !reads.is_empty())
            else {
                continue;
            };
            let best = log_likelihoods
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            let mut likelihoods = log_likelihoods.map(|value| float::exp(value - best));
            let total: f64 = likelihoods.iter().sum();
            for value in &mut likelihoods {
                *value /= total;
            }
            // Without the windowed inbreeding's 1/(4N) margin, which would keep every prior below
            // the settled bar in a cohort of fewer than 250 samples.
            let unbounded = match self.group_shares.get(sample) {
                Some(shares) if !site.group_copies.is_empty() => {
                    frequency_without_sample_from_groups_unbounded(
                        pooled,
                        samples_scored,
                        &site.group_copies,
                        shares,
                        likelihoods,
                    )
                }
                _ => frequency_without_sample_unbounded(pooled, samples_scored, likelihoods),
            };
            let prior = group_prior(unbounded, self.inbreeding[sample]);
            for_each_read_group(reads, |read_group, reads| {
                if let Some(tally) = self.tallies[read_group.get() as usize].as_mut() {
                    tally.add(prior, reads);
                }
            });
        }
    }

    /// **Fit every shallow read group and read off its table** (spec §3.2, §3.3): one outcome for
    /// each read group of a sample whose route is not [`SampleRoute::OwnReads`], in read-group
    /// order. `shapes` is each read group's shape.
    ///
    /// # Panics
    ///
    /// When `shapes` is not one a read group.
    #[must_use]
    pub fn finish(
        self,
        shapes: &[crate::read::read_class::ReadGroupShape],
    ) -> Vec<ReadGroupOutcome> {
        assert_eq!(
            shapes.len(),
            self.sample_of_read_group.len(),
            "one shape a read group"
        );
        let Self {
            routes,
            sample_of_read_group,
            tallies,
            ..
        } = self;
        let fits: Vec<Option<(ReadGroupFit, u64)>> = tallies
            .into_iter()
            .map(|tally| tally.map(|tally| (tally.fit(), tally.sites)))
            .collect();
        (0..sample_of_read_group.len())
            .filter(|&at| routes[sample_of_read_group[at]] != SampleRoute::OwnReads)
            .map(|at| {
                let sample = sample_of_read_group[at];
                let siblings: Vec<&ReadGroupFit> = sample_of_read_group
                    .iter()
                    .zip(&fits)
                    .filter(|(of, _)| **of == sample)
                    .filter_map(|(_, fit)| fit.as_ref().map(|(fit, _)| fit))
                    .collect();
                let (table, sites) = match &fits[at] {
                    Some((own, sites)) => {
                        let table =
                            table_of(own, &siblings, shapes[at].top_mapq, shapes[at].paired);
                        (table.floor.is_some().then_some(table), *sites)
                    }
                    None => (None, 0),
                };
                ReadGroupOutcome {
                    read_group: ReadGroupId(at as u32),
                    sample,
                    route: routes[sample],
                    sites,
                    table,
                }
            })
            .collect()
    }
}

/// Call `each` with every read group's run of `reads` (sorted by read group).
fn for_each_read_group(
    reads: &[(ReadGroupId, ClassReads)],
    mut each: impl FnMut(ReadGroupId, &[ClassReads]),
) {
    let mut scratch: Vec<ClassReads> = Vec::new();
    let mut start = 0;
    while start < reads.len() {
        let group = reads[start].0;
        let end = start
            + reads[start..]
                .iter()
                .take_while(|(of, _)| *of == group)
                .count();
        scratch.clear();
        scratch.extend(reads[start..end].iter().map(|(_, r)| *r));
        each(group, &scratch);
        start = end;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parameter_estimation::misplacement_table::{IN_PLACE, TOP_MAPQ_PART, class_index};

    /// **The first pass's collector, end to end on settled sites** (spec §3.3): two shallow
    /// samples of a 48-sample cohort, each fully inbred, at sites the cohort settles as
    /// alternative homozygotes. One read in thirty at the top class shows the reference; the floor
    /// comes back near it. A lone shallow sample gets no table.
    ///
    /// **48 samples, not 2,000**: with the windowed inbreeding's `1/(4N)` margin on the
    /// leave-one-out frequency, no cohort under 250 samples settled a site, and this test, at
    /// 2,000, did not see it (2026-12-16).
    #[test]
    fn the_collector_fits_a_shallow_cohort_sample_from_settled_sites() {
        use crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods;
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let mut collector = FirstPassCollector::new(
            vec![SampleRoute::of(3.0, 48), SampleRoute::of(3.0, 48)],
            vec![0.99, 0.99],
            Vec::new(),
            vec![0, 1],
        );
        for site in 0..3_000u64 {
            let reference = u32::from(site % 10 == 0);
            let reads = |group: u32| {
                vec![(
                    ReadGroupId(group),
                    ClassReads {
                        class: top,
                        reference,
                        alternative: 3 - reference,
                        error: 1e-3,
                    },
                )]
            };
            let likelihoods = [-12.0, -2.5, -0.5];
            collector.offer(&TwoAlleleSiteLikelihoods {
                alternative_copies: 96.0 - 0.01,
                copies_scored: 96.0,
                log_likelihoods: vec![Some(likelihoods), Some(likelihoods)],
                group_copies: Vec::new(),
                class_reads: vec![reads(0), reads(1)],
            });
        }
        let shapes = [crate::read::read_class::ReadGroupShape::FALLBACK; 2];
        let outcomes = collector.finish(&shapes);
        for outcome in &outcomes {
            assert_eq!(outcome.route, SampleRoute::SettledSites);
            assert_eq!(outcome.sites, 3_000);
            let floor = outcome
                .table
                .as_ref()
                .and_then(|table| table.floor)
                .expect("a floor");
            // 300 sites with one reference read in three: 1 in 30, less e/3.
            assert!((floor - (1.0 / 30.0 - 1e-3 / 3.0)).abs() < 1e-3, "{floor}");
        }

        let alone = FirstPassCollector::new(
            vec![SampleRoute::of(3.0, 1)],
            vec![0.0],
            Vec::new(),
            vec![0],
        );
        let outcomes = alone.finish(&shapes[..1]);
        assert_eq!(outcomes[0].route, SampleRoute::ShallowAlone);
        assert_eq!(outcomes[0].table, None);
    }

    /// **A site where the other samples carry a reference copy is not settled**: in a 48-sample
    /// cohort, one reference copy among the other 94 puts the prior under 0.999 even for a fully
    /// inbred sample.
    #[test]
    fn a_site_the_other_samples_do_not_settle_is_not_counted() {
        use crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods;
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let mut collector = FirstPassCollector::new(
            vec![SampleRoute::of(3.0, 48)],
            vec![0.99],
            Vec::new(),
            vec![0],
        );
        let reads = vec![(
            ReadGroupId(0),
            ClassReads {
                class: top,
                reference: 0,
                alternative: 3,
                error: 1e-3,
            },
        )];
        for _ in 0..100 {
            collector.offer(&TwoAlleleSiteLikelihoods {
                alternative_copies: 95.0,
                copies_scored: 96.0,
                log_likelihoods: vec![Some([-12.0, -2.5, -0.5])],
                group_copies: Vec::new(),
                class_reads: vec![reads.clone()],
            });
        }
        let shapes = [crate::read::read_class::ReadGroupShape::FALLBACK];
        let outcomes = collector.finish(&shapes);
        assert_eq!(outcomes[0].sites, 0);
    }

    /// **A deep sample is offered nothing and given no outcome** (`read_stray_floor_in_census.md`
    /// §5.2): its table, floor and foreign share come from `estimate-parameters`. Beside it in the
    /// same cohort, a shallow sample is fitted from the same sites as it would be alone with the
    /// cohort.
    #[test]
    fn a_deep_sample_gets_no_outcome_and_a_shallow_one_beside_it_is_fitted() {
        use crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods;
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let routes = vec![SampleRoute::of(30.0, 48), SampleRoute::of(3.0, 48)];
        assert_eq!(routes[0], SampleRoute::OwnReads);
        let mut collector =
            FirstPassCollector::new(routes, vec![0.99, 0.99], Vec::new(), vec![0, 1]);
        for site in 0..3_000u64 {
            let reference = u32::from(site % 10 == 0);
            let reads = |group: u32| {
                vec![(
                    ReadGroupId(group),
                    ClassReads {
                        class: top,
                        reference,
                        alternative: 3 - reference,
                        error: 1e-3,
                    },
                )]
            };
            let likelihoods = [-12.0, -2.5, -0.5];
            collector.offer(&TwoAlleleSiteLikelihoods {
                alternative_copies: 96.0 - 0.01,
                copies_scored: 96.0,
                log_likelihoods: vec![Some(likelihoods), Some(likelihoods)],
                group_copies: Vec::new(),
                class_reads: vec![reads(0), reads(1)],
            });
        }
        let shapes = [crate::read::read_class::ReadGroupShape::FALLBACK; 2];
        let outcomes = collector.finish(&shapes);
        assert_eq!(outcomes.len(), 1, "{outcomes:?}");
        assert_eq!(outcomes[0].read_group, ReadGroupId(1));
        assert_eq!(outcomes[0].route, SampleRoute::SettledSites);
        assert_eq!(outcomes[0].sites, 3_000);
        assert!(outcomes[0].table.is_some());
    }
}
