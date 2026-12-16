//! **What `call-from-psps`'s first pass gathers for the misplacement fit, and the fit at its end**
//! (`doc/devel/ng/spec/read_stray.md` §3.3). The fit itself is
//! [`misplacement_table`](crate::parameter_estimation::misplacement_table)'s; this is the part that
//! reads calling's sites and evidence.

use crate::float;
use crate::parameter_estimation::misplacement_table::{
    CLASSES, ClassReads, FitSite, MisplacementTable, ReadGroupFit, SampleRoute, SettledTally,
    SitePrior, SiteSample, fit_own_reads, foreign_share, group_prior, table_of,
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
        let error = float::exp(observation.q_sum / f64::from(observation.num_reads));
        for class in split.iter() {
            let code = usize::from(class.class.0);
            if code >= CLASSES || class.reads == 0 {
                continue;
            }
            let at = match out
                .iter()
                .position(|(group, reads)| *group == observation.read_group && reads.class == code)
            {
                Some(at) => at,
                None => {
                    out.push((
                        observation.read_group,
                        ClassReads {
                            class: code,
                            reference: 0,
                            alternative: 0,
                            error: 0.0,
                        },
                    ));
                    out.len() - 1
                }
            };
            let reads = &mut out[at].1;
            let before = f64::from(reads.reference + reads.alternative);
            let added = f64::from(class.reads);
            reads.error = (reads.error * before + error * added) / (before + added);
            if allele == 0 {
                reads.reference += class.reads;
            } else {
                reads.alternative += class.reads;
            }
        }
    }
    out.sort_by_key(|(group, reads)| (group.get(), reads.class));
    out
}

/// **Research aid, not a feature**: with `PVC_MISPLACEMENT_DUMP=<path>` set, the deep-sample fit's
/// input sites are appended to that file as TSV (site, weight, prior, class, reference reads,
/// alternative reads, base error), one line a class at a site, so fit variants can be tried
/// outside the caller. Unset, nothing is written. A write that fails is reported and ignored.
fn dump_fit_sites(sites: &[FitSite]) {
    use std::io::Write as _;
    let Some(path) = std::env::var_os("PVC_MISPLACEMENT_DUMP") else {
        return;
    };
    let written = (|| -> std::io::Result<()> {
        let file = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)?;
        let mut out = std::io::BufWriter::new(file);
        for (at, site) in sites.iter().enumerate() {
            let prior = match site.prior {
                SitePrior::Shared => "shared".to_owned(),
                SitePrior::Settled([rr, ra, aa]) => format!("{rr},{ra},{aa}"),
            };
            for r in &site.reads {
                writeln!(
                    out,
                    "{at}\t{}\t{prior}\t{}\t{}\t{}\t{:e}",
                    site.weight, r.class, r.reference, r.alternative, r.error
                )?;
            }
        }
        out.flush()
    })();
    if let Err(error) = written {
        tracing::warn!("PVC_MISPLACEMENT_DUMP: {error}");
    }
}

/// **Research aid, not a feature**: with `PVC_MISPLACEMENT_SITES=<path>` set, every site a
/// deep sample offers its own fit is appended to that file before any sampling, one line a read
/// class: contig index, position as the first pass gives it, read group, class, reference reads,
/// alternative reads, base error. A site's lines are written together. Unset, nothing is written.
fn dump_offered_site(contig: u32, position: u64, read_group: u32, reads: &[ClassReads]) {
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
    for r in reads {
        text.push_str(&format!(
            "{contig}\t{position}\t{read_group}\t{}\t{}\t{}\t{:e}\n",
            r.class, r.reference, r.alternative, r.error
        ));
    }
    if let Ok(mut file) = file.lock() {
        let _ = file.write_all(text.as_bytes());
    }
}

/// **A sample's genotype is taken as the alternative homozygote, for `E[1 − p]`, when its own
/// reads give it this share of the likelihood or more.**
const HOMOZYGOUS_ALTERNATIVE_SHARE: f64 = 0.999;

/// `E[1 − p]` where it cannot be measured: a lone sample, or no homozygous-alternative site. The
/// site prior's expectation at the stated human prior, about a third (spec §5.2).
pub const REFERENCE_IN_FOREIGN_UNMEASURED: f64 = 1.0 / 3.0;

/// **What the first pass gathers for the misplacement fit, and the fit at its end** (spec §3.3).
/// One collector a run; each site is offered once, in the walk's order.
#[derive(Debug)]
pub struct FirstPassCollector {
    routes: Vec<SampleRoute>,
    inbreeding: Vec<f64>,
    /// Each sample's shares in the run's genetic groups, where the first pass compares each sample
    /// with its groups; empty otherwise, and the settled prior is the pooled one.
    group_shares: Vec<Vec<f64>>,
    sample_of_read_group: Vec<usize>,
    sampled: Vec<Option<SiteSample>>,
    sampled_sites: Vec<u64>,
    tallies: Vec<Option<SettledTally>>,
    /// Per sample: `Σ (1 − p)` and the count, at the sites its own reads make it homozygous for
    /// the alternative.
    reference_in_foreign: Vec<(f64, u64)>,
}

/// **One read group's outcome**: the route its sample took, the sites the fit read, its table
/// where it has a floor, and its foreign share where fitted.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadGroupOutcome {
    pub read_group: ReadGroupId,
    pub sample: usize,
    pub route: SampleRoute,
    pub sites: u64,
    /// `None` where the route fits nothing, or the fit left the top class too thin for a floor.
    pub table: Option<MisplacementTable>,
    pub foreign_share: Option<f64>,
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
        let sampled = sample_of_read_group
            .iter()
            .map(|&sample| (routes[sample] == SampleRoute::OwnReads).then(SiteSample::default))
            .collect();
        let tallies = sample_of_read_group
            .iter()
            .map(|&sample| {
                (routes[sample] == SampleRoute::SettledSites).then(SettledTally::default)
            })
            .collect();
        Self {
            sampled_sites: vec![0; sample_of_read_group.len()],
            reference_in_foreign: vec![(0.0, 0); samples],
            routes,
            inbreeding,
            group_shares,
            sample_of_read_group,
            sampled,
            tallies,
        }
    }

    /// Offer the site at `contig`:`position`. `class_reads[sample]` is the sample's reads by read
    /// group and class ([`class_reads_of`]).
    pub fn offer(
        &mut self,
        contig: u32,
        position: u64,
        site: &crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods,
    ) {
        use crate::calling::local_inbreeding::model::{
            frequency_without_sample, frequency_without_sample_from_groups,
            frequency_without_sample_from_groups_unbounded, frequency_without_sample_unbounded,
        };
        if site.copies_scored <= 0.0 {
            return;
        }
        let pooled = site.alternative_copies / site.copies_scored;
        let samples_scored = site.copies_scored / 2.0;
        let key = crate::splitmix::splitmix64((u64::from(contig) << 40) ^ position);
        for (sample, log_likelihoods) in site.log_likelihoods.iter().enumerate() {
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
            let without_sample = || match self.group_shares.get(sample) {
                Some(shares) if !site.group_copies.is_empty() => {
                    frequency_without_sample_from_groups(
                        pooled,
                        samples_scored,
                        &site.group_copies,
                        shares,
                        likelihoods,
                    )
                }
                _ => frequency_without_sample(pooled, samples_scored, likelihoods),
            };
            match self.routes[sample] {
                SampleRoute::OwnReads => {
                    if self.routes.len() > 1 && likelihoods[2] >= HOMOZYGOUS_ALTERNATIVE_SHARE {
                        let slot = &mut self.reference_in_foreign[sample];
                        slot.0 += 1.0 - without_sample();
                        slot.1 += 1;
                    }
                    for_each_read_group(reads, |read_group, reads| {
                        let at = read_group.get() as usize;
                        if let Some(sampled) = self.sampled[at].as_mut() {
                            dump_offered_site(contig, position, read_group.get(), reads);
                            self.sampled_sites[at] += 1;
                            sampled.offer(
                                key,
                                FitSite {
                                    prior: SitePrior::Shared,
                                    reads: reads.to_vec(),
                                    weight: 1.0,
                                },
                            );
                        }
                    });
                }
                SampleRoute::SettledSites => {
                    // Without the windowed inbreeding's 1/(4N) margin, which would keep every
                    // prior below the settled bar in a cohort of fewer than 250 samples.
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
                        _ => {
                            frequency_without_sample_unbounded(pooled, samples_scored, likelihoods)
                        }
                    };
                    let prior = group_prior(unbounded, self.inbreeding[sample]);
                    for_each_read_group(reads, |read_group, reads| {
                        if let Some(tally) = self.tallies[read_group.get() as usize].as_mut() {
                            tally.add(prior, reads);
                        }
                    });
                }
                SampleRoute::ShallowAlone => {}
            }
        }
    }

    /// **Fit every read group and read off its table and foreign share** (spec §3.2, §3.3, §5.2).
    /// `shapes` is each read group's shape; `contamination_fitted` says the run's contamination fit
    /// filled the foreign slot, and `s` is then not taken.
    ///
    /// # Panics
    ///
    /// When `shapes` is not one a read group.
    #[must_use]
    pub fn finish(
        self,
        shapes: &[crate::read::read_class::ReadGroupShape],
        contamination_fitted: bool,
    ) -> Vec<ReadGroupOutcome> {
        assert_eq!(
            shapes.len(),
            self.sample_of_read_group.len(),
            "one shape a read group"
        );
        let Self {
            routes,
            sample_of_read_group,
            sampled,
            sampled_sites,
            tallies,
            reference_in_foreign,
            ..
        } = self;
        let fits: Vec<Option<(ReadGroupFit, u64)>> = sampled
            .into_iter()
            .zip(tallies)
            .zip(&sampled_sites)
            .zip(shapes)
            .map(
                |(((sampled, tally), &offered), shape)| match (sampled, tally) {
                    (Some(sampled), _) => {
                        let sites = sampled.into_sites();
                        dump_fit_sites(&sites);
                        Some((fit_own_reads(&sites, shape.top_mapq), offered))
                    }
                    (None, Some(tally)) => Some((tally.fit(), tally.sites)),
                    (None, None) => None,
                },
            )
            .collect();
        let samples = routes.len();
        (0..sample_of_read_group.len())
            .map(|at| {
                let sample = sample_of_read_group[at];
                let route = routes[sample];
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
                // `s` only from a deep sample's own reads, and only where no contamination was
                // fitted (spec §5.1; §10 Q4).
                let foreign = match (&table, route, contamination_fitted) {
                    (Some(table), SampleRoute::OwnReads, false) => table.floor.map(|floor| {
                        let (sum, count) = reference_in_foreign[sample];
                        let expected = if samples > 1 && count > 0 {
                            sum / count as f64
                        } else {
                            REFERENCE_IN_FOREIGN_UNMEASURED
                        };
                        foreign_share(floor, expected)
                    }),
                    _ => None,
                };
                ReadGroupOutcome {
                    read_group: ReadGroupId(at as u32),
                    sample,
                    route,
                    sites,
                    table,
                    foreign_share: foreign,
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
            collector.offer(
                1,
                site,
                &TwoAlleleSiteLikelihoods {
                    alternative_copies: 96.0 - 0.01,
                    copies_scored: 96.0,
                    log_likelihoods: vec![Some(likelihoods), Some(likelihoods)],
                    group_copies: Vec::new(),
                    class_reads: vec![reads(0), reads(1)],
                },
            );
        }
        let shapes = [crate::read::read_class::ReadGroupShape::FALLBACK; 2];
        let outcomes = collector.finish(&shapes, false);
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
            // A shallow cohort sample takes no foreign share (§10 Q4).
            assert_eq!(outcome.foreign_share, None);
        }

        let alone = FirstPassCollector::new(
            vec![SampleRoute::of(3.0, 1)],
            vec![0.0],
            Vec::new(),
            vec![0],
        );
        let outcomes = alone.finish(&shapes[..1], false);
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
        for site in 0..100u64 {
            collector.offer(
                1,
                site,
                &TwoAlleleSiteLikelihoods {
                    alternative_copies: 95.0,
                    copies_scored: 96.0,
                    log_likelihoods: vec![Some([-12.0, -2.5, -0.5])],
                    group_copies: Vec::new(),
                    class_reads: vec![reads.clone()],
                },
            );
        }
        let shapes = [crate::read::read_class::ReadGroupShape::FALLBACK];
        let outcomes = collector.finish(&shapes, false);
        assert_eq!(outcomes[0].sites, 0);
    }
}
