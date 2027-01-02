//! **The deep read groups' misplacement tables, floors and foreign shares, fitted from the census**
//! (`doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §4; `read_stray.md` §3.3, §5.2).
//!
//! A sample of 15 reads a position or more is **deep**: its table is learned from its own reads.
//! Each of its psps' censuses keeps, per read group, a bounded sample of the two-allele SNP sites
//! the fit reads. Here each deep read group is fitted from that sample
//! ([`fit_own_reads`] then [`table_of`]), and its foreign share is read off its floor and the
//! sample's `E[1 − p]`, which the joint fit measured from the census positions
//! ([`ReferenceInForeign`]). The answer is one `[misplacement]` row a deep read group, marked
//! `fitted_by = "estimate_parameters"`. Shallow samples get no row: their tables need the other
//! samples' genotypes, which only the first pass over the psps has, later in the command
//! (`inbreeding_segments.rs`).
//!
//! **Before a read group is fitted, its census sites go through the first pass's last test**
//! ([`CensusSiteScorer`]): a site is kept where the sample, scored alone under this run's fitted
//! calibration, contamination and prior seed, carries half a copy of the alternative or more.
//! `generate-psps` cannot apply it, and without it the census keeps sites whose alternative reads
//! are sequencing errors (plan §5.11).

use std::collections::BTreeMap;

use rayon::prelude::*;

use crate::calling::FrozenParameters;
use crate::calling::census_site_copies::{CensusSite, CensusSiteScorer, typical_read_error};
use crate::calling::parameters_file::{
    FITTED_BY_ESTIMATE_PARAMETERS, FLOOR_NOT_CREDIBLE, Misplacement, MisplacementClassRow,
    MisplacementReadGroupRow,
};
use crate::parameter_estimation::joint::census::{CensusError, CohortCensusEvidence};
use crate::parameter_estimation::joint::contamination::ContaminationEstimate;
use crate::parameter_estimation::joint::fit::JointFit;
use crate::parameter_estimation::joint::reference_in_foreign::ReferenceInForeign;
use crate::parameter_estimation::misplacement_table::{
    FitSite, FloorDoubt, MIN_CLASS_READS, MIN_MEAN_DEPTH_FOR_OWN_READS, MapqSpan, ReadGroupFit,
    SampleRoute, SampledSites, SitePrior, fit_own_reads, foreign_share, table_of,
};
use crate::read::read_class::ReadGroupShape;
use crate::run::{OpenPspCohort, SampleMisplacementShape};
use crate::types::ReadGroupId;

/// **At most this many deep samples' sites are decoded at once.** One read group's sites take
/// up to about 30 MB decoded and laid out for the fit (plan §3.5), so a band of eight
/// single-library samples holds about a quarter of a gigabyte.
const SAMPLES_A_BAND: usize = 8;

/// **Which samples are deep**, one flag a sample in the cohort's order: what the joint fit is told
/// to measure `E[1 − p]` for.
pub(super) fn deep_samples(shapes: &[SampleMisplacementShape]) -> Vec<bool> {
    shapes
        .iter()
        .map(|sample| sample.route == SampleRoute::OwnReads)
        .collect()
}

/// **One deep read group, as the fit and the file need it.**
struct DeepReadGroup {
    sample: usize,
    /// Its run-wide id: what the census and the run's parameters key it by.
    id: ReadGroupId,
    /// Its index in its psp header: what the file names it by.
    header_index: u32,
    shape: ReadGroupShape,
    /// The mapping qualities its reads span: from the lowest its walk admitted to its top.
    mapqs: MapqSpan,
    /// What the read group's contamination fit gave, where batches were declared.
    contamination_measured: bool,
}

/// **One deep read group's fit**, before its sample's other read groups are known.
struct Fitted {
    at: usize,
    fit: ReadGroupFit,
    /// The sites the census's sample stands for: each kept site times its weight.
    sites: u64,
    /// The census sites offered, and those the first pass's test kept.
    offered: usize,
    kept: usize,
}

/// **The `[misplacement]` section of the cohort's deep read groups**, or `None` where there is
/// none: no deep sample, or psps written without the read-stray model, whose censuses keep no
/// sites.
///
/// `cohort` and `evidence` hold the same samples in the same order (sample name); `shapes` is
/// `cohort`'s ([`OpenPspCohort::misplacement_shapes`]); `fit` is the joint fit, which carries each
/// sample's `E[1 − p]` and its read groups' contamination; `parameters` are the run's, built from
/// that fit, which score each census site before it is fitted ([`CensusSiteScorer`]).
///
/// # Errors
///
/// [`CensusError`] where a census will not give up its sites.
///
/// # Panics
///
/// When `cohort` and `evidence` do not hold the same samples in the same order, or a read group
/// the census declares is not in its psp's header.
pub(super) fn section_from_the_census(
    evidence: &mut CohortCensusEvidence,
    cohort: &OpenPspCohort,
    shapes: &[SampleMisplacementShape],
    fit: &JointFit,
    parameters: &FrozenParameters<'_>,
) -> Result<Option<Misplacement>, CensusError> {
    assert!(
        evidence.sample_names().eq(cohort.sample_names()),
        "the census and the psps hold the samples in one order"
    );
    let names: Vec<String> = evidence.sample_names().map(str::to_owned).collect();
    let deep: Vec<usize> = (0..shapes.len())
        .filter(|&s| shapes[s].route == SampleRoute::OwnReads)
        .collect();

    // Each deep read group, by its run-wide id in the census's numbering.
    let mut read_groups: Vec<DeepReadGroup> = Vec::new();
    let mut slot_of: BTreeMap<ReadGroupId, usize> = BTreeMap::new();
    for &s in &deep {
        let in_the_header: Vec<&str> = cohort.read_groups().read_groups_per_sample()[s]
            .read_groups
            .iter()
            .map(|&id| &*cohort.read_groups().get(id).id)
            .collect();
        let contamination = fit.contamination.get(&names[s]);
        for (id, named) in evidence.samples()[s].declared_read_groups() {
            let header_index = in_the_header
                .iter()
                .position(|declared| *declared == named.declared_id)
                .unwrap_or_else(|| {
                    panic!(
                        "read group {} of sample {} is in its census and not in its psp's header",
                        named.declared_id, names[s]
                    )
                });
            slot_of.insert(*id, read_groups.len());
            read_groups.push(DeepReadGroup {
                sample: s,
                id: *id,
                header_index: header_index as u32,
                shape: shapes[s].read_groups[header_index].1,
                mapqs: shapes[s].mapqs_of(header_index),
                contamination_measured: contamination.is_some_and(|estimates| {
                    estimates.iter().any(|(group, estimate)| {
                        group == id && matches!(estimate, ContaminationEstimate::Estimated { .. })
                    })
                }),
            });
        }
    }

    // Each deep sample's read groups, for its scorer.
    let mut groups_of: BTreeMap<usize, Vec<ReadGroupId>> = BTreeMap::new();
    for group in &read_groups {
        groups_of.entry(group.sample).or_default().push(group.id);
    }

    // **The fits, a band of consecutive deep samples at a time**, every read group of the band in
    // parallel; each read group's census sites first go through the first pass's test.
    let mut fitted: Vec<Fitted> = Vec::new();
    for band in bands_of(&deep, SAMPLES_A_BAND) {
        let start = band.start;
        let of_band = evidence.with_misplacement_sites(band, |samples| {
            let work: Vec<(usize, &SampledSites)> = samples
                .iter()
                .enumerate()
                .filter(|(offset, _)| shapes[start + offset].route == SampleRoute::OwnReads)
                .flat_map(|(_, groups)| groups.iter())
                .map(|(id, sites)| (slot_of[id], *sites))
                .collect();
            work.into_par_iter()
                .map(|(at, sampled)| {
                    let group = &read_groups[at];
                    let offered = sampled.fit_sites();
                    let offered_count = offered.len();
                    let mut scorer = CensusSiteScorer::new(parameters, &groups_of[&group.sample]);
                    let typical_error =
                        typical_read_error(offered.iter().map(|site| site.reads.as_slice()));
                    let mut kept_at: Vec<usize> = Vec::new();
                    let sites: Vec<FitSite> = offered
                        .into_iter()
                        .enumerate()
                        .filter(|(_, site)| {
                            scorer.carries_the_alternative(
                                group.id,
                                CensusSite {
                                    reads: &site.reads,
                                    mapqs: group.mapqs,
                                    typical_error,
                                },
                            )
                        })
                        .map(|(index, site)| {
                            kept_at.push(index);
                            site
                        })
                        .collect();
                    dump_kept_sites(group.header_index, &kept_at, &sites);
                    dump_fit_sites(&sites);
                    let stands_for: f64 = sites.iter().map(|site| site.weight).sum();
                    Fitted {
                        at,
                        fit: fit_own_reads(
                            &sites,
                            group.mapqs,
                            group.shape.paired,
                            reference_in_foreign_of(group.sample, &fit.reference_in_foreign)
                                .expected,
                        ),
                        sites: stands_for.round() as u64,
                        offered: offered_count,
                        kept: sites.len(),
                    }
                })
                .collect::<Vec<Fitted>>()
        })?;
        let mut of_band = of_band;
        of_band.sort_by_key(|one| (read_groups[one.at].sample, read_groups[one.at].header_index));
        for one in &of_band {
            let group = &read_groups[one.at];
            crate::parameter_estimation::progress::note(format!(
                "misplacement: sample {}, read group {}: {} of {} census sites kept, {} dropped \
                 (the sample alone carries under half a copy of the alternative there); its floor \
                 fitted at the {} site(s) whose reads all have the top mapping quality; the last \
                 fit of its other classes ran {} rounds",
                names[group.sample],
                group.header_index,
                one.kept,
                one.offered,
                one.offered - one.kept,
                one.fit.floor.map_or(0, |floor| floor.sites),
                one.fit.rounds
            ));
            if !one.fit.converged {
                tracing::warn!(
                    "misplacement: sample {}, read group {}: the fit had not converged after {} \
                     rounds (a round still moved a rate by more than 1 part in 10,000 of \
                     itself, or a genotype weight or a misplaced read's chance of showing the \
                     alternative by more than 1 in 10,000); its table is written as the last \
                     round left it",
                    names[group.sample],
                    group.header_index,
                    one.fit.rounds
                );
            }
        }
        fitted.extend(of_band);
    }
    if fitted.is_empty() {
        return Ok(None);
    }
    for one in &fitted {
        let group = &read_groups[one.at];
        if let Some(doubt) = one.doubt(group.sample, &fit.reference_in_foreign) {
            tracing::warn!(
                "misplacement: sample {}, read group {}: its floor is not used, because {doubt}. \
                 Calling scores its reads at the mapping quality the aligner states, and it gets \
                 no foreign share",
                names[group.sample],
                group.header_index,
            );
        }
    }
    Ok(Some(rows_of(
        &names,
        &read_groups,
        fitted,
        &fit.reference_in_foreign,
    )))
}

/// A sample's `E[1 − p]`, or the stated value where the joint fit measured none.
fn reference_in_foreign_of(sample: usize, measured: &[ReferenceInForeign]) -> ReferenceInForeign {
    measured
        .get(sample)
        .copied()
        .unwrap_or(ReferenceInForeign::UNMEASURED)
}

impl Fitted {
    /// Why this read group's floor is not to be used, if it is not, at its sample's `E[1 − p]`.
    fn doubt(&self, sample: usize, measured: &[ReferenceInForeign]) -> Option<FloorDoubt> {
        self.fit
            .floor?
            .doubt(reference_in_foreign_of(sample, measured).expected)
    }
}

/// **The rows of the fitted read groups**: each one's table from its fit and its sample's other
/// read groups' fits, its floor, and its foreign share at its sample's `E[1 − p]`. Rows in
/// sample-name order and then header order, as the first pass writes them; classes in the rows'
/// order and then by class.
///
/// **A read group whose floor is not believed** ([`FloorDoubt`]) gets a row marked
/// [`FLOOR_NOT_CREDIBLE`] with no floor, no share and no classes, which calling reads as it reads
/// a missing table; and none of its classes is lent to the sample's other read groups.
fn rows_of(
    names: &[String],
    read_groups: &[DeepReadGroup],
    mut fitted: Vec<Fitted>,
    reference_in_foreign: &[ReferenceInForeign],
) -> Misplacement {
    fitted.sort_by_key(|one| {
        let group = &read_groups[one.at];
        (group.sample, group.header_index)
    });
    let mut rows = Vec::with_capacity(fitted.len());
    let mut classes = Vec::new();
    for one in &fitted {
        let group = &read_groups[one.at];
        let siblings: Vec<&ReadGroupFit> = fitted
            .iter()
            .filter(|other| {
                read_groups[other.at].sample == group.sample
                    && other.doubt(group.sample, reference_in_foreign).is_none()
            })
            .map(|other| &other.fit)
            .collect();
        let expected = reference_in_foreign_of(group.sample, reference_in_foreign);
        let doubted = one.doubt(group.sample, reference_in_foreign).is_some();
        let mut table = table_of(&one.fit, &siblings, group.mapqs, group.shape.paired);
        if doubted {
            table.floor = None;
        }
        let share = table
            .floor
            .map(|floor| foreign_share(floor, expected.expected));
        let name = &names[group.sample];
        rows.push(MisplacementReadGroupRow {
            read_group: group.header_index,
            sample: name.clone(),
            top_mapq: group.shape.top_mapq,
            fragment_bound: group.shape.fragment_bound,
            paired: group.shape.paired,
            fitted_from: if table.floor.is_some() {
                "own_reads"
            } else if doubted {
                FLOOR_NOT_CREDIBLE
            } else {
                "no_floor"
            }
            .to_owned(),
            sites: one.sites,
            floor: table.floor,
            foreign_share: share,
            foreign_share_from: if share.is_some() {
                "floor"
            } else if group.contamination_measured {
                "contamination"
            } else {
                "none"
            }
            .to_owned(),
            fitted_by: FITTED_BY_ESTIMATE_PARAMETERS.to_owned(),
            expected_reference_in_foreign: Some(expected.expected),
            reference_in_foreign_positions: Some(expected.positions),
        });
        if table.floor.is_some() {
            classes.extend(MisplacementClassRow::rows_of(
                name,
                group.header_index,
                &table,
            ));
        }
    }
    Misplacement {
        read_groups: rows,
        classes,
    }
}

/// **What the log says about each table this run did not fit** (review 2026-12-23), one line
/// each; empty where every deep read group got its table. Before it, a cohort with no sample of
/// 15 reads a position or more ran through `estimate-parameters` without a word about
/// misplacement, and a deep read group left without a table showed only its count of sites.
///
/// - **No deep sample**: no table is fitted here. Which numbers calling then uses depends on the
///   cohort: a sample alone is scored at the mapping quality its aligner states; in a cohort,
///   `estimate-parameters`' first pass fits each sample from the sites the other samples settle.
/// - **Deep samples whose censuses keep no sites** (`section` is `None`): psps walked without the
///   read-stray model.
/// - **A deep read group without a floor** (`no_floor`): its reads of the top mapping quality, at
///   the sites whose reads all have it, were under [`MIN_CLASS_READS`], so its excesses cannot be
///   read off. (One whose floor is not believed is warned about where it is judged.)
pub(super) fn lines_for_what_was_not_fitted(
    shapes: &[SampleMisplacementShape],
    section: Option<&Misplacement>,
) -> Vec<String> {
    let deep = shapes
        .iter()
        .filter(|sample| sample.route == SampleRoute::OwnReads)
        .count();
    if deep == 0 {
        let then = if shapes.len() == 1 {
            "the sample is alone, so calling scores its reads at the mapping quality the aligner \
             states"
        } else {
            "the first pass over the psps, later in this run, fits each sample's table from \
             the sites the other samples settle"
        };
        return vec![format!(
            "misplacement: no sample has {MIN_MEAN_DEPTH_FOR_OWN_READS} reads a position or more, \
             so no misplacement table and no foreign share is fitted here; {then}"
        )];
    }
    let Some(section) = section else {
        return vec![format!(
            "misplacement: {deep} sample(s) have {MIN_MEAN_DEPTH_FOR_OWN_READS} reads a position \
             or more, but their psps keep no sites for the fit (psps written without the \
             read-stray model), so no misplacement table is fitted"
        )];
    };
    section
        .read_groups
        .iter()
        .filter(|row| row.fitted_from == "no_floor")
        .map(|row| {
            format!(
                "misplacement: sample {}, read group {}: no table. Its reads of the top mapping \
                 quality, at those of the {} site(s) the fit read whose reads all have it, are \
                 under the {MIN_CLASS_READS} a floor needs; calling scores its reads at the mapping quality the aligner states, and \
                 it gets no foreign share from the floor",
                row.sample, row.read_group, row.sites
            )
        })
        .collect()
}

/// **Research aid, not a feature**: with `PVC_MISPLACEMENT_DUMP=<path>` set, each deep read
/// group's fit sites are appended to that file as TSV (site, weight, prior, class, reference
/// reads, alternative reads, base error), one line a class at a site, so fit variants can be tried
/// outside the caller. Unset, nothing is written. A write that fails is reported and ignored.
/// The only writer: the deep read groups are fitted here and nowhere else.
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

/// **Research aid, not a feature**: with `PVC_MISPLACEMENT_KEPT_SITES=<path>` set, every census
/// site a deep read group keeps after the first pass's test ([`CensusSiteScorer`]) is appended to
/// that file, one line a read class, in the columns of `generate-psps`'s `PVC_MISPLACEMENT_SITES`
/// (`run::misplacement_sites`): contig, position, read group (its index in its psp header, which
/// is the walk's own id), class, reference reads, alternative reads, base error.
///
/// **The census keeps no position**, so the contig column is `.` and the position column holds
/// the site's index among the read group's census sites (both tiers, top-MAPQ tier first, each in
/// genome order); the indices the test dropped are missing. A read group's lines are written
/// together; read groups fitted in parallel share the file. Unset, nothing is written. A write
/// that fails is reported and ignored.
fn dump_kept_sites(read_group: u32, kept_at: &[usize], sites: &[FitSite]) {
    use std::io::Write as _;
    use std::sync::{Mutex, OnceLock};
    static FILE: OnceLock<Option<Mutex<std::fs::File>>> = OnceLock::new();
    let file = FILE.get_or_init(|| {
        let path = std::env::var_os("PVC_MISPLACEMENT_KEPT_SITES")?;
        match std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
        {
            Ok(file) => Some(Mutex::new(file)),
            Err(error) => {
                tracing::warn!("PVC_MISPLACEMENT_KEPT_SITES: {error}");
                None
            }
        }
    });
    let Some(file) = file else {
        return;
    };
    let mut text = String::new();
    for (index, site) in kept_at.iter().zip(sites) {
        for r in &site.reads {
            text.push_str(&format!(
                ".\t{index}\t{read_group}\t{}\t{}\t{}\t{:e}\n",
                r.class, r.reference, r.alternative, r.error
            ));
        }
    }
    if let Ok(mut file) = file.lock()
        && let Err(error) = file.write_all(text.as_bytes())
    {
        tracing::warn!("PVC_MISPLACEMENT_KEPT_SITES: {error}");
    }
}

/// `samples` (ascending) cut into runs of consecutive indices, each at most `most` long.
fn bands_of(samples: &[usize], most: usize) -> Vec<std::ops::Range<usize>> {
    let mut out: Vec<std::ops::Range<usize>> = Vec::new();
    for &s in samples {
        match out.last_mut() {
            Some(band) if band.end == s && band.len() < most => band.end = s + 1,
            _ => out.push(s..s + 1),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **Bands are runs of consecutive deep samples**, cut at the bound: a shallow sample between
    /// two deep ones is never decoded.
    #[test]
    fn bands_are_runs_of_consecutive_samples_cut_at_the_bound() {
        assert_eq!(
            bands_of(&[0, 1, 2, 4, 5, 9], 2),
            vec![0..2, 2..3, 4..6, 9..10]
        );
        assert!(bands_of(&[], 8).is_empty());
    }

    /// **The rows are in sample-name order and then header order, whatever order the read groups
    /// were fitted in, and each divides its floor by its own sample's `E[1 − p]`**: the measured
    /// one for one sample, the stated 1/3 over no position for the other.
    #[test]
    fn rows_are_in_sample_then_header_order_with_the_samples_e_one_minus_p() {
        use crate::parameter_estimation::misplacement_table::{
            ClassReads, FitSite, IN_PLACE, SitePrior, TOP_MAPQ_PART, class_index,
        };
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        // 2,000 alternative-homozygous sites, one reference read in a hundred at the top class.
        let sites: Vec<FitSite> = (0..2_000)
            .map(|site| FitSite {
                prior: SitePrior::Shared,
                reads: vec![ClassReads {
                    class: top,
                    reference: u32::from(site % 10 == 0),
                    alternative: 10 - u32::from(site % 10 == 0),
                    error: 1e-3,
                }],
                weight: 1.0,
            })
            .collect();
        let shape = ReadGroupShape {
            top_mapq: 60,
            fragment_bound: 600,
            fragment_bound_measured: true,
            paired: true,
        };
        let group = |sample, header_index| DeepReadGroup {
            sample,
            id: ReadGroupId(header_index),
            header_index,
            shape,
            mapqs: MapqSpan::up_to(shape.top_mapq),
            contamination_measured: false,
        };
        let read_groups = vec![group(1, 0), group(0, 1), group(0, 0)];
        let fitted = (0..3)
            .map(|at| Fitted {
                at,
                fit: fit_own_reads(&sites, MapqSpan::up_to(60), true, 1.0 / 3.0),
                sites: 2_000,
                offered: 2_000,
                kept: 2_000,
            })
            .collect();
        let expected = [
            ReferenceInForeign {
                expected: 0.5,
                positions: 40,
            },
            ReferenceInForeign::UNMEASURED,
        ];
        let section = rows_of(
            &["alpha".to_owned(), "beta".to_owned()],
            &read_groups,
            fitted,
            &expected,
        );
        let order: Vec<(&str, u32)> = section
            .read_groups
            .iter()
            .map(|row| (row.sample.as_str(), row.read_group))
            .collect();
        assert_eq!(order, vec![("alpha", 0), ("alpha", 1), ("beta", 0)]);
        for row in &section.read_groups {
            assert_eq!(row.fitted_by, FITTED_BY_ESTIMATE_PARAMETERS);
            assert_eq!(row.fitted_from, "own_reads");
            assert_eq!(row.foreign_share_from, "floor");
            let floor = row.floor.expect("a floor over 20,000 top-class reads");
            let (divisor, positions) = if row.sample == "alpha" {
                (0.5, 40)
            } else {
                (1.0 / 3.0, 0)
            };
            assert_eq!(row.expected_reference_in_foreign, Some(divisor));
            assert_eq!(row.reference_in_foreign_positions, Some(positions));
            assert_eq!(row.foreign_share, Some(foreign_share(floor, divisor)));
        }
        assert!(
            section.classes.iter().all(|class| section
                .read_groups
                .iter()
                .any(|row| row.sample == class.sample && row.read_group == class.read_group)),
            "every class row belongs to a row"
        );
        assert!(!section.classes.is_empty());
    }

    /// **A read group whose floor would make 6 reads in 10 another individual's gets a row that
    /// says so, with no floor, no share and no classes, and lends its rates to nobody**: the
    /// sample's other read group has 50 reads of the lower class, under the 100 a rate of its own
    /// needs, and takes the first's while the first is believed.
    #[test]
    fn a_floor_that_is_not_believed_leaves_a_marked_row_and_is_not_lent() {
        use crate::parameter_estimation::misplacement_table::{
            ClassReads, IN_PLACE, PLACEMENTS, TOP_MAPQ_PART, class_index,
        };
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let low = 3 * PLACEMENTS + IN_PLACE;
        let all_alternative = |class| ClassReads {
            class,
            reference: 0,
            alternative: 10,
            error: 1e-3,
        };
        let sites = |of_low: usize| -> Vec<FitSite> {
            (0..2_000)
                .map(|site| FitSite {
                    prior: SitePrior::Shared,
                    reads: if site < of_low {
                        vec![all_alternative(low), all_alternative(top)]
                    } else {
                        vec![all_alternative(top)]
                    },
                    weight: 1.0,
                })
                .collect()
        };
        let fit_of = |of_low| fit_own_reads(&sites(of_low), MapqSpan::up_to(60), true, 1.0 / 3.0);
        let section_with = |floor_of_the_first: Option<f64>| {
            let mut first = fit_of(1_000);
            if let Some(rate) = floor_of_the_first {
                let floor = first.floor.as_mut().expect("a floor");
                floor.class.rate = rate;
                floor.rate_from_the_high_start = rate;
            }
            let group = |header_index| DeepReadGroup {
                sample: 0,
                id: ReadGroupId(header_index),
                header_index,
                shape: ReadGroupShape {
                    top_mapq: 60,
                    fragment_bound: 600,
                    fragment_bound_measured: true,
                    paired: true,
                },
                mapqs: MapqSpan::up_to(60),
                contamination_measured: false,
            };
            let fitted = [first, fit_of(5)]
                .into_iter()
                .enumerate()
                .map(|(at, fit)| Fitted {
                    at,
                    fit,
                    sites: 2_000,
                    offered: 2_000,
                    kept: 2_000,
                })
                .collect();
            rows_of(
                &["alpha".to_owned()],
                &[group(0), group(1)],
                fitted,
                &[ReferenceInForeign::UNMEASURED],
            )
        };
        let classes = |section: &Misplacement, read_group| {
            section
                .classes
                .iter()
                .filter(|class| class.read_group == read_group)
                .count()
        };
        let believed = section_with(None);
        assert_eq!(believed.read_groups[0].fitted_from, "own_reads");
        let lent = classes(&believed, 1);

        let doubted = section_with(Some(0.2));
        let row = &doubted.read_groups[0];
        assert_eq!(row.fitted_from, FLOOR_NOT_CREDIBLE);
        assert_eq!((row.floor, row.foreign_share), (None, None));
        assert_eq!(row.foreign_share_from, "none");
        assert_eq!(classes(&doubted, 0), 0);
        assert_eq!(doubted.read_groups[1].fitted_from, "own_reads");
        assert!(
            classes(&doubted, 1) < lent,
            "{} classes with the doubted read group's, {lent} when it was believed",
            classes(&doubted, 1)
        );
        // Named once, where it is judged, and not again among the tables that were not fitted.
        let deep = SampleMisplacementShape {
            route: SampleRoute::OwnReads,
            read_groups: vec![(ReadGroupId(0), ReadGroupShape::FALLBACK)],
            lowest_mapq: 20,
        };
        assert!(lines_for_what_was_not_fitted(&[deep], Some(&doubted)).is_empty());
    }

    /// **A run that fits no table says so, and why** (review 2026-12-23): a lone shallow sample,
    /// a shallow cohort, deep samples whose psps keep no sites, and a deep read group without a
    /// floor each get a line; a deep read group with its table gets none.
    #[test]
    fn the_log_names_each_table_that_was_not_fitted() {
        use crate::calling::parameters_file::tests_support::an_estimate_parameters_row;
        let sample = |route| SampleMisplacementShape {
            route,
            read_groups: vec![(ReadGroupId(0), ReadGroupShape::FALLBACK)],
            lowest_mapq: 20,
        };
        let alone = lines_for_what_was_not_fitted(&[sample(SampleRoute::ShallowAlone)], None);
        assert_eq!(alone.len(), 1);
        assert!(alone[0].contains("no sample has 15 reads a position or more"));
        assert!(alone[0].contains("the mapping quality the aligner states"));

        let cohort = lines_for_what_was_not_fitted(
            &[
                sample(SampleRoute::SettledSites),
                sample(SampleRoute::SettledSites),
            ],
            None,
        );
        assert_eq!(cohort.len(), 1);
        assert!(cohort[0].contains("fits each sample's table"));

        let deep = [
            sample(SampleRoute::OwnReads),
            sample(SampleRoute::SettledSites),
        ];
        let without_sites = lines_for_what_was_not_fitted(&deep, None);
        assert_eq!(without_sites.len(), 1);
        assert!(without_sites[0].contains("keep no sites for the fit"));

        let with_floor = an_estimate_parameters_row();
        assert!(with_floor.floor.is_some(), "the fixture's row has a floor");
        let mut without_floor = an_estimate_parameters_row();
        without_floor.sample = "floorless".to_owned();
        without_floor.read_group = 3;
        without_floor.fitted_from = "no_floor".to_owned();
        without_floor.sites = 7;
        without_floor.floor = None;
        without_floor.foreign_share = None;
        let section = Misplacement {
            read_groups: vec![with_floor, without_floor],
            classes: Vec::new(),
        };
        let lines = lines_for_what_was_not_fitted(&deep, Some(&section));
        assert_eq!(lines.len(), 1, "{lines:?}");
        assert!(lines[0].contains("sample floorless, read group 3: no table"));
        assert!(lines[0].contains("7 site(s)"));
        assert!(lines[0].contains("under the 100 a floor needs"));
    }
}
