//! **The misplacement fit in `call-from-psps`'s first pass** (`doc/devel/ng/spec/read_stray.md`
//! §3.3): what the pass is told about each sample and read group, and the `[misplacement]` section
//! written into `--parameters` at its end.

use std::path::Path;

use crate::calling::misplacement_collector::{FirstPassCollector, ReadGroupOutcome};
use crate::calling::parameters_file::{
    FORMAT_THAT_ADDED_THE_MISPLACEMENT, Misplacement, MisplacementClassRow,
    MisplacementReadGroupRow,
};
use crate::parameter_estimation::misplacement_table::{
    ClassWarrant, SampleRoute, is_fingerprinted, mapq_part_of, placement_of,
};
use crate::read::read_class::ReadGroupShape;
use crate::run::OpenPspCohort;
use crate::types::InbreedingF;

use super::autozygosity::{AutozygosityStepError, read_parameters_file, write_replacing};

/// **What the first pass is told for the fit**: each sample's route, its coefficient and name,
/// each read group's sample and shape, and whether the run's contamination fit filled the foreign
/// slot.
#[derive(Debug, Clone)]
pub(super) struct MisplacementPlan {
    pub routes: Vec<SampleRoute>,
    pub inbreeding: Vec<f64>,
    pub sample_names: Vec<String>,
    pub sample_of_read_group: Vec<usize>,
    /// Each read group's index among its sample's read groups, in its psp header's order.
    pub index_in_sample: Vec<u32>,
    pub shapes: Vec<ReadGroupShape>,
    pub contamination_fitted: bool,
}

impl MisplacementPlan {
    /// The plan for `cohort`: each sample's route from its psp's mean depth (spec §3.3), each read
    /// group's shape from its psp's recalibration row.
    pub fn of(
        cohort: &OpenPspCohort,
        inbreeding: &[InbreedingF],
        contamination_fitted: bool,
    ) -> Self {
        let samples = cohort.sample_count();
        let read_groups = cohort.read_groups();
        let mut shapes = vec![ReadGroupShape::FALLBACK; read_groups.len()];
        let mut sample_of_read_group = vec![0; read_groups.len()];
        let mut index_in_sample = vec![0; read_groups.len()];
        let mut routes = Vec::with_capacity(samples);
        for (sample, (header, own)) in cohort
            .headers()
            .zip(read_groups.read_groups_per_sample())
            .enumerate()
        {
            let recalibration = &header.base_quality_recalibration;
            routes.push(SampleRoute::of(recalibration.mean_depth, samples));
            for (index, &read_group) in own.read_groups.iter().enumerate() {
                sample_of_read_group[read_group.get() as usize] = sample;
                index_in_sample[read_group.get() as usize] = index as u32;
            }
            for row in &recalibration.read_groups {
                if let Some(&read_group) = own.read_groups.get(row.walk_local_id.get() as usize) {
                    shapes[read_group.get() as usize] = row.shape;
                }
            }
        }
        Self {
            routes,
            inbreeding: inbreeding.iter().map(|f| f.get()).collect(),
            sample_names: cohort.sample_names().map(str::to_owned).collect(),
            sample_of_read_group,
            index_in_sample,
            shapes,
            contamination_fitted,
        }
    }

    /// The collector the first pass feeds, comparing each sample with its genetic groups where
    /// `group_shares` holds them.
    pub fn collector(&self, group_shares: Vec<Vec<f64>>) -> FirstPassCollector {
        FirstPassCollector::new(
            self.routes.clone(),
            self.inbreeding.clone(),
            group_shares,
            self.sample_of_read_group.clone(),
        )
    }
}

/// **The `[misplacement]` section of the fit's outcomes**, rows in sample-name order and then
/// read-group order.
pub(super) fn section_of(plan: &MisplacementPlan, outcomes: &[ReadGroupOutcome]) -> Misplacement {
    let mut order: Vec<&ReadGroupOutcome> = outcomes.iter().collect();
    order.sort_by(|one, other| {
        plan.sample_names[one.sample]
            .cmp(&plan.sample_names[other.sample])
            .then(
                plan.index_in_sample[one.read_group.get() as usize]
                    .cmp(&plan.index_in_sample[other.read_group.get() as usize]),
            )
    });
    let mut read_groups = Vec::with_capacity(order.len());
    let mut classes = Vec::new();
    for outcome in order {
        let at = outcome.read_group.get() as usize;
        let shape = plan.shapes[at];
        let fitted_from = match (&outcome.table, outcome.route) {
            (None, SampleRoute::OwnReads | SampleRoute::SettledSites) => "no_floor",
            (_, route) => route.word(),
        };
        let foreign_share_from = if plan.contamination_fitted {
            "contamination"
        } else if outcome.foreign_share.is_some() {
            "floor"
        } else {
            "none"
        };
        let index = plan.index_in_sample[at];
        read_groups.push(MisplacementReadGroupRow {
            read_group: index,
            sample: plan.sample_names[outcome.sample].clone(),
            top_mapq: shape.top_mapq,
            fragment_bound: shape.fragment_bound,
            paired: shape.paired,
            fitted_from: fitted_from.to_owned(),
            sites: outcome.sites,
            floor: outcome.table.as_ref().and_then(|table| table.floor),
            foreign_share: outcome.foreign_share,
            foreign_share_from: foreign_share_from.to_owned(),
        });
        if let Some(table) = &outcome.table {
            for (k, entry) in table.entries.iter().enumerate() {
                let Some(entry) = entry else { continue };
                classes.push(MisplacementClassRow {
                    sample: plan.sample_names[outcome.sample].clone(),
                    read_group: index,
                    mapq_part: mapq_part_of(k) as u8,
                    mate: ["in_place", "elsewhere", "unpaired"][placement_of(k)].to_owned(),
                    fingerprint: is_fingerprinted(k),
                    chance: entry.chance,
                    warrant: match entry.warrant {
                        ClassWarrant::Fitted => "fitted",
                        ClassWarrant::PooledOverMates => "pooled_over_mates",
                        ClassWarrant::PooledOverFingerprinted => "pooled_over_fingerprinted",
                        ClassWarrant::PooledOverReadGroups => "pooled_over_read_groups",
                        ClassWarrant::Stated => "stated",
                    }
                    .to_owned(),
                    reads: entry.reads,
                });
            }
        }
    }
    Misplacement {
        read_groups,
        classes,
    }
}

/// **Write `section` into the parameters file at `path`**, raising an older format to the one
/// that added it.
///
/// # Errors
///
/// When the file cannot be read or written.
pub(super) fn write_into(path: &Path, section: Misplacement) -> Result<(), AutozygosityStepError> {
    let mut file = read_parameters_file(path)?;
    file.misplacement = Some(section);
    file.format_version = file.format_version.max(FORMAT_THAT_ADDED_THE_MISPLACEMENT);
    write_replacing(path, file.to_toml().as_bytes())
}

/// **One line a read group for the terminal**: its sample, how its table was fitted, the sites,
/// the floor and the foreign share, and its fitted classes as Phred.
pub(super) fn report_lines(section: &Misplacement) -> Vec<String> {
    section
        .read_groups
        .iter()
        .map(|row| {
            let classes: Vec<String> = section
                .classes
                .iter()
                .filter(|class| {
                    class.sample == row.sample
                        && class.read_group == row.read_group
                        && class.warrant != "stated"
                })
                .map(|class| {
                    format!(
                        "{}{}{}:{:.1}",
                        if class.mapq_part == 26 {
                            "top".to_owned()
                        } else {
                            format!("{}x", class.mapq_part)
                        },
                        match class.mate.as_str() {
                            "in_place" => "",
                            "elsewhere" => "/e",
                            _ => "/u",
                        },
                        if class.fingerprint { "/f" } else { "" },
                        -10.0 * crate::float::log10(class.chance.max(1e-30))
                    )
                })
                .collect();
            format!(
                "misplacement: {} read group {}: {} over {} sites; floor {}; foreign share {} ({}); \
                 classes (Phred) {}",
                row.sample,
                row.read_group,
                row.fitted_from,
                row.sites,
                row.floor.map_or("absent".to_owned(), |floor| format!("{floor:.2e}")),
                row.foreign_share
                    .map_or("absent".to_owned(), |share| format!("{share:.2e}")),
                row.foreign_share_from,
                if classes.is_empty() {
                    "none".to_owned()
                } else {
                    classes.join(" ")
                }
            )
        })
        .collect()
}
