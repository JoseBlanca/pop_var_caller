//! **The shallow samples' misplacement tables, fitted from the first pass over the psps**
//! (`doc/devel/ng/spec/read_stray.md` §3.3; plan
//! `doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §5): what the first pass is told about
//! each sample and read group, and the `[misplacement]` section it hands back.
//!
//! **Two fits, one section, both in `estimate-parameters`.** The census fit
//! ([`misplacement`](super::misplacement)) fits each deep sample's read groups (15 reads a
//! position or more) and marks its rows `fitted_by = "estimate_parameters"`. The first pass
//! ([`inbreeding_segments`](super::inbreeding_segments)) scores with those rows, fits the
//! shallow cohort samples' tables from settled sites, and hands the section back with the deep
//! rows unchanged and its own rows added. Until 2026-12-24 the first pass ran in
//! `call-from-psps`, which is why its rows are called `first_pass` rows and carry no
//! `fitted_by` key.

use crate::calling::misplacement_collector::{FirstPassCollector, ReadGroupOutcome};
use crate::calling::parameters_file::{
    FITTED_BY_FIRST_PASS, Misplacement, MisplacementClassRow, MisplacementReadGroupRow,
};
use crate::parameter_estimation::misplacement_table::SampleRoute;
use crate::read::read_class::ReadGroupShape;
use crate::run::OpenPspCohort;
use crate::types::InbreedingF;

/// **What the first pass is told for the fit**: each sample's route, its coefficient and name,
/// each read group's sample, index and shape, whether the run's contamination fit measured it, and
/// the rows `estimate-parameters` wrote, which go back into the section unchanged.
#[derive(Debug, Clone)]
pub(super) struct MisplacementPlan {
    pub routes: Vec<SampleRoute>,
    pub inbreeding: Vec<f64>,
    pub sample_names: Vec<String>,
    pub sample_of_read_group: Vec<usize>,
    /// Each read group's index among its sample's read groups, in its psp header's order.
    pub index_in_sample: Vec<u32>,
    pub shapes: Vec<ReadGroupShape>,
    /// The lowest MAPQ each read group's sample's walk admitted, by run-wide read-group id
    /// ([`SampleMisplacementShape::lowest_mapq`]).
    pub lowest_mapq: Vec<u8>,
    /// Whether the run's contamination fit measured each read group (`c` from markers it put
    /// reads on), by run-wide read-group id.
    pub contamination_measured: Vec<bool>,
    /// The parameters file's `estimate_parameters` rows, with their classes.
    pub estimated: Misplacement,
}

impl MisplacementPlan {
    /// The plan for `cohort`: each sample's route from its psp's mean depth (spec §3.3), each read
    /// group's shape from its psp's recalibration row. `contamination_measured` is by run-wide
    /// read-group id, empty where the run has no contamination at all; `estimated` is the file's
    /// `estimate_parameters` rows.
    pub fn of(
        cohort: &OpenPspCohort,
        inbreeding: &[InbreedingF],
        contamination_measured: Vec<bool>,
        estimated: Misplacement,
    ) -> Self {
        let read_groups = cohort.read_groups();
        let mut shapes = vec![ReadGroupShape::FALLBACK; read_groups.len()];
        let mut lowest_mapq = vec![0; read_groups.len()];
        let mut sample_of_read_group = vec![0; read_groups.len()];
        let mut index_in_sample = vec![0; read_groups.len()];
        let mut routes = Vec::with_capacity(cohort.sample_count());
        for (sample, of_sample) in cohort.misplacement_shapes().into_iter().enumerate() {
            routes.push(of_sample.route);
            let lowest = of_sample.lowest_mapq;
            for (index, (read_group, shape)) in of_sample.read_groups.into_iter().enumerate() {
                lowest_mapq[read_group.get() as usize] = lowest;
                sample_of_read_group[read_group.get() as usize] = sample;
                index_in_sample[read_group.get() as usize] = index as u32;
                shapes[read_group.get() as usize] = shape;
            }
        }
        Self {
            routes,
            inbreeding: inbreeding.iter().map(|f| f.get()).collect(),
            sample_names: cohort.sample_names().map(str::to_owned).collect(),
            sample_of_read_group,
            index_in_sample,
            shapes,
            lowest_mapq,
            contamination_measured,
            estimated,
        }
    }

    /// The collector the first pass feeds, comparing each sample with the pooled cohort.
    pub fn collector(&self) -> FirstPassCollector {
        FirstPassCollector::new(
            self.routes.clone(),
            self.inbreeding.clone(),
            self.sample_of_read_group.clone(),
        )
    }
}

/// **The `[misplacement]` section the first pass hands back** (plan §5.2): the plan's
/// `estimate_parameters` rows copied as they are, and one `first_pass` row for each shallow read
/// group the collector fitted, rows in sample-name order and then header order, classes in the
/// rows' order. A shallow row's foreign slot is `contamination` where the run's contamination fit
/// measured the read group and `none` otherwise: a shallow sample takes no `s` (spec §10 Q4).
pub(super) fn section_of(plan: &MisplacementPlan, outcomes: &[ReadGroupOutcome]) -> Misplacement {
    let classes_of = plan.estimated.classes_by_read_group();
    let mut rows: Vec<(MisplacementReadGroupRow, Vec<MisplacementClassRow>)> = plan
        .estimated
        .read_groups
        .iter()
        .map(|row| {
            let classes = classes_of
                .get(&(row.sample.as_str(), row.read_group))
                .map(|classes| classes.iter().map(|&class| class.clone()).collect())
                .unwrap_or_default();
            (row.clone(), classes)
        })
        .collect();
    for outcome in outcomes {
        let at = outcome.read_group.get() as usize;
        let shape = plan.shapes[at];
        let fitted_from = match (&outcome.table, outcome.route) {
            (None, SampleRoute::OwnReads | SampleRoute::SettledSites) => "no_floor",
            (_, route) => route.word(),
        };
        let measured = plan
            .contamination_measured
            .get(at)
            .copied()
            .unwrap_or(false);
        let index = plan.index_in_sample[at];
        let name = &plan.sample_names[outcome.sample];
        let classes = outcome
            .table
            .as_ref()
            .map(|table| MisplacementClassRow::rows_of(name, index, table))
            .unwrap_or_default();
        rows.push((
            MisplacementReadGroupRow {
                read_group: index,
                sample: name.clone(),
                top_mapq: shape.top_mapq,
                fragment_bound: shape.fragment_bound,
                paired: shape.paired,
                fitted_from: fitted_from.to_owned(),
                sites: outcome.sites,
                floor: outcome.table.as_ref().and_then(|table| table.floor),
                foreign_share: None,
                foreign_share_from: if measured { "contamination" } else { "none" }.to_owned(),
                fitted_by: FITTED_BY_FIRST_PASS.to_owned(),
                expected_reference_in_foreign: None,
                reference_in_foreign_positions: None,
            },
            classes,
        ));
    }
    rows.sort_by(|(one, _), (other, _)| {
        one.sample
            .cmp(&other.sample)
            .then(one.read_group.cmp(&other.read_group))
    });
    let mut read_groups = Vec::with_capacity(rows.len());
    let mut classes = Vec::new();
    for (row, of_row) in rows {
        read_groups.push(row);
        classes.extend(of_row);
    }
    Misplacement {
        read_groups,
        classes,
    }
}

/// **One line a read group for the terminal**: its sample, how its table was fitted, the sites,
/// the floor and the foreign share, and its fitted classes as Phred.
pub(super) fn report_lines(section: &Misplacement) -> Vec<String> {
    let classes_of = section.classes_by_read_group();
    section
        .read_groups
        .iter()
        .map(|row| {
            let classes: Vec<String> = classes_of
                .get(&(row.sample.as_str(), row.read_group))
                .map(Vec::as_slice)
                .unwrap_or_default()
                .iter()
                .filter(|class| class.warrant != "stated")
                .map(|class| {
                    format!(
                        "{}{}{}:{:.1}",
                        if usize::from(class.mapq_part) == crate::parameter_estimation::misplacement_table::TOP_MAPQ_PART {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::parameters_file::FITTED_BY_ESTIMATE_PARAMETERS;
    use crate::calling::parameters_file::tests_support::an_estimate_parameters_row;
    use crate::parameter_estimation::misplacement_table::MisplacementTable;
    use crate::types::ReadGroupId;

    /// A plan of two samples: `deep` (read groups 0 and 1, `estimate-parameters` rows for both)
    /// and `shallow` (read group 2), every read group measured by the contamination fit where
    /// `batched`.
    fn a_plan(batched: bool) -> MisplacementPlan {
        let row = |read_group: u32| {
            let mut row = an_estimate_parameters_row();
            row.sample = "deep".to_owned();
            row.read_group = read_group;
            row
        };
        let mut class = crate::calling::parameters_file::tests_support::a_misplacement_section()
            .classes[0]
            .clone();
        class.sample = "deep".to_owned();
        class.read_group = 1;
        MisplacementPlan {
            routes: vec![SampleRoute::OwnReads, SampleRoute::SettledSites],
            inbreeding: vec![0.0, 0.0],
            sample_names: vec!["deep".to_owned(), "shallow".to_owned()],
            sample_of_read_group: vec![0, 0, 1],
            index_in_sample: vec![0, 1, 0],
            shapes: vec![ReadGroupShape::FALLBACK; 3],
            lowest_mapq: vec![0; 3],
            contamination_measured: if batched { vec![true; 3] } else { Vec::new() },
            estimated: Misplacement {
                read_groups: vec![row(0), row(1)],
                classes: vec![class],
            },
        }
    }

    fn a_shallow_outcome(floor: Option<f64>) -> ReadGroupOutcome {
        ReadGroupOutcome {
            read_group: ReadGroupId(2),
            sample: 1,
            route: SampleRoute::SettledSites,
            sites: 3_000,
            table: floor.map(|floor| MisplacementTable {
                entries: Vec::new(),
                floor: Some(floor),
            }),
        }
    }

    /// **The section keeps the `estimate_parameters` rows as they came and adds the first pass's
    /// own** (`read_stray_floor_in_census.md` §5.2), in sample-name and header order; in a batched
    /// run, the deep read groups' slot says `floor` and the shallow one's `contamination`, and
    /// without batches the shallow one's says `none`.
    #[test]
    fn the_section_keeps_the_deep_rows_and_adds_the_shallow_ones() {
        let plan = a_plan(true);
        let section = section_of(&plan, &[a_shallow_outcome(Some(0.01))]);
        let order: Vec<(&str, u32, &str)> = section
            .read_groups
            .iter()
            .map(|row| (row.sample.as_str(), row.read_group, row.fitted_by.as_str()))
            .collect();
        assert_eq!(
            order,
            vec![
                ("deep", 0, FITTED_BY_ESTIMATE_PARAMETERS),
                ("deep", 1, FITTED_BY_ESTIMATE_PARAMETERS),
                ("shallow", 0, FITTED_BY_FIRST_PASS),
            ]
        );
        assert_eq!(section.read_groups[..2], plan.estimated.read_groups[..]);
        assert_eq!(section.classes, plan.estimated.classes);
        assert_eq!(section.read_groups[0].foreign_share_from, "floor");
        let shallow = &section.read_groups[2];
        assert_eq!(shallow.fitted_from, "settled_sites");
        assert_eq!(shallow.floor, Some(0.01));
        assert_eq!(shallow.foreign_share, None);
        assert_eq!(shallow.foreign_share_from, "contamination");

        let unbatched = section_of(&a_plan(false), &[a_shallow_outcome(None)]);
        assert_eq!(unbatched.read_groups[2].foreign_share_from, "none");
        assert_eq!(unbatched.read_groups[2].fitted_from, "no_floor");
    }

    /// **A second run replaces the first pass's rows and keeps the deep ones**: the section a
    /// first run wrote, read back as the next run's plan does (its `estimate_parameters` rows
    /// only), gives the same deep rows and the new shallow row.
    #[test]
    fn a_second_run_replaces_the_first_passs_rows_and_keeps_the_deep_ones() {
        let first = section_of(&a_plan(false), &[a_shallow_outcome(Some(0.01))]);
        let mut again = a_plan(false);
        again.estimated = first.fitted_by_estimate_parameters();
        let second = section_of(&again, &[a_shallow_outcome(Some(0.02))]);
        assert_eq!(second.read_groups.len(), 3);
        assert_eq!(second.read_groups[..2], first.read_groups[..2]);
        assert_eq!(second.read_groups[2].floor, Some(0.02));
    }
}
