//! **The misplacement tables in `call-from-psps`** (`doc/devel/ng/spec/read_stray.md` §3.3; plan
//! `doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §5): which rows of the parameters file
//! each pass scores with, the refusal of a file that lacks the deep samples' rows, what the first
//! pass is told about each sample and read group, and the `[misplacement]` section written into
//! `--parameters` at its end.
//!
//! **Two writers, one section.** `estimate-parameters` fits each deep sample's read groups (15
//! reads a position or more) from the census; the first pass scores with those rows, fits the
//! shallow cohort samples' tables from settled sites, and writes the section back with the deep
//! rows unchanged and its own rows replacing any an earlier run left.

use std::path::Path;

use crate::calling::misplacement_collector::{FirstPassCollector, ReadGroupOutcome};
use crate::calling::parameters_file::{
    FITTED_BY_ESTIMATE_PARAMETERS, FITTED_BY_FIRST_PASS,
    FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS, FORMAT_THAT_ADDED_THE_MISPLACEMENT, Misplacement,
    MisplacementClassRow, MisplacementReadGroupRow,
};
use crate::calling::read_stray::ReadStrayParametersError;
use crate::parameter_estimation::misplacement_table::SampleRoute;
use crate::read::read_class::ReadGroupShape;
use crate::run::{OpenPspCohort, SampleMisplacementShape};
use crate::types::InbreedingF;

use super::autozygosity::{AutozygosityStepError, read_parameters_file, write_replacing};

/// **Refuse a parameters file that does not carry the deep samples' rows** (plan §5.1, §7
/// question 5), for a cohort walked under the read-stray model. `format` is the file's format
/// version; `shapes` and `sample_names` are the cohort's, in its order. Refused:
///
/// - a file of a format before the one in which `estimate-parameters` writes such rows;
/// - a deep read group (route [`SampleRoute::OwnReads`]) with a row some other command wrote and
///   none `estimate-parameters` wrote: the section an earlier build's first pass left;
/// - a deep read group with no row at all, where the section holds `estimate_parameters` rows for
///   other read groups: a file fitted for other psps.
///
/// **A deep read group with no row in a section without `estimate_parameters` rows is not
/// refused**, nor is a file without the section. `estimate-parameters` writes a row for every
/// deep read group, so such a file was written by a calling run: the parameters file a run logs,
/// which carries no `[misplacement]`, handed back as `--parameters`, perhaps with the shallow rows
/// this run's first pass then added. Such a run scores every deep read group with its table absent,
/// as a `--defaults` run does. The rule reads the file's content alone, so the first pass and the
/// calling pass after it judge a file alike.
///
/// # Errors
///
/// [`ReadStrayParametersError::FileOlderThanItsDeepRows`] or
/// [`ReadStrayParametersError::NoRowForADeepReadGroup`], naming the first such read group.
pub(super) fn refuse_a_file_without_the_deep_rows<'a>(
    format: u32,
    section: Option<&Misplacement>,
    shapes: &[SampleMisplacementShape],
    sample_names: impl IntoIterator<Item = &'a str>,
) -> Result<(), ReadStrayParametersError> {
    if format < FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS {
        return Err(ReadStrayParametersError::FileOlderThanItsDeepRows {
            format,
            wanted: FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS,
        });
    }
    let Some(section) = section else {
        return Ok(());
    };
    let fitted_by_estimate_parameters = section
        .read_groups
        .iter()
        .any(|row| row.fitted_by == FITTED_BY_ESTIMATE_PARAMETERS);
    // Each read group's first row, looked up rather than scanned for: thousands of samples
    // hold thousands of rows.
    let mut first_row: std::collections::HashMap<(&str, u32), &MisplacementReadGroupRow> =
        std::collections::HashMap::new();
    for row in &section.read_groups {
        first_row
            .entry((row.sample.as_str(), row.read_group))
            .or_insert(row);
    }
    for (shape, name) in shapes.iter().zip(sample_names) {
        if shape.route != SampleRoute::OwnReads {
            continue;
        }
        for index in 0..shape.read_groups.len() as u32 {
            let refused = match first_row.get(&(name, index)) {
                Some(row) => row.fitted_by != FITTED_BY_ESTIMATE_PARAMETERS,
                None => fitted_by_estimate_parameters,
            };
            if refused {
                return Err(ReadStrayParametersError::NoRowForADeepReadGroup {
                    sample: name.to_owned(),
                    read_group: index,
                });
            }
        }
    }
    Ok(())
}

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

/// **The `[misplacement]` section the first pass writes** (plan §5.2): the plan's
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

    fn deep_and_shallow() -> Vec<SampleMisplacementShape> {
        vec![
            SampleMisplacementShape {
                route: SampleRoute::OwnReads,
                read_groups: vec![
                    (ReadGroupId(0), ReadGroupShape::FALLBACK),
                    (ReadGroupId(1), ReadGroupShape::FALLBACK),
                ],
                lowest_mapq: 20,
            },
            SampleMisplacementShape {
                route: SampleRoute::SettledSites,
                read_groups: vec![(ReadGroupId(2), ReadGroupShape::FALLBACK)],
                lowest_mapq: 20,
            },
        ]
    }

    /// **A deep read group without an `estimate_parameters` row is refused, naming the sample, the
    /// read group and `estimate-parameters`** (plan §5.1): one whose row the first pass wrote, and
    /// one with no row beside a deep read group that has one. A file of format 14 is refused
    /// whatever it holds (§7 question 5). Accepted: a file with both deep rows (the shallow sample
    /// needs none), a file without the section, and a section with no row for either deep read
    /// group and none `estimate-parameters` wrote, which is what a logged file looks like after a
    /// first pass.
    #[test]
    fn a_deep_read_group_without_its_row_is_refused() {
        let shapes = deep_and_shallow();
        let names = ["deep", "shallow"];
        let complete = a_plan(false).estimated;
        assert_eq!(
            refuse_a_file_without_the_deep_rows(15, Some(&complete), &shapes, names),
            Ok(())
        );
        assert_eq!(
            refuse_a_file_without_the_deep_rows(15, None, &shapes, names),
            Ok(())
        );
        let missing = |section: Option<&Misplacement>| {
            refuse_a_file_without_the_deep_rows(15, section, &shapes, names)
                .expect_err("a deep read group has no row")
        };
        let mut shallow_only = complete.clone();
        shallow_only.read_groups = vec![MisplacementReadGroupRow {
            sample: "shallow".to_owned(),
            read_group: 0,
            fitted_from: "settled_sites".to_owned(),
            fitted_by: FITTED_BY_FIRST_PASS.to_owned(),
            foreign_share: None,
            expected_reference_in_foreign: None,
            reference_in_foreign_positions: None,
            ..an_estimate_parameters_row()
        }];
        shallow_only.classes.clear();
        assert_eq!(
            refuse_a_file_without_the_deep_rows(15, Some(&shallow_only), &shapes, names),
            Ok(())
        );
        let mut first_pass_only = complete.clone();
        for row in &mut first_pass_only.read_groups {
            row.fitted_by = FITTED_BY_FIRST_PASS.to_owned();
        }
        let error = missing(Some(&first_pass_only));
        assert_eq!(
            error,
            ReadStrayParametersError::NoRowForADeepReadGroup {
                sample: "deep".to_owned(),
                read_group: 0,
            }
        );
        let said = error.to_string();
        assert!(
            said.contains("sample deep") && said.contains("run estimate-parameters"),
            "{said}"
        );
        assert!(!said.contains("  "), "{said}");

        let mut one_missing = complete.clone();
        one_missing.read_groups.truncate(1);
        assert!(matches!(
            missing(Some(&one_missing)),
            ReadStrayParametersError::NoRowForADeepReadGroup { read_group: 1, .. }
        ));

        let older = refuse_a_file_without_the_deep_rows(14, Some(&complete), &shapes, names)
            .expect_err("a format-14 file is refused");
        assert_eq!(
            older,
            ReadStrayParametersError::FileOlderThanItsDeepRows {
                format: 14,
                wanted: 15
            }
        );
        assert!(older.to_string().contains("run estimate-parameters"));
        assert!(!older.to_string().contains("  "));
    }
}
