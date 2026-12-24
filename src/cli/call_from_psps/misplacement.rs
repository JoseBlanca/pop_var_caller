//! **The misplacement tables in `call-from-psps`** (`doc/devel/ng/spec/read_stray.md` §3.3; plan
//! `doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §5): the refusal of a parameters file
//! that lacks the deep samples' rows. Calling scores with every row of the file's
//! `[misplacement]` section; `estimate-parameters` writes them all, the deep samples' from the
//! census and the shallow samples' from its first pass over the psps.

use crate::calling::parameters_file::{
    FITTED_BY_ESTIMATE_PARAMETERS, FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS, Misplacement,
    MisplacementReadGroupRow,
};
use crate::calling::read_stray::ReadStrayParametersError;
use crate::parameter_estimation::misplacement_table::SampleRoute;
use crate::run::SampleMisplacementShape;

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
/// which carries no `[misplacement]`, handed back as `--parameters`. Such a run scores every deep
/// read group with its table absent, as a `--defaults` run does.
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::parameters_file::FITTED_BY_FIRST_PASS;
    use crate::calling::parameters_file::tests_support::an_estimate_parameters_row;
    use crate::read::read_class::ReadGroupShape;
    use crate::types::ReadGroupId;

    /// The `estimate_parameters` rows of a sample `deep` with two read groups.
    fn the_deep_rows() -> Misplacement {
        let row = |read_group: u32| {
            let mut row = an_estimate_parameters_row();
            row.sample = "deep".to_owned();
            row.read_group = read_group;
            row
        };
        Misplacement {
            read_groups: vec![row(0), row(1)],
            classes: Vec::new(),
        }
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
    /// group and none `estimate-parameters` wrote.
    #[test]
    fn a_deep_read_group_without_its_row_is_refused() {
        let shapes = deep_and_shallow();
        let names = ["deep", "shallow"];
        let complete = the_deep_rows();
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
