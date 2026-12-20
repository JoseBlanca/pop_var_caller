//! **The read-stray model at calling** (`doc/devel/ng/spec/read_stray.md` §3.1, §5): for each read
//! group, the chance a read of each class came from elsewhere, and the share of its reads that came
//! from another individual.
//!
//! A read scores
//!
//! ```text
//! (1 − m_r) · ((1 − s) · own + s · u)  +  m_r · u,      u = 1
//! m_r = 1 − (1 − a_r)(1 − d_r)
//! ```
//!
//! `d_r` arrives with the read, pooled in the psp's misplacement sums. This module supplies the
//! other two: `a_r`, the aligner's share, from the read group's table where it was fitted and from
//! the read's own MAPQ where it was not; and `s`, the foreign share, where it was fitted from the
//! floor. A read group with `s` is scored with it whether or not batches were declared; one
//! without it is scored with the contamination fit's `c`, if any (§5.1, amended 2026-12-17).
//!
//! **Present exactly where the psps were written under the read-stray model.** A run over psps
//! written without it scores every read as principled did, with MAPQ in the read's error and in its
//! misplacement weight; such a run carries no [`ReadStrayParameters`] at all.

use crate::calling::parameters_file::Misplacement;
use crate::float;
use crate::read::read_class::ReadClassCode;
use crate::types::ReadGroupId;

/// The class of reads whose class is not known: no table holds an entry for it, so its reads
/// score at their stated chance.
pub const UNCLASSED: ReadClassCode = ReadClassCode(u8::MAX);

/// Each read group's misplacement table and foreign share, indexed by [`ReadGroupId`].
#[derive(Debug, Clone, PartialEq)]
pub struct ReadStrayParameters {
    read_groups: Vec<ReadGroupStray>,
    /// `δ`, the chance the other copy carries a variant at a site; `None` scores reads placed here
    /// from elsewhere at `u = 1` (spec §3.1, amended 2026-12-14).
    site_divergence: Option<f64>,
    /// `q`, the chance a foreign read shows a variant; `None` scores it at `u = 1`.
    foreign_variant_frequency: Option<f64>,
}

/// One read group's part of [`ReadStrayParameters`].
#[derive(Debug, Clone, PartialEq, Default)]
struct ReadGroupStray {
    /// `ln(1 − t_k)` for each class code, `None` for a class the table holds no entry for, which
    /// then scores at its stated value. `None` as a whole where the table is absent.
    ln_placed_by_class: Option<Vec<Option<f64>>>,
    /// `s`, where fitted.
    foreign_share: Option<f64>,
}

/// Why a `[misplacement]` section could not be used for this run.
#[derive(Debug, thiserror::Error, PartialEq)]
pub enum ReadStrayParametersError {
    #[error(
        "the [misplacement] section names read group {read_group} of sample {sample}, which this \
         run does not have"
    )]
    UnknownReadGroup { sample: String, read_group: u32 },
    #[error(
        "the [misplacement] section holds a class `{mate}` at MAPQ part {mapq_part}, which no read class is"
    )]
    UnknownClass { mapq_part: u8, mate: String },
    #[error(
        "the [misplacement] section gives read group {read_group} a chance of {chance}, outside 0 to 1"
    )]
    ChanceOutOfRange { read_group: u32, chance: f64 },
    #[error(
        "the [misplacement] section gives read group {read_group} a foreign share of {share}, outside 0 to 1/2"
    )]
    ShareOutOfRange { read_group: u32, share: f64 },
    /// A read group of a sample of 15 reads a position or more whose table, floor and foreign
    /// share `estimate-parameters` did not fit: the file was written by an older build, or for
    /// other psps.
    #[error(
        "sample {sample} is read deeply enough (15 reads a position or more) to have its \
         misplacement table fitted by estimate-parameters, and the parameters file has no row \
         estimate-parameters wrote for its read group {read_group}; run estimate-parameters on \
         these psps with this build and call with the file it writes"
    )]
    NoRowForADeepReadGroup { sample: String, read_group: u32 },
    /// A parameters file of a format before the one in which `estimate-parameters` fits the deep
    /// samples' tables, used with psps walked under the read-stray model.
    #[error(
        "the parameters file is of format {format}, written before estimate-parameters fitted the \
         misplacement tables of deep samples (format {wanted}), and these psps were walked under \
         the read-stray model; run estimate-parameters on these psps with this build and call \
         with the file it writes"
    )]
    FileOlderThanItsDeepRows { format: u32, wanted: u32 },
}

/// `δ` by default: the misplacement model's divergence between copies (3 in 100).
/// `PVC_READ_STRAY_SITE=off` gives `u = 1`, and `=<δ>` another value; for measurement, not an
/// interface.
fn default_site_divergence() -> Option<f64> {
    match std::env::var("PVC_READ_STRAY_SITE") {
        Ok(v) if v == "off" => None,
        Ok(v) => v.parse::<f64>().ok().filter(|v| *v > 0.0 && *v < 1.0),
        Err(_) => Some(crate::read::misplacement::DEFAULT_MODEL.divergence),
    }
}

/// **`q` by default, where no batches are declared: 1 in 3.** Not fitted: without batches the
/// contaminant's frequency at the site is unknown, and 1 in 3 is the value measured (spec §3.1,
/// amended 2026-12-14). `PVC_READ_STRAY_FOREIGN_Q=off` gives `u = 1`, and `=<q>` another value;
/// for measurement, not an interface.
fn default_foreign_variant_frequency() -> Option<f64> {
    match std::env::var("PVC_READ_STRAY_FOREIGN_Q") {
        Ok(v) if v == "off" => None,
        Ok(v) => v.parse::<f64>().ok().filter(|v| (0.0..=1.0).contains(v)),
        Err(_) => Some(FOREIGN_VARIANT_FREQUENCY),
    }
}

/// [`default_foreign_variant_frequency`]'s value.
pub const FOREIGN_VARIANT_FREQUENCY: f64 = 1.0 / 3.0;

impl ReadStrayParameters {
    /// Every table and every foreign share absent: each read's aligner share at its stated MAPQ,
    /// and no foreign share. What a run without a `[misplacement]` section calls with, and the
    /// starting point [`Self::from_section`] fills in.
    #[must_use]
    pub fn absent(read_group_count: usize) -> Self {
        Self {
            read_groups: vec![ReadGroupStray::default(); read_group_count],
            site_divergence: default_site_divergence(),
            foreign_variant_frequency: default_foreign_variant_frequency(),
        }
    }

    /// The same tables with reads from elsewhere scored at `u = 1` in both slots, as before the
    /// 2026-12-14 amendment: for tests that check the tables' plumbing against that row.
    #[must_use]
    pub fn with_uniform_elsewhere(mut self) -> Self {
        self.site_divergence = None;
        self.foreign_variant_frequency = None;
        self
    }

    /// `δ`, the chance the other copy carries a variant at a site, or `None` for `u = 1`.
    #[must_use]
    pub fn site_divergence(&self) -> Option<f64> {
        self.site_divergence
    }

    /// `q`, the chance a foreign read shows a variant, or `None` for `u = 1`.
    #[must_use]
    pub fn foreign_variant_frequency(&self) -> Option<f64> {
        self.foreign_variant_frequency
    }

    /// The tables and shares of a parameters file's `[misplacement]` section, for a run whose
    /// samples hold `read_groups_of_each_sample`: each sample's name and its read groups' run ids, in
    /// its psp header's order. A section's rows name a read group by its sample and its index there.
    ///
    /// # Errors
    ///
    /// A section that names a read group this run lacks, names a class no read class is, or holds
    /// a chance or a share out of range.
    pub fn from_section(
        section: &Misplacement,
        read_groups_of_each_sample: &[(&str, &[ReadGroupId])],
    ) -> Result<Self, ReadStrayParametersError> {
        let read_group_count = read_groups_of_each_sample
            .iter()
            .map(|(_, groups)| groups.len())
            .sum();
        let mut out = Self::absent(read_group_count);
        // Each sample's read groups by name, the first sample of a name as a scan would find it;
        // looked up for every row and class row, of which a large cohort holds about 100,000.
        let mut groups_of: std::collections::HashMap<&str, &[ReadGroupId]> =
            std::collections::HashMap::new();
        for (name, groups) in read_groups_of_each_sample {
            groups_of.entry(name).or_insert(groups);
        }
        let slot = |sample: &str, read_group: u32| {
            groups_of
                .get(sample)
                .and_then(|groups| groups.get(read_group as usize))
                .map(|id| id.get() as usize)
                .filter(|&at| at < read_group_count)
                .ok_or_else(|| ReadStrayParametersError::UnknownReadGroup {
                    sample: sample.to_owned(),
                    read_group,
                })
        };
        for row in &section.read_groups {
            let at = slot(&row.sample, row.read_group)?;
            if let Some(share) = row.foreign_share {
                if !(0.0..=0.5).contains(&share) {
                    return Err(ReadStrayParametersError::ShareOutOfRange {
                        read_group: row.read_group,
                        share,
                    });
                }
                out.read_groups[at].foreign_share = Some(share);
            }
            // **A table is fitted where the section has a floor for it**: the floor is what the
            // fit measured its excesses above, and a read group without one has its table absent.
            if row.floor.is_some() {
                out.read_groups[at].ln_placed_by_class = Some(vec![None; ReadClassCode::COUNT]);
            }
        }
        let shares: Vec<f64> = out
            .read_groups
            .iter()
            .filter_map(|group| group.foreign_share)
            .collect();
        if !shares.is_empty() {
            crate::calling::quality::artifact_correction::record_run_foreign_share(
                shares.iter().sum::<f64>() / shares.len() as f64,
            );
        }
        for row in &section.classes {
            let at = slot(&row.sample, row.read_group)?;
            let placement = match row.mate.as_str() {
                "in_place" => 0,
                "elsewhere" => 1,
                "unpaired" => 2,
                _ => {
                    return Err(ReadStrayParametersError::UnknownClass {
                        mapq_part: row.mapq_part,
                        mate: row.mate.clone(),
                    });
                }
            };
            let code = usize::from(row.mapq_part) * 3 + placement;
            if code >= ReadClassCode::UNFINGERPRINTED {
                return Err(ReadStrayParametersError::UnknownClass {
                    mapq_part: row.mapq_part,
                    mate: row.mate.clone(),
                });
            }
            let code = if row.fingerprint {
                code + usize::from(ReadClassCode::FINGERPRINT_OFFSET)
            } else {
                code
            };
            if !(0.0..=1.0).contains(&row.chance) {
                return Err(ReadStrayParametersError::ChanceOutOfRange {
                    read_group: row.read_group,
                    chance: row.chance,
                });
            }
            // A class row for a read group with no floor is a record of the stated value, and the
            // stated value is what an absent table scores with already.
            if let Some(table) = out.read_groups[at].ln_placed_by_class.as_mut() {
                table[code] = Some(float::ln_1p(-row.chance));
            }
        }
        Ok(out)
    }

    /// Set read group `read_group`'s table from `ln(1 − t_k)` per class code (`None` for a class
    /// without an entry) and its foreign share. For tests.
    pub fn set_read_group(
        &mut self,
        read_group: ReadGroupId,
        ln_placed_by_class: Option<Vec<Option<f64>>>,
        foreign_share: Option<f64>,
    ) {
        if let Some(table) = &ln_placed_by_class {
            assert_eq!(table.len(), ReadClassCode::COUNT, "one entry a class code");
        }
        self.read_groups[read_group.get() as usize] = ReadGroupStray {
            ln_placed_by_class,
            foreign_share,
        };
    }

    /// How many read groups this covers.
    #[must_use]
    pub fn read_group_count(&self) -> usize {
        self.read_groups.len()
    }

    /// Whether `read_group`'s table was fitted. Where it was, the mapping-quality contrast is
    /// switched off for its reads: the table already measured what their MAPQ says (§10 Q1).
    #[must_use]
    pub fn table_fitted(&self, read_group: ReadGroupId) -> bool {
        self.of(read_group).ln_placed_by_class.is_some()
    }

    /// `s` for `read_group`, where fitted.
    #[must_use]
    pub fn foreign_share(&self, read_group: ReadGroupId) -> Option<f64> {
        self.of(read_group).foreign_share
    }

    /// `ln(1 − a)` for `reads` reads of `class` in `read_group` whose MAPQs sum to `mapq_sum`: the
    /// table's entry where it has one, the stated value at their mean MAPQ otherwise.
    #[must_use]
    pub fn ln_aligner_placed(
        &self,
        read_group: ReadGroupId,
        class: ReadClassCode,
        reads: u32,
        mapq_sum: u32,
    ) -> f64 {
        self.of(read_group)
            .ln_placed_by_class
            .as_ref()
            .and_then(|table| table.get(usize::from(class.0)).copied().flatten())
            .unwrap_or_else(|| stated_ln_placed(reads, mapq_sum))
    }

    fn of(&self, read_group: ReadGroupId) -> &ReadGroupStray {
        let at = read_group.get() as usize;
        self.read_groups.get(at).unwrap_or_else(|| {
            panic!(
                "read group {at} has no read-stray entry; the run supplied {}",
                self.read_groups.len()
            )
        })
    }
}

/// `ln(1 − 10^(−MAPQ/10))` at the mean MAPQ of `reads` reads summing to `mapq_sum`: the aligner's
/// own statement. Zero reads state nothing.
#[must_use]
pub fn stated_ln_placed(reads: u32, mapq_sum: u32) -> f64 {
    if reads == 0 {
        return 0.0;
    }
    let mean = f64::from(mapq_sum) / f64::from(reads);
    float::ln_1p(-float::powf(10.0, -mean / 10.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::parameters_file::{MisplacementClassRow, MisplacementReadGroupRow};

    fn read_group_row(
        read_group: u32,
        sample: &str,
        floor: Option<f64>,
    ) -> MisplacementReadGroupRow {
        MisplacementReadGroupRow {
            read_group,
            sample: sample.to_owned(),
            top_mapq: 60,
            fragment_bound: 1500,
            paired: true,
            fitted_from: if floor.is_some() {
                "own_reads"
            } else {
                "shallow_alone"
            }
            .to_owned(),
            sites: 10,
            floor,
            foreign_share: floor.map(|_| 0.01),
            foreign_share_from: "floor".to_owned(),
            fitted_by: crate::calling::parameters_file::FITTED_BY_FIRST_PASS.to_owned(),
            expected_reference_in_foreign: None,
            reference_in_foreign_positions: None,
        }
    }

    fn class_row(
        sample: &str,
        read_group: u32,
        mapq_part: u8,
        mate: &str,
        chance: f64,
    ) -> MisplacementClassRow {
        MisplacementClassRow {
            sample: sample.to_owned(),
            read_group,
            mapq_part,
            mate: mate.to_owned(),
            fingerprint: false,
            chance,
            warrant: "fitted".to_owned(),
            reads: 500.0,
        }
    }

    #[test]
    fn the_stated_value_is_the_aligners_chance_at_the_mean_mapq() {
        // Two reads at MAPQ 10 and 30 average 20: one chance in 100.
        let ln = stated_ln_placed(2, 40);
        assert!((ln - float::ln_1p(-0.01)).abs() < 1e-15);
        assert_eq!(stated_ln_placed(0, 0), 0.0);
        // MAPQ 0 says the read is anywhere: ln(1 − 1).
        assert_eq!(stated_ln_placed(1, 0), f64::NEG_INFINITY);
    }

    #[test]
    fn a_fitted_table_answers_where_it_has_an_entry_and_the_stated_value_elsewhere() {
        let section = Misplacement {
            read_groups: vec![
                read_group_row(0, "a", Some(1e-4)),
                read_group_row(0, "b", None),
            ],
            classes: vec![
                class_row("a", 0, 2, "elsewhere", 0.2),
                class_row("b", 0, 2, "elsewhere", 0.2),
            ],
        };
        let parameters = ReadStrayParameters::from_section(
            &section,
            &[("a", &[ReadGroupId(0)]), ("b", &[ReadGroupId(1)])],
        )
        .unwrap();
        let rg0 = ReadGroupId(0);
        let rg1 = ReadGroupId(1);
        let band_two_elsewhere = ReadClassCode(2 * 3 + 1);
        assert!(parameters.table_fitted(rg0));
        assert!(!parameters.table_fitted(rg1));
        assert_eq!(parameters.foreign_share(rg0), Some(0.01));
        assert_eq!(parameters.foreign_share(rg1), None);
        assert_eq!(
            parameters.ln_aligner_placed(rg0, band_two_elsewhere, 3, 75),
            float::ln_1p(-0.2)
        );
        // No floor: the class row is a record, and the reads' own MAPQ decides.
        assert_eq!(
            parameters.ln_aligner_placed(rg1, band_two_elsewhere, 3, 75),
            stated_ln_placed(3, 75)
        );
        // A class the fitted table holds no entry for.
        assert_eq!(
            parameters.ln_aligner_placed(rg0, ReadClassCode::TOP_IN_PLACE, 2, 120),
            stated_ln_placed(2, 120)
        );
    }

    /// **The first pass scores with the rows `estimate-parameters` wrote, and only those**
    /// (`read_stray_floor_in_census.md` §5.1): from a section holding one row of each writer,
    /// the filtered section gives the deep read group its table and share, and leaves the read
    /// group whose row an earlier first pass wrote absent.
    #[test]
    fn the_first_pass_reads_only_the_rows_estimate_parameters_wrote() {
        let mut deep = read_group_row(0, "a", Some(1e-4));
        deep.fitted_by = crate::calling::parameters_file::FITTED_BY_ESTIMATE_PARAMETERS.to_owned();
        let mut shallow = read_group_row(0, "b", Some(2e-4));
        shallow.fitted_from = "settled_sites".to_owned();
        shallow.foreign_share = None;
        let section = Misplacement {
            read_groups: vec![deep, shallow],
            classes: vec![
                class_row("a", 0, 2, "elsewhere", 0.2),
                class_row("b", 0, 2, "elsewhere", 0.3),
            ],
        };
        let read = ReadStrayParameters::from_section(
            &section.fitted_by_estimate_parameters(),
            &[("a", &[ReadGroupId(0)]), ("b", &[ReadGroupId(1)])],
        )
        .unwrap();
        assert!(read.table_fitted(ReadGroupId(0)));
        assert_eq!(read.foreign_share(ReadGroupId(0)), Some(0.01));
        assert!(!read.table_fitted(ReadGroupId(1)));
        assert_eq!(read.foreign_share(ReadGroupId(1)), None);
    }

    /// **A fingerprinted class row lands in the fingerprinted half of the codes** (spec §3.5), and
    /// the unfingerprinted class of the same MAPQ band and placement keeps its own chance.
    #[test]
    fn a_fingerprinted_class_row_is_its_own_class() {
        let mut fingerprinted = class_row("a", 0, 2, "elsewhere", 0.3);
        fingerprinted.fingerprint = true;
        let section = Misplacement {
            read_groups: vec![read_group_row(0, "a", Some(1e-4))],
            classes: vec![class_row("a", 0, 2, "elsewhere", 0.2), fingerprinted],
        };
        let parameters =
            ReadStrayParameters::from_section(&section, &[("a", &[ReadGroupId(0)])]).unwrap();
        let rg0 = ReadGroupId(0);
        let plain = ReadClassCode(2 * 3 + 1);
        assert_eq!(
            parameters.ln_aligner_placed(rg0, plain, 3, 75),
            float::ln_1p(-0.2)
        );
        assert_eq!(
            parameters.ln_aligner_placed(rg0, plain.with_fingerprint(), 3, 75),
            float::ln_1p(-0.3)
        );
    }

    #[test]
    fn a_section_for_another_run_is_refused() {
        let section = Misplacement {
            read_groups: vec![read_group_row(0, "a", Some(1e-4))],
            classes: vec![],
        };
        assert!(matches!(
            ReadStrayParameters::from_section(&section, &[("b", &[ReadGroupId(0)])]),
            Err(ReadStrayParametersError::UnknownReadGroup { .. })
        ));
        assert!(matches!(
            ReadStrayParameters::from_section(&section, &[("a", &[])]),
            Err(ReadStrayParametersError::UnknownReadGroup { .. })
        ));
        let bad_class = Misplacement {
            read_groups: vec![read_group_row(0, "a", Some(1e-4))],
            classes: vec![class_row("a", 0, 2, "sideways", 0.2)],
        };
        assert!(matches!(
            ReadStrayParameters::from_section(&bad_class, &[("a", &[ReadGroupId(0)])]),
            Err(ReadStrayParametersError::UnknownClass { .. })
        ));
    }
}
